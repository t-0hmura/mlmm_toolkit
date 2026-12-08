"""Energy and force evaluation that skips terms among frozen atoms.

When a set of atoms never moves (the frozen layer of an ML/MM model), every MM
term whose atoms are all frozen contributes a constant energy and a constant
force that acts only on frozen atoms. :class:`FrozenSplit` keeps the terms with
at least one movable atom ("active" terms) and adds the frozen-only part as a
cached constant:

    E(x) = E_active(x) + E_frozen,    F(x) = F_active(x) + F_frozen

The frozen-only part is not stored as its own term list (for large systems the
frozen-frozen pairs are most of the pair list); it is the difference between a
full evaluation and an active evaluation at the same coordinates. It is keyed by
the exact frozen coordinates, so a call whose frozen atoms moved is evaluated
in full, never with a stale constant:

* first call with given frozen coordinates: one full evaluation, returned as is;
* second call with the same frozen coordinates: the active terms at the first
  coordinates give the constant, then the active terms at the new coordinates;
* later calls with the same frozen coordinates: the active terms only.

Only the native CPU path without autograd is split. The analytical Hessian does
not use this module.
"""

from __future__ import annotations

import atexit
import dataclasses
import os
import sys
import threading
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import torch

from .native.bonded import bonded_energy_force_native
from .native.nonbonded import nonbonded_energy_force_native
from .system import AmberSystem

# Pairs are masked in blocks so that the temporary boolean masks stay small for
# systems with ~1e8 pairs.
_MASK_BLOCK = 1 << 24

# Frozen-coordinate entries kept per split (different frozen coordinates appear
# when one model evaluates structures from different inputs).
_MAX_ENTRIES = 4

FullEval = Callable[[torch.Tensor], Tuple[torch.Tensor, torch.Tensor]]

# MLMM_DEBUG_FROZEN_SPLIT=1 writes one line to stderr per full evaluation (miss)
# with the largest frozen-coordinate change against the nearest cached entry,
# and a hit/miss summary at exit.
_DEBUG_ENV = "MLMM_DEBUG_FROZEN_SPLIT"


def _debug_enabled() -> bool:
    return os.environ.get(_DEBUG_ENV, "").strip() not in ("", "0")


def _keep_rows(frozen: torch.Tensor, *cols: torch.Tensor) -> torch.Tensor:
    """Boolean mask of terms that have at least one non-frozen atom."""
    n = int(cols[0].numel())
    if n == 0:
        return torch.zeros((0,), dtype=torch.bool, device=cols[0].device)
    keep = torch.empty((n,), dtype=torch.bool, device=cols[0].device)
    for start in range(0, n, _MASK_BLOCK):
        sl = slice(start, start + _MASK_BLOCK)
        all_frozen = frozen[cols[0][sl]]
        for c in cols[1:]:
            all_frozen = all_frozen & frozen[c[sl]]
        torch.logical_not(all_frozen, out=keep[sl])
    return keep


def _select_pairs(
    frozen: torch.Tensor, pair_i: torch.Tensor, pair_j: torch.Tensor
) -> Tuple[torch.Tensor, torch.Tensor]:
    """Active pairs in their original order, gathered block by block."""
    n = int(pair_i.numel())
    if n == 0:
        return pair_i.clone(), pair_j.clone()
    out_i: List[torch.Tensor] = []
    out_j: List[torch.Tensor] = []
    for start in range(0, n, _MASK_BLOCK):
        sl = slice(start, start + _MASK_BLOCK)
        bi, bj = pair_i[sl], pair_j[sl]
        keep = torch.logical_not(frozen[bi] & frozen[bj])
        out_i.append(bi[keep])
        out_j.append(bj[keep])
    return torch.cat(out_i), torch.cat(out_j)


def split_active_system(
    system: AmberSystem, frozen_atoms: Sequence[int]
) -> Tuple[AmberSystem, Dict[str, Tuple[int, int]]]:
    """Return a copy of ``system`` with only the terms that touch a movable atom.

    Atom-level data and parameter tables are shared with ``system``. The second
    value maps each term kind to ``(full count, active count)``.
    """
    natom = int(system.natom)
    frozen = torch.zeros((natom,), dtype=torch.bool, device=system.charge.device)
    if len(frozen_atoms):
        frozen[torch.as_tensor(list(frozen_atoms), dtype=torch.long, device=frozen.device)] = True

    s = system
    counts: Dict[str, Tuple[int, int]] = {}
    repl: Dict[str, torch.Tensor] = {}

    def take(kind: str, idx_cols: Sequence[str], value_cols: Sequence[str]) -> None:
        cols = [getattr(s, c) for c in idx_cols]
        keep = _keep_rows(frozen, *cols)
        counts[kind] = (int(keep.numel()), int(keep.sum()))
        for c in list(idx_cols) + list(value_cols):
            repl[c] = getattr(s, c)[keep]

    take("bond", ("bond_i", "bond_j"), ("bond_k", "bond_r0"))
    take("angle", ("angle_i", "angle_j", "angle_k"), ("angle_k0", "angle_t0"))
    take(
        "dihedral",
        ("dihed_i", "dihed_j", "dihed_k", "dihed_l"),
        ("dihed_force", "dihed_period", "dihed_phase"),
    )
    take("cmap", ("cmap_i", "cmap_j", "cmap_k", "cmap_l", "cmap_m"), ("cmap_type",))
    take("pair14", ("pair14_i", "pair14_j"), ("pair14_inv_scee", "pair14_inv_scnb"))

    pi, pj = _select_pairs(frozen, s.pair_i, s.pair_j)
    counts["pair"] = (int(s.pair_i.numel()), int(pi.numel()))
    repl["pair_i"] = pi
    repl["pair_j"] = pj
    return dataclasses.replace(s, **repl), counts


def active_energy_force(
    sub: AmberSystem, coords: torch.Tensor
) -> Tuple[torch.Tensor, torch.Tensor]:
    """``(E_total, force)`` of the terms in ``sub``, in the order ForceFieldTorch sums them."""
    e_bond, e_angle, e_dihed, e_cmap, f_bonded = bonded_energy_force_native(
        coords=coords,
        bond_i=sub.bond_i,
        bond_j=sub.bond_j,
        bond_k=sub.bond_k,
        bond_r0=sub.bond_r0,
        angle_i=sub.angle_i,
        angle_j=sub.angle_j,
        angle_k=sub.angle_k,
        angle_k0=sub.angle_k0,
        angle_t0=sub.angle_t0,
        dihed_i=sub.dihed_i,
        dihed_j=sub.dihed_j,
        dihed_k=sub.dihed_k,
        dihed_l=sub.dihed_l,
        dihed_force=sub.dihed_force,
        dihed_period=sub.dihed_period,
        dihed_phase=sub.dihed_phase,
        cmap_type=sub.cmap_type,
        cmap_i=sub.cmap_i,
        cmap_j=sub.cmap_j,
        cmap_k=sub.cmap_k,
        cmap_l=sub.cmap_l,
        cmap_m=sub.cmap_m,
        cmap_size=sub.cmap_size,
        cmap_delta=sub.cmap_delta,
        cmap_offset=sub.cmap_offset,
        cmap_coeff=sub.cmap_coeff,
    )
    e_coul, e_lj, e_coul14, e_lj14, f_nb = nonbonded_energy_force_native(
        coords=coords,
        charge=sub.charge,
        atom_type=sub.atom_type.long(),
        lj_acoef=sub.lj_acoef,
        lj_bcoef=sub.lj_bcoef,
        hb_acoef=sub.hb_acoef,
        hb_bcoef=sub.hb_bcoef,
        nb_index=sub.nb_index.long(),
        pair_i=sub.pair_i.long(),
        pair_j=sub.pair_j.long(),
        pair14_i=sub.pair14_i.long(),
        pair14_j=sub.pair14_j.long(),
        pair14_inv_scee=sub.pair14_inv_scee,
        pair14_inv_scnb=sub.pair14_inv_scnb,
        cpu_fast=True,
    )
    e_nb = e_coul + e_lj + e_coul14 + e_lj14
    energy = e_bond + e_angle + e_dihed + e_cmap + e_nb
    return energy, f_bonded + f_nb


@dataclasses.dataclass
class _Entry:
    frozen_xyz: torch.Tensor
    # Pending (seen once): the full result at x0.
    x0: Optional[torch.Tensor] = None
    e_full0: Optional[torch.Tensor] = None
    f_full0: Optional[torch.Tensor] = None
    # Ready: the frozen-only constant.
    e_frozen: Optional[torch.Tensor] = None
    f_frozen: Optional[torch.Tensor] = None


class FrozenSplit:
    """Active terms of one system for one frozen set, plus the frozen-only constants."""

    def __init__(self, system: AmberSystem, frozen_atoms: Sequence[int]):
        frozen = sorted({int(i) for i in frozen_atoms})
        natom = int(system.natom)
        if not frozen or frozen[0] < 0 or frozen[-1] >= natom:
            raise ValueError("frozen_atoms must be a non-empty list of atom indices of the system")
        self.natom = natom
        self.frozen_idx = torch.as_tensor(frozen, dtype=torch.long, device=system.charge.device)
        movable = torch.ones((natom,), dtype=torch.bool, device=system.charge.device)
        movable[self.frozen_idx] = False
        self.movable_idx = torch.nonzero(movable, as_tuple=False).reshape(-1)
        self.sub, self.counts = split_active_system(system, frozen)
        self._entries: List[_Entry] = []
        self._lock = threading.Lock()
        self.stats = {"calls": 0, "miss": 0, "resolve": 0, "hit": 0, "repeat": 0}
        self._debug = _debug_enabled()
        if self._debug:
            atexit.register(self._print_summary)
            print(
                f"[frozen-split] new split {id(self):#x}: natom={natom} frozen={len(frozen)} "
                f"active pairs={self.counts['pair'][1]} of {self.counts['pair'][0]}",
                file=sys.stderr,
                flush=True,
            )

    def _print_summary(self) -> None:
        print(f"[frozen-split] summary {id(self):#x} {self.stats}", file=sys.stderr, flush=True)

    def _debug_miss(self, frozen_xyz: torch.Tensor) -> None:
        if not self._entries:
            near = "none"
        else:
            diffs = [
                float((e.frozen_xyz - frozen_xyz).abs().max()) for e in self._entries
            ]
            k = min(range(len(diffs)), key=diffs.__getitem__)
            n_changed = int(
                (self._entries[k].frozen_xyz != frozen_xyz).any(dim=1).sum()
            )
            near = f"{diffs[k]:.3e} A on {n_changed} atoms (entry {k})"
        print(
            f"[frozen-split] miss {self.stats['miss']} of {self.stats['calls']} calls: "
            f"entries={len(self._entries)} nearest max|dx|={near}",
            file=sys.stderr,
            flush=True,
        )

    def _find(self, frozen_xyz: torch.Tensor) -> Optional[_Entry]:
        for k, entry in enumerate(self._entries):
            if torch.equal(entry.frozen_xyz, frozen_xyz):
                self._entries.append(self._entries.pop(k))
                return entry
        return None

    def _add(self, entry: _Entry) -> None:
        self._entries.append(entry)
        while len(self._entries) > _MAX_ENTRIES:
            self._entries.pop(0)

    def energy_force(
        self, coords: torch.Tensor, full_eval: FullEval
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        """``(E_total, force)`` equal to ``full_eval(coords)`` within rounding."""
        frozen_xyz = coords.index_select(0, self.frozen_idx)
        with self._lock:
            self.stats["calls"] += 1
            entry = self._find(frozen_xyz)
            if entry is None:
                self.stats["miss"] += 1
                if self._debug:
                    self._debug_miss(frozen_xyz)
                e_full, f_full = full_eval(coords)
                self._add(
                    _Entry(
                        frozen_xyz=frozen_xyz.clone(),
                        x0=coords.detach().clone(),
                        e_full0=e_full.detach().clone(),
                        f_full0=f_full.detach().clone(),
                    )
                )
                return e_full, f_full
            if entry.e_frozen is None:
                if torch.equal(coords, entry.x0):
                    self.stats["repeat"] += 1
                    return entry.e_full0.clone(), entry.f_full0.clone()
                self.stats["resolve"] += 1
                e_a0, f_a0 = active_energy_force(self.sub, entry.x0)
                f_frozen = entry.f_full0 - f_a0
                # Frozen-only terms exert no force on movable atoms; the
                # difference there is rounding only.
                f_frozen.index_fill_(0, self.movable_idx, 0.0)
                entry.e_frozen = entry.e_full0 - e_a0
                entry.f_frozen = f_frozen
                entry.x0 = entry.e_full0 = entry.f_full0 = None
            else:
                self.stats["hit"] += 1
            e_frozen, f_frozen = entry.e_frozen, entry.f_frozen
        e_a, f_a = active_energy_force(self.sub, coords)
        return e_a + e_frozen, f_a + f_frozen
