from __future__ import annotations

from dataclasses import dataclass

import torch
from torch import nn

from ..constants import COULOMB_K, validate_coords
from ..native.nonbonded import (
    nonbonded_energy_force_native,
    nonbonded_energy_force_preparam_native,
)


_PAIR_PARAM_BLOCK_SIZE = 1 << 20


@dataclass
class NonbondedEnergies:
    coulomb: torch.Tensor
    lj: torch.Tensor
    coulomb14: torch.Tensor
    lj14: torch.Tensor


class NonbondedTerm(nn.Module):
    """No-PBC AMBER nonbonded term."""

    _COEFFICIENT_NAMES = tuple(
        f"{prefix}_{kind}_coeff"
        for prefix in ("pair", "pair14")
        for kind in ("coul", "a12", "b6", "b10")
    )

    def __init__(
        self,
        natom: int,
        charge: torch.Tensor,
        atom_type: torch.Tensor,
        lj_acoef: torch.Tensor,
        lj_bcoef: torch.Tensor,
        hb_acoef: torch.Tensor,
        hb_bcoef: torch.Tensor,
        nb_index: torch.Tensor,
        pair_i: torch.Tensor,
        pair_j: torch.Tensor,
        pair14_i: torch.Tensor,
        pair14_j: torch.Tensor,
        pair14_inv_scee: torch.Tensor,
        pair14_inv_scnb: torch.Tensor,
        cpu_fast_kernel: bool = True,
    ):
        super().__init__()
        self.natom = int(natom)
        self.cpu_fast_kernel = bool(cpu_fast_kernel)

        self.register_buffer("charge", charge)
        self.register_buffer("atom_type", atom_type.long())
        self.register_buffer("lj_acoef", lj_acoef)
        self.register_buffer("lj_bcoef", lj_bcoef)
        self.register_buffer("hb_acoef", hb_acoef)
        self.register_buffer("hb_bcoef", hb_bcoef)
        self.register_buffer("nb_index", nb_index.long())

        self.register_buffer("pair_i", pair_i.long())
        self.register_buffer("pair_j", pair_j.long())
        self.register_buffer("pair14_i", pair14_i.long())
        self.register_buffer("pair14_j", pair14_j.long())
        self.register_buffer("pair14_inv_scee", pair14_inv_scee)
        self.register_buffer("pair14_inv_scnb", pair14_inv_scnb)

        for name in self._COEFFICIENT_NAMES:
            self.register_buffer(name, None, persistent=False)

    def __getattr__(self, name):
        value = super().__getattr__(name)
        if value is None and name in self._COEFFICIENT_NAMES:
            self._cache_pair_params()
            return self._buffers[name]
        return value

    @torch.inference_mode(False)
    @torch.no_grad()
    def _cache_pair_params(self):
        # The fast native kernel reads the topology tables directly.
        p_coul, p_a12, p_b6, p_b10 = self._build_pair_params(
            self.pair_i,
            self.pair_j,
            inv_scee=None,
            inv_scnb=None,
        )
        p14_coul, p14_a12, p14_b6, p14_b10 = self._build_pair_params(
            self.pair14_i,
            self.pair14_j,
            inv_scee=self.pair14_inv_scee,
            inv_scnb=self.pair14_inv_scnb,
        )
        self._buffers.update(zip(
            self._COEFFICIENT_NAMES,
            (p_coul, p_a12, p_b6, p_b10, p14_coul, p14_a12, p14_b6, p14_b10),
        ))

    def _load_from_state_dict(self, state_dict, prefix, *args, **kwargs):
        for name in self._COEFFICIENT_NAMES:
            state_dict.pop(prefix + name, None)
            self._buffers[name] = None
        super()._load_from_state_dict(state_dict, prefix, *args, **kwargs)

    def _save_to_state_dict(self, destination, prefix, keep_vars):
        super()._save_to_state_dict(destination, prefix, keep_vars)
        for name in self._COEFFICIENT_NAMES:
            coefficient = getattr(self, name)
            destination[prefix + name] = coefficient if keep_vars else coefficient.detach()

    def _build_pair_params(
        self,
        pair_i: torch.Tensor,
        pair_j: torch.Tensor,
        inv_scee: torch.Tensor | None,
        inv_scnb: torch.Tensor | None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        dtype = self.charge.dtype
        device = self.charge.device
        n = int(pair_i.numel())
        if n == 0:
            z = torch.zeros((0,), dtype=dtype, device=device)
            return z, z, z, z

        coul = self.charge.new_empty((n,))
        a12 = torch.zeros_like(coul)
        b6 = torch.zeros_like(coul)
        b10 = torch.zeros_like(coul)
        # Keep the gathers and masks local to each block while keeping the
        # stored coefficients in the original pair order.
        for start in range(0, n, _PAIR_PARAM_BLOCK_SIZE):
            block = slice(start, start + _PAIR_PARAM_BLOCK_SIZE)
            scee = inv_scee
            if scee is not None and scee.numel() > 1:
                scee = scee[block]
            scnb = inv_scnb[block] if inv_scnb is not None else None
            self._fill_pair_params_block(
                pair_i[block],
                pair_j[block],
                scee,
                scnb,
                (coul[block], a12[block], b6[block], b10[block]),
            )
        return coul, a12, b6, b10

    def _fill_pair_params_block(
        self,
        ii: torch.Tensor,
        jj: torch.Tensor,
        inv_scee: torch.Tensor | None,
        inv_scnb: torch.Tensor | None,
        coeffs: tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor],
    ) -> None:
        dtype = self.charge.dtype
        coul_out, a12, b6, b10 = coeffs
        qq = self.charge[ii] * self.charge[jj]
        coul = qq * float(COULOMB_K)
        if inv_scee is not None and inv_scee.numel() > 0:
            coul = coul * inv_scee.to(dtype=dtype)
        coul_out.copy_(coul)

        ti = self.atom_type[ii]
        tj = self.atom_type[jj]
        raw = self.nb_index[ti, tj]

        lj_mask = raw > 0
        if bool(torch.any(lj_mask)):
            lj_idx = raw[lj_mask] - 1
            a = self.lj_acoef.index_select(0, lj_idx)
            b = self.lj_bcoef.index_select(0, lj_idx)
            if inv_scnb is not None and inv_scnb.numel() > 0:
                s = inv_scnb[lj_mask].to(dtype=dtype)
                a = a * s
                b = b * s
            a12.index_put_((lj_mask,), a)
            b6.index_put_((lj_mask,), b)

        hb_mask = raw < 0
        if bool(torch.any(hb_mask)) and int(self.hb_acoef.numel()) > 0 and int(self.hb_bcoef.numel()) > 0:
            hb_idx_full = (-raw[hb_mask]) - 1
            valid = (
                (hb_idx_full >= 0)
                & (hb_idx_full < int(self.hb_acoef.numel()))
                & (hb_idx_full < int(self.hb_bcoef.numel()))
            )
            if bool(torch.any(valid)):
                hb_pos = torch.nonzero(hb_mask, as_tuple=False).reshape(-1)[valid]
                hb_idx = hb_idx_full[valid]
                a = self.hb_acoef.index_select(0, hb_idx)
                b = self.hb_bcoef.index_select(0, hb_idx)
                if inv_scnb is not None and inv_scnb.numel() > 0:
                    s = inv_scnb[hb_pos].to(dtype=dtype)
                    a = a * s
                    b = b * s
                a12.index_put_((hb_pos,), a)
                b10.index_put_((hb_pos,), b)

    @staticmethod
    def _torch_pair_energies(
        coords: torch.Tensor,
        pair_i: torch.Tensor,
        pair_j: torch.Tensor,
        coul_coeff: torch.Tensor,
        a12_coeff: torch.Tensor,
        b6_coeff: torch.Tensor,
        b10_coeff: torch.Tensor,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        if pair_i.numel() == 0:
            zero = coords.new_zeros(())
            return zero, zero
        displacement = coords.index_select(0, pair_j) - coords.index_select(
            0, pair_i
        )
        distance_sq = torch.sum(displacement * displacement, dim=-1).clamp_min(
            1.0e-24
        )
        inv_r = torch.rsqrt(distance_sq)
        inv_r2 = inv_r * inv_r
        inv_r6 = inv_r2 * inv_r2 * inv_r2
        inv_r10 = inv_r6 * inv_r2 * inv_r2
        inv_r12 = inv_r6 * inv_r6
        coulomb = torch.sum(coul_coeff * inv_r)
        vdw = torch.sum(
            a12_coeff * inv_r12
            - b6_coeff * inv_r6
            - b10_coeff * inv_r10
        )
        return coulomb, vdw

    def _torch_energies(self, coords: torch.Tensor) -> NonbondedEnergies:
        coulomb, lj = self._torch_pair_energies(
            coords,
            self.pair_i,
            self.pair_j,
            self.pair_coul_coeff,
            self.pair_a12_coeff,
            self.pair_b6_coeff,
            self.pair_b10_coeff,
        )
        coulomb14, lj14 = self._torch_pair_energies(
            coords,
            self.pair14_i,
            self.pair14_j,
            self.pair14_coul_coeff,
            self.pair14_a12_coeff,
            self.pair14_b6_coeff,
            self.pair14_b10_coeff,
        )
        return NonbondedEnergies(
            coulomb=coulomb,
            lj=lj,
            coulomb14=coulomb14,
            lj14=lj14,
        )

    def _native_energy_force(
        self,
        coords: torch.Tensor,
    ) -> tuple[NonbondedEnergies, torch.Tensor]:
        validate_coords(
            coords, self.natom, self.charge.dtype, self.charge.device,
            label="coords (nonbonded)",
        )
        if not self.cpu_fast_kernel:
            out = nonbonded_energy_force_preparam_native(
                coords=coords,
                pair_i=self.pair_i,
                pair_j=self.pair_j,
                pair_coul_coeff=self.pair_coul_coeff,
                pair_a12_coeff=self.pair_a12_coeff,
                pair_b6_coeff=self.pair_b6_coeff,
                pair_b10_coeff=self.pair_b10_coeff,
                pair14_i=self.pair14_i,
                pair14_j=self.pair14_j,
                pair14_coul_coeff=self.pair14_coul_coeff,
                pair14_a12_coeff=self.pair14_a12_coeff,
                pair14_b6_coeff=self.pair14_b6_coeff,
                pair14_b10_coeff=self.pair14_b10_coeff,
            )
        else:
            out = nonbonded_energy_force_native(
                coords=coords,
                charge=self.charge,
                atom_type=self.atom_type,
                lj_acoef=self.lj_acoef,
                lj_bcoef=self.lj_bcoef,
                hb_acoef=self.hb_acoef,
                hb_bcoef=self.hb_bcoef,
                nb_index=self.nb_index,
                pair_i=self.pair_i,
                pair_j=self.pair_j,
                pair14_i=self.pair14_i,
                pair14_j=self.pair14_j,
                pair14_inv_scee=self.pair14_inv_scee,
                pair14_inv_scnb=self.pair14_inv_scnb,
                cpu_fast=self.cpu_fast_kernel,
            )

        e_coul, e_lj, e_coul14, e_lj14, force = out
        return (
            NonbondedEnergies(
                coulomb=e_coul,
                lj=e_lj,
                coulomb14=e_coul14,
                lj14=e_lj14,
            ),
            force,
        )

    def forward(self, coords: torch.Tensor) -> NonbondedEnergies:
        validate_coords(
            coords,
            self.natom,
            self.charge.dtype,
            self.charge.device,
            label="coords (nonbonded)",
        )
        if coords.requires_grad:
            return self._torch_energies(coords)
        return self._native_energy_force(coords)[0]

    def energy_force(self, coords: torch.Tensor) -> tuple[NonbondedEnergies, torch.Tensor]:
        """Return nonbonded energies and analytical force (native backend)."""
        return self._native_energy_force(coords)
