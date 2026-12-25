"""
Rule-based residue selection with an atom-count range (``--selection rule``).

The first coordination sphere is every residue with a heavy atom within 3.5 Å
of a center heavy atom plus every water whose O is within 3.2 Å of a center
N/O; the second sphere adds salt-bridge partners of the selected charged
groups, the residues that coordinate selected metal ions, and the residues and
waters hydrogen-bonded to the selected side chains, waters and centers. Amino
acids contribute their side chains; the main chain is kept only as peptide units
(CA–C(=O)–N(H)–CA) on the side that touches a center or forms the hydrogen bond.
The model is then fitted to ``min_atoms``–``max_atoms`` (all output atoms, cap
hydrogens included).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Hashable, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
from Bio import PDB
from Bio.PDB import NeighborSearch

from mlmm.core.residue_data import AMINO_ACIDS, CAP_RESNAMES, ION, WATER_RES
from mlmm.io.structure_formats import standard_resname

SHELL_CUTOFF = 3.5          # Å, residue heavy atom to center heavy atom
WATER_CUTOFF = 3.2          # Å, water O to center N/O
HBOND_CUTOFF = 3.2          # Å, N/O/S to N/O
SALT_BRIDGE_CUTOFF = 4.0    # Å, charged N/O to charged N/O of opposite sign
METAL_COORD_CUTOFF = 2.8    # Å, N/O/S to a metal ion
# Å, metals with longer bonds: chosen from the N/O/S counts around these metals in PDB
# structures; mean metal-water distances are 2.5-3.1 Å (Persson 2022, 10.3390/liquids2030014).
LARGE_METAL_CUTOFFS = {"SR": 3.0, "PB": 3.0, "K": 3.2, "BA": 3.2, "RA": 3.2, "RB": 3.5, "CS": 3.5, "TL": 3.5}

# Charged groups for salt bridges: amino acids with a nonzero charge in the residue
# table whose charged atoms carry standard names (wwPDB CCD / Amber).
_PHOSPHATE = {"O1P", "O2P", "O3P"}
ANIONIC_ATOMS: Dict[str, Set[str]] = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
    "DAS": {"OD1", "OD2"},
    "DGL": {"OE1", "OE2"},
    "CYM": {"SG"},
    "TYM": {"OH"},
    "SEP": _PHOSPHATE,
    "TPO": _PHOSPHATE,
    "PTR": _PHOSPHATE,
    "CSD": {"OD1", "OD2"},
    "OCS": {"OD1", "OD2", "OD3"},
    "KCX": {"OQ1", "OQ2"},
    "CGU": {"OE11", "OE12", "OE21", "OE22"},
}
CATIONIC_ATOMS: Dict[str, Set[str]] = {
    "LYS": {"NZ"},
    "ARG": {"NE", "NH1", "NH2"},
    "HIP": {"ND1", "NE2"},
    "MLY": {"NZ"},
    "DLY": {"NZ"},
    "DAR": {"NE", "NH1", "NH2"},
}
HIS_RING_N = {"ND1", "NE2"}
C_TERMINAL_ATOMS = {"O", "OXT", "OT1", "OT2"}       # OT1, OT2: CHARMM
BACKBONE_HEAVY = {"N", "CA", "C"} | C_TERMINAL_ATOMS
PEPTIDE_N_SIDE = {"CA", "C", "O"}        # heavy atoms the N-side residue keeps for a peptide unit
PEPTIDE_C_SIDE = {"N", "CA"}             # heavy atoms the C-side residue keeps
C_TERMINAL_GROUP = {"CA", "C"} | C_TERMINAL_ATOMS
PEPTIDE_BOND_MAX = 1.9                   # Å, C(i)–N(i+1) of a peptide bond
_NOT_METAL = {"NH4", "H3O+", "H3O", "HE+", "HZ+"}

# Removal order when the model is too large: lowest tier first.
TIER_NAMES = {
    0: "second sphere, nonpolar",
    1: "second sphere, polar",
    2: "first sphere, nonpolar",
    3: "second sphere, chargeable",
    4: "first sphere, polar",
    5: "first sphere, chargeable",
}

# Residues that can carry a charge, whatever their protonation state; amino acids
# with a nonzero charge in the residue table and charged ions also count.
CHARGEABLE_RESNAMES = {"ASP", "ASH", "GLU", "GLH", "LYS", "LYN", "ARG", "ARN",
                       "HIS", "HID", "HIE", "HIP", "DHI"}


@dataclass(frozen=True)
class PeptideUnit:
    """
    The peptide bond CA_i–C_i(=O)–N_i+1(H)–CA_i+1, kept as one unit: residue ``n_side``
    keeps CA, C and O, residue ``c_side`` keeps N, H and CA. At a chain end or break one
    side is None and the other residue keeps its terminal group instead (CA, C, O and
    OXT, or N, its H and CA).
    """

    n_side: Optional[Hashable]
    c_side: Optional[Hashable]


def unit_sort_key(uid) -> Tuple:
    """A total order over unit ids (residue full-ids and PeptideUnit)."""
    if isinstance(uid, PeptideUnit):
        return (1, uid.n_side or (), uid.c_side or ())
    return (0, uid)


@dataclass
class Unit:
    """A residue, water or peptide unit that the rules can add or remove."""

    sphere: int          # 1 = first coordination sphere, 2 = second
    polar: bool          # polar contact with its partner (see module docstring)
    distance: float      # shortest heavy-atom distance to the centers (Å)
    reason: str
    charged: bool = False  # can carry a charge (see CHARGEABLE_RESNAMES)

    @property
    def tier(self) -> int:
        """Removal order, lowest first (see TIER_NAMES)."""
        if self.charged:
            return 3 if self.sphere == 2 else 5
        if self.sphere == 2:
            return 1 if self.polar else 0
        return 4 if self.polar else 2

    @property
    def removal_key(self) -> Tuple[int, float]:
        """Sort key for removal: by tier, then the farthest from the centers first."""
        return (self.tier, -self.distance)


def _element(atom: PDB.Atom.Atom) -> str:
    element = str(atom.element or "").strip().upper()
    return "H" if element == "D" else element


def _heavy(atoms: Iterable[PDB.Atom.Atom]) -> List[PDB.Atom.Atom]:
    return [a for a in atoms if _element(a) != "H"]


def _polar(atoms: Iterable[PDB.Atom.Atom], elements: Sequence[str] = ("N", "O")) -> List[PDB.Atom.Atom]:
    return [a for a in atoms if _element(a) in elements]


def _his_is_cationic(res: PDB.Residue.Residue) -> bool:
    """HIS is a cation when both ring N carry an H (HD1 and HE2). A HIS without any
    hydrogen atom counts as a cation, as protonation cannot be read from it."""
    names = {a.get_name() for a in res if _element(a) == "H"}
    if not names:
        return True
    return {"HD1", "HE2"} <= names


def _charged_groups(res: PDB.Residue.Residue) -> List[Tuple[int, List[PDB.Atom.Atom]]]:
    """Return the charged groups of a residue as (sign, atoms).

    Side chains of the residues in ANIONIC_ATOMS / CATIONIC_ATOMS, HIP and a HIS or DHI
    with H on both ring N (or with no H atoms at all), and the C-terminal carboxylate
    (O and OXT of a residue that has OXT). HID, HIE and a HIS with one ring H are neutral.
    """
    name = standard_resname(res)
    groups: List[Tuple[int, List[PDB.Atom.Atom]]] = []
    if name in ANIONIC_ATOMS:
        groups.append((-1, [a for a in res if a.get_name() in ANIONIC_ATOMS[name]]))
    elif name in CATIONIC_ATOMS:
        groups.append((1, [a for a in res if a.get_name() in CATIONIC_ATOMS[name]]))
    elif name in ("HIS", "DHI") and _his_is_cationic(res):
        groups.append((1, [a for a in res if a.get_name() in HIS_RING_N]))
    if any(a.get_name() in {"OXT", "OT2"} for a in res):
        groups.append((-1, [a for a in res if a.get_name() in C_TERMINAL_ATOMS]))
    return [(sign, atoms) for sign, atoms in groups if atoms]


def _is_chargeable(res: PDB.Residue.Residue, amino_acids: Mapping[str, int]) -> bool:
    name = standard_resname(res)
    if name in CHARGEABLE_RESNAMES:
        return True
    if name in amino_acids:
        return amino_acids[name] != 0
    return name in ION and ION[name] != 0


def _is_metal(res: PDB.Residue.Residue) -> bool:
    name = standard_resname(res)
    return name in ION and ION[name] > 0 and name not in _NOT_METAL


def _near_metals(ns: NeighborSearch, metals: Sequence[PDB.Atom.Atom]) -> List[PDB.Atom.Atom]:
    """Atoms of ``ns`` within the coordination distance of a metal."""
    groups: Dict[float, List[PDB.Atom.Atom]] = {}
    for atom in metals:
        groups.setdefault(LARGE_METAL_CUTOFFS.get(_element(atom), METAL_COORD_CUTOFF), []).append(atom)
    return [a for cutoff, group in groups.items() for a in _within(ns, group, cutoff)]


def _min_distance(atoms: Sequence[PDB.Atom.Atom], ref_xyz: np.ndarray) -> float:
    if not atoms or ref_xyz.size == 0:
        return float("inf")
    xyz = np.array([a.get_coord() for a in atoms], dtype=float)
    diff = xyz[:, None, :] - ref_xyz[None, :, :]
    return float(np.sqrt((diff * diff).sum(axis=2)).min())


def _within(ns: NeighborSearch, atoms: Iterable[PDB.Atom.Atom], cutoff: float) -> List[PDB.Atom.Atom]:
    found: Dict[int, PDB.Atom.Atom] = {}
    for atom in atoms:
        for other in ns.search(atom.get_coord(), cutoff):
            found[id(other)] = other
    return list(found.values())


def classify_residues(
    structure: PDB.Structure.Structure,
    center_residues: Sequence[PDB.Residue.Residue],
    include_h2o: bool,
    *,
    amino_acids: Mapping[str, int] = AMINO_ACIDS,
    kept_atoms: Optional[Sequence[PDB.Atom.Atom]] = None,
    exclude_ids: Iterable[Tuple] = (),
) -> Tuple[Dict[Hashable, Unit], List[Tuple[Tuple, Unit]]]:
    """
    Apply the rules to one structure.

    ``kept_atoms`` (the atoms of a built model) replaces the centers and the units chosen
    here as the partners of the ``fill_candidates``, and ``exclude_ids`` are never candidates.

    Returns
    -------
    units : dict unit-id -> Unit
        Residues and waters (by full-id; an amino acid contributes its side chain) and
        PeptideUnit main-chain pieces chosen by the rules.
    fill_candidates : list of (full-id, Unit)
        Residues and waters to add, in order, when the model is below ``min_atoms``:
        hydrogen-bond partners of the selection first, then the residues nearest to the centers.
    """
    center_ids = {r.get_full_id() for r in center_residues}
    center_atoms = [a for r in center_residues for a in r]
    center_heavy = _heavy(center_atoms)
    center_np = _polar(center_atoms)
    center_xyz = np.array([a.get_coord() for a in center_heavy], dtype=float).reshape(-1, 3)
    center_metals = [a for r in center_residues if _is_metal(r) for a in r]

    all_atoms = list(structure.get_atoms())
    ns = NeighborSearch(all_atoms)

    def is_water(res) -> bool:
        return standard_resname(res) in WATER_RES

    def is_amino_acid(res) -> bool:
        return standard_resname(res) in amino_acids

    def is_main_chain(atom) -> bool:
        res = atom.get_parent()
        return is_amino_acid(res) and (atom.get_name() in BACKBONE_HEAVY
                                       or standard_resname(res) in CAP_RESNAMES)

    def side_atoms(res) -> List[PDB.Atom.Atom]:
        """Heavy atoms an amino acid keeps without its main chain (all of any other residue)."""
        return [a for a in _heavy(res) if not is_main_chain(a)]

    def distance(res) -> float:
        return _min_distance(_heavy(res), center_xyz)

    def contacts(res, partner_np: Sequence[PDB.Atom.Atom],
                 partner_metals: Sequence[PDB.Atom.Atom]) -> bool:
        """Polar contact of the atoms the residue keeps (an amino acid without its main
        chain): an N/O/S within 3.2 Å of a partner N/O or coordinating a partner metal."""
        nos = _polar(side_atoms(res), ("N", "O", "S"))
        if partner_np:
            if _within(NeighborSearch(list(partner_np)), nos, HBOND_CUTOFF):
                return True
        if partner_metals and nos:
            if _near_metals(NeighborSearch(list(nos)), partner_metals):
                return True
        return False

    # Peptide-bonded neighbors (C(i)–N(i+1) within 1.9 Å, amino acids only).
    chains: Dict[Tuple, Tuple[List[PDB.Residue.Residue], Dict[Tuple, int]]] = {}

    def neighbors(res):
        chain = res.get_parent()
        key = (chain.get_parent().id, chain.id)
        if key not in chains:
            residues = list(chain.get_residues())
            chains[key] = (residues, {r.get_full_id(): i for i, r in enumerate(residues)})
        residues, index = chains[key]
        i = index[res.get_full_id()]
        prev_res = next((r for r in reversed(residues[:i]) if is_amino_acid(r)), None)
        next_res = next((r for r in residues[i + 1:] if is_amino_acid(r)), None)

        def bonded(a, b):
            return (a is not None and "C" in a and "N" in b
                    and float(np.linalg.norm(a["C"].get_coord() - b["N"].get_coord())) <= PEPTIDE_BOND_MAX)

        return (prev_res if bonded(prev_res, res) else None,
                next_res if next_res is not None and bonded(res, next_res) else None)

    def peptide_of(atom) -> Optional[PeptideUnit]:
        """The peptide unit that holds main-chain atom ``atom``: N on the side of the
        previous residue, C/O/OXT on the side of the next one, CA on the side of the nearer
        of N and C. None between two centers."""
        res = atom.get_parent()
        name = atom.get_name()
        if standard_resname(res) in CAP_RESNAMES:
            before = standard_resname(res) != "ACE"  # ACE joins the next residue, NME/NHE the previous
        elif name == "CA":
            dn = _min_distance([a for a in res if a.get_name() == "N"], center_xyz)
            dc = _min_distance([a for a in res if a.get_name() == "C"], center_xyz)
            before = dn < dc
        else:
            before = name == "N"
        prev_res, next_res = neighbors(res)
        fid = res.get_full_id()
        if before:
            unit = PeptideUnit(prev_res.get_full_id() if prev_res is not None else None, fid)
        else:
            unit = PeptideUnit(fid, next_res.get_full_id() if next_res is not None else None)
        if all(f is None or f in center_ids for f in (unit.n_side, unit.c_side)):
            return None
        return unit

    def peptide_atoms(unit: PeptideUnit) -> List[PDB.Atom.Atom]:
        """Heavy atoms the unit keeps, without those of centers (an end cap is kept whole)."""
        out: List[PDB.Atom.Atom] = []
        for fid, names in ((unit.n_side, PEPTIDE_N_SIDE if unit.c_side is not None else C_TERMINAL_GROUP),
                           (unit.c_side, PEPTIDE_C_SIDE)):
            if fid is None or fid in center_ids:
                continue
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if standard_resname(res) in CAP_RESNAMES:
                out += _heavy(res)
            else:
                out += [a for a in res if a.get_name() in names]
        return out

    units: Dict[Hashable, Unit] = {}

    def add(uid, unit: Unit) -> None:
        """Add a unit; one already chosen keeps its class unless the new one is first sphere."""
        seen = units.get(uid)
        if seen is None or unit.sphere < seen.sphere:
            if seen is not None:
                unit.charged = unit.charged or seen.charged  # a salt-bridging terminal group stays chargeable
            units[uid] = unit
        elif unit.sphere == seen.sphere:
            seen.polar = seen.polar or unit.polar
            seen.charged = seen.charged or unit.charged

    def add_peptide(unit: Optional[PeptideUnit], sphere: int, polar: bool, reason: str,
                    charged: bool = False) -> None:
        if unit is not None:
            add(unit, Unit(sphere=sphere, polar=polar, distance=_min_distance(peptide_atoms(unit), center_xyz),
                           reason=reason, charged=charged))

    # First sphere: heavy-atom shell (waters excluded here). Amino acids enter with their
    # side chain; a main-chain contact keeps the peptide unit on that side (below).
    touching: List[PDB.Atom.Atom] = []
    for atom in _within(ns, center_heavy, SHELL_CUTOFF):
        if _element(atom) == "H":
            continue
        res = atom.get_parent()
        fid = res.get_full_id()
        if fid in center_ids or is_water(res):
            continue
        if is_main_chain(atom):
            touching.append(atom)
        if fid not in units and side_atoms(res):
            units[fid] = Unit(sphere=1, polar=False, distance=distance(res), reason="shell",
                              charged=_is_chargeable(res, amino_acids))

    # First sphere: waters whose O is within 3.2 Å of a center N/O or coordinates a
    # center metal.
    if include_h2o:
        for atom in (_within(ns, center_np, WATER_CUTOFF)
                     + _near_metals(ns, center_metals)):
            res = atom.get_parent()
            fid = res.get_full_id()
            if is_water(res) and _element(atom) == "O" and fid not in center_ids:
                units[fid] = Unit(sphere=1, polar=True, distance=distance(res), reason="water")

    for fid, unit in units.items():
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if _is_metal(res) or is_water(res) or contacts(res, center_np, center_metals):
            unit.polar = True

    # Second sphere: salt-bridge partners of the charged side chains selected so far (a
    # selected residue keeps no main chain here). A partner whose charged group is a
    # C-terminal carboxylate enters as its C-terminal group.
    for fid in list(units):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        for sign, charged in _charged_groups(res):
            if any(is_main_chain(a) for a in charged):
                continue
            for atom in _within(ns, charged, SALT_BRIDGE_CUTOFF):
                other = atom.get_parent()
                ofid = other.get_full_id()
                if ofid in center_ids or ofid == fid:
                    continue
                for osign, ocharged in _charged_groups(other):
                    if osign != -sign or not any(atom is a for a in ocharged):
                        continue
                    # A C-terminal carboxylate counts even when the side chain of its residue is chosen.
                    if is_main_chain(atom):
                        add_peptide(peptide_of(atom), 2, True, "salt bridge", charged=True)
                    elif ofid not in units:
                        units[ofid] = Unit(sphere=2, polar=True, distance=distance(other),
                                           reason="salt bridge", charged=True)
                    break

    # Second sphere: residues and waters that coordinate a selected metal ion; a
    # main-chain O keeps its peptide unit.
    metals = list(center_metals)
    for fid in [u for u in units if not isinstance(u, PeptideUnit)]:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if _is_metal(res):
            metals.extend(res)
    for atom in _near_metals(ns, metals):
        if _element(atom) not in ("N", "O", "S"):
            continue
        res = atom.get_parent()
        fid = res.get_full_id()
        if fid in center_ids or (is_water(res) and not include_h2o):
            continue
        if is_main_chain(atom):
            add_peptide(peptide_of(atom), 2, True, "metal coordination")
        elif fid in units:
            units[fid].polar = True
        else:
            units[fid] = Unit(sphere=2, polar=True, distance=distance(res), reason="metal coordination",
                              charged=_is_chargeable(res, amino_acids))

    # First sphere: peptide units of the main chain that touches the centers.
    center_np_ns = NeighborSearch(list(center_np)) if center_np else None
    for atom in touching:
        unit = peptide_of(atom)
        if unit is None:
            continue
        nos = _polar(peptide_atoms(unit), ("N", "O", "S"))
        polar = bool((center_np_ns and _within(center_np_ns, nos, HBOND_CUTOFF))
                     or (nos and _near_metals(NeighborSearch(list(nos)), center_metals)))
        add_peptide(unit, 1, polar, "main chain")

    # Second sphere: hydrogen-bond partners (N/O/S within 3.2 Å) of the N/O of the centers
    # and of the side chains and waters chosen so far. A partner's main-chain N or O keeps
    # its peptide unit; any other partner atom brings its residue or water.
    sources = list(center_np)
    for fid in [u for u in units if not isinstance(u, PeptideUnit)]:
        sources += _polar(side_atoms(structure[fid[1]][fid[2]].child_dict[fid[3]]))
    for src in sources:
        src_res = src.get_parent()
        for atom in ns.search(src.get_coord(), HBOND_CUTOFF):
            if _element(atom) not in ("N", "O", "S"):
                continue
            res = atom.get_parent()
            fid = res.get_full_id()
            if res is src_res or fid in center_ids or (is_water(res) and not include_h2o):
                continue
            if is_main_chain(atom):
                add_peptide(peptide_of(atom), 2, True, "hydrogen bond")
            elif fid not in units:
                units[fid] = Unit(sphere=2, polar=True, distance=distance(res), reason="hydrogen bond",
                                  charged=_is_chargeable(res, amino_acids))

    # Candidates for --min-atoms: hydrogen-bond partners of the kept N/O first (side chains
    # and waters), then the residues nearest to the centers.
    if kept_atoms is not None:
        selected_np = _polar(kept_atoms)
    else:
        selected_np = list(center_np)
        for uid in units:
            if isinstance(uid, PeptideUnit):
                selected_np += _polar(peptide_atoms(uid))
            else:
                selected_np += _polar(side_atoms(structure[uid[1]][uid[2]].child_dict[uid[3]]))
    exclude = set(exclude_ids)
    hbond: Dict[Tuple, Unit] = {}
    for atom in _within(ns, selected_np, HBOND_CUTOFF):
        if _element(atom) not in ("N", "O") or is_main_chain(atom):
            continue
        res = atom.get_parent()
        fid = res.get_full_id()
        if fid in center_ids or fid in units or fid in hbond or fid in exclude:
            continue
        if is_water(res) and not include_h2o:
            continue
        hbond[fid] = Unit(sphere=2, polar=True, distance=distance(res), reason="hydrogen bond")
    nearest: Dict[Tuple, Unit] = {}
    for res in structure.get_residues():
        fid = res.get_full_id()
        if fid in center_ids or fid in units or fid in hbond or fid in exclude or is_water(res):
            continue
        if fid[1] != center_residues[0].get_full_id()[1]:
            continue
        if not side_atoms(res):
            continue  # GLY: nothing left once the main chain is dropped
        nearest[fid] = Unit(sphere=2, polar=False, distance=distance(res), reason="nearest")
    fill = sorted(hbond.items(), key=lambda kv: (kv[1].distance, kv[0]))
    fill += sorted(nearest.items(), key=lambda kv: (kv[1].distance, kv[0]))
    return units, fill


def fit_atom_range(
    units: Mapping[Tuple, Unit],
    fill_candidates: Sequence[Tuple[Tuple, Unit]] | Callable[[Set[Tuple]], Sequence[Tuple[Tuple, Unit]]],
    count_atoms: Callable[[Set[Tuple]], int],
    max_atoms: int,
    min_atoms: int,
    *,
    count_kept: Optional[Callable[[Set[Tuple]], int]] = None,
) -> Tuple[Set[Tuple], int, List[Tuple[Tuple, Unit]], List[Tuple[Tuple, Unit]]]:
    """
    Fit the selection to the atom range.

    ``count_atoms(unit_ids)`` returns the number of output atoms (cap hydrogens
    included) of the model built from the centers, the forced residues and
    ``unit_ids``. Above ``max_atoms``, units are removed by tier
    (second sphere nonpolar → second sphere polar → first sphere nonpolar →
    second sphere chargeable → first sphere polar → first sphere chargeable),
    the farthest from the centers first; a removed unit that a kept residue brings back
    stays in the model and is not reported. Below ``min_atoms``, also after removals,
    ``fill_candidates`` are added in order until the first one that would take the model
    over ``max_atoms``; ``fill_candidates`` may be a function of the kept unit ids.
    ``count_kept(unit_ids)`` counts the input atoms of the model without cap hydrogens
    (default ``count_atoms``): a unit that leaves it unchanged is already in the model.

    Returns (unit_ids, n_atoms, removed, added).
    """
    count_kept = count_kept or count_atoms
    current: Set[Tuple] = set(units)
    n_atoms = count_atoms(current)
    removed: List[Tuple[Tuple, Unit]] = []
    added: List[Tuple[Tuple, Unit]] = []

    if n_atoms > max_atoms:
        order = sorted(units.items(), key=lambda kv: (kv[1].removal_key, unit_sort_key(kv[0])))
        for fid, unit in order:
            current.discard(fid)
            removed.append((fid, unit))
            n_atoms = count_atoms(current)
            if n_atoms <= max_atoms:
                break
        # A removed unit that a kept residue brings back (a disulfide partner, a
        # --selected-resn residue) is still in the model: keep it and do not report it.
        n_kept = count_kept(current)
        back = {fid for fid, _ in removed if count_kept(current | {fid}) == n_kept}
        current |= back
        removed = [(fid, unit) for fid, unit in removed if fid not in back]
    if n_atoms < min_atoms:
        if callable(fill_candidates):
            fill_candidates = fill_candidates(current)
        n_kept = count_kept(current)
        for fid, unit in fill_candidates:
            trial = current | {fid}
            n_trial = count_atoms(trial)
            if n_trial > max_atoms:
                break  # stop at the first candidate that does not fit; later ones are farther
            n_trial_kept = count_kept(trial)
            if n_trial_kept == n_kept:
                continue  # already in the model (a disulfide partner of a kept residue)
            current, n_atoms, n_kept = trial, n_trial, n_trial_kept
            added.append((fid, unit))
            if n_atoms >= min_atoms:
                break
    return current, n_atoms, removed, added
