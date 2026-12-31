"""Residue / ion / water dictionaries shared by L2 (workflows) and L3 (domain).

Foundation-tier data — no MLIP / numpy / torch / Bio dependencies, and no
Click / workflow imports.  ``mlmm.workflows.extract`` (charge inference),
``mlmm.domain.add_elem_info`` (element inference), and ``mlmm.workflows.mm_parm``
all consume these tables, so this is the single source of truth: editing one
table can no longer change element inference without changing charge inference.

The public tables are exported **read-only** (``MappingProxyType`` / ``frozenset``)
so a consumer cannot mutate the canonical catalog.  Callers that must add
entries (e.g. ``extract``'s ``--modified-residue``) copy into a request-local
``dict`` at their single mutation boundary; the canonical table stays intact.

For the amino-acid keys, ``rn = standard_resname(res).upper()`` is used at the
charge-inference lookup, so uppercase keys are what the protein/terminus path
reads.  The ``ION`` table additionally carries Amber-style mixed-case aliases
for the raw-name path (``mm_parm``); their uppercase folds equal the uppercase
keys, so the upper-casing consumers see an identical table.
"""

from __future__ import annotations

from collections import Counter
from types import MappingProxyType
from typing import AbstractSet, Dict, Iterable, Mapping, Optional, Tuple

_AMINO_ACIDS: Dict[str, int] = {
    # --- Standard 20 (L) ---
    "ALA":  0, "ARG": +1, "ASN":  0, "ASP": -1, "CYS":  0,
    "GLU": -1, "GLN":  0, "GLY":  0, "HIS":  0, "ILE":  0,
    "LEU":  0, "LYS": +1, "MET":  0, "PHE":  0, "PRO":  0,
    "SER":  0, "THR":  0, "TRP":  0, "TYR":  0, "VAL":  0,

    # --- Canonical extras ---
    # "SEC": 0,  # require an explicit --modified-residue or -l charge
    # "PYL": 0,  # require an explicit --modified-residue or -l charge

    # --- Protonation / tautomers (Amber/CHARMM style) ---
    "HIP": +1,   # fully protonated His
    "HID":  0,   # Nδ-protonated His
    "HIE":  0,   # Nε-protonated His
    "ASH":  0,   # neutral Asp
    "GLH":  0,   # neutral Glu
    "LYN":  0,   # neutral Lys
    "ARN":  0,   # neutral Arg
    "TYM": -1,   # deprotonated Tyr (phenolate)

    # --- Phosphorylated residues ---
    "SEP": -2, "TPO": -2, "PTR": -2,
    "S1P": -1, "T1P": -1, "Y1P": -1,   # monoanionic phospho-Ser/Thr/Tyr

    # --- Phosphorylated histidines (phosaa19SB) ---
    "H1D":  0,  # ND1-phospho-His, neutral
    "H2D": -1,  # ND1-phospho-His, anionic
    "H1E":  0,  # NE2-phospho-His, neutral
    "H2E": -1,  # NE2-phospho-His, anionic

    # --- Cys family ---
    "CYX":  0,   # disulfide Cys
    # "CSO": 0,  # require an explicit --modified-residue or -l charge
    "CSD": -1,   # Cys sulfinic acid
    # "CSX": 0,  # require an explicit --modified-residue or -l charge
    "OCS": -1,   # cysteic acid
    "CYM": -1,   # deprotonated Cys

    # --- Lys variants / carboxylation ---
    "MLY": +1,
    # "LLP": 0,  # require an explicit --modified-residue or -l charge
    "KCX": -1,   # Lysine Nz-Carboxylic Acid

    # --- D isomers (19 residues) ---
    "DAL":  0, "DAR": +1, "DSG": 0, "DAS": -1, "DCY": 0,
    "DGN":  0, "DGL": -1, "DHI": 0, "DIL":  0, "DLE": 0,
    "DLY": +1, "MED":  0, "DPN": 0, "DPR":  0, "DSN": 0,
    "DTH":  0, "DTR":  0, "DTY": 0, "DVA":  0,

    # --- Carboxylation / cyclization / others ---
    "CGU": -2,   # gamma-carboxy-glutamate
    "CGA": -1,   # carboxymethylated glutamate
    "PCA":  0,   # pyroglutamate
    "MSE":  0,   # selenomethionine
    "OMT":  0,   # methionine sulfone

    # --- Other modified residues possibly encountered ---
    "ASA": 0, "CIR": 0, "FOR": 0, "MVA": 0, "IIL": 0, "AIB": 0, "HTN": 0,
    "SAR": 0, "NMC": 0, "PFF": 0, "NFA": 0, "ALY": 0, "AZF": 0, "CNX": 0, "CYF": 0,

    # --- Hydroxyproline ---
    "HYP": 0,

    # --- All C-terminus ---
    "CALA": -1, "CARG":  0, "CASN": -1, "CASP": -2, "CCYS": -1,
    "CCYX": -1, "CGLN": -1, "CGLU": -2, "CGLY": -1, "CHID": -1,
    "CHIE": -1, "CHIP":  0, "CHYP": -1, "CILE": -1, "CLEU": -1,
    "CLYS":  0, "CMET": -1, "CPHE": -1, "CPRO": -1, "CSER": -1,
    "CTHR": -1, "CTRP": -1, "CTYR": -1, "CVAL": -1, "NHE": 0,
    "NME": 0,
    "CTER": -1,  # generic C-terminus

    # --- All N-terminus ---
    "NALA": +1, "NARG": +2, "NASN": +1, "NASP":  0, "NCYS": +1,
    "NCYX": +1, "NGLN": +1, "NGLU":  0, "NGLY": +1, "NHID": +1,
    "NHIE": +1, "NHIP": +2, "NILE": +1, "NLEU": +1, "NLYS": +2,
    "NMET": +1, "NPHE": +1, "NPRO": +1, "NSER": +1, "NTHR": +1,
    "NTRP": +1, "NTYR": +1, "NVAL": +1, "NHYP": +1, "ACE": 0,
    "NTER": +1,  # generic N-terminus
}

_ION: Dict[str, int] = {
    # +1
    "LI": +1, "NA": +1, "K": +1, "RB": +1, "CS": +1, "TL": +1, "AG": +1, "CU1": +1,
    "K+": +1, "NA+": +1, "NH4": +1, "H3O+": +1, "H3O": +1, "HE+": +1, "HZ+": +1,

    # +2
    "MG": +2, "CA": +2, "SR": +2, "BA": +2, "MN": +2, "FE2": +2, "CO": +2, "NI": +2,
    "CU": +2, "ZN": +2, "CD": +2, "HG": +2, "PB": +2, "BE": +2, "PD": +2, "PT": +2,
    "SN": +2, "RA": +2, "EU": +2, "YB2": +2, "V2+": +2,

    # +3
    "FE": +3, "AU3": +3, "AL": +3, "GA": +3, "IN": +3,
    "CE": +3, "CR": +3, "DY": +3, "EU3": +3, "ER": +3,
    "GD3": +3, "LA": +3, "LU": +3, "ND": +3, "PR": +3, "SM": +3, "TB": +3,
    "TM": +3, "Y": +3, "PU": +3,

    # +4
    "U4+": +4, "TH": +4, "HF": +4, "ZR": +4,

    # -1
    "F": -1, "CL": -1, "BR": -1, "I": -1, "CL-": -1, "IOD": -1,

    # Amber-style mixed-case aliases: some consumers (e.g. mm_parm) look up the
    # raw PDB residue name without upper-casing, and Amber writes ions like "Na+"
    # "Cl-", or "Be". Same charges as the upper-case keys above; kept so a single
    # canonical ION table serves both the upper-casing (extract) and raw-name paths.
    "Na+": +1, "Ag": +1, "Tl": +1,
    "Be": +2, "Ra": +2, "Sn": +2,
    "Ce": +3, "Cr": +3, "Dy": +3, "Er": +3, "Nd": +3, "Pu": +3, "Sm": +3, "Tm": +3,
    "Hf": +4, "Th": +4, "Zr": +4,
    "Cl-": -1,
}

# Terminal residue names whose AMINO_ACIDS value already BAKES IN the
# ionized-terminus formal charge (e.g. CGLU=-2, NLYS=+2). Amber names are read
# as the standard residue (TERMINAL_RESNAME_BASE), so the "do not apply the
# kept-cap correction again" check only matters for the generic NTER/CTER.
C_TERMINAL_RESNAMES: frozenset = frozenset({
    "CALA", "CARG", "CASN", "CASP", "CCYS", "CCYX", "CGLN", "CGLU", "CGLY",
    "CHID", "CHIE", "CHIP", "CHYP", "CILE", "CLEU", "CLYS", "CMET", "CPHE",
    "CPRO", "CSER", "CTHR", "CTRP", "CTYR", "CVAL", "CTER",
})
N_TERMINAL_RESNAMES: frozenset = frozenset({
    "NALA", "NARG", "NASN", "NASP", "NCYS", "NCYX", "NGLN", "NGLU", "NGLY",
    "NHID", "NHIE", "NHIP", "NILE", "NLEU", "NLYS", "NMET", "NPHE", "NPRO",
    "NSER", "NTHR", "NTRP", "NTYR", "NVAL", "NHYP", "NTER",
})

# Amber terminal name -> standard residue (NPRO -> PRO, CGLU -> GLU). The
# terminal group and its charge are then read from the atoms (H1-H3, OXT).
TERMINAL_RESNAME_BASE: Mapping[str, str] = MappingProxyType({
    name: name[1:]
    for name in sorted(N_TERMINAL_RESNAMES | C_TERMINAL_RESNAMES)
    if name not in {"NTER", "CTER"}
})

WATER_RES: frozenset = frozenset({"HOH", "WAT", "H2O", "DOD", "TIP", "TIP3", "SOL"})
PROLINE_RESNAMES: frozenset = frozenset({"PRO", "HYP", "DPR"})

# End caps of a peptide chain. --selection rule counts all their atoms as main chain and
# keeps the whole cap when a peptide unit reaches it.
CAP_RESNAMES: frozenset = frozenset({"ACE", "NME", "NHE"})

C_TERMINAL_CARBOXYLATE_O: frozenset = frozenset({"OXT", "OT2"})
C_TERMINAL_PROTON_H: frozenset = frozenset({"HXT", "HOXT"})
NO_AMIDE_H_RESNAMES: frozenset = frozenset({"PRO", "HYP", "DPR", "MVA", "NMC", "SAR"})
TWO_HA_RESNAMES: frozenset = frozenset({"GLY", "SAR", "NMC"})
ZERO_HA_RESNAMES: frozenset = frozenset({"AIB"})
NON_SPLITTABLE_BACKBONE_RESNAMES: frozenset = frozenset({
    "ACE", "NME", "NHE", "FOR", "PCA", "NFA", "ASA",
})

# Single expected internal-unit elemental composition for every catalog amino acid
# and modified residue (verified against AmberTools .lib and RCSB PDB CCD).
_AMINO_ACID_COMPOSITIONS: Dict[str, Mapping[str, int]] = {
    # Standard 20 (L)
    "ALA": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 1}),
    "ARG": MappingProxyType({"C": 6, "H": 13, "N": 4, "O": 1}),
    "ASN": MappingProxyType({"C": 4, "H": 6, "N": 2, "O": 2}),
    "ASP": MappingProxyType({"C": 4, "H": 4, "N": 1, "O": 3}),
    "CYS": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 1, "S": 1}),
    "GLU": MappingProxyType({"C": 5, "H": 6, "N": 1, "O": 3}),
    "GLN": MappingProxyType({"C": 5, "H": 8, "N": 2, "O": 2}),
    "GLY": MappingProxyType({"C": 2, "H": 3, "N": 1, "O": 1}),
    "HIS": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 1}),
    "ILE": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "LEU": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "LYS": MappingProxyType({"C": 6, "H": 13, "N": 2, "O": 1}),
    "MET": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 1, "S": 1}),
    "PHE": MappingProxyType({"C": 9, "H": 9, "N": 1, "O": 1}),
    "PRO": MappingProxyType({"C": 5, "H": 7, "N": 1, "O": 1}),
    "SER": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 2}),
    "THR": MappingProxyType({"C": 4, "H": 7, "N": 1, "O": 2}),
    "TRP": MappingProxyType({"C": 11, "H": 10, "N": 2, "O": 1}),
    "TYR": MappingProxyType({"C": 9, "H": 9, "N": 1, "O": 2}),
    "VAL": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 1}),
    # Protonation / tautomers
    "HIP": MappingProxyType({"C": 6, "H": 8, "N": 3, "O": 1}),
    "HID": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 1}),
    "HIE": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 1}),
    "ASH": MappingProxyType({"C": 4, "H": 5, "N": 1, "O": 3}),
    "GLH": MappingProxyType({"C": 5, "H": 7, "N": 1, "O": 3}),
    "LYN": MappingProxyType({"C": 6, "H": 12, "N": 2, "O": 1}),
    "ARN": MappingProxyType({"C": 6, "H": 12, "N": 4, "O": 1}),
    "TYM": MappingProxyType({"C": 9, "H": 8, "N": 1, "O": 2}),
    # Phosphorylated residues
    "SEP": MappingProxyType({"C": 3, "H": 4, "N": 1, "O": 5, "P": 1}),
    "TPO": MappingProxyType({"C": 4, "H": 6, "N": 1, "O": 5, "P": 1}),
    "PTR": MappingProxyType({"C": 9, "H": 8, "N": 1, "O": 5, "P": 1}),
    "S1P": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 5, "P": 1}),
    "T1P": MappingProxyType({"C": 4, "H": 7, "N": 1, "O": 5, "P": 1}),
    "Y1P": MappingProxyType({"C": 9, "H": 9, "N": 1, "O": 5, "P": 1}),
    "H1D": MappingProxyType({"C": 6, "H": 8, "N": 3, "O": 4, "P": 1}),
    "H2D": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 4, "P": 1}),
    "H1E": MappingProxyType({"C": 6, "H": 8, "N": 3, "O": 4, "P": 1}),
    "H2E": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 4, "P": 1}),
    # Cys family
    "CYX": MappingProxyType({"C": 3, "H": 4, "N": 1, "O": 1, "S": 1}),
    "CSD": MappingProxyType({"C": 3, "H": 4, "N": 1, "O": 3, "S": 1}),
    "OCS": MappingProxyType({"C": 3, "H": 4, "N": 1, "O": 4, "S": 1}),
    "CYM": MappingProxyType({"C": 3, "H": 4, "N": 1, "O": 1, "S": 1}),
    # Lys variants
    "MLY": MappingProxyType({"C": 8, "H": 17, "N": 2, "O": 1}),
    "KCX": MappingProxyType({"C": 7, "H": 11, "N": 2, "O": 3}),
    # D isomers (19)
    "DAL": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 1}),
    "DAR": MappingProxyType({"C": 6, "H": 13, "N": 4, "O": 1}),
    "DSG": MappingProxyType({"C": 4, "H": 6, "N": 2, "O": 2}),
    "DAS": MappingProxyType({"C": 4, "H": 4, "N": 1, "O": 3}),
    "DCY": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 1, "S": 1}),
    "DGN": MappingProxyType({"C": 5, "H": 8, "N": 2, "O": 2}),
    "DGL": MappingProxyType({"C": 5, "H": 6, "N": 1, "O": 3}),
    "DHI": MappingProxyType({"C": 6, "H": 7, "N": 3, "O": 1}),
    "DIL": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "DLE": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "DLY": MappingProxyType({"C": 6, "H": 13, "N": 2, "O": 1}),
    "MED": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 1, "S": 1}),
    "DPN": MappingProxyType({"C": 9, "H": 9, "N": 1, "O": 1}),
    "DPR": MappingProxyType({"C": 5, "H": 7, "N": 1, "O": 1}),
    "DSN": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 2}),
    "DTH": MappingProxyType({"C": 4, "H": 7, "N": 1, "O": 2}),
    "DTR": MappingProxyType({"C": 11, "H": 10, "N": 2, "O": 1}),
    "DTY": MappingProxyType({"C": 9, "H": 9, "N": 1, "O": 2}),
    "DVA": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 1}),
    # Carboxylation / cyclization / other modified residues
    "CGU": MappingProxyType({"C": 6, "H": 5, "N": 1, "O": 5}),
    "CGA": MappingProxyType({"C": 7, "H": 8, "N": 1, "O": 5}),
    "PCA": MappingProxyType({"C": 5, "H": 6, "N": 1, "O": 2}),
    "MSE": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 1, "Se": 1}),
    "OMT": MappingProxyType({"C": 5, "H": 9, "N": 1, "O": 3, "S": 1}),
    "ASA": MappingProxyType({"C": 4, "H": 6, "N": 1, "O": 3}),
    "CIR": MappingProxyType({"C": 6, "H": 11, "N": 3, "O": 2}),
    "FOR": MappingProxyType({"C": 1, "H": 1, "O": 1}),
    "MVA": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "IIL": MappingProxyType({"C": 6, "H": 11, "N": 1, "O": 1}),
    "AIB": MappingProxyType({"C": 4, "H": 7, "N": 1, "O": 1}),
    "HTN": MappingProxyType({"C": 5, "H": 8, "N": 2, "O": 3}),
    "SAR": MappingProxyType({"C": 3, "H": 5, "N": 1, "O": 1}),
    "NMC": MappingProxyType({"C": 6, "H": 9, "N": 1, "O": 1}),
    "PFF": MappingProxyType({"C": 9, "H": 8, "F": 1, "N": 1, "O": 1}),
    "NFA": MappingProxyType({"C": 9, "H": 11, "N": 2, "O": 1}),
    "ALY": MappingProxyType({"C": 8, "H": 14, "N": 2, "O": 2}),
    "AZF": MappingProxyType({"C": 9, "H": 8, "N": 4, "O": 1}),
    "CNX": MappingProxyType({"C": 12, "H": 19, "N": 2, "O": 2, "S": 2}),
    "CYF": MappingProxyType({"C": 10, "H": 8, "N": 2, "O": 1}),
    # Hydroxyproline & peptide caps
    "HYP": MappingProxyType({"C": 5, "H": 7, "N": 1, "O": 2}),
    "ACE": MappingProxyType({"C": 2, "H": 3, "O": 1}),
    "NME": MappingProxyType({"C": 1, "H": 4, "N": 1}),
    "NHE": MappingProxyType({"H": 2, "N": 1}),
}
AMINO_ACID_COMPOSITIONS: Mapping[str, Mapping[str, int]] = MappingProxyType(
    _AMINO_ACID_COMPOSITIONS
)


def expected_residue_composition(
    resname: str,
    atom_names: AbstractSet[str],
) -> Optional[Dict[str, int]]:
    """Return the single expected elemental count for *resname* given present backbone/terminal atom names.

    Returns ``None`` if *resname* has no fixed catalog composition (e.g. generic NTER/CTER).
    """
    base_name = TERMINAL_RESNAME_BASE.get(resname.upper(), resname.upper())
    base = AMINO_ACID_COMPOSITIONS.get(base_name)
    if base is None:
        return None
    exp: Counter[str] = Counter(base)
    names = {str(n).strip().upper() for n in atom_names}
    if base_name not in NON_SPLITTABLE_BACKBONE_RESNAMES:
        if "C" not in names:
            exp["C"] -= 1
            exp["O"] -= 1
        if "N" not in names:
            exp["N"] -= 1
            if base_name not in NO_AMIDE_H_RESNAMES:
                exp["H"] -= 1
        if "CA" not in names:
            exp["C"] -= 1
            if base_name in TWO_HA_RESNAMES:
                exp["H"] -= 2
            elif base_name not in ZERO_HA_RESNAMES:
                exp["H"] -= 1
    if names & C_TERMINAL_CARBOXYLATE_O:
        exp["O"] += 1
        if names & C_TERMINAL_PROTON_H:
            exp["H"] += 1
    elif {"NT", "CAT"} <= names:
        exp["C"] += 1
        exp["H"] += 4
        exp["N"] += 1
    elif "NT" in names and "C" in names:
        exp["N"] += 1
        exp["H"] += 2
    if "N" in names and base_name not in {"ACE", "NME", "NHE", "FOR"}:
        amber_n = max(len({"H1", "H2", "H3"} & names), len({"H", "H2", "H3"} & names))
        charmm_n = 0 if {"NT", "CAT"} <= names else len({"HT1", "HT2", "HT3"} & names)
        n_count = max(amber_n, charmm_n)
        has_nterm_label = bool(
            {"H1", "H2", "H3", "HT1", "HT2", "HT3", "HN1", "HN2"} & names
        )
        if base_name in NO_AMIDE_H_RESNAMES:
            if n_count >= 2 or {"HN1", "HN2"} <= names:
                exp["H"] += 2
            elif has_nterm_label:
                exp["H"] += 1
        else:
            if n_count == 3:
                exp["H"] += 2
            elif has_nterm_label and n_count == 2:
                exp["H"] += 1
    return {elem: count for elem, count in exp.items() if count > 0}


def observed_residue_composition(
    atom_elements: Iterable[Tuple[str, str]],
) -> Dict[str, int]:
    """Count elemental symbols from ``(atom_name, element_str)`` pairs."""
    counts: Counter[str] = Counter()
    for atom_name, raw_elem in atom_elements:
        sym = str(raw_elem or "").strip()
        if sym:
            elem = sym[0].upper() + sym[1:].lower()
        else:
            cleaned = "".join(ch for ch in str(atom_name or "").strip() if ch.isalpha())
            elem = cleaned[0].upper() if cleaned else "?"
        counts[elem] += 1
    return dict(counts)


def format_composition(comp: Mapping[str, int]) -> str:
    """Format an element-count mapping in Hill-like alphabetical order (C, H, then alphabetical)."""
    parts = []
    for elem in ("C", "H"):
        if comp.get(elem, 0):
            n = comp[elem]
            parts.append(f"{elem}{n if n != 1 else ''}")
    for elem in sorted(k for k in comp if k not in {"C", "H"} and comp[k]):
        n = comp[elem]
        parts.append(f"{elem}{n if n != 1 else ''}")
    return "".join(parts) or "(empty)"

DISULFIDE_CUTOFF = 2.5   # Å Sγ–Sγ (SG–SG)
EXACT_EPS = 1e-3         # Å tolerance for exact match

# Cross-structure residue identity: (chain, hetflag, resseq, icode, resname, occurrence).
ResidueKey = Tuple[str, str, str, str, str, int]

# Public read-only views of the mutable source tables above.  Mutating either
# proxy raises ``TypeError``; consumers that must extend the catalog copy into a
# request-local ``dict`` first (see ``extract`` ``--modified-residue``).
AMINO_ACIDS: Mapping[str, int] = MappingProxyType(_AMINO_ACIDS)
ION: Mapping[str, int] = MappingProxyType(_ION)
