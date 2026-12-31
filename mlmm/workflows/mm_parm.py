"""
AmberTools prmtop/rst7 builder with automatic GAFF2 ligand parameterization.

Example:
    mlmm mm-parm -i input.pdb --out-prefix complex -l "GPP=-3"

For detailed documentation, see: docs/mm_parm.md
"""

from __future__ import annotations

from mlmm.cli.completion import completion_guard

import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from itertools import groupby
from math import dist
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import click

from mlmm.core.result_commit import ResultCommitError, commit_payloads

logger = logging.getLogger(__name__)
DisulfideResidue = Tuple[str, int, str]
DisulfidePair = Tuple[DisulfideResidue, DisulfideResidue]

# ===================== User dictionaries & constants =====================

from mlmm.core.residue_data import (  # single source of truth (was a drifted local copy)
    AMINO_ACIDS,
    ION,
    N_TERMINAL_RESNAMES,
    WATER_RES,
    DISULFIDE_CUTOFF,
)

# Distance cutoff (Å) for retaining a peptide C-N connection when adding TERs.
PEPTIDE_BOND_CUTOFF = 1.9

# Hint message printed when the build fails
HINT_MESSAGE = (
    "[HINT] When the build fails, please check:\n"
    "  - TER records are present between protein chains in the input PDB.\n"
    "  - Ligand formal charges are set correctly via --ligand-charge (default: 0). Automatic ligand charges require spin multiplicity 1.\n"
    "  - Hydrogens are present on the ligand (--add-h adds them to a ligand only when PDBFixer can download its CCD definition and the atom names match).\n"
)

# The files loaded after leaprc.protein.ff19SB and leaprc.phosaa19SB reload
# parm10.dat, overwriting these Lennard-Jones parameters (XC is the alpha
# carbon, OP is the monoanionic phosphate oxygen) and the phosphohistidine
# CC-NA-P-OP torsion. Loading this frcmod last restores them without reloading
# frcmod.ff19SB / frcmod.phosaa19SB (which would duplicate CMAP terms). LEaP
# skips a type without a MASS line.
FF19SB_LJ_FRCMOD_NAME = "ff19SB_lj.frcmod"
FF19SB_LJ_FRCMOD = """Lennard-Jones and dihedral parameters of ff19SB/phosaa19SB overwritten by parm10.dat
MASS
XC 12.01         0.360
S  32.06         2.900
SH 32.06         2.900
HS 1.008         0.135
OP 16.00         0.434

BOND

ANGLE

DIHE
CC-NA-P -OP   1    0.021517    180.0             3.

IMPROPER

NONB
  XC          1.9080  0.1094
  S           1.9825  0.2824
  SH          1.9825  0.2824
  HS          0.6112  0.0124
  OP          1.7493  0.2100

"""

# ff19SB/OPC3 + nucleic/lipid/GLYCAM + GAFF2
LEAPRC_LINES = [
    "source leaprc.protein.ff19SB",
    "source leaprc.phosaa19SB",
    "source leaprc.protein.ff19SB_modAA",
    "source leaprc.lipid21",
    "source leaprc.RNA.OL3",
    "source leaprc.DNA.OL21",
    "source leaprc.GLYCAM_06j-1",
    "source leaprc.water.opc3",
    "source leaprc.gaff2",
    "loadamberparams frcmod.ionslm_126_opc3",
    f"loadamberparams {FF19SB_LJ_FRCMOD_NAME}",
]

# AmberTools leaprc set for ff14SB/TIP3P
LEAPRC_LINES_OLD = [
    "source leaprc.protein.ff14SB",
    "source leaprc.phosaa14SB",
    "source leaprc.protein.ff14SB_modAA",
    "source leaprc.lipid21",
    "source leaprc.RNA.OL3",
    "source leaprc.DNA.OL21",
    "source leaprc.GLYCAM_06j-1",
    "source leaprc.water.tip3p",
    "source leaprc.gaff2",
    "loadamberparams frcmod.ionsjc_tip3p",
    "loadamberparams frcmod.ions1lm_126_tip3p",
    "loadamberparams frcmod.ions234lm_126_tip3p",
]

# ===================== Utilities =====================


# Scheduler jobs may invoke the environment's mlmm executable without
# activating the environment, so search beside sys.executable and sys.prefix.
def which(cmd: str) -> Optional[str]:
    """Return the path if *cmd* is available; otherwise None.

    Searches ``$PATH`` first, then the directory of the running interpreter
    and ``<sys.prefix>/bin`` (and ``<sys.prefix>/Scripts`` on Windows). This
    makes the AmberTools preflight succeed when ``mlmm`` is invoked by an
    absolute path from a conda env (e.g. ``/.../envs/mlmm/bin/mlmm``) WITHOUT
    ``conda activate`` — tleap/antechamber/parmchk2 then sit next to the
    interpreter but are not on ``$PATH``.
    """
    found = shutil.which(cmd)
    if found:
        return found
    extra_dirs = [
        os.path.dirname(os.path.realpath(sys.executable)),
        os.path.join(sys.prefix, "bin"),
        os.path.join(sys.prefix, "Scripts"),
    ]
    seen = set()
    for d in extra_dirs:
        if not d or d in seen:
            continue
        seen.add(d)
        cand = shutil.which(cmd, path=d)
        if cand:
            return cand
    return None


_AMBERTOOLS_REQUIRED_COMMANDS: Tuple[str, ...] = ("tleap", "antechamber", "parmchk2")


def ambertools_command_paths() -> Dict[str, Optional[str]]:
    """Return resolved paths for required AmberTools executables."""
    return {cmd: which(cmd) for cmd in _AMBERTOOLS_REQUIRED_COMMANDS}


def missing_ambertools_commands(paths: Optional[Dict[str, Optional[str]]] = None) -> List[str]:
    """Return required AmberTools commands that are missing from PATH."""
    resolved = paths if paths is not None else ambertools_command_paths()
    return [cmd for cmd in _AMBERTOOLS_REQUIRED_COMMANDS if not resolved.get(cmd)]


def copy_pdb_with_element_fields(
    source: Path, destination: Path, topology: Optional[Path] = None
) -> Tuple[int, int]:
    """Copy a LEaP PDB while filling missing element columns in place.

    LEaP commonly leaves columns 77--78 blank. With ``topology`` (the parm7 of
    the same tleap run), blank elements come from its atomic numbers, which the
    ML/MM calculator checks the PDB against; atoms without one fall back to the
    atom name. Preserve every record, line ending, and atom ordering; short atom
    records are padded only as needed to fill those columns. The exported PDB
    therefore remains topology-matched to the generated ``parm7``.

    Returns ``(assigned, unresolved)``.
    """
    from ase.data import chemical_symbols

    from mlmm.domain.add_elem_info import guess_element

    atomic_numbers: List[int] = []
    if topology is not None:
        import parmed as pmd

        atomic_numbers = [
            int(atom.atomic_number or 0) for atom in pmd.load_file(str(topology)).atoms
        ]

    assigned = 0
    unresolved = 0
    n_atoms = 0
    output_lines: List[str] = []
    with source.open(encoding="utf-8", errors="replace", newline="") as handle:
        for raw_line in handle:
            if raw_line.endswith("\r\n"):
                newline = "\r\n"
            elif raw_line.endswith("\n"):
                newline = "\n"
            elif raw_line.endswith("\r"):
                newline = "\r"
            else:
                newline = ""
            line = raw_line.rstrip("\r\n")
            if line.startswith(("ATOM  ", "HETATM")):
                z = atomic_numbers[n_atoms] if n_atoms < len(atomic_numbers) else 0
                n_atoms += 1
                padded = line.ljust(78)
                if not padded[76:78].strip():
                    if 0 < z < len(chemical_symbols):
                        element = chemical_symbols[z]
                    else:
                        element = guess_element(
                            padded[12:16],
                            padded[17:20].strip(),
                            padded.startswith("HETATM"),
                        )
                    if element:
                        line = padded[:76] + f"{element:>2}" + padded[78:]
                        assigned += 1
                    else:
                        line = padded
                        unresolved += 1
            output_lines.append(line + newline)
    if topology is not None and n_atoms != len(atomic_numbers):
        raise ValueError(
            f"{source} has {n_atoms} atoms, but {topology} has "
            f"{len(atomic_numbers)}."
        )

    destination = destination.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="", dir=destination.parent,
        delete=False,
    ) as handle:
        temporary = Path(handle.name)
        handle.writelines(output_lines)
    try:
        shutil.copymode(source, temporary)
        os.replace(temporary, destination)
    finally:
        if temporary.exists():
            temporary.unlink()
    return assigned, unresolved


def ambertools_available() -> bool:
    """Return True if tleap, antechamber and parmchk2 are available on PATH."""
    return not missing_ambertools_commands()


# Capture tleap/antechamber output and write the combined log after completion.
def run(cmd: List[str], cwd: Optional[Path] = None, logfile: Optional[Path] = None) -> int:
    """Run a subprocess, capture stdout+stderr into a log file, and return the return code."""
    if not cmd:
        raise ValueError("run() requires a non-empty command")
    executable = which(cmd[0])
    if executable is None:
        raise FileNotFoundError(f"Required executable '{cmd[0]}' was not found.")
    resolved_cmd = [executable, *cmd[1:]]
    with subprocess.Popen(
        resolved_cmd,
        cwd=str(cwd) if cwd else None,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    ) as p:
        lines: List[str] = []
        for line in p.stdout:  # type: ignore
            lines.append(line)
        rc = p.wait()
    if logfile:
        logfile.write_text("".join(lines), encoding="utf-8", errors="ignore")
    return rc


_TLEAP_COMPLEX_OUTPUTS = ("complex.parm7", "complex.inpcrd", "complex.pdb")
_TLEAP_REQUIRED_OUTPUTS = ("complex.parm7", "complex.inpcrd")


def _invalidate_tleap_complex_outputs(tmpdir: Path) -> None:
    """Remove the preceding LEaP pass before starting a new generation."""
    for name in _TLEAP_COMPLEX_OUTPUTS:
        (Path(tmpdir) / name).unlink(missing_ok=True)


def parse_ligand_charge(expr: Optional[str]) -> Dict[str, int]:
    """
    Parse '--ligand-charge' string into a dict.
    Accepts 'GPP=-3,MMT=-1' OR 'GPP:-3,MMT:-1' → {'GPP': -3, 'MMT': -1}.
    """
    if not expr:
        return {}
    out: Dict[str, int] = {}
    for tok in expr.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
        elif ":" in tok:
            k, v = tok.split(":", 1)
        else:
            raise click.BadParameter(
                f"invalid --ligand-charge token '{tok}': use RES=Q or RES:Q "
                f"(e.g. 'SAM:1,GPP:-3')."
            )
        try:
            # Residue names are matched case-insensitively (docs/cli-conventions.md), so
            # normalize here as extract.py does; a case mismatch would otherwise fall through
            # to the charge-0 default without any warning.
            out[k.strip().upper()] = int(v.strip())
        except ValueError:
            raise click.BadParameter(
                f"--ligand-charge value for '{k.strip()}' must be an integer, got '{v.strip()}'."
            )
    return out


def parse_ligand_mult(expr: Optional[str]) -> Dict[str, int]:
    """
    Parse '--ligand-mult' string into a dict of spin multiplicities.
    Accepts 'HEM=1,NO=2' OR 'HEM:1,NO:2' → {'HEM': 1, 'NO': 2}.
    """
    if not expr:
        return {}
    out: Dict[str, int] = {}
    for tok in expr.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
        elif ":" in tok:
            k, v = tok.split(":", 1)
        else:
            raise click.BadParameter(
                f"invalid --ligand-mult token '{tok}': use RES=M or RES:M "
                f"(e.g. 'HEM:1,NO:2')."
            )
        try:
            multiplicity = int(v.strip())
        except ValueError:
            raise click.BadParameter(
                f"--ligand-mult value for '{k.strip()}' must be an integer, "
                f"got '{v.strip()}'."
            )
        if multiplicity < 1:
            raise click.BadParameter(
                f"--ligand-mult value for '{k.strip()}' must be >= 1, "
                f"got {multiplicity}."
            )
        out[k.strip().upper()] = multiplicity
    return out


def copy_pdb_no_fix(pdb_path: Path, tmpdir: Path) -> Path:
    """Copy the input PDB verbatim to tmpdir/fixed.pdb (no structural fixing)."""
    fixed_pdb = tmpdir / "fixed.pdb"
    shutil.copy2(pdb_path, fixed_pdb)
    return fixed_pdb


_LEAP_WATER_ATOM_NAMES = {
    "OW": "O", "OH2": "O", "OD": "O", "HW1": "H1", "HW2": "H2",
    "1H": "H1", "2H": "H2", "D1": "H1", "D2": "H2", "1D": "H1", "2D": "H2",
}
# Mixed-case unit names from AmberTools atomic_ions.lib.
_LEAP_ION_ALIASES = {
    name.upper(): name for name in (
        "Na+", "Cl-", "Be", "Ra", "Sn", "Dy", "Er", "Hf", "Nd", "Pu", "Sm", "Th", "Tm", "Zr",
    )
}


def _prepare_leap_solvent_names(pdb_path: Path, tmpdir: Path) -> Path:
    """Use the selected LEaP water and ion templates for recognized aliases."""
    with pdb_path.open(encoding="ascii", errors="surrogateescape", newline="") as stream:
        lines = stream.readlines()
    changed = False
    for i, line in enumerate(lines):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[17:21].strip()
        key = name.upper()
        original_atom = atom = line[12:16].strip()
        if key in WATER_RES:
            residue = key if key in {"WAT", "HOH"} else "WAT"
            atom = _LEAP_WATER_ATOM_NAMES.get(atom.upper(), atom)
        elif key in _LEAP_ION_ALIASES:
            residue = _LEAP_ION_ALIASES[key]
            if atom.upper().rstrip("+-") == key.rstrip("+-"):
                atom = residue
        else:
            continue
        if (residue, atom) != (name, original_atom):
            lines[i] = f"{line[:12]}{atom:>4s}{line[16]}{residue:>3s} {line[21:]}"
            changed = True
    if not changed:
        return pdb_path
    normalized = tmpdir / "fixed_solvent.pdb"
    with normalized.open("w", encoding="ascii", errors="surrogateescape", newline="") as stream:
        stream.writelines(lines)
    return normalized


def add_hydrogens_with_pdbfixer(pdb_in: Path, pdb_out: Path, ph: float) -> None:
    """
    Add hydrogens at the specified pH using PDBFixer, without adding missing heavy atoms/residues.
    """
    try:
        from pdbfixer import PDBFixer
        from pdbfixer import pdbfixer as _pdbfixer_mod
    except Exception as e:
        raise RuntimeError(
            "PDBFixer is required to use --add-h, but it was not found."
        ) from e

    pdbfile_writer = getattr(getattr(_pdbfixer_mod, "app", None), "PDBFile", None)
    if pdbfile_writer is None:
        raise RuntimeError(
            "PDBFixer installation is incomplete: could not access PDB writer."
        )

    fixer = PDBFixer(filename=str(pdb_in))
    fixer.addMissingHydrogens(pH=ph)  # only Hs
    with open(pdb_out, "w") as f:
        pdbfile_writer.writeFile(fixer.topology, fixer.positions, f, keepIds=True)
    rename_pdbfixer_hydrogens_for_amber(pdb_out)


def rename_pdbfixer_hydrogens_for_amber(pdb_path: Path) -> None:
    """
    Rewrite two PDBFixer naming choices that tleap does not accept, in place.

    PDBFixer writes every histidine as HIS (tleap reads HIS as HIE, so an HD1-only His
    stops with "HD1 does not have a type") and the N-terminal NH3+ as H/H2/H3 (Amber's
    N-terminal templates use H1/H2/H3). His becomes HID/HIE/HIP from the hydrogens
    present, and the N-terminal H becomes H1.
    """
    lines = pdb_path.read_text().splitlines(keepends=True)
    groups: List[List[int]] = []
    previous_key = None
    for i, line in enumerate(lines):
        if not line.startswith(("ATOM  ", "HETATM")):
            previous_key = None
            continue
        key = (line[17:20], line[21], line[22:27])
        if key != previous_key:
            groups.append([])
            previous_key = key
        groups[-1].append(i)

    for group in groups:
        names = {lines[i][12:16].strip() for i in group}
        resname = lines[group[0]][17:20]
        new_resname = None
        if resname == "HIS" and names & {"HD1", "HE2"}:
            new_resname = (
                "HIP" if {"HD1", "HE2"} <= names else "HID" if "HD1" in names else "HIE"
            )
        for i in group:
            line = lines[i]
            if new_resname is not None:
                line = line[:17] + new_resname + line[20:]
            if (
                resname in AMINO_ACIDS
                and {"N", "H", "H2", "H3"} <= names
                and "H1" not in names
                and line[12:16].strip() == "H"
            ):
                line = line[:12] + " H1 " + line[16:]
            lines[i] = line
    pdb_path.write_text("".join(lines))


def detect_disulfides_from_pdb(
    pdb_path: Path,
    cutoff: float = DISULFIDE_CUTOFF,
    cyx_only: bool = False,
) -> List[DisulfidePair]:
    """
    Extract SG (or S) atoms from CYS/CYX in a PDB and return residue-pairs
    with SG–SG distance ≤ cutoff Å.

    With ``cyx_only`` the scan is restricted to residues already named CYX, so a
    disulfide is formed only where the input says so explicitly and a CYS that
    merely happens to sit close to another one is left alone.

    CYM is excluded because its thiolate template and charge are incompatible
    with adding a disulfide bond without an explicit CYX protonation choice.

    Return format: [((chainID, resSeq, iCode), (...)), ...]
    """
    sg_sites: List[Tuple[str, int, str, float, float, float]] = []
    with open(pdb_path, "r") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            resname = line[17:20].strip()
            # Restrict disulfide detection to residues defined in AMINO_ACIDS.
            if resname not in AMINO_ACIDS:
                continue
            if resname not in ({"CYX"} if cyx_only else {"CYS", "CYX"}):
                continue
            atom_name = line[12:16].strip()
            if atom_name not in {"SG", "S"}:
                continue
            # altLoc: only blank or 'A'
            altloc = line[16].strip()
            if altloc not in ("", "A"):
                continue
            chain = line[21]
            icode = line[26].strip()
            resseq_field = line[22:26]
            try:
                resseq = int(resseq_field)
            except Exception:
                try:
                    resseq = int(resseq_field.strip())
                except Exception:
                    continue
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except Exception:
                continue
            sg_sites.append((chain, resseq, icode, x, y, z))
    pairs: List[DisulfidePair] = []
    for i in range(len(sg_sites)):
        ci, ri, ii, xi, yi, zi = sg_sites[i]
        for j in range(i + 1, len(sg_sites)):
            cj, rj, ij, xj, yj, zj = sg_sites[j]
            dx = xi - xj
            dy = yi - yj
            dz = zi - zj
            dist = (dx * dx + dy * dy + dz * dz) ** 0.5
            if dist <= cutoff:
                pairs.append(((ci, ri, ii), (cj, rj, ij)))
    return pairs


def rename_disulfide_cys_to_cyx(
    pdb_in: Path,
    pdb_out: Path,
    ss_pairs: List[DisulfidePair],
) -> int:
    """
    Rename CYS -> CYX and remove HG for residues taking part in a detected disulfide.

    tleap's ``bond`` only adds the S-S connection; it does not strip the CYS
    template's HG. A disulfide cysteine left named CYS therefore keeps HG and
    its SG becomes hypervalent (CB + HG + SG). CYX is the Amber template for a
    disulfide-bonded cysteine (no HG), so the rename must happen before
    ``loadpdb``.

    Returns the number of renamed residues.
    """
    targets = {res for pair in ss_pairs for res in pair}
    renamed_res: Set[DisulfideResidue] = set()
    with open(pdb_in, "r") as fi, open(pdb_out, "w") as fo:
        for line in fi:
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 27:
                resname = line[17:20].strip()
                chain = line[21]
                icode = line[26].strip()
                try:
                    resseq = int(line[22:26])
                except ValueError:
                    fo.write(line)
                    continue
                if (chain, resseq, icode) in targets and resname in {"CYS", "CYX"}:
                    if resname == "CYS":
                        line = line[:17] + "CYX" + line[20:]
                        renamed_res.add((chain, resseq, icode))
                    if line[12:16].strip() == "HG":
                        continue
            fo.write(line)
    return len(renamed_res)


def build_leap_residue_index(
    pdb_path: Path,
) -> Dict[Tuple[str, str, str], int]:
    """
    Build a mapping (chainID, resSeq field, insertion code) → LEaP residue index
    by scanning the PDB in order. LEaP numbers residues by appearance order, which can
    differ from RESSEQ integers; this avoids mismatches when bonding.
    """
    mapping: Dict[Tuple[str, str, str], int] = {}
    seen: Set[Tuple[str, str, str]] = set()
    idx = 0
    with open(pdb_path, "r") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            chain = line[21]
            resseq = line[22:26]  # 4-character, right-justified
            icode = line[26].strip()
            key = (chain, resseq, icode)
            if key not in seen:
                idx += 1
                seen.add(key)
                mapping[key] = idx
    return mapping


def parse_tleap_unknown_residues(leap_log: Path) -> Set[str]:
    """Parse a LEaP log and collect residue names reported as unknown/failed."""
    txt = leap_log.read_text(encoding="utf-8", errors="ignore")
    res: Set[str] = set()
    patterns = [
        r"Unknown residue:\s+([A-Za-z0-9\+\-]+)",
        r"Could not find in database the residue:\s+([A-Za-z0-9\+\-]+)",
        r"createAtomUnit:.*\bresidue\s+([A-Za-z0-9\+\-]+)\b",
        r"Creating new UNIT for residue:\s+([A-Za-z0-9_+\-]+)",
    ]
    for pat in patterns:
        for m in re.finditer(pat, txt):
            rn = m.group(1).strip()
            if rn in WATER_RES:
                continue
            res.add(rn)
    return res


# -------- helpers for TER insertion --------


def insert_ter_around_special_residues(
    pdb_in: Path,
    pdb_out: Path,
    special_resnames: Set[str],
    *,
    peptide_ligands: Optional[Set[str]] = None,
) -> None:
    """
    Insert TER records before/after contiguous blocks of residues whose names are in
    `special_resnames` (e.g., ligand names from --ligand-charge, WATER_RES, and ION).
    Peptide-bonded occurrences of listed ligands are excluded from these blocks.
    If special residues are consecutive, do not insert TER between them. Also insert
    TERs between amino-acid residues that are adjacent in the file but not connected
    by a peptide C-N bond. Existing TER records are preserved and duplicate
    consecutive TERs are avoided.
    """

    def recname(line: str) -> str:
        return line[:6].strip()

    def is_special(line: str) -> bool:
        return (line[17:20].strip().upper() in special_resnames
                and line[17:27] not in (peptide_ligands or ()))

    def residue_key(line: str) -> Tuple[str, str, str]:
        return (line[21], line[22:26], line[26:27])

    def atom_name(line: str) -> str:
        return line[12:16].strip()

    def xyz(line: str) -> Optional[Tuple[float, float, float]]:
        try:
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            return None

    def dist(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
        dx = a[0] - b[0]
        dy = a[1] - b[1]
        dz = a[2] - b[2]
        return (dx * dx + dy * dy + dz * dz) ** 0.5

    def residue_info(lines: List[str]) -> Tuple[str, Tuple[str, str, str], Dict[str, Tuple[float, float, float]]]:
        first = lines[0]
        coords: Dict[str, Tuple[float, float, float]] = {}
        for ln in lines:
            pos = xyz(ln)
            if pos is not None:
                coords[atom_name(ln)] = pos
        return first[17:20].strip(), residue_key(first), coords

    def peptide_break(prev_lines: List[str], curr_lines: List[str]) -> bool:
        prev_res, prev_key, prev_atoms = residue_info(prev_lines)
        curr_res, curr_key, curr_atoms = residue_info(curr_lines)
        if prev_res not in AMINO_ACIDS or curr_res not in AMINO_ACIDS:
            return False
        if prev_key[0] != curr_key[0]:
            return True
        prev_c = prev_atoms.get("C")
        curr_n = curr_atoms.get("N")
        if prev_c is None or curr_n is None:
            return False
        return dist(prev_c, curr_n) > PEPTIDE_BOND_CUTOFF

    def write_ter_if_needed() -> None:
        nonlocal last_written_was_TER
        if not last_written_was_TER:
            out_lines.append("TER\n")
            last_written_was_TER = True

    out_lines: List[str] = []
    prev_residue_lines: Optional[List[str]] = None
    current_residue_lines: Optional[List[str]] = None
    current_key: Optional[Tuple[str, str, str]] = None
    last_written_was_TER = False

    def flush_current() -> None:
        nonlocal prev_residue_lines, current_residue_lines, current_key, last_written_was_TER
        if current_residue_lines is None:
            return
        starts_segment = prev_residue_lines is None
        if prev_residue_lines is not None:
            starts_segment = (
                is_special(prev_residue_lines[0]) != is_special(current_residue_lines[0])
                or peptide_break(prev_residue_lines, current_residue_lines)
            )
            if starts_segment:
                write_ter_if_needed()
        resname = current_residue_lines[0][17:20].strip()
        if (starts_segment and (resname == "HIS" or f"N{resname}" in N_TERMINAL_RESNAMES)
                and not is_special(current_residue_lines[0])):
            names = {atom_name(line) for line in current_residue_lines}
            terminal_h = "H2" if resname == "PRO" else "H1"
            if {"N", "H"} <= names and terminal_h not in names:
                current_residue_lines = [
                    f"{line[:12]} {terminal_h} {line[16:]}" if atom_name(line) == "H" else line
                    for line in current_residue_lines
                ]
        out_lines.extend(current_residue_lines)
        last_written_was_TER = False
        prev_residue_lines = current_residue_lines
        current_residue_lines = None
        current_key = None

    with open(pdb_in, "r") as f:
        for raw in f:
            line = raw if raw.endswith("\n") else raw + "\n"
            rn = recname(line)
            if rn in {"ATOM", "HETATM"}:
                key = residue_key(line)
                if current_key is None or key != current_key:
                    flush_current()
                    current_key = key
                    current_residue_lines = []
                current_residue_lines.append(line)

            elif rn == "TER":
                flush_current()
                write_ter_if_needed()
                prev_residue_lines = None
            else:
                flush_current()
                out_lines.append(line)

    flush_current()
    if prev_residue_lines is not None and is_special(prev_residue_lines[0]):
        write_ter_if_needed()

    with open(pdb_out, "w") as w:
        w.writelines(out_lines)


# -------- helpers for ligand parameterization --------


def _validate_ligand_multiplicities(ligand_mult: Dict[str, int], unknown_names: Set[str]) -> None:
    for name, multiplicity in ligand_mult.items():
        if name in unknown_names and multiplicity > 1:
            raise click.ClickException(
                f"Residue {name} requests spin multiplicity {multiplicity}. AmberTools sqm "
                "supports only singlets for automatic ligand charges. Derive open-shell "
                "charges externally, build the topology with those charges, and pass it "
                "to the compute subcommands via --parm."
            )


def _peptide_bonded_ligands(pdb: Path, ligand_names: Set[str]) -> Set[str]:
    if not ligand_names:
        return set()

    def record_key(line):
        record = line[:6].strip()
        return ("residue", line[17:27]) if record in {"ATOM", "HETATM"} else (record, "")

    bonded_ligands = set()

    def mark_bond(first, second):
        if first == second:
            return
        for residue in (first, second):
            name = residue[:3].strip().upper()
            if name in ligand_names:
                bonded_ligands.add(residue)

    previous_residue = None
    previous_carbon = None
    peptide_residues = set()
    by_serial = {}
    connections = []
    links = []
    with pdb.open() as stream:
        for (record, residue), lines in groupby(stream, key=record_key):
            if record == "LINK":
                for line in lines:
                    if {line[12:16].strip(), line[42:46].strip()} == {"C", "N"}:
                        links.append((line[17:27], line[47:57]))
            elif record == "CONECT":
                for line in lines:
                    connections.extend((line[6:11], line[i:i + 5]) for i in range(11, 31, 5))
            elif record == "residue":
                atoms = {}
                for line in lines:
                    name = line[12:16].strip()
                    by_serial[line[6:11]] = (residue, name)
                    if line[16:17] in (" ", "A") and name in {"N", "CA", "C"}:
                        try:
                            atoms[name] = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
                        except ValueError:
                            continue
                if residue[:3].strip().upper() in AMINO_ACIDS or {"N", "CA", "C"} <= atoms.keys():
                    peptide_residues.add(residue)
                    nitrogen = atoms.get("N")
                    if (previous_carbon is not None and nitrogen is not None
                            and previous_residue[4] == residue[4]
                            and dist(previous_carbon, nitrogen) <= PEPTIDE_BOND_CUTOFF):
                        mark_bond(previous_residue, residue)
                    previous_carbon = atoms.get("C")
                else:
                    previous_carbon = None
                previous_residue = residue
            elif record in {"TER", "ENDMDL"}:
                previous_residue = previous_carbon = None

    for first, second in connections:
        first_residue, first_atom = by_serial.get(first, ("", ""))
        second_residue, second_atom = by_serial.get(second, ("", ""))
        if {first_atom, second_atom} == {"C", "N"}:
            links.append((first_residue, second_residue))
    for first, second in links:
        if first in peptide_residues and second in peptide_residues:
            mark_bond(first, second)
    return bonded_ligands


def extract_first_residue_pdb(src_pdb: Path, resname: str, dst_pdb: Path) -> bool:
    """
    Extract only the *first occurrence* of the specified residue name from src_pdb,
    write it as a standalone PDB to dst_pdb, and return True on success.
    """
    found = False
    out_lines: List[str] = []
    with open(src_pdb, "r") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            rn = line[17:20].strip()
            if rn == resname and not found:
                resseq = line[22:27]  # with the insertion code
                chain = line[21]
                found = True
                break
    if not found:
        return False
    with open(src_pdb, "r") as f:
        for raw in f:
            if not (raw.startswith("ATOM") or raw.startswith("HETATM")):
                continue
            line = raw if raw.endswith("\n") else raw + "\n"
            rn = line[17:20].strip()
            if rn == resname and line[22:27] == resseq and line[21] == chain:
                out_lines.append(line)
    if not out_lines:
        return False
    with open(dst_pdb, "w") as w:
        for ln in out_lines:
            w.write(ln)
        w.write("END\n")
    return True


# antechamber -c values offered for residues that tleap does not know.
# ABCG2 (He et al., J. Chem. Phys. 2020, 153, 114502) is the default;
# AM1-BCC is used only when requested.
CHARGE_METHOD_LABELS: Dict[str, str] = {"abcg2": "ABCG2", "bcc": "AM1-BCC"}
DEFAULT_CHARGE_METHOD = "abcg2"


def _antechamber_charge_flag(charge_method: str) -> str:
    """Return the antechamber ``-c`` value for ``charge_method``."""
    key = str(charge_method).strip().lower()
    if key not in CHARGE_METHOD_LABELS:
        raise ValueError(
            f"Unknown charge method {charge_method!r}; choose from "
            f"{', '.join(CHARGE_METHOD_LABELS)}."
        )
    return key


def antechamber_parametrize(
    resname: str,
    res_charge: int,
    res_mult: int,
    workdir: Path,
    charge_method: str = DEFAULT_CHARGE_METHOD,
) -> Tuple[Path, Path]:
    """
    Run antechamber (GAFF2 + ``charge_method`` charges, ABCG2 by default) and
    parmchk2 to generate mol2/frcmod.
    Input: {resname}.pdb → Output: {resname}.mol2, {resname}.frcmod (paths returned).
    """
    pdb = workdir / f"{resname}.pdb"
    mol2 = workdir / f"{resname}.mol2"
    frcmod = workdir / f"{resname}.frcmod"

    # Catch an odd-electron ligand before
    # antechamber/sqm, which otherwise fails opaquely with the sub-log gone.
    # Most often this is a mis-specified ligand charge or protonation state
    # (e.g. SAM: 22 H = neutral / 23 H = +1).
    try:
        from mlmm.core.utils import validate_charge_spin
        from mlmm.domain.add_elem_info import guess_element

        _elems = []
        with open(pdb, encoding="utf-8", errors="ignore") as _fh:
            for _ln in _fh:
                if not _ln.startswith(("ATOM", "HETATM")):
                    continue
                _e = _ln[76:78].strip()
                if not _e:
                    _rn = _ln[17:20].strip()
                    _e = guess_element(_ln[12:16], _rn, _ln.startswith("HETATM"))
                if _e:
                    _elems.append(_e)
    except Exception:
        _elems = []
    if _elems:
        try:
            validate_charge_spin(_elems, res_charge, res_mult, source=str(pdb))
        except ValueError as _vc:
            raise RuntimeError(
                f"[{resname}] electron-count check failed before antechamber: "
                f"{_vc} Verify the charge/protonation of [{resname}] "
                f"(e.g. via --ligand-charge/--ligand-mult). For SAM, 22 H = "
                f"neutral (charge 0) and 23 H = +1 cation; the input PDB's "
                f"actual protonation must match the specified charge."
            ) from _vc

    cmd1 = [
        "antechamber",
        "-i",
        pdb.name,
        "-fi",
        "pdb",
        "-o",
        mol2.name,
        "-fo",
        "mol2",
        "-at",
        "gaff2",
        "-c",
        _antechamber_charge_flag(charge_method),
        "-nc",
        str(res_charge),
        "-m",
        str(res_mult),
        "-rn",
        resname,
        "-s",
        "2",
    ]
    rc1 = run(cmd1, cwd=workdir, logfile=workdir / f"{resname}.antechamber.log")
    if rc1 != 0 or not mol2.exists():
        raise RuntimeError(f"[{resname}] antechamber failed (see log).")
    cmd2 = ["parmchk2", "-i", mol2.name, "-f", "mol2", "-o", frcmod.name, "-s", "2"]
    rc2 = run(cmd2, cwd=workdir, logfile=workdir / f"{resname}.parmchk2.log")
    if rc2 != 0 or not frcmod.exists():
        raise RuntimeError(f"[{resname}] parmchk2 failed (see log).")
    click.echo(
        f"[mm-parm] Built GAFF2 parameter for [{resname}] (charge={res_charge}, mult={res_mult}, "
        f"charges={CHARGE_METHOD_LABELS[_antechamber_charge_flag(charge_method)]})."
    )
    return mol2, frcmod


def write_tleap_input(
    fixed_pdb: Path,
    lig_defs: List[Tuple[str, Path, Path]],
    ss_pairs: List[DisulfidePair],
    out_prefix: str,
    tleap_in: Path,
    leaprc_lines: List[str],
) -> None:
    """
    Compose a LEaP input script.
    - lig_defs: list of (RESNAME, lib_or_mol2_path, frcmod_path)
        * .lib  → loadoff + loadamberparams frcmod
        * .mol2 → RES = loadmol2 + loadamberparams frcmod
    - ss_pairs: ((chainID, resSeq, iCode), (...)) residue pairs to bond (S–S)
      (LEaP residue indices are resolved from PDB order via an internal mapping).
    """
    lines: List[str] = []
    lines += leaprc_lines

    # ligands / nonstandard residues
    for resname, param_file, frcmod in lig_defs:
        if param_file.suffix.lower() == ".lib":
            lines.append(f"loadoff {param_file.name}")
            lines.append(f"loadamberparams {frcmod.name}")
        else:
            lines.append(f"{resname} = loadmol2 {param_file.name}")
            lines.append(f"loadamberparams {frcmod.name}")

    # complex
    lines.append(f"complex = loadpdb {fixed_pdb.name}")

    # S–S bonds
    resnum_map = build_leap_residue_index(fixed_pdb)
    for (c1, r1, i1), (c2, r2, i2) in ss_pairs:
        key1 = (c1, f"{r1:>4}", i1)
        key2 = (c2, f"{r2:>4}", i2)
        if key1 in resnum_map and key2 in resnum_map:
            n1, n2 = resnum_map[key1], resnum_map[key2]
            lines.append(f"bond complex.{n1}.SG complex.{n2}.SG")
        else:
            # The tleap script comment is invisible to the user, and the residues have already
            # been renamed to CYX — without the bond the resulting parm7 is chemically wrong.
            lines.append(
                f"# WARN: could not resolve SS pair "
                f"({c1}{r1}{i1})-({c2}{r2}{i2})"
            )
            click.echo(
                f"[mm-parm] WARNING: could not resolve the S-S pair "
                f"({c1}{r1}{i1})-({c2}{r2}{i2}); "
                "no disulfide bond will be created even though both residues were renamed to "
                "CYX. Check the residue numbering in the input PDB.",
                err=True,
            )

    # For logging: print charge in tleap output
    lines.append("charge complex")

    # outputs (parm7/inpcrd + pdb)
    lines.append(f"saveamberparm complex {out_prefix}.parm7 {out_prefix}.inpcrd")
    lines.append(f"savepdb       complex {out_prefix}.pdb")
    lines.append("quit")
    tleap_in.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _tleap_log_details(log: Path, keep_temp: bool) -> str:
    if keep_temp:
        return f"See {log.resolve()}."
    lines = log.read_text(encoding="utf-8", errors="replace").splitlines()
    errors = [line for line in lines if "FATAL" in line or "Error:" in line]
    excerpt = "\n".join((errors or lines)[-12:]).strip()
    return excerpt or "LEaP did not write any diagnostics."


def ambertools_route(
    pdb: Path,
    out_prefix: str,
    ligand_charge: Dict[str, int],
    ligand_mult: Dict[str, int],
    keep_temp: bool,
    tmpdir: Path,
    ff_set: str,
    add_ter: bool,
    auto_disulfide: bool = True,
    *,
    pdb_output: Optional[Path] = None,
    charge_method: str = DEFAULT_CHARGE_METHOD,
    total_charge_shares: Optional[Dict[str, Optional[int]]] = None,
    original_pdb: Optional[Path] = None,
) -> Tuple[Path, Path]:
    """
    AmberTools route:
      - (Optionally) add hydrogens beforehand (done in run_pipeline).
      - Use the input PDB as-is (copied to fixed.pdb). Optionally insert TERs.
      - Detect candidate S–S bonds by SG–SG geometry.
      - First, run LEaP without extra parameters. If unknown residues are reported,
        parameterize them with antechamber+parmchk2 (GAFF2 with
        ``charge_method`` charges: ABCG2 by default, AM1-BCC with ``bcc``).
      - Residues listed in ``AMINO_ACIDS`` that remain unknown to LEaP are not treated
        automatically; the build aborts with an explanatory message.
      - Load parameters and re-run LEaP. LEaP writes complex.parm7/complex.inpcrd/
        complex.pdb; publish the requested files as one generation.
    """
    ligand_names = set(ligand_charge) | set(total_charge_shares or {})
    peptide_ligands = _peptide_bonded_ligands(pdb, ligand_names)
    if original_pdb is not None:
        # Hydrogen addition can omit explicit LINK or CONECT records.
        peptide_ligands |= _peptide_bonded_ligands(original_pdb, ligand_names)

    leaprc_lines = LEAPRC_LINES if ff_set == "ff19SB" else LEAPRC_LINES_OLD
    if ff_set == "ff19SB":
        (tmpdir / FF19SB_LJ_FRCMOD_NAME).write_text(FF19SB_LJ_FRCMOD, encoding="ascii")

    fixed_pdb = _prepare_leap_solvent_names(copy_pdb_no_fix(pdb, tmpdir), tmpdir)
    if add_ter:
        # Upper-case both sides: the option parsers normalize their keys, WATER_RES/AMINO_ACIDS
        # are uppercase, and ION deliberately carries both spellings of the same ion with the
        # same value (e.g. "TL" and "Tl"), so folding case here loses nothing.
        special_resnames: Set[str] = {
            str(name).upper()
            for name in (*ligand_charge.keys(), *WATER_RES, *ION.keys())
        }
        fixed_pdb_with_ter = tmpdir / "fixed_withTER.pdb"
        insert_ter_around_special_residues(
            fixed_pdb, fixed_pdb_with_ter, special_resnames, peptide_ligands=peptide_ligands,
        )
        fixed_pdb = fixed_pdb_with_ter

    # Detect S–S candidates. With --no-auto-disulfide only residues already named
    # CYX are considered, so a CYS is never bonded on proximity alone.
    ss_pairs = detect_disulfides_from_pdb(
        fixed_pdb, cutoff=DISULFIDE_CUTOFF, cyx_only=not auto_disulfide
    )

    # A disulfide cysteine must be CYX *before* loadpdb: tleap's `bond` adds the
    # S-S connection but does not strip the CYS template's HG, which would leave
    # SG hypervalent (CB + HG + SG). Only reachable with auto-detection on; with
    # --no-auto-disulfide every pair is already CYX, so nothing is renamed.
    if auto_disulfide and ss_pairs:
        cyx_pdb = tmpdir / "fixed_cyx.pdb"
        n_cyx = rename_disulfide_cys_to_cyx(fixed_pdb, cyx_pdb, ss_pairs)
        if n_cyx:
            from mlmm.core.output import emit as _emit
            _emit(f"[mm-parm] Renamed {n_cyx} disulfide CYS -> CYX before tleap.",
                  narrative=True)
        fixed_pdb = cyx_pdb

    # Pass 1 (no extra params) -> will write complex.parm7/.inpcrd/.pdb
    leap_in = tmpdir / "tleap_1.in"
    write_tleap_input(
        fixed_pdb,
        lig_defs=[],
        ss_pairs=ss_pairs,
        out_prefix="complex",
        tleap_in=leap_in,
        leaprc_lines=leaprc_lines,
    )
    log1 = tmpdir / "tleap_1.log"
    rc1 = run(["tleap", "-f", leap_in.name], cwd=tmpdir, logfile=log1)

    # Collect unknown residues
    need_params: Set[str] = parse_tleap_unknown_residues(log1)
    if rc1 != 0 and not need_params:
        raise RuntimeError(f"tleap pass 1 exited with code {rc1}.\n{_tleap_log_details(log1, keep_temp)}")
    unknown_names = {rn.upper() for rn in need_params}
    for source in (pdb, original_pdb):
        if source is not None:
            peptide_ligands |= _peptide_bonded_ligands(source, unknown_names - set(AMINO_ACIDS))
    for residue in sorted(peptide_ligands):
        if residue[:3].strip().upper() in unknown_names:
            raise click.ClickException(
                f"Residue {residue.strip()} is peptide-bonded to a neighbour and LEaP "
                "has no parameters for it. Prepare a topology with the peptide bond "
                "and supply it to the compute subcommands via --parm."
            )
    _validate_ligand_multiplicities(ligand_mult, unknown_names)

    # ``total_charge_shares`` holds the charge per residue name behind a
    # --ligand-charge given as one number (None: the number does not fix it).
    # Only the residues tleap does not know need it; build again as if the
    # charges had been given by name.
    shares = {
        rn.upper(): total_charge_shares[rn.upper()]
        for rn in need_params
        if rn.upper() in (total_charge_shares or {})
    }
    if shares:
        if None in shares.values():
            names = sorted(total_charge_shares)
            raise RuntimeError(
                "--ligand-charge as one number does not give the charge of each "
                f"residue ({', '.join(names)}). Give it by residue name, e.g. "
                f"-l '{','.join(f'{name}:<charge>' for name in names)}'."
            )
        _invalidate_tleap_complex_outputs(tmpdir)
        return ambertools_route(
            pdb, out_prefix, {**ligand_charge, **shares}, ligand_mult, keep_temp,
            tmpdir, ff_set, add_ter, auto_disulfide,
            pdb_output=pdb_output, charge_method=charge_method, original_pdb=original_pdb,
        )

    # Parameterize unknown residues
    lig_defs: List[Tuple[str, Path, Path]] = []
    for rn in sorted(need_params):
        # `rn` stays raw for the PDB text (extraction, file names); every mapping lookup and
        # membership test goes through the normalized form, so a lowercase residue name in the
        # PDB still matches a `--ligand-charge` entry (and vice versa).
        rn_key = rn.upper()
        charge = ligand_charge.get(rn_key, AMINO_ACIDS.get(rn_key, ION.get(rn_key, 0)))
        mult = ligand_mult.get(rn_key, 1)
        lig_pdb = tmpdir / f"{rn}.pdb"
        ok = extract_first_residue_pdb(fixed_pdb, rn, lig_pdb)
        if not ok:
            raise RuntimeError(f"Failed to extract PDB for unknown residue {rn}")

        # Explicit ligand-charge mappings take highest priority and force GAFF2 parameterization.
        if rn_key in ligand_charge:
            mol2, frcmod = antechamber_parametrize(rn, charge, mult, tmpdir, charge_method)
            lig_defs.append((rn, mol2, frcmod))
            continue

        # Amino-acid residues must be handled by the selected Amber protein force field.
        if rn_key in AMINO_ACIDS:
            raise RuntimeError(
                f"Nonstandard amino acid residue '{rn}' is not supported by mm_parm. "
                "Use a residue supported by the selected force field or prepare a topology "
                "with the required residue parameters and bonds, then supply it to the "
                "compute subcommands via --parm. "
                "For 4-point water (OPC/TIP4P), use --mm-backend openmm without --embedcharge. "
                "For electrostatic embedding or the default MM backend, use 3-point water such as OPC3."
            )

        mol2, frcmod = antechamber_parametrize(rn, charge, mult, tmpdir, charge_method)
        lig_defs.append((rn, mol2, frcmod))

    # A --ligand-charge/--ligand-mult entry for a residue tleap already knows is
    # simply never read. Silence there reads as "applied", and a mistyped residue
    # name is exactly how a user ends up parameterizing the wrong net charge.
    _unused_lig = sorted((set(ligand_charge) | set(ligand_mult)) - unknown_names)
    if _unused_lig:
        click.echo(
            "[mm-parm] WARNING: --ligand-charge/--ligand-mult "
            f"entr{'y' if len(_unused_lig) == 1 else 'ies'} "
            f"{', '.join(_unused_lig)} matched no residue needing parameters; "
            "tleap already has parameters for them, so the value was not used.",
            err=True,
        )

    # Pass 2 (with generated parameters) -> will (re)write complex.* including PDB
    if need_params:
        if add_ter and unknown_names - special_resnames:
            prepared_pdb = tmpdir / "fixed_ligandTER.pdb"
            insert_ter_around_special_residues(
                fixed_pdb, prepared_pdb, special_resnames | unknown_names,
                peptide_ligands=peptide_ligands,
            )
            fixed_pdb = prepared_pdb
        # Pass 2 is a distinct output generation.  Remove every pass-1
        # candidate before dispatch so a failed LEaP process cannot satisfy
        # the final existence checks with the preceding generation.
        _invalidate_tleap_complex_outputs(tmpdir)
        leap_in2 = tmpdir / "tleap_2.in"
        write_tleap_input(
            fixed_pdb,
            lig_defs=lig_defs,
            ss_pairs=ss_pairs,
            out_prefix="complex",
            tleap_in=leap_in2,
            leaprc_lines=leaprc_lines,
        )
        log2 = tmpdir / "tleap_2.log"
        rc2 = run(["tleap", "-f", leap_in2.name], cwd=tmpdir, logfile=log2)
        if rc2 != 0:
            raise RuntimeError(f"tleap pass 2 exited with code {rc2}.\n{_tleap_log_details(log2, keep_temp)}")
        if not all((tmpdir / name).exists() for name in _TLEAP_REQUIRED_OUTPUTS):
            raise RuntimeError(
                "tleap pass 2 did not produce a complete complex generation.\n"
                f"{_tleap_log_details(log2, keep_temp)}"
            )

    # Copy outputs (parm7, inpcrd) to final names
    src_parm = tmpdir / "complex.parm7"
    src_inp = tmpdir / "complex.inpcrd"
    if not (src_parm.exists() and src_inp.exists()):
        raise FileNotFoundError(f"LEaP output files were not created.\n{_tleap_log_details(log1, keep_temp)}")

    parm7 = Path(f"{out_prefix}.parm7").resolve()
    rst7 = Path(f"{out_prefix}.rst7").resolve()
    src_pdb = tmpdir / "complex.pdb"
    if pdb_output is not None and not src_pdb.exists():
        click.echo(
            "[mm-parm] WARNING: LEaP PDB (complex.pdb) was not found; skipping PDB export copy.",
            err=True,
        )
        pdb_output = None
    destinations = [parm7, rst7]
    if pdb_output is not None:
        pdb_output = pdb_output.resolve()
        destinations.append(pdb_output)
    if len(set(destinations)) != len(destinations):
        raise ResultCommitError(
            "prepare Amber outputs", parm7, ValueError("Amber output paths must be distinct.")
        )
    payloads = {parm7: src_parm.read_bytes(), rst7: src_inp.read_bytes()}
    assigned = unresolved = 0
    if pdb_output is not None:
        prepared_pdb = tmpdir / "complex_with_elements.pdb"
        try:
            assigned, unresolved = copy_pdb_with_element_fields(
                src_pdb, prepared_pdb, topology=src_parm
            )
            payloads[pdb_output] = prepared_pdb.read_bytes()
        except (OSError, ValueError) as exc:
            raise ResultCommitError("prepare PDB", pdb_output, exc) from exc

    commit_payloads(parm7, payloads)
    if pdb_output is not None:
        click.echo(f"[mm-parm] Wrote: {pdb_output}")
        if assigned:
            click.echo(f"[mm-parm] Populated element columns for {assigned} atoms.")
        if unresolved:
            click.echo(
                f"[mm-parm] WARNING: Could not infer element columns for {unresolved} atoms.",
                err=True,
            )
    return parm7, rst7


# ===================== Main pipeline (library/CLI entry) =====================


@dataclass
class Args:
    pdb: Path
    out_prefix: str
    ligand_charge: Dict[str, int]
    ligand_mult: Dict[str, int]
    keep_temp: bool
    add_ter: bool
    auto_disulfide: bool
    add_h: bool
    ph: float
    ff_set: str  # "ff19SB" or "ff14SB"
    out_prefix_given: bool  # whether user explicitly provided --out-prefix
    charge_method: str = DEFAULT_CHARGE_METHOD  # "abcg2" or "bcc" (antechamber -c)
    total_charge_shares: Optional[Dict[str, Optional[int]]] = None  # see ambertools_route


def run_pipeline(args: Args) -> None:
    if not args.pdb.exists():
        sys.exit(f"PDB not found: {args.pdb}")

    amber_paths = ambertools_command_paths()
    missing_cmds = missing_ambertools_commands(amber_paths)
    if missing_cmds:
        found_lines = [
            f"  {name}: {amber_paths[name]}"
            for name in _AMBERTOOLS_REQUIRED_COMMANDS
            if amber_paths.get(name)
        ]
        missing_text = ", ".join(missing_cmds)
        details = "\n".join(found_lines) if found_lines else "  (none found)"
        sys.exit(
            "AmberTools preflight failed.\n"
            f"Missing required command(s): {missing_text}\n"
            "Required: tleap, antechamber, parmchk2\n"
            "Detected command paths:\n"
            f"{details}"
        )

    # Decide PDB filename to export/copy (used both on success and as H-added fallback)
    # Without --out-prefix or --add-h, do not write <input_stem>_parm.pdb.
    final_pdb_out: Optional[Path]
    if args.out_prefix_given:
        final_pdb_out = Path(f"{args.out_prefix}.pdb").resolve()
    else:
        if args.add_h:
            final_pdb_out = Path(f"{Path(args.pdb).stem}_parm.pdb").resolve()
        else:
            final_pdb_out = None

    # Prepare temporary working directory
    tmp_mgr: Optional[tempfile.TemporaryDirectory] = None
    if args.keep_temp:
        tmpdir_path = Path(tempfile.mkdtemp(prefix="parm7build_", dir=os.getcwd()))
    else:
        tmp_mgr = tempfile.TemporaryDirectory(prefix="parm7build_")
        tmpdir_path = Path(tmp_mgr.name)

    fixed_pdb_with_H: Optional[Path] = None  # for fallback export

    try:
        # Copy input PDB locally (avoid path/lock issues)
        local_pdb = tmpdir_path / "input.pdb"
        shutil.copy2(args.pdb, local_pdb)

        # Optional: add hydrogens via PDBFixer at specified pH
        prepared_pdb = local_pdb
        if args.add_h:
            fixed_pdb = tmpdir_path / "input_withH.pdb"
            click.echo(f"[mm-parm] Adding hydrogens with PDBFixer at pH={args.ph:.2f} ...")
            try:
                add_hydrogens_with_pdbfixer(local_pdb, fixed_pdb, args.ph)
            except Exception as e:
                if args.keep_temp:
                    click.echo(
                        f"[mm-parm] ERROR: PDBFixer hydrogen addition failed: {e}\n"
                        f"Temporary working directory kept at: {tmpdir_path}",
                        err=True,
                    )
                raise
            prepared_pdb = fixed_pdb
            fixed_pdb_with_H = fixed_pdb
            click.echo("[mm-parm] Hydrogens added (PDBFixer).")

        try:
            click.echo(
                "[mm-parm] AmberTools detected. Using tleap + GAFF2 "
                f"({CHARGE_METHOD_LABELS[_antechamber_charge_flag(args.charge_method)]})."
            )
            click.echo(
                f"[mm-parm] FF set: {args.ff_set} | add_ter: {args.add_ter} | "
                f"add_h: {args.add_h} (pH={args.ph:.2f})"
            )
            parm7, rst7 = ambertools_route(
                prepared_pdb,
                args.out_prefix,
                args.ligand_charge,
                args.ligand_mult,
                args.keep_temp,
                tmpdir_path,
                ff_set=args.ff_set,
                add_ter=args.add_ter,
                auto_disulfide=args.auto_disulfide,
                pdb_output=final_pdb_out,
                charge_method=args.charge_method,
                total_charge_shares=args.total_charge_shares,
                original_pdb=local_pdb if args.add_h else None,
            )
        except Exception as e:
            # Fallback export of H-added PDB on failure
            if (
                not isinstance(e, ResultCommitError)
                and fixed_pdb_with_H is not None
                and fixed_pdb_with_H.exists()
                and final_pdb_out is not None
            ):
                if final_pdb_out.exists():
                    click.echo(
                        "[mm-parm] Build failed; preserved the existing canonical "
                        f"PDB instead of replacing it with a partial fallback: "
                        f"{final_pdb_out}",
                        err=True,
                    )
                else:
                    try:
                        shutil.copy2(fixed_pdb_with_H, final_pdb_out)
                        click.echo(f"[mm-parm] Build failed, but wrote hydrogen-added PDB fallback: {final_pdb_out}")
                    except Exception as copy_e:
                        click.echo(f"[mm-parm] WARNING: Failed to write fallback hydrogen-added PDB: {copy_e}", err=True)
            if args.keep_temp:
                click.echo(f"[mm-parm] ERROR: Failed: {e}\nTemporary working directory kept at: {tmpdir_path}", err=True)
            # Re-raise to preserve error behavior
            raise

        click.echo(f"[mm-parm] Wrote: {parm7}")
        click.echo(f"[mm-parm] Wrote: {rst7}")

        if args.keep_temp:
            click.echo(f"[mm-parm] Temporary directory kept: {tmpdir_path}")
            info = f"[mm-parm] LEaP logs: {tmpdir_path / 'tleap_1.log'}"
            if (tmpdir_path / "tleap_2.log").exists():
                info += f", {tmpdir_path / 'tleap_2.log'}"
            click.echo(info)
    except Exception:
        # Print a generic hint message on failure, then re-raise
        click.echo(HINT_MESSAGE, err=True)
        raise
    finally:
        if tmp_mgr is not None:
            try:
                tmp_mgr.cleanup()
            except Exception:
                logger.debug("Failed to clean up temporary directory", exc_info=True)


# ===================== Click CLI entry point =====================


@click.command(
    context_settings={"help_option_names": ["-h", "--help"]},
    help="Generate Amber parm7/rst7 (and a LEaP-exported PDB) from a PDB using AmberTools; --add-h also requires PDBFixer.",
)
@click.option(
    "-i",
    "--input",
    "pdb",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="Input PDB file.",
)
@click.option(
    "-o",
    "--out-prefix",
    "out_prefix",
    default=None,
    help=(
        "Output prefix (default: input PDB stem). For LEaP PDB: "
        "if omitted with --add-h, <input_stem>_parm.pdb is used."
    ),
)
@click.option(
    "-l",
    "--ligand-charge",
    default=None,
    help=(
        'Comma-separated mapping of residue=charge or residue:charge '
        '(e.g., "GPP=-3,MMT=-1" or "GPP:-3,MMT:-1")'
    ),
)
@click.option(
    "--ligand-mult",
    default=None,
    show_default="1",
    help=(
        'Comma-separated mapping of residue=multiplicity or residue:multiplicity '
        '(e.g., "GPP:1,MMT:1"). Automatic ligand charges require multiplicity 1.'
    ),
)
@click.option(
    "--keep-temp/--no-keep-temp",
    "keep_temp",
    default=False,
    show_default=True,
    help="Keep temporary working directory (in current dir) for debugging.",
)
@click.option(
    "--add-ter/--no-add-ter",
    "add_ter",
    default=True,
    show_default=True,
    help=(
        "Insert TER before/after target residues and disconnected peptide blocks. "
        "When target residues are contiguous, TER is not inserted between them."
    ),
)
@click.option(
    "--auto-disulfide/--no-auto-disulfide",
    "auto_disulfide",
    default=True,
    show_default=True,
    help=(
        "Detect disulfides from SG-SG geometry (<= 2.5 A) across CYS/CYX and bond "
        "them, renaming a bonded CYS to CYX so tleap drops its HG. With "
        "--no-auto-disulfide only residues already named CYX are bonded and CYS is "
        "left untouched."
    ),
)
@click.option(
    "--add-h/--no-add-h",
    "add_h",
    default=False,
    show_default=True,
    help="Add hydrogens using PDBFixer at the specified --ph.",
)
@click.option(
    "--ph",
    "ph",
    type=float,
    default=7.0, show_default=True,
    help="pH used by PDBFixer when adding hydrogens (--add-h).",
)
@click.option(
    "--ff-set",
    type=click.Choice(["ff19SB", "ff14SB"]),
    default="ff19SB", show_default=True,
    help="Amber force-field preset for proteins, water, and ions.",
)
@click.option(
    "--charge-method",
    type=click.Choice(list(CHARGE_METHOD_LABELS), case_sensitive=False),
    default=DEFAULT_CHARGE_METHOD, show_default=True,
    help="Partial charges for residues parameterized with antechamber: "
         "abcg2 (ABCG2) or bcc (AM1-BCC).",
)
def cli(
    pdb: Path,
    out_prefix: Optional[str],
    ligand_charge: Optional[str],
    ligand_mult: Optional[str],
    keep_temp: bool,
    add_ter: bool,
    auto_disulfide: bool,
    add_h: bool,
    ph: float,
    ff_set: str,
    charge_method: str,
) -> None:
    """Click entry point that mirrors the documented CLI."""
    time_start = time.perf_counter()
    args = Args(
        pdb=pdb,
        out_prefix=out_prefix if out_prefix is not None else Path(pdb).stem,
        ligand_charge=parse_ligand_charge(ligand_charge),
        ligand_mult=parse_ligand_mult(ligand_mult),
        keep_temp=keep_temp,
        add_ter=bool(add_ter),
        auto_disulfide=bool(auto_disulfide),
        add_h=bool(add_h),
        ph=ph,
        ff_set=ff_set,
        out_prefix_given=(out_prefix is not None),
        charge_method=_antechamber_charge_flag(charge_method),
    )
    run_pipeline(args)
    from mlmm.core.output import emit
    from mlmm.core.utils import format_elapsed

    emit(
        format_elapsed("[time] Elapsed Time for MM Parameters", time_start),
        narrative=True,
    )

cli.callback = completion_guard(cli.callback)
