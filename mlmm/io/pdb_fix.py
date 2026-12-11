#!/usr/bin/env python3
"""
pdb_fix.py - Drop alternate locations from PDB files

What it does
------------
1) Blank the PDB altLoc column (column 17, 1-based) with a single space.
   - This is a 1-character replacement (no shifting / no reformatting).
2) Select one coherent non-blank altLoc label per residue (A/B/... or custom
   labels such as H/L):
      - Highest mean occupancy across that residue's labelled atoms
      - A label with no parsed occupancies ranks below any parsed mean
      - Break equal scores by earliest appearance (including all-missing cases)
   Blank/shared atoms are retained unless replaced by a matching atom in the
   selected conformer. Atoms unique to other conformers are dropped.

Handled records
---------------
- ATOM / HETATM
- ANISOU is also handled: ANISOU lines are kept only if the corresponding
  ATOM/HETATM line (same serial) is kept.

Notes
-----
- Atom serial numbers are NOT renumbered (gaps may remain).
- CONECT and other connectivity/annotation records are NOT updated.

Usage
-----
  mlmm fix-altloc -i input.pdb -o output.pdb
  mlmm fix-altloc -i ./dir -o ./dir_clean --recursive
  mlmm fix-altloc -i ./dir --inplace --recursive
"""

from mlmm.cli.completion import completion_guard

from collections import Counter
import shutil
import time
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

import click

from mlmm.core.residue_data import WATER_RES
from mlmm.io.altloc import choose_altloc_label

COORD_RECORDS = ("ATOM  ", "HETATM")
ANISOU_RECORD = "ANISOU"

# PDB fixed columns (0-based Python indices)
ALTLOC_IDX = 16                 # column 17 (1-based)
SERIAL_SLICE = slice(6, 11)     # columns 7-11 (1-based), width 5
OCC_SLICE = slice(54, 60)       # columns 55-60 (1-based), width 6


def split_newline(line: str) -> Tuple[str, str]:
    """Split a line into (core, newline) while preserving the newline exactly."""
    if line.endswith("\r\n"):
        return line[:-2], "\r\n"
    if line.endswith("\n"):
        return line[:-1], "\n"
    if line.endswith("\r"):
        return line[:-1], "\r"
    return line, ""


def ensure_len(core: str, n: int) -> str:
    """Right-pad with spaces to guarantee at least n characters (no shifting)."""
    return core if len(core) >= n else core.ljust(n)


def blank_altloc(line: str, *, resname_field: Optional[str] = None) -> str:
    """
    Blank the altLoc field and optionally write the chosen residue name.

    IMPORTANT: This does NOT remove characters; it replaces exactly one character,
    so the fixed-width PDB formatting is preserved.
    """
    core, nl = split_newline(line)
    core = ensure_len(core, ALTLOC_IDX + 1)  # make sure core[ALTLOC_IDX] exists
    remainder = core[ALTLOC_IDX + 1:]
    if resname_field is not None:
        remainder = resname_field + core[21:]
    return core[:ALTLOC_IDX] + " " + remainder + nl


def atom_serial_5(line: str) -> str:
    """Return the 5-character atom serial field exactly as it appears (cols 7-11)."""
    core, _ = split_newline(line)
    core = ensure_len(core, SERIAL_SLICE.stop)
    return core[SERIAL_SLICE]


def parse_occupancy(line: str) -> Optional[float]:
    """
    Parse occupancy from columns 55-60 (1-based).
    Returns None if missing/unparseable.
    """
    core, _ = split_newline(line)
    core = ensure_len(core, OCC_SLICE.stop)
    s = core[OCC_SLICE].strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


_ResidueKey = Tuple[str, str, str, str, str]


def residue_identity_key(line: str) -> _ResidueKey:
    """Return the residue identity used for coherent altLoc selection."""
    core, _ = split_newline(line)
    core = ensure_len(core, 76)
    return (
        core[:6] if core.startswith("ATOM  ") else core[:6] + core[17:20],
        core[21:22],
        core[22:26],
        core[26:27],
        core[72:76],
    )


def altloc_label(line: str) -> str:
    """Return the stripped one-character altLoc label (empty for blank)."""
    core, _ = split_newline(line)
    core = ensure_len(core, ALTLOC_IDX + 1)
    return core[ALTLOC_IDX].strip()


def process_block(lines: List[str]) -> List[str]:
    """Select one conformer per residue and retain its matching ANISOU records."""
    atoms_by_position: Dict[Tuple[str, ...], Dict[_ResidueKey, Set[str]]] = {}
    labels_by_residue: Dict[_ResidueKey, Set[str]] = {}
    atoms = {}
    for index, line in enumerate(lines):
        if not line.startswith(COORD_RECORDS):
            continue
        residue = residue_identity_key(line)
        name = line[12:16].strip()
        label = altloc_label(line)
        atoms[index] = (residue, name, label)
        if label:
            labels_by_residue.setdefault(residue, set()).add(label)
        if line[17:20].strip().upper() not in WATER_RES:
            groups = atoms_by_position.setdefault(residue[1:], {})
            groups.setdefault(residue, set()).add(name)

    # A residue variant can change record type or residue name. A shared atom
    # name and distinct labels at the same position identify the variants.
    # Keep waters and other residues with no names in common independent.
    aliases: Dict[_ResidueKey, _ResidueKey] = {}
    for groups in atoms_by_position.values():
        if len(groups) != 2:
            continue
        (left, left_names), (right, right_names) = groups.items()
        left_labels = labels_by_residue.get(left, set())
        right_labels = labels_by_residue.get(right, set())
        if (left_names & right_names and (left_labels or right_labels)
                and left_labels.isdisjoint(right_labels)):
            aliases[right] = left

    observations: Dict[_ResidueKey, List[Tuple[str, Optional[float], int]]] = {}
    for index, (residue, name, label) in atoms.items():
        residue = aliases.get(residue, residue)
        atoms[index] = (residue, name, label)
        if label:
            observations.setdefault(residue, []).append(
                (label, parse_occupancy(lines[index]), index)
            )
    selected_labels = {
        residue: choose_altloc_label(values) for residue, values in observations.items()
    }

    # Pair repeated names by their order within each label. Each selected
    # record can replace one blank record with the same name in the residue.
    replacements: Counter[Tuple[_ResidueKey, str]] = Counter()
    selected_resnames: Dict[_ResidueKey, str] = {}
    kept: Dict[int, Optional[str]] = {}
    for index, (residue, name, label) in atoms.items():
        if label and label == selected_labels[residue]:
            replacements[residue, name] += 1
            kept[index] = None
            selected_resnames.setdefault(residue, lines[index][17:21])

    for index, (residue, name, label) in atoms.items():
        if label:
            continue
        if replacements[residue, name]:
            replacements[residue, name] -= 1
        else:
            resname = selected_resnames.get(residue)
            kept[index] = resname if resname != lines[index][17:21] else None

    chosen_serials = {atom_serial_5(lines[index]): resname for index, resname in kept.items()}
    out: List[str] = []
    for index, line in enumerate(lines):
        if index in atoms:
            if index in kept:
                out.append(blank_altloc(line, resname_field=kept[index]))
        elif line.startswith(ANISOU_RECORD):
            serial = atom_serial_5(line)
            if serial in chosen_serials:
                out.append(blank_altloc(line, resname_field=chosen_serials[serial]))
        else:
            out.append(line)
    return out


def process_stream(lines: Iterable[str]) -> Iterator[str]:
    """
    Handle MODEL/ENDMDL blocks:
      - If MODEL records exist, apply the selection independently within each MODEL block.
      - Text outside MODEL blocks is processed as a single block.
    """
    buffer: List[str] = []
    in_model = False

    for line in lines:
        if line[:6].strip() == "MODEL":
            # Flush anything accumulated before this MODEL
            if buffer:
                for x in process_block(buffer):
                    yield x
                buffer = []
            in_model = True
            yield line
            continue

        if in_model and line.startswith("ENDMDL"):
            # Process the model contents, then emit ENDMDL
            for x in process_block(buffer):
                yield x
            buffer = []
            in_model = False
            yield line
            continue

        buffer.append(line)

    # Flush remaining lines at EOF
    if buffer:
        for x in process_block(buffer):
            yield x


def clean_pdb_file(in_path: Path, out_path: Path) -> None:
    """Process a PDB file and write the cleaned output."""
    if (
        in_path.resolve() == out_path.resolve()
        or (out_path.exists() and in_path.samefile(out_path))
    ):
        raise ValueError("Input and output must be different files; use --inplace.")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with in_path.open("r", encoding="utf-8", errors="surrogateescape", newline="") as fin, out_path.open(
        "w", encoding="utf-8", errors="surrogateescape", newline=""
    ) as fout:
        for out_line in process_stream(fin):
            fout.write(out_line)


def collect_pdb_files(input_path: Path, recursive: bool) -> List[Path]:
    """Collect *.pdb files from a file or directory (optionally recursive)."""
    if input_path.is_file():
        return [input_path]
    pattern = "**/*.pdb" if recursive else "*.pdb"
    return sorted([p for p in input_path.glob(pattern) if p.is_file()])



def has_altloc(pdb_path: Path) -> bool:
    """
    Check if a PDB file contains any non-blank altLoc characters (column 17, 1-based).

    Returns True if at least one ATOM/HETATM record has a non-space character
    in the altLoc column. Returns False if no altLoc is found.
    """
    with open(pdb_path, "r", encoding="utf-8", errors="surrogateescape") as fh:
        for line in fh:
            if line.startswith(COORD_RECORDS):
                # altLoc is at column 17 (1-based), which is index 16 (0-based)
                if len(line) > ALTLOC_IDX:
                    altloc_char = line[ALTLOC_IDX]
                    if altloc_char != " " and altloc_char != "":
                        return True
    return False


def _run_fix_altloc(
    input_path: Path,
    out: Optional[Path],
    recursive: bool,
    inplace: bool,
    overwrite: bool,
    force: bool,
) -> None:
    """Core business logic for fix-altloc (called from Click CLI)."""
    pdb_files = collect_pdb_files(input_path, recursive)
    if not pdb_files:
        raise click.BadParameter(f"No .pdb files found in: {input_path}")

    skip_if_no_altloc = not force
    processed_count = 0
    skipped_count = 0

    # In-place mode
    if inplace:
        for in_path in pdb_files:
            if skip_if_no_altloc and not has_altloc(in_path):
                skipped_count += 1
                continue

            bak_path = in_path.with_suffix(in_path.suffix + ".bak")
            if not bak_path.exists():
                shutil.copy2(in_path, bak_path)

            tmp_path = in_path.with_suffix(in_path.suffix + ".tmp")
            clean_pdb_file(in_path, tmp_path)
            tmp_path.replace(in_path)
            processed_count += 1

        if processed_count > 0:
            click.echo(f"[fix-altloc] Processed {processed_count} file(s) in-place.")
        if skipped_count > 0:
            click.echo(f"[fix-altloc] Skipped {skipped_count} file(s) (no altLoc detected).")
        return

    # File input
    if input_path.is_file():
        in_path = input_path

        if skip_if_no_altloc and not has_altloc(in_path):
            click.echo(f"[fix-altloc] Skipped {in_path} (no altLoc detected).")
            return

        if out is None:
            out_path = in_path.with_name(in_path.stem + "_clean.pdb")
        else:
            if out.suffix.lower() == ".pdb":
                out_path = out
            else:
                out.mkdir(parents=True, exist_ok=True)
                out_path = out / in_path.name

        if out_path.exists() and not overwrite:
            raise click.BadParameter(f"Output exists: {out_path} (use --overwrite to overwrite)")

        clean_pdb_file(in_path, out_path)
        click.echo(f"[fix-altloc] Fixed altLoc → {out_path}")
        return

    # Directory input
    in_dir = input_path
    out_dir = out if out is not None else in_dir.with_name(in_dir.name + "_clean")
    out_dir.mkdir(parents=True, exist_ok=True)

    for in_path in pdb_files:
        if skip_if_no_altloc and not has_altloc(in_path):
            skipped_count += 1
            continue

        rel = in_path.relative_to(in_dir)
        out_path = out_dir / rel

        if out_path.exists() and not overwrite:
            raise click.BadParameter(f"Output exists: {out_path} (use --overwrite to overwrite)")

        clean_pdb_file(in_path, out_path)
        processed_count += 1

    if processed_count > 0:
        click.echo(f"[fix-altloc] Processed {processed_count} file(s) → {out_dir}")
    if skipped_count > 0:
        click.echo(f"[fix-altloc] Skipped {skipped_count} file(s) (no altLoc detected).")


@click.command(
    name="fix-altloc",
    help=(
        "Keep one altLoc per residue (highest mean occupancy, then earliest "
        "appearance) and blank the altLoc column (col 17)."
    ),
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i", "--input", "input_path",
    type=click.Path(exists=True, path_type=Path),
    required=True,
    help="Input PDB file or directory.",
)
@click.option(
    "-o", "--output", "--out", "out",
    type=click.Path(path_type=Path),
    default=None,
    help="Output file (if input is a file) or output directory (if input is a directory).",
)
@click.option(
    "--recursive/--no-recursive",
    default=False, show_default=True,
    help="When input is a directory, process *.pdb recursively.",
)
@click.option(
    "--inplace/--no-inplace",
    default=False, show_default=True,
    help="Overwrite input file(s) in place (creates .bak next to each file).",
)
@click.option(
    "--overwrite/--no-overwrite",
    default=False, show_default=True,
    help="Allow overwriting existing output files.",
)
@click.option(
    "--force/--no-force",
    default=False, show_default=True,
    help="Process files even if no altLoc is detected.",
)
def cli(
    input_path: Path,
    out: Optional[Path],
    recursive: bool,
    inplace: bool,
    overwrite: bool,
    force: bool,
) -> None:
    time_start = time.perf_counter()
    _run_fix_altloc(input_path, out, recursive, inplace, overwrite, force)
    from mlmm.core.output import emit, format_elapsed

    emit(
        format_elapsed("[time] Elapsed Time for Fix AltLoc", time_start),
        narrative=True,
    )





cli.callback = completion_guard(cli.callback)

if __name__ == "__main__":
    cli()
