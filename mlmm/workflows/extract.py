"""
Automated active-site model extraction from protein-substrate complexes.

Example:
    mlmm extract -i complex.pdb -c '123' -o pocket.pdb -l=-3

For detailed documentation, see: docs/extract.md
"""

from __future__ import annotations

from mlmm.cli.completion import completion_guard

import argparse
import io as _io
import math
import os
import time
from collections import Counter
from pathlib import Path
import re
from typing import Dict, List, Set, Tuple, Iterable, Any, Optional, Sequence, Mapping

import click
from click.core import ParameterSource
from mlmm.core.output import emit
import numpy as np
from Bio import PDB
from Bio.PDB import NeighborSearch
from pysisyphus.constants import BOHR2ANG
from pysisyphus.elem_data import COVALENT_RADII

from mlmm.io.pdb_indexing import INTERNAL_MODEL_IDS
from mlmm.io.bio_pdb import ResumedResidueBuilder
from mlmm.io.structure_formats import (
    CIF_SUFFIXES,
    CoordinateTemplate,
    attach_template_metadata,
    atom_site_from_biopython_atom,
    companion_cif_path,
    coordinate_template_for,
    register_output_template_and_write_cif,
    residue_auth_identity,
    residue_auth_number,
    restore_pdb_terminal_resnames,
    standard_resname,
    template_from_selected_structure,
)
from mlmm.workflows.selection import (
    PEPTIDE_BOND_MAX,
    TIER_NAMES,
    PeptideUnit,
    Unit,
    classify_residues,
    fit_atom_range,
    unit_sort_key,
)

# Public API
__all__ = ["extract", "extract_api"]

def _format_echo_message(msg: str, *args: Any) -> str:
    if not args:
        return str(msg)
    try:
        return str(msg) % args
    except Exception:
        tail = " ".join(str(x) for x in args)
        return f"{msg} {tail}".strip()


def _echo_info(msg: str, *args: Any, level: int = 2) -> None:
    # Extract output mapped to the unified `-v` console gate by tier:
    #   level 1 = milestone (atom counts, net/total charge, output path)
    #   level 2 = detail [default] (options, per-residue/per-resname, context)
    #   level 3 = debug (terminal-cap charge corrections, etc.)
    # The click.echo gate only fires inside the `all` pipeline (a standalone
    # leaf keeps full stdout). extract is the exception: its deliverable is the
    # pocket PDB, not stdout, so it should still tier by -v standalone. Apply
    # the same per-record gate here for the standalone case (silent at -v 0).
    from mlmm.core.utils import (
        is_console_gating,
        is_pipeline_mode,
        verbose_level,
    )

    if is_console_gating() and not is_pipeline_mode():
        _lvl = verbose_level()
        if _lvl <= 0:
            return
        required = 1 if level <= 1 else (2 if level == 2 else 3)
        if _lvl < required:
            return
    rendered = _format_echo_message(msg, *args)
    if is_console_gating():
        emit(rendered, narrative=(level <= 1), detail=(level == 2))
    else:
        # Programmatic extract_api callers do not install the CLI echo shim,
        # so passing private verbosity tags to vanilla Click would raise.
        click.echo(rendered)


def _echo_warning(msg: str, *args: Any) -> None:
    click.echo(f"WARNING: {_format_echo_message(msg, *args)}", err=True)


N_TERMINAL_H = {"H1", "H2", "H3", "HT1", "HT2", "HT3", "HN1", "HN2"}
C_TERMINAL_CARBOXYLATE_O = {"OXT", "OT2"}
C_TERMINAL_PROTON_H = {"HXT", "HOXT"}
C_TERMINAL_O = C_TERMINAL_CARBOXYLATE_O | {"OT1"}

BACKBONE_ATOMS: Set[str] = {
    "N", "C", "O", "CA", "H", "HN", "HA", "HA2", "HA3",
} | N_TERMINAL_H | C_TERMINAL_O | C_TERMINAL_PROTON_H
# When --exclude-backbone true, remove the full main-chain set:
BACKBONE_ALL: Set[str] = BACKBONE_ATOMS
PROLINE_RESNAMES = frozenset({"PRO", "HYP", "DPR"})
PROLINE_RING_MAIN_CHAIN = {"N", "CA", "HA", "H", "H1", "H2", "H3"}

# --- Residue / ion / water catalog (single source of truth) ---------------
# The canonical tables live in mlmm.core.residue_data (foundation-tier,
# read-only). Charge inference here and element inference in
# mlmm.domain.add_elem_info now read the SAME tables, so editing one can no
# longer change one kind of inference without the other.
from mlmm.core.residue_data import (
    AMINO_ACID_COMPOSITIONS,
    AMINO_ACIDS as _CANONICAL_AMINO_ACIDS,
    CAP_RESNAMES,
    ION,
    WATER_RES,
    C_TERMINAL_RESNAMES,
    N_TERMINAL_RESNAMES,
    DISULFIDE_CUTOFF,
    EXACT_EPS,
    ResidueKey,
    expected_residue_composition,
    format_composition,
    observed_residue_composition,
)

# Mutable working copy — the SINGLE mutation boundary. `--modified-residue`
# augments this dict and restores it via try/finally; the canonical table in
# residue_data stays immutable across requests.
AMINO_ACIDS: Dict[str, int] = dict(_CANONICAL_AMINO_ACIDS)

_COVALENT_NONMETALS = frozenset(
    {"H", "B", "C", "N", "O", "F", "SI", "P", "S", "CL", "AS", "SE", "BR", "I"}
)
_COVALENT_RADII_ANG = {
    element.upper(): float(radius) * BOHR2ANG
    for element, radius in COVALENT_RADII.items()
    if float(radius) > 0.0
}
_BOUNDARY_BOND_SCALE = 1.20 * (1.0 - 0.05)
_MAX_BOUNDARY_BOND_DISTANCE = _BOUNDARY_BOND_SCALE * 2.0 * max(
    _COVALENT_RADII_ANG[element]
    for element in _COVALENT_NONMETALS
    if element in _COVALENT_RADII_ANG
)





class AtomLimitError(ValueError):
    """The centers and --selected-resn alone exceed --max-atoms."""


def add_selection_options(command):
    """Options of --selection rule, shared by ``extract`` and ``all``."""
    for option in reversed((
        click.option(
            "--selection",
            type=click.Choice(["rule", "radius"]), default=None,
            show_default="rule; radius when -r, --radius-het2het or --exclude-backbone is given",
            help=(
                "How residues are chosen. 'radius': residues with an atom within -r/--radius of a center atom. "
                "'rule': residues with a heavy atom within 3.5 Å of a center heavy atom and waters bound "
                "to a center (first sphere), then their salt-bridge, metal-coordination and hydrogen-bond "
                "partners (second sphere). 'rule' keeps the main chain only as peptide units (CA, C and O of one "
                "residue with N, H and CA of the next) on the side in contact, and fits the model to "
                "--min-atoms and --max-atoms."
            ),
        ),
        click.option(
            "--max-atoms", "--max",
            type=click.IntRange(min=1), default=500, show_default=True,
            help=(
                "Largest model for --selection rule (ML atoms and the link H at the cut bonds). Above it, residues, "
                "waters and peptide units are removed in this order: second-sphere nonpolar, second-sphere "
                "polar, first-sphere nonpolar, second-sphere chargeable (Asp, Glu, Lys, Arg, His, other charged "
                "amino acids and ions), first-sphere polar, first-sphere chargeable; within each group the "
                "farthest from the centers goes first."
            ),
        ),
        click.option(
            "--min-atoms", "--min",
            type=click.IntRange(min=0), default=0, show_default=True,
            help=(
                "Smallest model for --selection rule. Below it, hydrogen-bond partners of the model and then "
                "the residues nearest to the centers are added, up to --max-atoms."
            ),
        ),
    )):
        command = option(command)
    return command


def resolve_selection(ctx: click.Context, selection: Optional[str], max_atoms: int, min_atoms: int) -> str:
    """Return the selection to use; reject explicit options that it does not use.

    Without --selection, the options of the radius selection choose it.
    """
    given = {
        name: [flag for option, flag in options if ctx.get_parameter_source(option) is ParameterSource.COMMANDLINE]
        for name, options in (
            ("radius", (("radius", "-r/--radius"), ("radius_het2het", "--radius-het2het"),
                        ("exclude_backbone", "--exclude-backbone"))),
            ("rule", (("max_atoms", "--max-atoms"), ("min_atoms", "--min-atoms"))),
        )
    }
    if selection is None:
        if given["radius"] and given["rule"]:
            raise click.UsageError(
                f"{', '.join(given['radius'])} (selection by radius) cannot be combined with "
                f"{', '.join(given['rule'])} (selection by rule)."
            )
        selection = "radius" if given["radius"] else "rule"
    other = "radius" if selection == "rule" else "rule"
    if given[other]:
        raise click.UsageError(f"{', '.join(given[other])} can be used only with --selection {other}.")
    if selection == "rule" and min_atoms > max_atoms:
        raise click.UsageError(f"--min-atoms {min_atoms} is larger than --max-atoms {max_atoms}.")
    return selection


@click.command(
    name="extract",
    help=(
        "Extract an active site model around extraction centers (from PDB/mmCIF or "
        "residue IDs/names), with biochemically aware truncation and optional "
        "link-H. For mmCIF input, nonempty models also get mmCIF output."
    ),
    context_settings={
        "help_option_names": ["-h", "--help"],
        "ignore_unknown_options": True,
        "allow_extra_args": True,
    },
)
@click.option(
    "-i", "--input", "complex_pdb",
    type=str, multiple=True, required=True,
    help=(
        "Protein-substrate complex PDB/mmCIF file(s). Multiple files may be given space-separated "
        "after one -i or by repeating -i. PDBs whose residue or atom numbers overflow the "
        "fixed PDB columns are also accepted. "
        "Multiple inputs must have identical atom counts and ordering."
    ),
)
@click.option(
    "-c", "--center", "substrate_pdb",
    type=str, required=True,
    help=(
        "Centers (normally substrate + catalytic residues): a PDB/mmCIF path or a comma/space-separated "
        "list mixing numbers and names, such as 'SAM,A:123'. A number without an insertion code "
        "matches only residues with a blank insertion code. Chain-qualified forms include "
        "'A:SAM' (all matches in chain A) / 'A:SAM:123' (one residue). "
        "The model is built around all matches."
    ),
)
@click.option(
    "-o", "--output", "output_pdb",
    type=str, multiple=True, default=(),
    help=(
        "Output path(s). Use .cif or .mmcif for mmCIF output. Nonempty PDB outputs get a .cif "
        "companion with original IDs for mmCIF input or PDB input that reaches PDB size "
        "limits, overflows its fields, has repeated atom names within a residue, or has residue "
        "IDs that differ only by segment ID (segID). These rules "
        "apply after choosing alternate locations and the first MODEL of a PDB. For several "
        "inputs, one path writes a multi-model file, and one path per input writes separate files."
    ),
)
@add_selection_options
@click.option(
    "-r", "--radius",
    type=click.FloatRange(min=0.0), default=2.6, show_default=True,
    help=(
        "Cutoff (Å) around center atoms for active-site inclusion. "
        "0 disables radius-based expansion."
    ),
)
@click.option(
    "--radius-het2het",
    type=click.FloatRange(min=0.0), default=0, show_default=True,
    help="Cutoff (Å) for center heteroatom (excluding C, H, and D) to neighbor heteroatom proximity. 0 is treated as 0.001 Å (effectively off).",
)
@click.option(
    "--include-h2o/--no-include-h2o",
    "include_h2o",
    default=True, show_default=True,
    help="Include waters (HOH/WAT/H2O/DOD/TIP/TIP3/SOL).",
)
@click.option(
    "--exclude-backbone/--no-exclude-backbone",
    default=False, show_default=True,
    help=(
        "Delete main-chain atoms from amino acids. Retain proline rings, ACE caps, and the main chain "
        "between peptide-bonded extraction centers."
    ),
)
@click.option(
    "--add-linkh/--no-add-linkh",
    "add_linkh",
    default=False, show_default=True,
    help="Add link hydrogens (carbon boundaries only) at 1.09 Å along cut-bond directions.",
)
@click.option(
    "--selected-resn",
    type=str, default="", show_default=True,
    help=(
        "Force-include residues without radius expansion using IDs ('123', 'A:123A'), names ('SAM'), "
        "or chain-qualified names ('A:SAM', 'A:SAM:123'); comma/space separated."
    ),
)
@click.option(
    "--modified-residue",
    type=str, default="",
    help=(
        "Comma-separated residue names with charges to treat as amino acids "
        "for backbone truncation and charge assignment. "
        "A recognized residue may omit its charge. "
        "Example: 'HD1:0,SEP'."
    ),
)
@click.option(
    "-l",
    "--ligand-charge",
    type=str, default=None,
    help="Total ligand charge (number) or per-resname mapping like 'GPP:-3,SAM:1'.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json next to the first output file.",
)
@click.pass_context
def cli(
    ctx: click.Context,
    complex_pdb: Sequence[str],
    substrate_pdb: str,
    output_pdb: Sequence[str],
    selection: Optional[str],
    max_atoms: int,
    min_atoms: int,
    radius: float,
    radius_het2het: float,
    include_h2o: bool,
    exclude_backbone: bool,
    add_linkh: bool,
    selected_resn: str,
    modified_residue: str,
    ligand_charge: Optional[str],
    out_json: bool,
) -> None:
    time_start = time.perf_counter()
    from mlmm.core.utils import (
        collect_option_values,
        current_cli_args,
        format_elapsed,
        reject_option_like_extra_args,
    )

    _argv = current_cli_args(ctx)
    reject_option_like_extra_args(
        ctx.args,
        allowed_values=collect_option_values(_argv, ("-i", "--input", "-o", "--output")),
        consumed_values=[*complex_pdb, *output_pdb],
    )
    selection = resolve_selection(ctx, selection, max_atoms, min_atoms)
    # Accept space-separated multi-input / -output (``-i a.pdb b.pdb``), consistent with
    # `all` / `path-opt` / `path-search`: collect every value following each -i / -o from the
    # raw argv (a single -i may be followed by several paths; repeated -i / -o also works).
    input_list = collect_option_values(_argv, ("-i", "--input")) or list(complex_pdb)
    _outs = collect_option_values(_argv, ("-o", "--output"))
    output_list: Optional[List[str]] = _outs if _outs else (list(output_pdb) if output_pdb else None)
    if len(input_list) == 1 and output_list is not None and len(output_list) != 1:
        raise click.UsageError("A single input requires exactly one output path.")

    ns = argparse.Namespace(
        complex_pdb=input_list,
        substrate_pdb=substrate_pdb,
        output_pdb=output_list,
        selection=selection,
        max_atoms=max_atoms,
        min_atoms=min_atoms,
        radius=radius,
        radius_het2het=radius_het2het,
        include_h2o=include_h2o,
        exclude_backbone=exclude_backbone,
        add_linkh=add_linkh,
        selected_resn=selected_resn,
        modified_residue=modified_residue,
        ligand_charge=ligand_charge,
        verbose=True,  # INFO lines now gated by the unified global -v level
    )
    try:
        result = extract(ns, api=out_json)
    except AtomLimitError as exc:
        raise click.UsageError(str(exc)) from exc

    if out_json and result is not None:
        from pathlib import Path as _Path
        from mlmm.core.utils import write_result_json

        out_dir = _Path(ns.output_pdb[0]).resolve().parent
        output_paths = [_Path(path) for path in result["outputs"]]
        basename_counts = Counter(path.name for path in output_paths)

        counts = result.get("counts", [{}])
        first_counts = counts[0] if counts else {}
        charge_summary = result.get("charge_summary", {})

        result_data = {
            "status": "ok",
            "n_atoms_raw": first_counts.get("raw_atoms"),
            "n_atoms_extracted": first_counts.get("kept_atoms"),
            "total_charge": charge_summary.get("total_charge"),
            "protein_charge": charge_summary.get("protein_charge"),
            "ligand_total_charge": charge_summary.get("ligand_total_charge"),
            "ion_total_charge": charge_summary.get("ion_total_charge"),
            "ion_charges": charge_summary.get("ion_charges"),
            "unknown_residue_charges": charge_summary.get("unknown_residue_charges"),
            "n_link_hydrogens": result.get("n_link_hydrogens", 0),
            "files": {
                (path.name if basename_counts[path.name] == 1
                 else os.path.relpath(path.absolute(), out_dir)): original
                for path, original in zip(output_paths, result["outputs"])
            },
            "center": substrate_pdb,
            **({"selection": selection, "max_atoms": max_atoms, "min_atoms": min_atoms}
               if selection == "rule"
               else {"radius": radius, "exclude_backbone": exclude_backbone}),
            "include_h2o": include_h2o,
            "ligand_charge_input": ligand_charge,
            "input_files": [str(p) for p in input_list],
        }
        write_result_json(out_dir, result_data, command="extract")
    emit(
        format_elapsed("[time] Elapsed Time for Extract", time_start),
        narrative=True,
    )


class _ExtractStructureBuilder(ResumedResidueBuilder):
    """Use the PDB reader's element rules for blank element columns."""

    def init_atom(self, name, coord, b_factor, occupancy, altloc, fullname,
                  serial_number=None, element=None):
        if not element and self.residue is not None:
            from mlmm.domain.add_elem_info import guess_element

            residue = self.residue
            guessed = guess_element(fullname, residue.get_resname(), residue.id[0] != " ")
            if guessed:
                element = guessed.upper()
        super().init_atom(name, coord, b_factor, occupancy, altloc, fullname, serial_number, element)


def _order_residues_by_sequence(structure: PDB.Structure.Structure) -> None:
    """Put the polymer residues of an mmCIF input in label_seq_id order when the row order
    joins fewer peptide bonds.

    The order of atom_site rows has no meaning in mmCIF, while the peptide neighbor of a
    residue is looked up as the one before or after it.
    """
    for chain in structure.get_chains():
        residues = chain.child_list
        ranks: Dict[int, Tuple[int, int]] = {}
        chains: Dict[Tuple[str, str], int] = {}
        slots: List[int] = []
        for index, residue in enumerate(residues):
            site = atom_site_from_biopython_atom(residue.child_list[0])
            if site is None or not re.fullmatch(r"-?\d+", site.label_seq_id):
                continue
            slots.append(index)
            ranks[id(residue)] = (
                chains.setdefault((site.chain_id, site.label_asym_id), len(chains)), int(site.label_seq_id),
            )
        rows = [residues[index] for index in slots]
        by_sequence = sorted(rows, key=lambda residue: ranks[id(residue)])
        if all(a is b for a, b in zip(rows, by_sequence)):
            continue

        def n_peptide_bonds(order) -> int:
            return sum(1 for a, b in zip(order, order[1:])
                       if "C" in a and "N" in b and a["C"] - b["N"] <= PEPTIDE_BOND_MAX)

        # The count keeps the row order of files that repeat or restart label_seq_id along a chain.
        # Unique numbers win a tie, so that a frame with a broken peptide bond gets the same order.
        gain = n_peptide_bonds(by_sequence) - n_peptide_bonds(rows)
        if gain < 0 or (gain == 0 and len(set(ranks.values())) < len(rows)):
            continue
        for index, residue in zip(slots, by_sequence):
            residues[index] = residue


def load_structure(path: str, name: str) -> PDB.Structure.Structure:
    """
    Load PDB/mmCIF through the common internal-PDB bridge.
    """
    from pathlib import Path
    from mlmm.core.utils import prepare_input_structure

    prepared = prepare_input_structure(Path(path).expanduser(), preserve_duplicate_names=True)
    try:
        parser = PDB.PDBParser(QUIET=True, structure_builder=_ExtractStructureBuilder())
        with prepared.geom_path.open(encoding="utf-8", errors="surrogateescape") as handle:
            structure = parser.get_structure(name, handle)
        template = prepared.structure_template or coordinate_template_for(prepared.geom_path)
        if template is not None:
            attach_template_metadata(structure, template)
            if template.source_format == "mmcif":
                _order_residues_by_sequence(structure)
        else:
            restore_pdb_terminal_resnames(structure, prepared.geom_path)
    finally:
        prepared.cleanup()
    models = list(structure.get_models())
    if len(models) > 1:
        _echo_warning(
            "Input '%s' contains %d MODELs; extract supports single-model PDBs only. "
            "Using first model (%s) and ignoring the rest.",
            path,
            len(models),
            models[0].id,
        )
        for model in models[1:]:
            structure.detach_child(model.id)
    missing_elem = [a for a in structure.get_atoms() if not (getattr(a, "element", "") or "").strip()]
    if missing_elem:
        raise ValueError(
            f"Element symbols are missing in '{path}'. "
            f"For PDB input, run `mlmm add-elem-info -i {path} --overwrite`, or write "
            "a fixed PDB with `-o` and pass that file to extract; "
            "mmCIF must provide _atom_site.type_symbol."
        )
    return structure


#   Formatting helpers (for logging / API)

def _fmt_res_id(res: PDB.Residue.Residue) -> str:
    """
    Return a compact residue tag like 'A:123A SER' or '123 SER'.
    """
    chain, resseq, icode_txt, resname = residue_auth_identity(res)
    chain_txt = f"{chain}:" if chain.strip() else ""
    return f"{chain_txt}{resseq}{icode_txt} {resname}"


def _fmt_fid(structure, fid: Tuple) -> str:
    """
    Format a full-id into a human-friendly residue tag.
    """
    res: PDB.Residue.Residue = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _fmt_res_id(res)



def is_exact_match(lig_atoms: Dict[str, PDB.Vector.Vector],
                   cand: PDB.Residue.Residue) -> bool:
    """
    Return True if candidate residue matches ligand atom names and positions within EXACT_EPS.
    """
    for name, vec in lig_atoms.items():
        if name not in cand:
            return False
        if (vec - cand[name].get_vector()).norm() > EXACT_EPS:
            return False
    return True


def find_substrate_residues(complex_struct, substrate_struct) -> List[PDB.Residue.Residue]:
    """
    Find substrate residues in the complex by **exact coordinate match** to a substrate PDB.
    """
    substrate_res_list = list(substrate_struct.get_residues())
    matched: List[PDB.Residue.Residue] = []
    for lig in substrate_res_list:
        _, _, _, lig_name = residue_auth_identity(lig)
        lig_atoms = {a.get_name(): a.get_vector() for a in lig}
        candidates = [
            r
            for r in complex_struct.get_residues()
            if residue_auth_identity(r)[3] == lig_name and len(r) == len(lig_atoms)
        ]
        for cand in candidates:
            if is_exact_match(lig_atoms, cand):
                matched.append(cand)
                break
        else:
            chain_id, resseq, icode_str, _ = residue_auth_identity(lig)
            raise ValueError(
                f"Exact match not found for substrate residue {lig_name} chain {chain_id} {resseq}{icode_str}"
            )
    return matched


# ---------- Residue‑ID–based substrate selection ----------

_RES_TOKEN_RE = re.compile(r"""
    ^\s*
    (?:(?P<chain>[^:\s,]+)\s*:\s*)?   # optional chain like A or A_long
    (?P<resseq>[-+]?\d+)              # residue sequence number
    (?P<icode>[A-Za-z]?)              # optional insertion code (single letter)
    \s*$
""", re.VERBOSE)

def _parse_res_tokens(spec: str) -> List[Tuple[str | None, int, str | None]]:
    """
    Parse a residue specification string into (chain, resseq, icode) tuples.
    """
    # NOTE: ValueError here is intentional — callers use it to tell an ID
    # spec from a residue-name list.
    if not spec or not spec.strip():
        raise ValueError("Empty -c/--center specification.")
    tokens = [t.strip() for t in re.split(r"[,\s]+", spec) if t.strip()]
    parsed: List[Tuple[str | None, int, str | None]] = []
    for tok in tokens:
        m = _RES_TOKEN_RE.match(tok)
        if not m:
            raise ValueError(
                f"Invalid residue specifier '{tok}'. Use '123', '123A', 'A:123', or 'A:123A'."
            )
        chain = m.group("chain")
        resseq = int(m.group("resseq"))
        icode = m.group("icode") or None
        parsed.append((chain, resseq, icode))
    return parsed


def _match_residues(complex_struct, chain_req, resseq_req, icode_req, resname_req=None):
    """Return (matches, coded) for a chain (any when None), residue number (any when None)
    and residue name (any when None).

    Without an insertion code only residues without one match; the residues with that
    number and an insertion code are returned as ``coded``.
    """
    matches: List[PDB.Residue.Residue] = []
    coded: List[PDB.Residue.Residue] = []
    for res in complex_struct.get_residues():
        auth_chain, auth_resseq, auth_icode, auth_resname = residue_auth_identity(res)
        if chain_req is not None and auth_chain != chain_req:
            continue
        if resname_req is not None and auth_resname.upper() != resname_req:
            continue
        if resseq_req is None:
            matches.append(res)
            continue
        try:
            numeric_resseq = int(auth_resseq)
        except ValueError:
            continue
        if numeric_resseq != resseq_req:
            continue
        if icode_req is None and auth_icode:
            coded.append(res)
        elif icode_req is None or auth_icode == icode_req:
            matches.append(res)
    return matches, coded


def _require_matches(label: str, matches, coded) -> None:
    if matches:
        return
    if coded:
        chain, resseq, icode, _ = residue_auth_identity(coded[0])
        example = f"{chain}:{resseq}{icode}" if chain.strip() else f"{resseq}{icode}"
        raise ValueError(
            f"Residue '{label}' matches no residue without an insertion code, only "
            f"{', '.join(_fmt_res_id(r) for r in coded[:5])}. Add the insertion code, "
            f"for example '{example}'."
        )
    raise ValueError(f"Residue '{label}' not found in complex.")


def find_substrate_by_idspec(complex_struct, spec: str) -> List[PDB.Residue.Residue]:
    """
    Resolve a comma/space-separated residue list into residues within the complex.

    Matching rules
    --------------
    * Chain may be omitted (matches all chains).
    * Without an insertion code, only the residue without one matches.

    Returns
    -------
    list[Bio.PDB.Residue.Residue]
    """
    targets = _parse_res_tokens(spec)
    found: List[PDB.Residue.Residue] = []
    seen: Set[Tuple] = set()

    for chain_req, resseq_req, icode_req in targets:
        matches, coded = _match_residues(complex_struct, chain_req, resseq_req, icode_req)
        chain_txt = f"{chain_req}:" if chain_req is not None else ""
        _require_matches(f"{chain_txt}{resseq_req}{icode_req or ''}", matches, coded)
        for res in matches:
            fid = res.get_full_id()
            if fid not in seen:
                seen.add(fid)
                found.append(res)

    return found

# ---------- Residue-name-based substrate selection ----------

_CHAIN_RESNAME_TOKEN_RE = re.compile(
    r"^\s*(?P<chain>[^:\s,]+)\s*:\s*(?P<resname>[^:\s,]+)"
    r"(?:\s*:\s*(?P<resseq>[-+]?\d+)(?P<icode>[A-Za-z]?))?\s*$"
)


def _parse_chain_resname_tokens(
    spec: str,
) -> List[Tuple[str, str, int | None, str | None]]:
    """Parse ``CHAIN:RESNAME`` and ``CHAIN:RESNAME:RESSEQ`` selectors."""

    if not spec or not spec.strip():
        raise ValueError("Empty -c/--center specification.")
    parsed: List[Tuple[str, str, int | None, str | None]] = []
    for token in [item.strip() for item in re.split(r"[,\s]+", spec) if item.strip()]:
        match = _CHAIN_RESNAME_TOKEN_RE.match(token)
        if match is None:
            raise ValueError(
                f"Invalid chain/residue-name selector '{token}'. Use 'A:SAM' or 'A:SAM:123'."
            )
        parsed.append(
            (
                match.group("chain"),
                match.group("resname").upper(),
                int(match.group("resseq")) if match.group("resseq") else None,
                match.group("icode") or None,
            )
        )
    return parsed


def find_substrate_by_chain_resname(
    complex_struct,
    spec: str,
) -> List[PDB.Residue.Residue]:
    """Resolve chain-qualified residue names, optionally narrowed by resSeq."""

    selectors = _parse_chain_resname_tokens(spec)
    found: List[PDB.Residue.Residue] = []
    seen: Set[Tuple] = set()
    for chain_req, resname_req, resseq_req, icode_req in selectors:
        matches, coded = _match_residues(complex_struct, chain_req, resseq_req, icode_req, resname_req)
        suffix = f":{resseq_req}{icode_req or ''}" if resseq_req is not None else ""
        if not matches and not coded:
            raise ValueError(
                f"Residue selector '{chain_req}:{resname_req}{suffix}' not found in complex."
            )
        _require_matches(f"{chain_req}:{resname_req}{suffix}", matches, coded)
        if len(matches) > 1:
            sample = ", ".join(_fmt_res_id(residue) for residue in matches[:5])
            _echo_warning(
                "[extract] Selector '%s:%s%s' matched %d residues. Using all: %s",
                chain_req,
                resname_req,
                suffix,
                len(matches),
                sample,
            )
        for residue in matches:
            fid = residue.get_full_id()
            if fid not in seen:
                seen.add(fid)
                found.append(residue)
    return found

def find_substrate_by_resname(complex_struct, spec: str) -> List[PDB.Residue.Residue]:
    """
    Resolve a comma/space-separated residue-name list (e.g., 'GPP,SAM') into residues in the complex.

    Behavior
    --------
    * Case-insensitive match against residue `resname`.
    * If multiple residues share the same name, **all** are included and a **WARNING** is logged.
    """
    if not spec or not spec.strip():
        raise ValueError("Empty -c/--center specification.")
    tokens = [t.strip().upper() for t in re.split(r"[,\s]+", spec) if t.strip()]
    found: List[PDB.Residue.Residue] = []
    seen_fids: Set[Tuple] = set()
    for rn in tokens:
        matches = [
            r
            for r in complex_struct.get_residues()
            if residue_auth_identity(r)[3].upper() == rn
        ]
        if not matches:
            raise ValueError(f"Residue name '{rn}' not found in complex.")
        if len(matches) > 1:
            try:
                sample = ", ".join(_fmt_res_id(r) for r in matches[:5])
            except Exception:
                sample = "(list omitted)"
            _echo_warning("[extract] Multiple residues with resname '%s' found (%d). Using all: %s",
                            rn, len(matches), sample)
        for r in matches:
            fid = r.get_full_id()
            if fid not in seen_fids:
                seen_fids.add(fid)
                found.append(r)
    return found


def resolve_substrate_residues(complex_struct, center_spec: str) -> List[PDB.Residue.Residue]:
    """
    Resolve a PDB/mmCIF path or a list of residue selectors.
    """
    if Path(center_spec).suffix.lower() in ({".pdb"} | set(CIF_SUFFIXES)):
        substrate_struct = load_structure(center_spec, "substrate")
        return find_substrate_residues(complex_struct, substrate_struct)
    tokens = [t.strip() for t in re.split(r"[,\s]+", center_spec or "") if t.strip()]
    if not tokens:
        raise click.BadParameter(
            f"{center_spec!r} names no residue.", param_hint="-c / --center or --selected-resn"
        )
    found: List[PDB.Residue.Residue] = []
    seen: Set[Tuple] = set()
    for token in tokens:
        for residue in _resolve_selector_token(complex_struct, token):
            fid = residue.get_full_id()
            if fid not in seen:
                seen.add(fid)
                found.append(residue)
    return found


def _resolve_selector_token(complex_struct, token: str) -> List[PDB.Residue.Residue]:
    """Resolve one selector: a residue ID, CHAIN:NAME[:NUMBER] or a residue name.

    A token that reads both as a residue number and as a residue name (12A, A:100)
    uses the reading that matches, and stops when both match.
    """
    as_chain_name = _CHAIN_RESNAME_TOKEN_RE.match(token) is not None
    if _RES_TOKEN_RE.match(token) is None:
        if as_chain_name:
            return find_substrate_by_chain_resname(complex_struct, token)
        return find_substrate_by_resname(complex_struct, token)

    chain, resseq, icode = _parse_res_tokens(token)[0]
    id_hits, _ = _match_residues(complex_struct, chain, resseq, icode)
    if as_chain_name:
        chain, resname, resseq, icode = _parse_chain_resname_tokens(token)[0]
        name_hits, _ = _match_residues(complex_struct, chain, resseq, icode, resname)
    else:
        name_hits, _ = _match_residues(complex_struct, None, None, None, token.upper())
    if id_hits and name_hits:
        chain, resseq, icode, resname = residue_auth_identity(name_hits[0])
        # Without a chain ID the chain:name:number form cannot be written; a number can.
        use = (f"the chain:name:number form, for example '{chain}:{resname}:{resseq}{icode}'" if chain.strip()
               else f"the residue number, for example '{resseq}{icode}'")
        raise ValueError(
            f"Selector '{token}' matches residue number {', '.join(_fmt_res_id(r) for r in id_hits[:5])} "
            f"and residue name {', '.join(_fmt_res_id(r) for r in name_hits[:5])}. Use {use}."
        )
    if id_hits or not name_hits:
        return find_substrate_by_idspec(complex_struct, token)
    if as_chain_name:
        return find_substrate_by_chain_resname(complex_struct, token)
    return find_substrate_by_resname(complex_struct, token)


#   Polypeptide adjacency (C–N) helper

def are_peptide_adjacent(prev_res: PDB.Residue.Residue,
                         next_res: PDB.Residue.Residue,
                         max_cn_dist: float = 1.9,
                         *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> bool:
    """
    Return True if prev_res—next_res are peptide-bond adjacent based on C(prev)–N(next) distance.

    Notes
    -----
    Distance‑based criterion; in practice this avoids crossing TER boundaries because missing
    atoms or long inter‑residue distances will fail the check.
    """
    if standard_resname(prev_res) not in amino_acids or standard_resname(next_res) not in amino_acids:
        return False
    if ("C" not in prev_res) or ("N" not in next_res):
        return False
    try:
        d = (prev_res["C"].get_vector() - next_res["N"].get_vector()).norm()
    except Exception:
        return False
    return (d == d) and (d <= max_cn_dist)  # d==d to filter NaN



def _is_amino_backbone_atom(atom: PDB.Atom.Atom, *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> bool:
    res = atom.get_parent()
    if standard_resname(res) in PROLINE_RESNAMES and atom.get_name() in PROLINE_RING_MAIN_CHAIN:
        return False
    return (standard_resname(res) in amino_acids) and (atom.get_name() in BACKBONE_ATOMS)


def _add_residue_if_eligible(
    atom: PDB.Atom.Atom,
    include_h2o: bool,
    selected_ids: Set[Tuple],
    backbone_contact_ids: Set[Tuple],
    via_backbone: bool,
    *,
    amino_acids: Mapping[str, int] = AMINO_ACIDS,
) -> None:
    res = atom.get_parent()
    if not include_h2o and standard_resname(res) in WATER_RES:
        return
    fid = res.get_full_id()
    selected_ids.add(fid)
    if via_backbone and standard_resname(res) in amino_acids:
        backbone_contact_ids.add(fid)


def select_residues(complex_struct,
                    substrate_res_list: List[PDB.Residue.Residue],
                    r_as: float,
                    r_het: float,
                    include_h2o: bool,
                    exclude_backbone: bool,
                    *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Tuple[Set[Tuple], Set[Tuple]]:
    """
    Select model residues around the substrate.

    Selection rule
    --------------
    * Always include the substrate residues themselves.
    * Standard cutoff (`r_as`):
        - If `exclude_backbone` is **False**: include a residue if **any** atom is within `r_as`.
        - If `exclude_backbone` is **True**: for **amino acids**, require a **non‑backbone** atom
          to be within `r_as`; non‑amino‑acid residues are included if **any** atom is within `r_as`.
    * Hetero‑hetero cutoff (`r_het`):
        - Neighbor atom must be hetero (element not in {C,H}).
        - When `exclude_backbone` is **True** and the neighbor is an amino acid, that atom must
          also be **non‑backbone**.

    Returns
    -------
    (selected_ids, backbone_contact_ids)
      selected_ids : set of residue full-ids to output
      backbone_contact_ids : subset with any **backbone atom** within r_as or r_het of a substrate atom.
                             (Waters ignored; only relevant when exclude_backbone == False)
    """
    substrate_atoms = [a for lig in substrate_res_list for a in lig]
    substrate_het = [a for a in substrate_atoms if _normalized_element(a) not in ("C", "H")]
    ns = NeighborSearch(list(complex_struct.get_atoms()))

    selected_ids: Set[Tuple] = {res.get_full_id() for res in substrate_res_list}
    backbone_contact_ids: Set[Tuple] = set()

    # standard radius: any atom within r_as (with backbone filter when exclude_backbone==True)
    for atom in substrate_atoms if r_as != 0.0 else ():
        for neigh in ns.search(atom.get_coord(), r_as):
            if exclude_backbone and _is_amino_backbone_atom(neigh, amino_acids=amino_acids):
                continue  # require non-backbone atom for amino-acid residues
            via_backbone_neigh = (neigh.get_name() in BACKBONE_ATOMS)
            _add_residue_if_eligible(
                neigh,
                include_h2o,
                selected_ids,
                backbone_contact_ids,
                via_backbone_neigh,
                amino_acids=amino_acids,
            )

    # hetero-hetero radius: both sides non-C/H (and non-backbone filter for amino acids when exclude_backbone==True)
    het_cutoff = 0.001 if r_het == 0.0 else r_het
    for atom in substrate_het:
        for neigh in ns.search(atom.get_coord(), het_cutoff):
            if _normalized_element(neigh) in ("C", "H"):
                continue
            if exclude_backbone and _is_amino_backbone_atom(neigh, amino_acids=amino_acids):
                continue
            via_backbone_neigh = (neigh.get_name() in BACKBONE_ATOMS)
            _add_residue_if_eligible(
                neigh,
                include_h2o,
                selected_ids,
                backbone_contact_ids,
                via_backbone_neigh,
                amino_acids=amino_acids,
            )

    return selected_ids, backbone_contact_ids


def _normalized_element(atom: PDB.Atom.Atom) -> str:
    element = str(atom.element or "").strip().upper()
    return "H" if element == "D" else element


def _residue_label(residue: PDB.Residue.Residue) -> str:
    chain, resseq, icode, resname = residue_auth_identity(residue)
    return f"{chain or ' '}:{resname}:{resseq}{icode}"


def _atom_boundary_label(atom: PDB.Atom.Atom) -> str:
    record = atom_site_from_biopython_atom(atom)
    name = record.atom_name if record is not None else atom.get_name()
    return f"{_residue_label(atom.get_parent())}:{name}"


def _boundary_bonds(atoms, selected_ids: Set[Tuple], skip_map: Dict[Tuple, Set[str]]):
    """Yield inferred covalent bonds between a kept and a removed atom."""
    kept = {
        id(atom) for atom in atoms
        if atom.get_parent().get_full_id() in selected_ids
        and atom.get_name() not in skip_map.get(atom.get_parent().get_full_id(), set())
    }
    if not kept or len(kept) == len(atoms):
        return

    search = NeighborSearch(atoms)
    for atom in atoms:
        if id(atom) not in kept:
            continue
        element = _normalized_element(atom)
        radius = _COVALENT_RADII_ANG.get(element)
        if radius is None or element not in _COVALENT_NONMETALS:
            continue
        for other in search.search(atom.get_coord(), _MAX_BOUNDARY_BOND_DISTANCE):
            if id(other) in kept:
                continue
            other_element = _normalized_element(other)
            other_radius = _COVALENT_RADII_ANG.get(other_element)
            if other_radius is None or other_element not in _COVALENT_NONMETALS:
                continue
            distance = float(np.linalg.norm(atom.get_coord() - other.get_coord()))
            if distance <= _BOUNDARY_BOND_SCALE * (radius + other_radius):
                yield atom, other, distance


def _warn_uncapped_boundary_cuts(cuts: Sequence[Tuple[str, str, float]]) -> None:
    if not cuts:
        return
    shown = "; ".join(f"{kept}--{removed} ({distance:.2f} Å)" for kept, removed, distance in cuts[:5])
    remainder = f"; +{len(cuts) - 5} more" if len(cuts) > 5 else ""
    _echo_warning(
        "[extract] %d covalent bond(s) cross the pocket boundary outside the carbon cut "
        "positions used for link hydrogens (kept--removed): %s%s. The pocket is written "
        "as is; check its boundary and charge/multiplicity, or build the pocket by hand.",
        len(cuts),
        shown,
        remainder,
    )


def _detect_missing_loop_termini(
    structure,
    selected_ids: Set[Tuple],
    skip_map: Dict[Tuple, Set[str]],
    *,
    amino_acids: Mapping[str, int] = AMINO_ACIDS,
) -> List[Tuple[str, str, str]]:
    """Detect kept N/C backbone atoms at non-peptide-bonded internal chain breaks without terminal caps."""
    has_any_h = any(_normalized_element(a) == "H" for a in structure.get_atoms())
    breaks: List[Tuple[str, str, str]] = []
    seen: Set[Tuple[Tuple, str]] = set()
    for model in structure:
        for chain in model:
            aa_residues = [r for r in chain.get_residues() if standard_resname(r) in amino_acids]
            for idx, res in enumerate(aa_residues):
                fid = res.get_full_id()
                if fid not in selected_ids:
                    continue
                rn = standard_resname(res)
                if rn in {"ACE", "NME"}:
                    continue
                skip_set = skip_map.get(fid, set())
                kept = {a.get_name() for a in res if a.get_name() not in skip_set}
                if idx > 0:
                    prev_res = aa_residues[idx - 1]
                    if not are_peptide_adjacent(prev_res, res, amino_acids=amino_acids):
                        prev_has_oxt = bool({"OXT", "OT2"} & {a.get_name() for a in prev_res})
                        if (
                            "N" in kept
                            and not _has_n_terminal_hydrogens(rn, kept)
                            and not (prev_has_oxt and not has_any_h)
                            and (fid, "N") not in seen
                        ):
                            seen.add((fid, "N"))
                            breaks.append((_fmt_fid(structure, fid), "N", "N"))
                if idx + 1 < len(aa_residues):
                    next_res = aa_residues[idx + 1]
                    if not are_peptide_adjacent(res, next_res, amino_acids=amino_acids):
                        if (
                            "C" in kept
                            and not ({"OXT", "OT2"} & kept)
                            and (fid, "C") not in seen
                        ):
                            seen.add((fid, "C"))
                            breaks.append((_fmt_fid(structure, fid), "C", "C"))
    return breaks


def _warn_missing_loop_termini(
    structure,
    selected_ids: Set[Tuple],
    skip_map: Dict[Tuple, Set[str]],
    *,
    amino_acids: Mapping[str, int] = AMINO_ACIDS,
    tag: str = "[extract]",
) -> None:
    breaks = _detect_missing_loop_termini(
        structure, selected_ids, skip_map, amino_acids=amino_acids,
    )
    if not breaks:
        return
    shown = "; ".join(f"{res} ({side}-side, uncapped {atom})" for res, side, atom in breaks[:5])
    remainder = f"; +{len(breaks) - 5} more" if len(breaks) > 5 else ""
    _echo_warning(
        "%s Detected %d uncapped chain-break (missing-loop) terminus/termini in the "
        "extracted pocket: %s%s. The pocket is written as is; verify the missing loop "
        "or cap the broken backbone terminus manually before calculation.",
        tag,
        len(breaks),
        shown,
        remainder,
    )


def _uncapped_boundary_records(cuts: Sequence[Tuple[str, str, float]]) -> List[Dict[str, Any]]:
    return [
        {"kept": kept, "removed": removed, "distance": round(distance, 3)}
        for kept, removed, distance in cuts
    ]


def _report_truncated_centers(structure, center_ids: Set[Tuple],
                              skip_map: Dict[Tuple, Set[str]],
                              *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> None:
    """Name amino-acid centers whose main chain was cut, and centers left without atoms."""
    cut: List[str] = []
    emptied: List[str] = []
    for fid in _sorted_fids_by_file_order(structure, center_ids):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if standard_resname(res) not in amino_acids:
            continue
        skip_set = skip_map.get(fid, set())
        if not skip_set & {"N", "CA", "C"}:
            continue
        if {a.get_name() for a in res} <= skip_set:
            emptied.append(_residue_label(res))
        else:
            cut.append(_residue_label(res))
    if cut:
        _echo_info(
            "[extract] Main chain of center residue(s) %s is cut like other residues "
            "because no peptide-bonded neighbor keeps its main chain; add the neighbor "
            "to -c to keep it.",
            ", ".join(cut),
            level=1,
        )
    if emptied:
        _echo_warning(
            "[extract] Center residue(s) %s keep no atoms after main-chain truncation; "
            "add a peptide-bonded neighbor to -c to keep the main chain.",
            ", ".join(emptied),
        )



def _report_emptied_forced(structure, forced_ids: Set[Tuple], center_ids: Set[Tuple],
                           skip_map: Dict[Tuple, Set[str]]) -> None:
    """Name forced residues that lost every atom during truncation."""
    emptied = []
    for fid in _sorted_fids_by_file_order(structure, forced_ids - center_ids):
        residue = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if {atom.get_name() for atom in residue} <= skip_map.get(fid, set()):
            emptied.append(_residue_label(residue))
    if emptied:
        _echo_warning(
            "[extract] --selected-resn residue(s) %s keep no atoms after main-chain truncation; "
            "add a peptide-bonded neighbor to --selected-resn to keep the main chain.",
            ", ".join(emptied),
        )


def _ids_with_kept_atoms(structure, selected_ids: Set[Tuple], skip_map: Dict[Tuple, Set[str]]) -> Set[Tuple]:
    """Selected residues that keep an atom; one without atoms in the model carries no charge."""
    return {
        fid for fid in selected_ids
        if any(a.get_name() not in skip_map.get(fid, set()) for a in structure[fid[1]][fid[2]].child_dict[fid[3]])
    }


def augment_disulfides(structure, selected_ids: Set[Tuple],
                       cutoff: float = DISULFIDE_CUTOFF):
    """
    Include Cys–Cys disulfide partners if either residue is selected (SG–SG ≤ cutoff).
    """
    sg_atoms = [r["SG"] for r in structure.get_residues()
                if standard_resname(r) in {"CYS", "CYX"} and "SG" in r]

    if not sg_atoms:
        return

    ns = NeighborSearch(sg_atoms)
    for at in sg_atoms:
        for other in ns.search(at.get_coord(), cutoff):
            if other is at:
                continue
            f1 = at.get_parent().get_full_id()
            f2 = other.get_parent().get_full_id()
            if f1 in selected_ids or f2 in selected_ids:
                selected_ids.update((f1, f2))


#   Proline augmentation (N-side neighbor inclusion; TER-aware)

def augment_proline_prev_neighbor(structure, selected_ids: Set[Tuple], *, report: bool = True,
                                  amino_acids: Mapping[str, int] = AMINO_ACIDS):
    """
    Ensure that if a selected PRO/HYP is not at the N-terminus, the immediately
    preceding (N-side) amino-acid residue is also selected.

    Notes
    -----
    Uses peptide adjacency (C–N ≤ 1.9 Å) to avoid crossing TER boundaries.
    An added residue that is itself PRO/HYP gets its own preceding residue.
    """
    added = 0
    pending = list(selected_ids)
    while pending:
        pending = _proline_prev_pass(structure, selected_ids, pending, amino_acids)
        added += len(pending)
    if added and report:
        _echo_info("[extract] Added %d N-side neighbor residues for PRO/HYP (TER-aware).", added)


def _proline_prev_pass(structure, selected_ids: Set[Tuple], fids: Iterable[Tuple],
                       amino_acids: Mapping[str, int]) -> List[Tuple]:
    """Add the peptide-bonded N-side neighbor of each PRO/HYP in ``fids``; return the new ids."""
    new_ids: List[Tuple] = []
    for fid in list(fids):
        model_id, chain_id, res_id = fid[1], fid[2], fid[3]
        res: PDB.Residue.Residue = structure[model_id][chain_id].child_dict[res_id]
        if standard_resname(res) not in PROLINE_RESNAMES:
            continue
        chain = structure[model_id][chain_id]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if standard_resname(rj) in amino_acids:
                prev_res = rj
                break
        if prev_res is None:
            continue
        if not are_peptide_adjacent(prev_res, res, amino_acids=amino_acids):
            continue
        prev_fid = prev_res.get_full_id()
        if prev_fid not in selected_ids:
            selected_ids.add(prev_fid)
            new_ids.append(prev_fid)
    return new_ids


def _center_terminal_caps(structure, center_ids: Set[Tuple], *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Tuple[Set[Tuple], Set[Tuple]]:
    """
    Return (keep_ncap_ids, keep_ccap_ids) for amino-acid centers at a true chain
    terminus, so their terminal groups and terminal charges are kept.
    """
    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    for fid in center_ids:
        model_id, chain_id = fid[1], fid[2]
        chain = structure[model_id][chain_id]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, residue in enumerate(residues) if residue.get_full_id() == fid)
        except StopIteration:
            continue
        cur_res = residues[idx]
        if standard_resname(cur_res) not in amino_acids:
            continue
        prev_res = next(
            (
                residues[j]
                for j in range(idx - 1, -1, -1)
                if standard_resname(residues[j]) in amino_acids
            ),
            None,
        )
        next_res = next(
            (
                residues[j]
                for j in range(idx + 1, len(residues))
                if standard_resname(residues[j]) in amino_acids
            ),
            None,
        )
        if prev_res is None or not are_peptide_adjacent(prev_res, cur_res, amino_acids=amino_acids):
            keep_ncap_ids.add(fid)
        if next_res is None or not are_peptide_adjacent(cur_res, next_res, amino_acids=amino_acids):
            keep_ccap_ids.add(fid)
    return keep_ncap_ids, keep_ccap_ids


def _proline_terminal_ncaps(structure, selected_ids: Set[Tuple], *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Set[Tuple]:
    """Selected PRO/HYP at a true N-terminus; they always keep the ring N and its H."""
    pro_ids = {
        fid for fid in selected_ids
        if standard_resname(structure[fid[1]][fid[2]].child_dict[fid[3]]) in PROLINE_RESNAMES
    }
    return _center_terminal_caps(structure, pro_ids, amino_acids=amino_acids)[0]


#   Rule-based selection (--selection rule): keep only the main chain of the chosen peptide units

RULE_NSIDE_KEEP: Set[str] = {"CA", "HA", "HA2", "HA3", "C", "O"}
RULE_CSIDE_KEEP: Set[str] = {"N", "H", "HN", "CA", "HA", "HA2", "HA3"}
RULE_CTERM_KEEP: Set[str] = RULE_NSIDE_KEEP | C_TERMINAL_O | C_TERMINAL_PROTON_H
RULE_NTERM_KEEP: Set[str] = RULE_CSIDE_KEEP | N_TERMINAL_H


def add_rule_peptides(structure, selected_ids: Set[Tuple], peptides: Iterable):
    """
    Keep the main chain of the chosen peptide units. A unit keeps CA, C and O of its
    N-side residue and N, H and CA of its C-side residue; a unit at a chain end or break
    keeps the terminal group of its one residue (CA, C, O, OXT, or N, H1-H3 and CA). A
    residue added only for these keeps no side chain (PRO/HYP keep the ring) and counts
    as neutral. An ACE, NME or NHE end cap is kept whole.

    Returns (keep_ncap_ids, keep_ccap_ids, partial_ids, keep_names).
    """
    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    partial_ids: Set[Tuple] = set()
    keep_names: Dict[Tuple, Set[str]] = {}
    for unit in sorted(peptides, key=unit_sort_key):
        n_keep = RULE_NSIDE_KEEP if unit.c_side is not None else RULE_CTERM_KEEP
        c_keep = RULE_CSIDE_KEEP if unit.n_side is not None else RULE_NTERM_KEEP
        for fid, keep in ((unit.n_side, n_keep), (unit.c_side, c_keep)):
            if fid is None:
                continue
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if res.get_resname().strip() in CAP_RESNAMES:
                keep = {a.get_name() for a in res}
            if fid not in selected_ids:
                selected_ids.add(fid)
                if standard_resname(res) not in PROLINE_RESNAMES:
                    partial_ids.add(fid)
            keep_names.setdefault(fid, set()).update(keep)
        if unit.c_side is None:
            keep_ccap_ids.add(unit.n_side)
        if unit.n_side is None:
            keep_ncap_ids.add(unit.c_side)
    return keep_ncap_ids, keep_ccap_ids, partial_ids, keep_names


def apply_rule_backbone(structure,
                        skip: Dict[Tuple, Set[str]],
                        partial_ids: Set[Tuple],
                        keep_names: Mapping[Tuple, Set[str]]) -> None:
    """Restore the kept main-chain atoms and drop the side chains of partial neighbors."""
    for fid, names in keep_names.items():
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if fid in partial_ids:
            skip[fid] = {a.get_name() for a in res if a.get_name() not in names}
        else:
            skip.setdefault(fid, set()).difference_update(names)
    _sync_hydrogens_with_parents(structure, skip)


def _rule_build(structure,
                unit_ids: Set,
                forced_ids: Set[Tuple],
                center_ids: Set[Tuple],
                *,
                report: bool = False,
                amino_acids: Mapping[str, int] = AMINO_ACIDS,
                nside_ids: Set[Tuple] = frozenset()):
    """Build the truncated model for a rule-based selection.

    ``unit_ids`` holds residue full-ids (an amino acid keeps its side chain) and
    PeptideUnit main-chain pieces. ``nside_ids`` are kept like the N-side neighbor of a
    PRO/HYP (several inputs: a neighbor that another input adds).

    Returns (selected_ids, skip_map, keep_ncap_ids, keep_ccap_ids, partial_ids).
    """
    peptides = [u for u in unit_ids if isinstance(u, PeptideUnit)]
    residue_ids = {u for u in unit_ids if not isinstance(u, PeptideUnit)}
    selected_ids: Set[Tuple] = set(center_ids) | set(forced_ids) | residue_ids
    augment_disulfides(structure, selected_ids)
    keep_ncap_ids, keep_ccap_ids = _center_terminal_caps(structure, center_ids, amino_acids=amino_acids)
    kn, kc, partial_ids, keep_names = add_rule_peptides(structure, selected_ids, peptides)
    keep_ncap_ids |= kn
    keep_ccap_ids |= kc
    before_pro = set(selected_ids)
    augment_proline_prev_neighbor(structure, selected_ids, report=report, amino_acids=amino_acids)
    selected_ids |= nside_ids
    # A residue kept for the peptide bond into a PRO/HYP ring N keeps CA, C and O, like the
    # N-side neighbor of a main-chain contact (no side chain, neutral), also when it is the
    # C-side of a peptide unit; an end cap is kept whole.
    pro_prev = set(_proline_prev_pass(structure, set(), selected_ids, amino_acids)) | set(nside_ids)
    for fid in (selected_ids - before_pro) | (pro_prev & partial_ids):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if standard_resname(res) not in PROLINE_RESNAMES:
            partial_ids.add(fid)
            keep = {a.get_name() for a in res} if res.get_resname().strip() in CAP_RESNAMES else RULE_NSIDE_KEEP
            keep_names.setdefault(fid, set()).update(keep)
    keep_ncap_ids |= _proline_terminal_ncaps(structure, selected_ids, amino_acids=amino_acids)
    skip_map = mark_atoms_to_skip(
        structure, selected_ids, center_ids, True, keep_ncap_ids, keep_ccap_ids,
        amino_acids=amino_acids,
    )
    apply_rule_backbone(structure, skip_map, partial_ids, keep_names)
    return selected_ids, skip_map, keep_ncap_ids, keep_ccap_ids, partial_ids


def _rule_atom_count(structure, unit_ids, forced_ids, center_ids,
                     add_linkh: bool, *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> int:
    """Number of output atoms (cap hydrogens included when add_linkh) of a rule-based model."""
    selected_ids, skip_map, _, _, _ = _rule_build(
        structure, set(unit_ids), forced_ids, center_ids, amino_acids=amino_acids,
    )
    return _rule_model_count(structure, selected_ids, skip_map, add_linkh)


def _rule_kept_atoms(structure, selected_ids, skip_map) -> List[PDB.Atom.Atom]:
    """Input atoms that a built model keeps."""
    return [a for fid in selected_ids for a in structure[fid[1]][fid[2]].child_dict[fid[3]]
            if a.get_name() not in skip_map.get(fid, set())]


def _rule_cap_cuts(structure, selected_ids, skip_map) -> Set[Tuple[int, int]]:
    """Cut bonds of one model that take a link hydrogen in the calculation, as atom indices of
    the kept and the removed atom: those of ``_cap_boundaries(..., rule=True)`` and N-C bonds.

    It looks around the kept C and N only, because the fit to the atom range counts many models.
    """
    lookup = structure.xtra.get("rule_atom_lookup")
    if lookup is None:
        atoms = list(structure.get_atoms())
        lookup = NeighborSearch(atoms), {id(atom): i for i, atom in enumerate(atoms)}
        structure.xtra["rule_atom_lookup"] = lookup
    search, index = lookup
    cuts = {(index[id(parent)], index[id(partner)])
            for parent, partner in _standard_carbon_cuts(structure, selected_ids, skip_map, rule=True)}
    for atom in _rule_kept_atoms(structure, selected_ids, skip_map):
        kept_element = _normalized_element(atom)
        if kept_element not in ("C", "N"):
            continue
        for other in search.search(atom.get_coord(), _MAX_BOUNDARY_BOND_DISTANCE):
            element = _normalized_element(other)
            if element == "H" or element not in _COVALENT_NONMETALS or (kept_element == "N" and element != "C"):
                continue
            fid = other.get_parent().get_full_id()
            if fid in selected_ids and other.get_name() not in skip_map.get(fid, set()):
                continue
            distance = float(np.linalg.norm(atom.get_coord() - other.get_coord()))
            if distance <= _BOUNDARY_BOND_SCALE * (_COVALENT_RADII_ANG[kept_element] + _COVALENT_RADII_ANG[element]):
                cuts.add((index[id(atom)], index[id(other)]))
    return cuts


def _rule_model_count(structure, selected_ids, skip_map, add_linkh: bool) -> int:
    """Number of output atoms of a built model (cap hydrogens included when add_linkh)."""
    kept = len(_rule_kept_atoms(structure, selected_ids, skip_map))
    if add_linkh:
        kept += len(_rule_cap_cuts(structure, selected_ids, skip_map))
    return kept


def _fmt_unit(structure, uid) -> str:
    """Residue tag of a unit id, or the residues of a peptide unit."""
    if not isinstance(uid, PeptideUnit):
        return _fmt_fid(structure, uid)
    if uid.n_side is not None and uid.c_side is not None:
        return f"peptide bond {_fmt_fid(structure, uid.n_side)} - {_fmt_fid(structure, uid.c_side)}"
    if uid.n_side is not None:
        return f"C-terminal group of {_fmt_fid(structure, uid.n_side)}"
    return f"N-terminal group of {_fmt_fid(structure, uid.c_side)}"


def _report_rule_selection(structure, units, unit_ids, removed, added, n_atoms, max_atoms, min_atoms,
                           tag: str = "[extract]") -> None:
    first = sum(1 for u in units.values() if u.sphere == 1)
    _echo_info("%s Rule selection: %d first-sphere and %d second-sphere units "
               "(residues, waters and peptide units).",
               tag, first, len(units) - first)
    for fid, unit in removed:
        _echo_info("%s   removed %s (%s, %.2f angstrom) to stay within --max-atoms %d.",
                   tag, _fmt_unit(structure, fid), TIER_NAMES[unit.tier], unit.distance, max_atoms)
    for fid, unit in added:
        _echo_info("%s   added %s (%s, %.2f angstrom) to reach --min-atoms %d.",
                   tag, _fmt_fid(structure, fid), unit.reason, unit.distance, min_atoms)
    _echo_info("%s Rule selection: %d atoms with link H (range %d-%d).", tag, n_atoms, min_atoms, max_atoms, level=1)
    if n_atoms > max_atoms:
        raise AtomLimitError(
            f"The centers and --selected-resn alone give {n_atoms} atoms, "
            f"more than --max-atoms {max_atoms}."
        )
    if n_atoms < min_atoms:
        _echo_warning("%s The model has %d atoms, fewer than --min-atoms %d: no more residues "
                      "fit within --max-atoms %d.", tag, n_atoms, min_atoms, max_atoms)


def _rule_single(structure, center_residues, forced_ids: Set[Tuple], args, *,
                 amino_acids: Mapping[str, int] = AMINO_ACIDS):
    """Rule-based selection for one structure; returns the model of ``_rule_build``."""
    center_ids = {r.get_full_id() for r in center_residues}
    units, _fill = classify_residues(structure, center_residues, args.include_h2o, amino_acids=amino_acids)

    def fill(ids):
        # --min-atoms candidates bonded to the model left after the removals
        sel, skip, _, _, partial = _rule_build(structure, set(ids), forced_ids, center_ids, amino_acids=amino_acids)
        return classify_residues(
            structure, center_residues, args.include_h2o, amino_acids=amino_acids,
            kept_atoms=_rule_kept_atoms(structure, sel, skip), exclude_ids=sel - partial,
        )[1]

    # The calculator adds the link H whether or not the output holds them.
    def count(ids, add_linkh):
        return _rule_atom_count(structure, ids, forced_ids, center_ids, add_linkh, amino_acids=amino_acids)

    unit_ids, n_atoms, removed, added = fit_atom_range(
        units, fill, lambda ids: count(ids, True), args.max_atoms, args.min_atoms,
        count_kept=lambda ids: count(ids, False),
    )
    _report_rule_selection(structure, units, unit_ids, removed, added, n_atoms, args.max_atoms, args.min_atoms)
    return _rule_build(structure, unit_ids, forced_ids, center_ids, report=True, amino_acids=amino_acids)


#   Backbone-contact neighbor augmentation (exclude_backbone == False; TER-aware)

def augment_backbone_contact_neighbors(structure,
                                       selected_ids: Set[Tuple],
                                       backbone_contact_ids: Set[Tuple],
                                       center_ids: Set[Tuple],
                                       *,
                                       report: bool = True,
                                       amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Tuple[Set[Tuple], Set[Tuple]]:
    """
    If a truncated residue had **any backbone atom** within selection radii,
    include its immediate N- and C-side amino-acid neighbors **only if peptide-bond adjacent**.

    If a side has no peptide-adjacent neighbor (true terminus; e.g., separated by TER),
    mark the residue to **keep** the respective terminal atoms (N/H* for N-terminus; C/O/OXT for C-terminus).

    Returns
    -------
    keep_ncap_ids, keep_ccap_ids : sets of full-ids whose terminal caps must be preserved
    """
    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    added = 0
    termini_kept_n = 0
    termini_kept_c = 0

    for fid in list(backbone_contact_ids):
        if fid in center_ids:
            continue
        model_id, chain_id = fid[1], fid[2]
        chain = structure[model_id][chain_id]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue

        cur_res = residues[idx]

        # previous amino-acid — require peptide adjacency
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if standard_resname(rj) in amino_acids:
                prev_res = rj
                break
        if prev_res is not None and are_peptide_adjacent(prev_res, cur_res, amino_acids=amino_acids):
            prev_fid = prev_res.get_full_id()
            if prev_fid not in selected_ids:
                selected_ids.add(prev_fid)
                added += 1
        else:
            keep_ncap_ids.add(fid)
            termini_kept_n += 1

        # next amino-acid — require peptide adjacency
        next_res = None
        for j in range(idx + 1, len(residues)):
            rj = residues[j]
            if standard_resname(rj) in amino_acids:
                next_res = rj
                break
        if next_res is not None and are_peptide_adjacent(cur_res, next_res, amino_acids=amino_acids):
            next_fid = next_res.get_full_id()
            if next_fid not in selected_ids:
                selected_ids.add(next_fid)
                added += 1
        else:
            keep_ccap_ids.add(fid)
            termini_kept_c += 1

    if report and (added or termini_kept_n or termini_kept_c):
        _echo_info("[extract] Backbone-contact context (TER-aware): added %d neighbors; kept N-cap on %d, C-cap on %d residues.",
                     added, termini_kept_n, termini_kept_c)
    return keep_ncap_ids, keep_ccap_ids



def mark_atoms_to_skip(structure, selected_ids: Set[Tuple], center_ids: Set[Tuple],
                       exclude_backbone: bool,
                       keep_ncap_ids: Set[Tuple] | None = None,
                       keep_ccap_ids: Set[Tuple] | None = None,
                       *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Dict[Tuple, Set[str]]:
    """
    Decide which atoms to delete from selected residues.

    Returns
    -------
    dict[full-id -> set(atom_names_to_delete)]
    """
    keep_ncap_ids = keep_ncap_ids or set()
    keep_ccap_ids = keep_ccap_ids or set()

    # Amino-acid centers are cut like other residues at segment ends. With
    # --exclude-backbone only centers form segments, so the main chain is kept
    # only between peptide-bonded centers.
    segment_ids = (selected_ids & center_ids) if exclude_backbone else selected_ids
    chain_map: Dict[Tuple[str, str], List[Tuple]] = {}
    for fid in _sorted_fids_by_file_order(structure, segment_ids):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if fid in center_ids and standard_resname(res) not in amino_acids:
            continue
        if standard_resname(res) in WATER_RES:
            continue
        chain_map.setdefault((fid[1], fid[2]), []).append(fid)

    skip: Dict[Tuple, Set[str]] = {}

    # --- TER-aware segmentation: split by peptide adjacency in file order ---
    for (model, chain), fids in chain_map.items():
        chain_obj = structure[model][chain]
        residues_all: List[PDB.Residue.Residue] = list(chain_obj.get_residues())
        index_map: Dict[Tuple, int] = {r.get_full_id(): i for i, r in enumerate(residues_all)}

        # sort by file order
        fids.sort(key=lambda x: index_map.get(x, 10**9))

        # build segments by peptide-bond adjacency
        segs: List[List[Tuple]] = []
        cur_seg: List[Tuple] = []
        for _k, fid in enumerate(fids):
            if not cur_seg:
                cur_seg = [fid]
                continue
            prev_fid = cur_seg[-1]
            prev_res = chain_obj.child_dict[prev_fid[3]]
            cur_res = chain_obj.child_dict[fid[3]]
            if are_peptide_adjacent(prev_res, cur_res, amino_acids=amino_acids):
                cur_seg.append(fid)
            else:
                segs.append(cur_seg)
                cur_seg = [fid]
        if cur_seg:
            segs.append(cur_seg)

        # apply cap deletions on these TER-aware segments
        for seg in segs:
            n_id, c_id = seg[0], seg[-1]
            single = len(seg) == 1

            def add(fid_local, names):
                skip.setdefault(fid_local, set()).update(names)

            n_res = chain_obj.child_dict[n_id[3]]
            c_res = chain_obj.child_dict[c_id[3]]

            n_name = standard_resname(n_res)
            c_name = standard_resname(c_res)
            # ACE methyl hydrogens can use the same names as terminal ammonium hydrogens.
            if (n_name in amino_acids and n_name != "ACE" and n_name not in PROLINE_RESNAMES
                    and n_id not in keep_ncap_ids):
                add(n_id, {"N", "H", "HN"} | N_TERMINAL_H)
            # CCD names both the ACE carbonyl carbon and NME methyl carbon C.
            if (c_name in amino_acids and c_name not in {"ACE", "NME"}
                    and c_id not in keep_ccap_ids):
                add(c_id, {"C", "O"} | C_TERMINAL_O)

            # Isolated stretch – remove CA/HA* (only for amino acids; except PRO/HYP
            # and residues that keep a terminal group on CA)
            if single and (standard_resname(n_res) in amino_acids) and (standard_resname(n_res) not in PROLINE_RESNAMES) \
                    and (n_id not in keep_ncap_ids) and (n_id not in keep_ccap_ids):
                add(n_id, {"CA", "HA", "HA2", "HA3"})

    #   Optional: remove all backbone atoms outside the centers (the centers were
    #             cut by the segment rule above). PRO/HYP keep N, CA, and HA* to
    #             preserve the ring.
    if exclude_backbone:
        for fid in _sorted_fids_by_file_order(structure, selected_ids):
            if fid in center_ids:
                continue
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if standard_resname(res) in WATER_RES:
                continue
            if standard_resname(res) in amino_acids and standard_resname(res) != "ACE":
                if standard_resname(res) in PROLINE_RESNAMES:
                    to_remove = BACKBONE_ALL - (PROLINE_RING_MAIN_CHAIN | N_TERMINAL_H)
                else:
                    to_remove = BACKBONE_ALL
                skip.setdefault(fid, set()).update(to_remove)

        # Preserve peptide carbonyl on the N-side neighbor of PRO/HYP
        for fid in _sorted_fids_by_file_order(structure, selected_ids):
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if standard_resname(res) not in PROLINE_RESNAMES:
                continue
            chain = structure[fid[1]][fid[2]]
            residues: List[PDB.Residue.Residue] = list(chain.get_residues())
            try:
                idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
            except StopIteration:
                continue
            prev_res = None
            for j in range(idx - 1, -1, -1):
                rj = residues[j]
                if standard_resname(rj) in amino_acids:
                    prev_res = rj
                    break
            if prev_res is None:
                continue
            if not are_peptide_adjacent(prev_res, res, amino_acids=amino_acids):
                continue
            prev_fid = prev_res.get_full_id()
            if prev_fid in selected_ids:
                sk = skip.setdefault(prev_fid, set())
                for nm in {"C", "O"} | C_TERMINAL_O:
                    if nm in sk:
                        sk.remove(nm)

    # Always keep CA on the N-side neighbor of PRO/HYP (independent of --exclude-backbone)
    for fid in _sorted_fids_by_file_order(structure, selected_ids):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if standard_resname(res) not in PROLINE_RESNAMES:
            continue
        chain = structure[fid[1]][fid[2]]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if standard_resname(rj) in amino_acids:
                prev_res = rj
                break
        if prev_res is None:
            continue
        if not are_peptide_adjacent(prev_res, res, amino_acids=amino_acids):
            continue
        prev_fid = prev_res.get_full_id()
        if prev_fid in selected_ids:
            sk = skip.setdefault(prev_fid, set())
            if "CA" in sk:
                sk.remove("CA")

    # A CA bonded to two kept carbons (CB1 and CB2 of AIB) stays: the caps of the two cut
    # bonds would point at its position, 0.7 angstrom apart.
    for fid, names in skip.items():
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if "CA" not in names or "CA" not in res:
            continue
        bond_max = _BOUNDARY_BOND_SCALE * 2.0 * _COVALENT_RADII_ANG["C"]
        n_kept = sum(1 for a in res if a.get_name() not in names and _normalized_element(a) == "C"
                     and np.linalg.norm(a.get_coord() - res["CA"].get_coord()) <= bond_max)
        if n_kept > 1:
            names.discard("CA")

    _sync_hydrogens_with_parents(structure, skip)
    return skip


_H_PARENT_MAX_DISTANCE = 1.5  # Å; covers C/N/O–H and S–H bonds


def _sync_hydrogens_with_parents(structure, skip: Dict[Tuple, Set[str]]) -> None:
    """Keep or remove each hydrogen together with its nearest heavy atom in the same residue."""
    for fid, skip_set in skip.items():
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        heavy = [a for a in res if _normalized_element(a) != "H"]
        if not heavy:
            continue
        heavy_xyz = np.array([a.get_coord() for a in heavy], dtype=float)
        for atom in res:
            if _normalized_element(atom) != "H":
                continue
            dist = np.linalg.norm(heavy_xyz - np.asarray(atom.get_coord(), dtype=float), axis=1)
            nearest = int(np.argmin(dist))
            if dist[nearest] > _H_PARENT_MAX_DISTANCE:
                continue
            if heavy[nearest].get_name() in skip_set:
                skip_set.add(atom.get_name())
            else:
                skip_set.discard(atom.get_name())


def _atom_present_in_output(res: PDB.Residue.Residue, name: str, skip_set: Set[str]) -> bool:
    """
    True if the atom exists originally AND is not marked for deletion.
    """
    return (name in res) and (name not in skip_set)

def _atom_removed_by_truncation(res: PDB.Residue.Residue, name: str, skip_set: Set[str]) -> bool:
    """
    True if the atom exists originally AND is marked for deletion.
    """
    return (name in res) and (name in skip_set)

def compute_linkH_atoms(structure,
                        selected_ids: Set[Tuple],
                        skip_map: Dict[Tuple, Set[str]]) -> List[Tuple[float, float, float]]:
    """Place cap H atoms 1.09 Å along the cut bonds of kept carbons."""
    coords, _ = _cap_boundaries([structure], [selected_ids], [skip_map])
    return coords[0]


def _max_serial_from_pdb_text(pdb_text: str) -> int:
    """
    Find the maximum atom serial number in PDB text.
    """
    max_serial = 0
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            try:
                serial = int(line[6:11])
                if serial > max_serial:
                    max_serial = serial
            except Exception:
                continue
    return max_serial


def _format_linkH_block(link_coords: List[Tuple[float, float, float]],
                        start_serial: int,
                        chain_id: str = "L") -> str:
    """
    Format a contiguous HETATM block for link‑H atoms.

    Conventions
    -----------
    * Atom name: HL
    * Residue name: LKH
    * Chain: chain_id (default 'L')
    * Residue numbers: 1..N (one pseudo‑residue per H)
    """
    lines: List[str] = []
    serial = start_serial
    resseq = 1
    for (x, y, z) in link_coords:
        serial = serial % 99_999 + 1
        line = (
            f"HETATM{serial:5d} "
            f"{'HL':>4s} "
            f"{'LKH':>3s} "
            f"{chain_id}"
            f"{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{1.00:6.2f}{0.00:6.2f}"
            f"          {'H':>2s}"
        )
        lines.append(line)
        resseq += 1
    return ("\n".join(lines) + ("\n" if lines else ""))



def _sorted_fids_by_file_order(structure, fids: Iterable[Tuple]) -> List[Tuple]:
    """
    Sort full-ids by file order using a residue index map.
    """
    order: Dict[Tuple, int] = {}
    idx = 0
    for model in structure:
        for chain in model:
            for res in chain.get_residues():
                order[res.get_full_id()] = idx
                idx += 1
    return sorted(set(fids), key=lambda fid: order.get(fid, 10**12))

def _residue_key_from_res(res: PDB.Residue.Residue) -> ResidueKey:
    """
    Build a cross-structure residue key from a residue.
    """
    chain_id, resseq, icode, resname = residue_auth_identity(res)
    hetflag = str(res.id[0])
    return (chain_id.strip(), hetflag, resseq, icode, resname,
            res.xtra.get("auth_residue_occurrence", 0))

def _residue_key_from_fid(structure, fid: Tuple) -> ResidueKey:
    """
    Build a cross-structure residue key from a full-id.
    """
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _residue_key_from_res(res)

# ---- helper for parsing --ligand-charge (number or 'RES:Q' mapping) ----
def _parse_ligand_charge_option(ligand_charge: float | str | Dict[str, float] | None
                                ) -> Tuple[Optional[float], Optional[Dict[str, float]]]:
    """
    Returns
    -------
    (total_charge, mapping)
      total_charge : float | None
      mapping      : dict[RESNAME -> float] | None
    """
    if ligand_charge is None:
        return None, None
    if isinstance(ligand_charge, (int, float)):
        return float(ligand_charge), None
    if isinstance(ligand_charge, dict):
        mapping = {str(k).upper(): float(v) for k, v in ligand_charge.items()}
        return None, mapping
    if isinstance(ligand_charge, str):
        s = ligand_charge.strip()
        if not s:
            return None, None
        # try numeric
        try:
            return float(s), None
        except ValueError:
            pass
        # mapping: tokens "RES:Q"
        tokens = [t for t in re.split(r"[,\s]+", s) if t]
        mapping: Dict[str, float] = {}
        for tok in tokens:
            if ":" not in tok:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}'. "
                    "Use 'RES:Q' (e.g., GPP:-3) or a bare number (e.g., -3).",
                    param_hint="-l / --ligand-charge",
                )
            res, qtxt = tok.split(":", 1)
            resname = res.strip().upper()
            if not resname:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': empty residue name.",
                    param_hint="-l / --ligand-charge",
                )
            try:
                qval = float(qtxt.strip())
            except ValueError:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': "
                    f"'{qtxt}' is not a number.",
                    param_hint="-l / --ligand-charge",
                )
            mapping[resname] = qval
        if not mapping:
            raise ValueError("Empty --ligand-charge mapping.")
        return None, mapping
    raise TypeError(f"Unsupported type for ligand_charge: {type(ligand_charge)!r}")


def _has_n_terminal_hydrogens(resname: str, atom_names: Set[str]) -> bool:
    """Recognize Amber, CHARMM and OpenMM names for the terminal ammonium hydrogens."""
    # OpenMM and PDBFixer write H, H2 and H3.
    amber_count = max(len({"H1", "H2", "H3"} & atom_names), len({"H", "H2", "H3"} & atom_names))
    # CHARMM CT3 uses HT1-HT3 for the C-terminal methyl group on CAT.
    charmm_count = 0 if {"NT", "CAT"} <= atom_names else len({"HT1", "HT2", "HT3"} & atom_names)
    count = max(amber_count, charmm_count)
    if resname in PROLINE_RESNAMES:
        return count >= 2 or {"HN1", "HN2"} <= atom_names
    return count == 3


def amino_acids_with_modified_residues(modified_residue: str = "") -> Dict[str, int]:
    """The residue catalog plus the entries of ``--modified-residue`` ('HD1:0,SEP')."""
    amino_acids = AMINO_ACIDS.copy()
    for token in (modified_residue or "").replace(' ', ',').split(','):
        token = token.strip()
        if not token:
            continue
        if ':' in token:
            name, charge_str = token.split(':', 1)
            charge_value = float(charge_str.strip())
            if not math.isfinite(charge_value) or not charge_value.is_integer():
                raise ValueError(
                    f"Modified residue {name.strip()!r} charge must be a finite integer."
                )
            amino_acids[name.strip().upper()] = int(charge_value)
        else:
            name = token.upper()
            if name not in amino_acids:
                raise ValueError(
                    f"Modified residue {name!r} is not in the residue catalog; "
                    f"specify its integer charge as {name}:charge."
                )
    return amino_acids


def _explicit_modified_residue_names(modified_residue: str = "") -> Set[str]:
    names: Set[str] = set()
    for token in (modified_residue or "").replace(" ", ",").split(","):
        token = token.strip()
        if not token:
            continue
        name = token.split(":", 1)[0].strip().upper()
        if name:
            names.add(name)
    return names


def compute_charge_summary(structure,
                           selected_ids: Set[Tuple],
                           substrate_ids: Set[Tuple],
                           ligand_charge: float | str | Dict[str, float] | None = None,
                           keep_ncap_ids: Set[Tuple] | None = None,
                           keep_ccap_ids: Set[Tuple] | None = None,
                           *,
                           neutral_ids: Set[Tuple] | None = None,
                           amino_acids: Mapping[str, int] = AMINO_ACIDS,
                           explicit_charge_resnames: Set[str] | None = None) -> Dict[str, Any]:
    """
    Compute model charge summary.

    Args
    ----
    structure : Bio.PDB.Structure.Structure
        The (first) structure to evaluate.
    selected_ids : set[tuple]
        Residues included in the model.
    substrate_ids : set[tuple]
        Residues designated as substrate.
    neutral_ids : set[tuple] | None
        Amino acids of which the model keeps only the main chain; their side-chain charge is not counted.
    ligand_charge : float | str | dict[str,float] | None
        - float: total charge to assign across **unknown residues** (preferring unknown substrate).
        - str  : numeric string (total) or mapping like 'GPP:-3,SAM:1' (per‑resname).
        - dict : mapping {RESNAME: charge}. In mapping mode, other unknown residues remain 0.

    Returns
    -------
    dict with keys:
      - total_charge : float
      - protein_charge : float
      - ligand_total_charge : float
      - ion_total_charge : float
      - ion_charges : list[(str tag, float)]
      - unknown_residue_charges : dict[str -> float]  # keyed by name, or by residue when charges differ
    """
    keep_ncap_ids = keep_ncap_ids or set()
    keep_ccap_ids = keep_ccap_ids or set()
    neutral_ids = neutral_ids or set()
    explicit_resnames = {str(n).strip().upper() for n in (explicit_charge_resnames or set())}
    terminal_corrections: List[Tuple[str, Any, int]] = []

    total_spec, mapping_spec = _parse_ligand_charge_option(ligand_charge)
    matched_override_resnames: Set[str] = set()
    composition_mismatches: List[str] = []

    per_map: Dict[Tuple, float] = {}
    aa_charge = 0.0
    total = 0.0

    fids_in_order = _sorted_fids_by_file_order(structure, selected_ids)

    # First pass: dictionary/ion/water charges; collect unknowns and ions
    unknown_fids: List[Tuple] = []
    unknown_substrate_fids: List[Tuple] = []
    ion_entries: List[Tuple[str, float]] = []
    selected_ion_charges: Dict[str, float] = {}

    for fid in fids_in_order:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        raw_rn = residue_auth_identity(res)[3].upper()
        rn = standard_resname(res)
        if rn in WATER_RES:
            q = 0.0
        elif rn in amino_acids:
            q = float(amino_acids[rn])
            atom_names = {a.get_name().strip().upper() for a in res}
            is_main_chain_only = (
                rn not in {"GLY", "ACE", "NME", "NHE", "FOR", "NTER", "CTER"}
                and (
                    fid in neutral_ids
                    or (q == AMINO_ACIDS.get(rn) and atom_names <= BACKBONE_ATOMS)
                )
            )
            is_explicit_override = (
                rn in explicit_resnames
                or raw_rn in explicit_resnames
                or rn not in AMINO_ACIDS
                or amino_acids[rn] != AMINO_ACIDS.get(rn)
            )
            overridden_by_ligand_map = False
            if is_main_chain_only:
                q = 0.0  # main-chain piece without its charged side chain (pdb2pocket models)
            elif not is_explicit_override and rn in AMINO_ACID_COMPOSITIONS:
                expected_comp = expected_residue_composition(rn, atom_names)
                observed_comp = observed_residue_composition(
                    (a.get_name(), getattr(a, "element", "")) for a in res
                )
                if expected_comp is not None and observed_comp != expected_comp:
                    override_key = None
                    if mapping_spec is not None:
                        if raw_rn in mapping_spec:
                            override_key = raw_rn
                        elif rn in mapping_spec:
                            override_key = rn
                    if override_key is not None:
                        q = float(mapping_spec[override_key])
                        matched_override_resnames.add(override_key)
                        overridden_by_ligand_map = True
                    else:
                        composition_mismatches.append(
                            f"  - {_fmt_res_id(res)} (nominal charge {int(amino_acids[rn]):+d}): "
                            f"observed {format_composition(observed_comp)}, "
                            f"expected {format_composition(expected_comp)}"
                        )
            if rn == "NTER" and fid not in keep_ncap_ids:
                q = 0.0
            elif rn == "CTER" and (
                fid not in keep_ccap_ids or bool(atom_names & C_TERMINAL_PROTON_H)
            ):
                q = 0.0
            # Terminal-cap charge: -COO- = -1, -NH3+ = +1; protonated -COOH (OXT+HXT) = 0.
            if not overridden_by_ligand_map and rn not in {"ACE", "NME"} and (keep_ccap_ids or keep_ncap_ids):
                if (
                    fid in keep_ccap_ids
                    and (atom_names & C_TERMINAL_CARBOXYLATE_O)
                    and not (atom_names & C_TERMINAL_PROTON_H)
                    and rn not in C_TERMINAL_RESNAMES
                ):
                    q -= 1.0
                    terminal_corrections.append((residue_auth_identity(res)[3], residue_auth_number(res), -1))
                if (
                    fid in keep_ncap_ids
                    and _has_n_terminal_hydrogens(rn, atom_names)
                    and rn not in N_TERMINAL_RESNAMES
                ):
                    q += 1.0
                    terminal_corrections.append((residue_auth_identity(res)[3], residue_auth_number(res), 1))
            aa_charge += q
        elif rn in ION:
            q = float(ION[rn])
            ion_entries.append((_fmt_fid(structure, fid), q))
            selected_ion_charges[rn] = q
        else:
            q = 0.0
            unknown_fids.append(fid)
            if fid in substrate_ids:
                unknown_substrate_fids.append(fid)
        per_map[fid] = q
        total += q

    if composition_mismatches:
        raise click.BadParameter(
            "Residue atomic composition does not match the expected charge-table entry:\n"
            + "\n".join(composition_mismatches)
            + "\nFix the residue name/protonation state in the input structure "
            "(e.g. ASP vs ASH, GLU vs GLH, HIS/HID/HIE vs HIP), or specify the charge "
            "explicitly via -l/--ligand-charge (e.g. 'RES:Q'), --modified-residue, or -q/--charge.",
            param_hint="-l / --ligand-charge or -q / --charge",
        )

    if total_spec is not None:
        # Distribute total across unknown substrate if present, else across all unknowns
        targets = unknown_substrate_fids if unknown_substrate_fids else unknown_fids
        if targets:
            per_res_val = float(total_spec) / float(len(targets))
            for fid in targets:
                per_map[fid] = per_res_val
            # recompute totals
            total = sum(per_map.values())
        else:
            _echo_warning(
                "[extract] --ligand-charge %s was provided but no unknown "
                "(non-dictionary) residues were found to apply it to; the value "
                "is ignored — check the substrate/ligand resname.", total_spec)
    elif mapping_spec is not None:
        # Per‑resname mapping. Unspecified unknown residues remain 0.
        matched_resnames: Set[str] = set(matched_override_resnames)
        for fid in unknown_fids:
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            rn = standard_resname(res)
            if rn in mapping_spec:
                per_map[fid] = float(mapping_spec[rn])
                matched_resnames.add(rn)
        matched_resnames.update(
            rn
            for rn, q in selected_ion_charges.items()
            if rn in mapping_spec and abs(float(mapping_spec[rn]) - q) <= 1e-9
        )
        unmatched_resnames = sorted(set(mapping_spec) - matched_resnames)
        if unmatched_resnames:
            _echo_warning(
                "[extract] --ligand-charge mapping entr%s %s matched no "
                "unknown (non-dictionary) selected residue%s and %s ignored. "
                "Standard/modified amino acids, ions, and water use the "
                "internal charge tables; otherwise check the input and "
                "residue selector. Use -q to override the derived total charge.",
                "y" if len(unmatched_resnames) == 1 else "ies",
                ", ".join(unmatched_resnames),
                "" if len(unmatched_resnames) == 1 else "s",
                "was" if len(unmatched_resnames) == 1 else "were",
            )
        # recompute totals
        total = sum(per_map.values())

    ligand_total = sum(per_map[fid] for fid in unknown_fids)
    ion_total = sum(q for _, q in ion_entries)

    # Use the residue name when all instances carry the same charge.
    fids_by_name: Dict[str, List[Tuple]] = {}
    for fid in unknown_fids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        fids_by_name.setdefault(standard_resname(res), []).append(fid)
    unknown_residue_charges: Dict[str, float] = {}
    for rn, fids in fids_by_name.items():
        if len({per_map[fid] for fid in fids}) == 1:
            unknown_residue_charges[rn] = float(per_map[fids[0]])
        else:
            for fid in fids:
                label = _fmt_fid(structure, fid)
                copy = _residue_key_from_fid(structure, fid)[-1]
                if copy:
                    label = f"{label} (copy {copy + 1})"
                unknown_residue_charges[label] = float(per_map[fid])

    return {
        "total_charge": float(total),
        "protein_charge": float(aa_charge),
        "ligand_total_charge": float(ligand_total),
        "ion_total_charge": float(ion_total),
        "ion_charges": [(tag, float(q)) for tag, q in ion_entries],
        "unknown_residue_charges": unknown_residue_charges,
        "terminal_corrections": terminal_corrections,
    }

def log_charge_summary(prefix: str,
                       summary: Dict[str, Any]):
    """
    Emit concise charge summary logs.
    """
    total = summary["total_charge"]
    protein = summary["protein_charge"]
    ligand = summary.get("ligand_total_charge", 0.0)
    ion_list: List[Tuple[str, float]] = summary.get("ion_charges", [])
    ion_total = summary.get("ion_total_charge", sum(q for _, q in ion_list))
    unk_map: Dict[str, float] = summary.get("unknown_residue_charges", {}) or {}

    if unk_map:
        items = ", ".join(f"{res}: {q:g}" for res, q in sorted(unk_map.items()))
        _echo_info("%s Ligand charges: %s", prefix, items)
    else:
        _echo_info("%s Ligand charges: (none)", prefix)

    _echo_info("%s Net protein charge: %+g", prefix, protein, level=1)
    _echo_info("%s Net ligand charge: %+g", prefix, ligand, level=1)
    if ion_list:
        _echo_info("%s Ion charges (each):", prefix)
        for tag, q in ion_list:
            _echo_info("  %s  ->  %+g", tag, q)
        _echo_info("%s Net ion charge: %+g", prefix, ion_total)
    else:
        _echo_info("%s Ion charges: (none)", prefix)
    _echo_info("%s Total active site model charge: %+g", prefix, total, level=1)
    for _rn, _rs, _dq in summary.get("terminal_corrections", []):
        _lbl = "C-terminal carboxylate" if _dq < 0 else "N-terminal ammonium"
        _echo_info("%s   %s %s %s: %+d", prefix, _lbl, _rn, _rs, _dq, level=3)


# =========================== Cross-structure helpers ===========================
#   Multi-model driver utilities

def _build_key_maps(structure) -> Tuple[Dict[ResidueKey, Tuple], Dict[Tuple, ResidueKey]]:
    """
    Create maps between ResidueKey and full-id for a structure.
    """
    key2fid: Dict[ResidueKey, Tuple] = {}
    fid2key: Dict[Tuple, ResidueKey] = {}
    for model in structure:
        for chain in model:
            for res in chain.get_residues():
                key = _residue_key_from_res(res)
                fid = res.get_full_id()
                key2fid[key] = fid
                fid2key[fid] = key
    return key2fid, fid2key

def _keys_to_fids(structure, keys: Iterable[ResidueKey]) -> Set[Tuple]:
    """
    Translate a set of ResidueKeys into full-ids for this structure.
    """
    key2fid, _ = _build_key_maps(structure)
    fids: Set[Tuple] = set()
    missing: List[ResidueKey] = []
    for k in keys:
        fid = key2fid.get(k)
        if fid is None:
            missing.append(k)
        else:
            fids.add(fid)
    if missing:
        raise ValueError(f"Some residues not found in structure: {missing[:5]}{' ...' if len(missing)>5 else ''}")
    return fids

def _fids_to_keys(structure, fids: Iterable[Tuple]) -> Set[ResidueKey]:
    """
    Translate a set of full-ids into ResidueKeys.
    """
    return {_residue_key_from_fid(structure, fid) for fid in fids}

def _substrate_residues_for_structs(structs: List[PDB.Structure.Structure],
                                    center_spec: str) -> List[List[PDB.Residue.Residue]]:
    """
    Resolve substrate residues per structure.

    Behavior
    --------
    * If `center_spec` is a PDB/mmCIF path: exact-match on the first structure only,
      then match the same residue identities in the other structures.
    * Otherwise apply the residue selectors to each structure.
    """
    if Path(center_spec).suffix.lower() in ({".pdb"} | set(CIF_SUFFIXES)):
        sub_first = resolve_substrate_residues(structs[0], center_spec)
        selected_keys = [_residue_key_from_res(res) for res in sub_first]
        out: List[List[PDB.Residue.Residue]] = []
        for st in structs:
            residues_by_key = {_residue_key_from_res(res): res for res in st.get_residues()}
            missing = [key for key in selected_keys if key not in residues_by_key]
            if missing:
                raise ValueError(
                    "Center-file residue identity is missing from a reaction "
                    f"structure: {missing[:5]}"
                )
            out.append([residues_by_key[key] for key in selected_keys])
        return out
    return [resolve_substrate_residues(st, center_spec) for st in structs]


def _disulfide_partner_keys(structure, candidate_keys: Set[ResidueKey],
                            cutoff: float = DISULFIDE_CUTOFF) -> Set[ResidueKey]:
    """
    Return ResidueKeys of disulfide partners to include for any selected CYS/CYX.
    """
    key2fid, _ = _build_key_maps(structure)
    sg_atoms: List[PDB.Atom.Atom] = []
    res_of_atom: Dict[PDB.Atom.Atom, ResidueKey] = {}
    for res in structure.get_residues():
        if standard_resname(res) in {"CYS", "CYX"} and "SG" in res:
            at = res["SG"]
            sg_atoms.append(at)
            res_of_atom[at] = _residue_key_from_res(res)
    add: Set[ResidueKey] = set()
    if not sg_atoms:
        return add
    ns = NeighborSearch(sg_atoms)
    for at in sg_atoms:
        for other in ns.search(at.get_coord(), cutoff):
            if other is at:
                continue
            k1 = res_of_atom[at]
            k2 = res_of_atom[other]
            if (k1 in candidate_keys) or (k2 in candidate_keys):
                add.add(k1); add.add(k2)
    return add

def _assert_atom_ordering_identical(structs: List[PDB.Structure.Structure]):
    """
    Enforce identical atom counts and compare every ordered atom identity
    across all input structures.
    """
    # The input's atom name: Bio.PDB holds only its first four characters. A PDB input has no
    # longer name to compare.
    templates = [getattr(st, "_mlmm_coordinate_template", None) for st in structs]
    full_names = all(t is not None and t.source_format == "mmcif" for t in templates)

    def signature(st: PDB.Structure.Structure, by_row: bool = False) -> List[str]:
        # Models are written in the order of the structure. mmCIF inputs must also agree row by
        # row, because their residues may have been sorted since they were read.
        rows = {}
        if by_row:
            rows = {id(record): row for row, record in enumerate(getattr(st, "_mlmm_coordinate_template").records)}
        sig: List[Tuple[int, str]] = []
        for model in st:
            for chain in model:
                for res in chain.get_residues():
                    het, resseq, icode = res.id
                    auth_chain, auth_resseq, auth_icode, auth_resname = residue_auth_identity(res)
                    base = f"{auth_chain}|{het}|{auth_resseq}{auth_icode}|{auth_resname}"
                    for atom in res:
                        name = atom.xtra["mlmm_atom_site"].atom_name if full_names else atom.get_name()
                        row = rows[id(atom.xtra["mlmm_atom_site"])] if by_row else len(sig)
                        sig.append((row, base + f"|{name}"))
        return [entry for _row, entry in sorted(sig)]
    sig0 = signature(structs[0])
    for i in range(1, len(structs)):
        sigi = signature(structs[i])
        if len(sigi) != len(sig0):
            raise ValueError(f"[multi] Atom count mismatch between input #1 and input #{i+1}: {len(sig0)} vs {len(sigi)}")
        # Full per-atom signature identity: a swapped MIDDLE atom (e.g. OE1/OE2
        # order flip in a mid-chain GLU) must raise, not just first/last-10.
        # A prior first10/last10 spot-check AND-gate let reordered middles pass
        # silently -> positionally-mispaired R/P endpoints -> nonphysical coord.
        if sig0 != sigi or (
            full_names and signature(structs[0], by_row=True) != signature(structs[i], by_row=True)
        ):
            raise ValueError(f"[multi] Atom order mismatch between input #1 and input #{i+1}.")


def _restore_four_char_resnames(structure, selected_ids, pdb_text: str) -> str:
    """Keep terminal residue names that use PDB columns 18-21."""
    names = {}
    for fid in selected_ids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        name = residue_auth_identity(res)[3]
        if name.upper() in N_TERMINAL_RESNAMES or name.upper() in C_TERMINAL_RESNAMES:
            names[(fid[2], res.id[1], res.id[2], res.get_resname())] = name
    if not names:
        return pdb_text
    lines = pdb_text.splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith(("ATOM  ", "HETATM", "TER   ")):
            key = (line[21], int(line[22:26]), line[26], line[17:20].strip())
            if key in names:
                lines[i] = line[:17] + names[key] + line[21:]
    return "".join(lines)


def _strip_trailing_END(text: str) -> str:
    """
    Remove trailing 'END' lines and ensure a final newline.
    """
    lines = [ln for ln in text.splitlines() if ln.strip() != "END"]
    out = "\n".join(lines)
    if not out.endswith("\n"):
        out += "\n"
    return out


def _standard_carbon_cuts(structure, selected_ids: Set[Tuple], skip_map: Dict[Tuple, Set[str]],
                          *, rule: bool = False):
    """Yield the existing named carbon cuts in their original order; ``rule`` adds CA-CB,
    the cut of a residue that keeps its main chain only."""
    for fid in _sorted_fids_by_file_order(structure, selected_ids):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if standard_resname(res) in WATER_RES:
            continue
        skipped = skip_map.get(fid, set())
        pairs = (("CA", "C"),) if standard_resname(res) in PROLINE_RESNAMES else (
            ("CB", "CA"), ("CA", "N"), ("CA", "C"), *((("CA", "CB"),) if rule else ()),
        )
        for parent, partner in pairs:
            if (
                _atom_present_in_output(res, parent, skipped)
                and _atom_removed_by_truncation(res, partner, skipped)
                and (res[parent].element or parent[0]).upper() == "C"
            ):
                yield res[parent], res[partner]


def _cap_boundaries(structures, selections, skip_maps, *, rule: bool = False):
    """Return the cap coordinates for each model and the cuts without a cap position."""
    atoms_per_model = [list(st.get_atoms()) for st in structures]
    standard_targets = []
    carbon_targets = set()
    boundary_cuts = {}
    for st, atoms, selected, skipped in zip(structures, atoms_per_model, selections, skip_maps):
        # The multi-input path has already verified that atom order matches across models.
        indices = {id(atom): i for i, atom in enumerate(atoms)}
        standard_targets.append([
            (indices[id(parent)], indices[id(partner)])
            for parent, partner in _standard_carbon_cuts(st, selected, skipped, rule=rule)
        ])
        for parent, partner, distance in _boundary_bonds(atoms, selected, skipped):
            target = (indices[id(parent)], indices[id(partner)])
            labels = (_atom_boundary_label(parent), _atom_boundary_label(partner))
            boundary_cuts.setdefault(target, (*labels, distance))
            if _normalized_element(parent) == "C" and _normalized_element(partner) != "H":
                carbon_targets.add(target)

    if any(targets != standard_targets[0] for targets in standard_targets[1:]):
        raise RuntimeError(
            "[multi] link-H targets/order differ between models. "
            "Ensure inputs and options produce identical truncation across models."
        )

    # Use the same additional cut bonds in each model even if a distance crosses
    # the bond-detection cutoff in one of them.
    targets = standard_targets[0] + sorted(carbon_targets - set(standard_targets[0]))
    if rule:
        # List the caps residue by residue; the named cuts of a residue stay first.
        atoms = atoms_per_model[0]
        residue_rank: Dict[int, int] = {}
        for atom in atoms:
            residue_rank.setdefault(id(atom.get_parent()), len(residue_rank))
        targets.sort(key=lambda target: residue_rank[id(atoms[target[0]].get_parent())])
    coordinates = [[] for _ in structures]
    for i, j in targets:
        cap_positions = []
        for atoms in atoms_per_model:
            origin = np.asarray(atoms[i].get_coord(), dtype=float)
            direction = np.asarray(atoms[j].get_coord(), dtype=float) - origin
            distance = np.linalg.norm(direction)
            if not np.isfinite(distance) or distance < 1e-6:
                break
            cap = origin + direction / distance * 1.09
            cap_positions.append((float(cap[0]), float(cap[1]), float(cap[2])))
        if len(cap_positions) == len(structures):
            for model_coords, cap in zip(coordinates, cap_positions):
                model_coords.append(cap)
            boundary_cuts.pop((i, j), None)

    cuts = {}
    for kept, removed, distance in boundary_cuts.values():
        cuts.setdefault((kept, removed), (kept, removed, distance))
    return coordinates, [cuts[key] for key in sorted(cuts)]


def _default_extract_outputs(inputs: Sequence[str]) -> List[str]:
    if len(inputs) == 1:
        return ["pocket.pdb"]
    names = [f"pocket_{Path(path).stem}.pdb" for path in inputs]
    counts = Counter(names)
    reserved = set(names)
    for index, name in enumerate(names, start=1):
        if counts[name] == 1:
            continue
        stem = Path(name).stem
        number = index
        candidate = f"{stem}_{number:02d}.pdb"
        while candidate in reserved:
            number += 1
            candidate = f"{stem}_{number:02d}.pdb"
        names[index - 1] = candidate
        reserved.add(candidate)
    return names


def _guard_extract_output_paths(
    args: argparse.Namespace, paths: Sequence[str | Path],
) -> None:
    sources = [Path(path) for path in args.complex_pdb]
    for spec in (args.substrate_pdb, getattr(args, "selected_resn", "")):
        if spec and Path(spec).suffix.lower() in {".pdb", *CIF_SUFFIXES}:
            sources.append(Path(spec))

    destinations = [Path(path).expanduser().resolve() for path in paths]
    for source in sources:
        input_path = source.expanduser().resolve()
        for destination in destinations:
            if input_path == destination or (
                input_path.exists() and destination.exists()
                and input_path.samefile(destination)
            ):
                raise click.UsageError(
                    f"Input {source} physically aliases extract output {destination}."
                )


def _guard_extract_companions(
    args: argparse.Namespace, templates: Sequence[CoordinateTemplate | None],
) -> List[Path]:
    # The combined multi-model writer uses the first template for its only output.
    companions = [
        companion_cif_path(path).resolve()
        for path, template in zip(map(Path, args.output_pdb), templates)
        if template is not None and template.natoms and path.suffix.lower() not in CIF_SUFFIXES
    ]
    if companions:
        _guard_extract_output_paths(args, companions)
    return companions


def _rule_multi(structs, subs_per_struct, args, *, amino_acids: Mapping[str, int] = AMINO_ACIDS):
    """Rule-based selection for several structures: the rules are applied to every model,
    merged by residue, fitted to the atom range, and built per model.

    Returns (selected_ids_per_struct, skip_maps_per_struct, substrate_idsets_per_struct,
    keep_ncap_union, keep_ccap_union, neutral_keys, forced_keys).
    """

    def uid_to_key(st, uid):
        if isinstance(uid, PeptideUnit):
            return PeptideUnit(*(None if f is None else _residue_key_from_fid(st, f)
                                 for f in (uid.n_side, uid.c_side)))
        return _residue_key_from_fid(st, uid)

    def key_to_uid(key2fid, key):
        """The unit id of a key in one structure, or None when a residue is missing."""
        if isinstance(key, PeptideUnit):
            sides = [None if r is None else key2fid.get(r) for r in (key.n_side, key.c_side)]
            if any(r is not None and f is None for r, f in zip((key.n_side, key.c_side), sides)):
                return None
            return PeptideUnit(*sides)
        return key2fid.get(key)

    def keys_to_uids(st, keys):
        key2fid, _ = _build_key_maps(st)
        uids = {k: key_to_uid(key2fid, k) for k in keys}
        missing = [k for k, u in uids.items() if u is None]
        if missing:
            raise ValueError(f"Some residues not found in structure: {missing[:5]}{' ...' if len(missing)>5 else ''}")
        return uids

    merged: Dict[object, Unit] = {}
    for st, subs in zip(structs, subs_per_struct):
        units, _fill = classify_residues(st, subs, args.include_h2o, amino_acids=amino_acids)
        for uid, unit in units.items():
            key = uid_to_key(st, uid)
            seen = merged.get(key)
            if seen is None:
                merged[key] = Unit(unit.sphere, unit.polar, unit.distance, unit.reason, unit.charged)
            else:
                # As within one model: the first-sphere class wins, polar is merged within a sphere.
                if unit.sphere < seen.sphere:
                    seen.sphere, seen.polar = unit.sphere, unit.polar
                elif unit.sphere == seen.sphere:
                    seen.polar = seen.polar or unit.polar
                seen.charged = seen.charged or unit.charged
                seen.distance = min(seen.distance, unit.distance)

    forced_keys: Set[ResidueKey] = set()
    if getattr(args, "selected_resn", ""):
        for st in structs:
            forced_keys |= {_residue_key_from_res(r) for r in resolve_substrate_residues(st, args.selected_resn)}

    def build_all(keys, nside_keys=frozenset(), n_models=None):
        built = []
        for st, subs in list(zip(structs, subs_per_struct))[:n_models]:
            centers = {r.get_full_id() for r in subs}
            built.append((st, subs, centers, _rule_build(
                st, set(keys_to_uids(st, keys).values()), _keys_to_fids(st, forced_keys), centers,
                report=False, amino_acids=amino_acids, nside_ids=_keys_to_fids(st, nside_keys),
            )))
        return built

    def build_union(keys, n_models=None):
        """Build the models from ``keys`` and the disulfide partners and PRO/HYP N-side
        neighbors that any model adds."""
        union_keys: Set[ResidueKey] = set()
        partial_keys: Set[ResidueKey] = set()
        full_keys: Set[ResidueKey] = set()
        nside_keys: Set[ResidueKey] = set()
        for st, _subs, centers, (sel, _skip, _kn, _kc, partial) in build_all(keys):
            union_keys |= _fids_to_keys(st, sel - centers)
            partial_keys |= _fids_to_keys(st, partial)
            full_keys |= _fids_to_keys(st, sel - partial)
            nside_keys |= _fids_to_keys(st, set(_proline_prev_pass(st, set(), sel, amino_acids)))
        partial_keys -= full_keys
        peptide = {k for k in keys if isinstance(k, PeptideUnit)}
        return build_all((union_keys - partial_keys) | (keys & partial_keys) | peptide,
                         nside_keys - full_keys, n_models)

    st0 = structs[0]
    key2fid0, _ = _build_key_maps(st0)
    uid0 = keys_to_uids(st0, merged)
    units0 = {uid0[k]: u for k, u in merged.items()}

    def count0(ids, add_linkh):
        # The kept atoms are the same in every input; a bond cut in any input is capped in all of them.
        built = build_union({uid_to_key(st0, u) for u in ids}, None if add_linkh else 1)
        sel, skip = built[0][3][:2]
        cuts = [_rule_cap_cuts(st, model[0], model[1]) for st, _subs, _centers, model in built] if add_linkh else []
        return len(_rule_kept_atoms(st0, sel, skip)) + len(set().union(*cuts))

    def fill0(ids):
        # --min-atoms candidates bonded to the models left after the removals, merged by residue.
        rank: Dict[ResidueKey, Tuple[int, float]] = {}
        best: Dict[ResidueKey, Unit] = {}
        for st, subs, _centers, (sel, skip, _kn, _kc, partial) in build_union({uid_to_key(st0, u) for u in ids}):
            _units, fill = classify_residues(st, subs, args.include_h2o, amino_acids=amino_acids,
                                             kept_atoms=_rule_kept_atoms(st, sel, skip), exclude_ids=sel - partial)
            for fid, unit in fill:
                key = _residue_key_from_fid(st, fid)
                r = (0 if unit.reason == "hydrogen bond" else 1, unit.distance)
                if key not in rank or r < rank[key]:
                    rank[key], best[key] = r, unit
        return [(key2fid0[k], best[k]) for k in sorted((k for k in rank if k not in merged), key=lambda k: (rank[k], k))]

    unit_ids0, n_atoms, removed, added = fit_atom_range(
        units0, fill0, lambda ids: count0(ids, True),
        args.max_atoms, args.min_atoms, count_kept=lambda ids: count0(ids, False),
    )
    _report_rule_selection(st0, units0, unit_ids0, removed, added, n_atoms,
                           args.max_atoms, args.min_atoms, tag="[extract:multi]")
    unit_keys = {uid_to_key(st0, u) for u in unit_ids0}
    final = [(st, centers, built) for st, _subs, centers, built in build_union(unit_keys)]

    selected_ids_per_struct: List[Set[Tuple]] = []
    skip_maps_per_struct: List[Dict[Tuple, Set[str]]] = []
    substrate_idsets_per_struct: List[Set[Tuple]] = []
    keep_ncap_union: Set[ResidueKey] = set()
    keep_ccap_union: Set[ResidueKey] = set()
    neutral_keys: Set[ResidueKey] = set()
    for st, centers, (sel, skip, kn, kc, partial) in final:
        selected_ids_per_struct.append(sel)
        skip_maps_per_struct.append(skip)
        substrate_idsets_per_struct.append(centers)
        keep_ncap_union |= _fids_to_keys(st, kn)
        keep_ccap_union |= _fids_to_keys(st, kc)
        neutral_keys |= _fids_to_keys(st, partial)
    return (selected_ids_per_struct, skip_maps_per_struct, substrate_idsets_per_struct,
            keep_ncap_union, keep_ccap_union, neutral_keys, forced_keys)


def extract_multi(args: argparse.Namespace, api=False, *, amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Dict[str, Any]:
    """
    Multi‑structure driver.

    Args
    ----
    args : argparse.Namespace
        Parsed CLI arguments (or equivalent) controlling selection, truncation, outputs.

    Returns
    -------
    dict
        {
          'outputs': List[str],
          'counts': List[{'raw_atoms': int, 'kept_atoms': int}],  # per model
          'charge_summary': {...},  # computed on model #1
          'n_link_hydrogens': int,
          'uncapped_boundaries': List[{'kept': str, 'removed': str, 'distance': float}],
        }
    """
    paths: List[str] = args.complex_pdb
    names = [f"complex{i+1}" for i in range(len(paths))]
    structs: List[PDB.Structure.Structure] = [load_structure(p, n) for p, n in zip(paths, names)]

    _echo_info("[extract:multi] Loaded %d structures.", len(structs))
    _assert_atom_ordering_identical(structs)

    # Substrates per structure (PDB-path -> first only, then propagate by IDs)
    subs_per_struct: List[List[PDB.Residue.Residue]] = _substrate_residues_for_structs(structs, args.substrate_pdb)

    neutral_keys: Set[ResidueKey] = set()
    if args.selection == "rule":
        (selected_ids_per_struct, skip_maps_per_struct, substrate_idsets_per_struct,
         keep_ncap_union, keep_ccap_union, neutral_keys, forced_union) = _rule_multi(
            structs, subs_per_struct, args, amino_acids=amino_acids,
        )
    else:
        union_sel_keys: Set[ResidueKey] = set()
        union_bb_contact_keys: Set[ResidueKey] = set()

        for st, subs in zip(structs, subs_per_struct):
            selected_ids, bb_contact_ids = select_residues(st, subs, args.radius, args.radius_het2het, args.include_h2o, args.exclude_backbone, amino_acids=amino_acids)
            union_sel_keys |= _fids_to_keys(st, selected_ids)
            union_bb_contact_keys |= _fids_to_keys(st, bb_contact_ids)

        _echo_info("[extract:multi] Initial union selection: %d residues; backbone-contact: %d residues.",
                     len(union_sel_keys), len(union_bb_contact_keys))

        # 1a) Force-include residues via --selected-resn (OR across structures)
        forced_union: Set[ResidueKey] = set()
        if getattr(args, "selected_resn", ""):
            for st in structs:
                forced_res = resolve_substrate_residues(st, args.selected_resn)
                forced_union |= {_residue_key_from_res(r) for r in forced_res}
            if forced_union:
                _echo_info("[extract:multi] Force-include (--selected-resn): +%d residues.", len(forced_union))
                union_sel_keys |= forced_union

        keep_ncap_union: Set[ResidueKey] = set()
        keep_ccap_union: Set[ResidueKey] = set()
        for st, subs in zip(structs, subs_per_struct):
            kn_fids, kc_fids = _center_terminal_caps(st, {r.get_full_id() for r in subs}, amino_acids=amino_acids)
            keep_ncap_union |= _fids_to_keys(st, kn_fids)
            keep_ccap_union |= _fids_to_keys(st, kc_fids)
        if not args.exclude_backbone and union_bb_contact_keys:
            added_neighbor_union: Set[ResidueKey] = set()
            for st, subs in zip(structs, subs_per_struct):
                sel_ids = _keys_to_fids(st, union_sel_keys)
                bb_ids = _keys_to_fids(st, union_bb_contact_keys & _fids_to_keys(st, sel_ids))
                sub_ids = {r.get_full_id() for r in subs}
                # single call performs neighbor augmentation and returns cap-preservation flags
                kn_fids, kc_fids = augment_backbone_contact_neighbors(
                    st, sel_ids, bb_ids, sub_ids, report=False,
                    amino_acids=amino_acids,
                )
                after_keys = _fids_to_keys(st, sel_ids)
                added_neighbor_union |= (after_keys - union_sel_keys)
                keep_ncap_union |= _fids_to_keys(st, kn_fids)
                keep_ccap_union |= _fids_to_keys(st, kc_fids)
            if added_neighbor_union:
                _echo_info("[extract:multi] Backbone-contact neighbor addition (union): +%d residues.",
                             len(added_neighbor_union))
            union_sel_keys |= added_neighbor_union

        before_proline = len(union_sel_keys)
        while True:
            pro_prev_add_union: Set[ResidueKey] = set()
            for st in structs:
                sel_ids = _keys_to_fids(st, union_sel_keys)
                augment_proline_prev_neighbor(st, sel_ids, amino_acids=amino_acids)
                pro_prev_add_union |= _fids_to_keys(st, sel_ids) - union_sel_keys
            if not pro_prev_add_union:
                break
            union_sel_keys.update(pro_prev_add_union)
        if len(union_sel_keys) > before_proline:
            _echo_info("[extract:multi] PRO/HYP N-side neighbor addition (union): +%d residues.",
                       len(union_sel_keys) - before_proline)

        # Include partners of cysteines added by the backbone and proline rules.
        dis_keys_union: Set[ResidueKey] = set()
        for st in structs:
            dis_keys_union |= _disulfide_partner_keys(st, union_sel_keys, DISULFIDE_CUTOFF)
        if dis_keys_union:
            _echo_info("[extract:multi] Disulfide partner addition (union): +%d residues.", len(dis_keys_union))
        union_sel_keys |= dis_keys_union

        for st in structs:
            keep_ncap_union |= _fids_to_keys(
                st, _proline_terminal_ncaps(st, _keys_to_fids(st, union_sel_keys), amino_acids=amino_acids)
            )

        # ==== Build skip maps per structure (using unified selection and cap-keep flags) ====
        selected_ids_per_struct: List[Set[Tuple]] = []
        skip_maps_per_struct: List[Dict[Tuple, Set[str]]] = []
        substrate_idsets_per_struct: List[Set[Tuple]] = []

        for st, subs in zip(structs, subs_per_struct):
            sel_fids = _keys_to_fids(st, union_sel_keys)
            selected_ids_per_struct.append(sel_fids)
            sub_ids = {r.get_full_id() for r in subs}
            substrate_idsets_per_struct.append(sub_ids)
            kn_fids = _keys_to_fids(st, keep_ncap_union)
            kc_fids = _keys_to_fids(st, keep_ccap_union)
            skip_map = mark_atoms_to_skip(
                st, sel_fids, sub_ids, args.exclude_backbone, kn_fids, kc_fids,
                amino_acids=amino_acids,
            )
            skip_maps_per_struct.append(skip_map)

    def _skip_names_by_key(st, skip_map):
        return {
            _residue_key_from_fid(st, fid): frozenset(names)
            for fid, names in skip_map.items()
            if names
        }

    ref_skip = _skip_names_by_key(structs[0], skip_maps_per_struct[0])
    for i in range(1, len(structs)):
        if _skip_names_by_key(structs[i], skip_maps_per_struct[i]) != ref_skip:
            raise RuntimeError(
                f"[extract:multi] Removed atoms differ between model #1 and model #{i+1} "
                f"because a hydrogen is nearest to different heavy atoms; check the input geometries."
            )

    _report_truncated_centers(structs[0], substrate_idsets_per_struct[0], skip_maps_per_struct[0], amino_acids=amino_acids)

    _report_emptied_forced(
        structs[0], _keys_to_fids(structs[0], forced_union),
        substrate_idsets_per_struct[0], skip_maps_per_struct[0],
    )
    link_coords_per_struct, uncapped_cuts = _cap_boundaries(
        structs, selected_ids_per_struct, skip_maps_per_struct, rule=args.selection == "rule",
    )
    _warn_uncapped_boundary_cuts(uncapped_cuts)
    _warn_missing_loop_termini(
        structs[0],
        selected_ids_per_struct[0],
        skip_maps_per_struct[0],
        amino_acids=amino_acids,
        tag="[extract:multi]",
    )
    n_caps = len(link_coords_per_struct[0])
    _echo_info("[extract:multi] link-H targets common across models: %d.", n_caps)

    # ==== Write outputs ====
    per_file_outputs = (len(args.output_pdb) == len(paths))
    if not per_file_outputs and len(args.output_pdb) != 1:
        raise ValueError("[extract:multi] Provide either a single output path for a multi‑MODEL PDB "
                         "or exactly N output paths where N == number of inputs for per‑structure outputs.")

    io = PDB.PDBIO()
    model_texts: List[str] = []
    model_counts: List[Dict[str, int]] = []
    output_templates = []

    for m, (st, sel_fids, skip_map) in enumerate(zip(structs, selected_ids_per_struct, skip_maps_per_struct), start=1):
        io.set_structure(st)
        buf = _io.StringIO()
        io.save(buf, AS_Select(sel_fids, skip_map), preserve_atom_numbering=True)
        main_text = _strip_trailing_END(_restore_four_char_resnames(st, sel_fids, buf.getvalue()))

        # Atom-count diagnostics
        raw_atoms = sum(len(st[f[1]][f[2]].child_dict[f[3]]) for f in sel_fids)
        kept_atoms = sum(
            1 for fid in sel_fids
            for a in st[fid[1]][fid[2]].child_dict[fid[3]]
            if a.get_name() not in skip_map.get(fid, set())
        )
        _echo_info("[extract:multi] Raw atoms (model %d): %d", m, raw_atoms, level=1)
        _echo_info("[extract:multi] Atoms after truncation (model %d): %d", m, kept_atoms, level=1)
        model_counts.append({"raw_atoms": raw_atoms, "kept_atoms": kept_atoms})

        # Append TER + link‑H block (honor --add-linkh)
        link_coords = link_coords_per_struct[m - 1]
        if args.add_linkh and link_coords:
            if not main_text.endswith("\n"):
                main_text += "\n"
            parts = [main_text]
            last_line = main_text.splitlines()[-1].strip() if main_text.strip() else ""
            if last_line != "TER":
                parts.append("TER\n")
            start_serial = _max_serial_from_pdb_text(main_text)
            parts.append(_format_linkH_block(link_coords, start_serial))
            main_text = "".join(parts)

        model_texts.append(main_text)
        output_templates.append(
            template_from_selected_structure(
                st,
                sel_fids,
                skip_map,
                link_coordinates=link_coords if args.add_linkh else (),
            )
        )

    # ==== Charge summary (first model only) ====
    charge_summary = compute_charge_summary(
        structs[0],
        _ids_with_kept_atoms(structs[0], selected_ids_per_struct[0], skip_maps_per_struct[0]),
        substrate_idsets_per_struct[0],
        getattr(args, "ligand_charge", None),
        keep_ncap_ids=_keys_to_fids(structs[0], keep_ncap_union),
        keep_ccap_ids=_keys_to_fids(structs[0], keep_ccap_union),
        neutral_ids=_keys_to_fids(structs[0], neutral_keys),
        amino_acids=amino_acids,
        explicit_charge_resnames=_explicit_modified_residue_names(getattr(args, "modified_residue", "")),
    )

    companions = _guard_extract_companions(args, output_templates)
    if per_file_outputs:
        destinations = {Path(path).resolve() for path in args.output_pdb}
        if len(destinations) != len(args.output_pdb):
            raise ValueError("[extract:multi] Per-structure output paths must be distinct.")
        if set(companions) & destinations or len(set(companions)) != len(companions):
            raise ValueError("[extract:multi] Output paths and their .cif companions must be distinct.")

    outputs: List[str] = []
    if per_file_outputs:
        for idx, text in enumerate(model_texts):
            content = text
            if not content.endswith("\n"):
                content += "\n"
            content += "END\n"
            out_path = args.output_pdb[idx]
            Path(out_path).expanduser().parent.mkdir(parents=True, exist_ok=True)
            with open(out_path, "w") as fh:
                if output_templates[idx] is not None:
                    fh.write(INTERNAL_MODEL_IDS)
                fh.write(content)
            outputs.append(out_path)
            cif_path = register_output_template_and_write_cif(
                out_path,
                output_templates[idx],
                preserve_existing_companion=True,
            )
            if cif_path is not None:
                outputs.append(str(cif_path))
                _echo_info("[extract:multi] mmCIF model saved to %s", cif_path, level=1)
            _echo_info("[extract:multi] Single‑model active site model saved to %s", out_path, level=1)
    else:
        buf_models: List[str] = []
        for m, text in enumerate(model_texts, start=1):
            model_block = []
            model_block.append(f"MODEL     {m}\n")
            model_block.append(text)
            model_block.append("ENDMDL\n")
            buf_models.append("".join(model_block))
        out_path = args.output_pdb[0]
        Path(out_path).expanduser().parent.mkdir(parents=True, exist_ok=True)
        with open(out_path, "w") as fh:
            if output_templates[0] is not None:
                fh.write(INTERNAL_MODEL_IDS)
            for blk in buf_models:
                fh.write(blk)
            fh.write("END\n")
        outputs.append(out_path)
        cif_path = register_output_template_and_write_cif(
            out_path,
            output_templates[0] if output_templates else None,
            preserve_existing_companion=True,
        )
        if cif_path is not None:
            outputs.append(str(cif_path))
            _echo_info("[extract:multi] Multi-model mmCIF saved to %s", cif_path, level=1)
        _echo_info("[extract:multi] Multi‑MODEL active site model saved to %s", out_path, level=1)

    log_charge_summary("[extract:multi]", charge_summary)

    n_linkh = n_caps if args.add_linkh else 0

    if api:
        return {
            "outputs": outputs,
            "counts": model_counts,
            "charge_summary": charge_summary,
            "n_link_hydrogens": n_linkh,
            "uncapped_boundaries": _uncapped_boundary_records(uncapped_cuts),
        }
    else:
        return


class AS_Select(PDB.Select):
    """
    Biopython Select subclass that filters residues/atoms according to skip map.
    """
    def __init__(self, selected_ids: Set[Tuple], skip_map: Dict[Tuple, Set[str]]):
        self.ids = selected_ids
        self.skip = skip_map

    def accept_residue(self, residue):
        return residue.get_full_id() in self.ids

    def accept_atom(self, atom):
        fid = atom.get_parent().get_full_id()
        return atom.get_name() not in self.skip.get(fid, set())


#   Main driver (single or multi) — CLI or API

def extract(args: argparse.Namespace, api=False) -> Dict[str, Any]:
    """
    Run extraction with a pre-built argparse Namespace.

    The CLI entry point is the ``cli()`` Click command, which builds the
    Namespace and calls this function.  For programmatic use, build the
    Namespace manually or use :func:`extract_api`.

    Args
    ----
    args : argparse.Namespace
        Parsed arguments (required; use ``extract_api()`` for keyword API).
    api : bool
        If True, return a structured result dictionary; if False (CLI), return None.

    Returns
    -------
    dict | None
        When api=True, returns { 'outputs', 'counts', 'charge_summary', 'n_link_hydrogens',
        'uncapped_boundaries' }. Otherwise, None.
    """
    if args is None:
        raise TypeError(
            "extract() requires an argparse.Namespace; "
            "use the 'mlmm extract' CLI or extract_api() for keyword API."
        )

    # A Namespace without these fields selects by radius.
    for name, default in (("selection", "radius"), ("max_atoms", 500), ("min_atoms", 0)):
        if not hasattr(args, name):
            setattr(args, name, default)

    _mod_res = getattr(args, 'modified_residue', '') or ''
    amino_acids = amino_acids_with_modified_residues(_mod_res)
    if _mod_res:
        _echo_info("[extract] Modified residues added to amino acid list: %s", _mod_res)

    # Log extract options
    if args.selection == "rule":
        _echo_info("[extract] Options: selection=rule, max_atoms=%d, min_atoms=%d, "
                   "include_h2o=%s, add_linkh=%s, selected_resn='%s'",
                   args.max_atoms, args.min_atoms, args.include_h2o,
                   getattr(args, 'add_linkh', False),
                   getattr(args, 'selected_resn', ''))
    else:
        _echo_info("[extract] Options: radius=%.2f, radius_het2het=%.2f, "
                   "include_h2o=%s, exclude_backbone=%s, add_linkh=%s, "
                   "selected_resn='%s'",
                   args.radius, args.radius_het2het,
                   args.include_h2o, args.exclude_backbone,
                   getattr(args, 'add_linkh', False),
                   getattr(args, 'selected_resn', ''))

    if args.output_pdb is None:
        args.output_pdb = _default_extract_outputs(args.complex_pdb)
    args.output_pdb = [os.path.expanduser(path) for path in args.output_pdb]
    _guard_extract_output_paths(args, args.output_pdb)

    # Single-structure path
    if len(args.complex_pdb) == 1:
        complex_struct = load_structure(args.complex_pdb[0], "complex")

        # Resolve substrate residues from PDB path or residue-ID/name list
        substrate_residues = resolve_substrate_residues(complex_struct, args.substrate_pdb)
        substrate_ids = {r.get_full_id() for r in substrate_residues}
        _echo_info("[extract] Center residues matched: resseq %s",
                     [residue_auth_number(res) for res in substrate_residues])

        neutral_ids: Set[Tuple] = set()
        if args.selection == "rule":
            forced_ids = set()
            if getattr(args, "selected_resn", ""):
                forced_ids = {r.get_full_id() for r in resolve_substrate_residues(complex_struct, args.selected_resn)}
            selected_ids, skip_map, keep_ncap_ids, keep_ccap_ids, neutral_ids = _rule_single(
                complex_struct, substrate_residues, forced_ids, args, amino_acids=amino_acids,
            )
        else:
            selected_ids, backbone_contact_ids = select_residues(
                complex_struct, substrate_residues,
                args.radius, args.radius_het2het,
                args.include_h2o,
                args.exclude_backbone,
                amino_acids=amino_acids,
            )

            # Force-include residues via --selected-resn
            forced_ids = set()
            if getattr(args, "selected_resn", ""):
                forced_res = resolve_substrate_residues(complex_struct, args.selected_resn)
                forced_ids = {r.get_full_id() for r in forced_res}
                add_n = len(forced_ids - selected_ids)
                selected_ids |= forced_ids
                if add_n:
                    _echo_info("[extract] Force-include (--selected-resn): +%d residues.", add_n)

            # Terminal groups of centers, then backbone-contact context (if enabled)
            keep_ncap_ids, keep_ccap_ids = _center_terminal_caps(complex_struct, substrate_ids, amino_acids=amino_acids)
            if not args.exclude_backbone and backbone_contact_ids:
                kn, kc = augment_backbone_contact_neighbors(
                    complex_struct,
                    selected_ids,
                    backbone_contact_ids,
                    substrate_ids,
                    amino_acids=amino_acids,
                )
                keep_ncap_ids.update(kn)
                keep_ccap_ids.update(kc)

            # Ensure PRO's N-side neighbor is included (TER-aware)
            augment_proline_prev_neighbor(complex_struct, selected_ids, amino_acids=amino_acids)
            keep_ncap_ids |= _proline_terminal_ncaps(complex_struct, selected_ids, amino_acids=amino_acids)
            augment_disulfides(complex_struct, selected_ids)

            skip_map = mark_atoms_to_skip(
                complex_struct, selected_ids, substrate_ids,
                args.exclude_backbone,
                keep_ncap_ids,
                keep_ccap_ids,
                amino_acids=amino_acids,
            )

        # Atom counts
        raw = sum(len(complex_struct[f[1]][f[2]].child_dict[f[3]]) for f in selected_ids)
        _echo_info("[extract] Raw atoms: %d", raw, level=1)

        _report_truncated_centers(complex_struct, substrate_ids, skip_map, amino_acids=amino_acids)
        _report_emptied_forced(complex_struct, forced_ids, substrate_ids, skip_map)
        cap_coords, uncapped_cuts = _cap_boundaries(
            [complex_struct], [selected_ids], [skip_map], rule=args.selection == "rule",
        )
        _warn_uncapped_boundary_cuts(uncapped_cuts)
        _warn_missing_loop_termini(
            complex_struct,
            selected_ids,
            skip_map,
            amino_acids=amino_acids,
            tag="[extract]",
        )

        kept_atoms = sum(
            1 for fid in selected_ids
            for a in complex_struct[fid[1]][fid[2]].child_dict[fid[3]]
            if a.get_name() not in skip_map.get(fid, set())
        )
        _echo_info("[extract] Atoms after truncation: %d", kept_atoms, level=1)

        # Warn about non-standard residues that may be amino acids
        _bb_full = {"N", "CA", "C", "O"}
        for fid in selected_ids:
            res = complex_struct[fid[1]][fid[2]].child_dict[fid[3]]
            resname = standard_resname(res)
            if resname in amino_acids or resname in WATER_RES:
                continue
            if fid in substrate_ids:
                continue
            res_atoms = {a.get_name() for a in res}
            if _bb_full.issubset(res_atoms):
                auth_resseq = residue_auth_identity(res)[1]
                _echo_info(
                    "[extract] WARNING: Residue %s %s may be an amino acid "
                    "(has N, CA, C, O) but is not recognized as a standard residue name. "
                    "Backbone truncation was not applied. "
                    "Consider preparing the active site model manually.",
                    resname, auth_resseq,
                )

        # Charge summary (single model)
        charge_summary = compute_charge_summary(
            complex_struct, _ids_with_kept_atoms(complex_struct, selected_ids, skip_map),
            substrate_ids, getattr(args, "ligand_charge", None),
            keep_ncap_ids=keep_ncap_ids,
            keep_ccap_ids=keep_ccap_ids,
            neutral_ids=neutral_ids,
            amino_acids=amino_acids,
            explicit_charge_resnames=_explicit_modified_residue_names(getattr(args, "modified_residue", "")),
        )

        # Save structure (and optionally append link‑H block)
        io = PDB.PDBIO()
        io.set_structure(complex_struct)

        buf = _io.StringIO()
        io.save(buf, AS_Select(selected_ids, skip_map), preserve_atom_numbering=True)
        main_pdb_text = _restore_four_char_resnames(complex_struct, selected_ids, buf.getvalue())
        if getattr(complex_struct, "_mlmm_coordinate_template", None) is not None:
            main_pdb_text = INTERNAL_MODEL_IDS + main_pdb_text

        output_path = args.output_pdb[0]
        link_coords = cap_coords[0] if args.add_linkh else []
        output_template = template_from_selected_structure(
            complex_struct, selected_ids, skip_map, link_coordinates=link_coords,
        )
        _guard_extract_companions(args, [output_template])
        Path(output_path).expanduser().parent.mkdir(parents=True, exist_ok=True)
        outputs: List[str] = []

        if args.add_linkh:
            _echo_info("[extract] Link-H to add: %d", len(link_coords))

            lines = [ln for ln in main_pdb_text.splitlines() if ln.strip() != "END"]
            if lines and lines[-1].strip() == "TER":
                pass
            main_no_end = "\n".join(lines)
            if not main_no_end.endswith("\n"):
                main_no_end += "\n"

            final_parts = [main_no_end]
            if link_coords:
                final_parts.append("TER\n")
                start_serial = _max_serial_from_pdb_text(main_no_end)
                final_parts.append(_format_linkH_block(link_coords, start_serial))
            final_parts.append("END\n")

            with open(output_path, "w") as fh:
                fh.write("".join(final_parts))
            _echo_info("[extract] Binding-Pocket (Active Site) + link-H saved to %s", output_path, level=1)
            outputs.append(output_path)
        else:
            with open(output_path, "w") as fh:
                fh.write(main_pdb_text)
            _echo_info("[extract] Binding-Pocket (Active Site) saved to %s", output_path, level=1)
            outputs.append(output_path)

        cif_path = register_output_template_and_write_cif(
            output_path, output_template, preserve_existing_companion=True,
        )
        if cif_path is not None:
            outputs.append(str(cif_path))
            _echo_info("[extract] mmCIF active-site model saved to %s", cif_path, level=1)

        log_charge_summary("[extract]", charge_summary)

        n_linkh = len(link_coords) if args.add_linkh else 0

        if api:
            return {
                "outputs": outputs,
                "counts": [{"raw_atoms": raw, "kept_atoms": kept_atoms}],
                "charge_summary": charge_summary,
                "n_link_hydrogens": n_linkh,
                "uncapped_boundaries": _uncapped_boundary_records(uncapped_cuts),
            }
        else:
            return

    # Multi-structure path
    return extract_multi(args, api=api, amino_acids=amino_acids)


def extract_api(complex_pdb: List[str],
                   center: str,
                   output: Optional[List[str]] = None,
                   radius: Optional[float] = None,
                   radius_het2het: Optional[float] = None,
                   include_h2o: bool = True,
                   exclude_backbone: Optional[bool] = None,
                   add_linkh: bool = False,
                   selected_resn: str = "",
                   modified_residue: str = "",
                   ligand_charge: Optional[float | str | Dict[str, float]] = None,
                   verbose: bool = False,
                   selection: Optional[str] = None,
                   max_atoms: int = 500,
                   min_atoms: int = 0) -> Dict[str, Any]:
    """
    Convenience API for programmatic use.

    Args
    ----
    complex_pdb : list[str]
        Input PDB/mmCIF path(s). len==1 → single, len>1 → multi.
    center : str
        Extraction centers: a PDB/mmCIF path, residue IDs such as 'A:123,456',
        residue names such as 'GPP,SAM', or chain-qualified names such as 'A:SAM'.
    output : list[str] | None
        Output path(s): one path for multi‑MODEL PDB, or N paths for per‑file outputs.
        If None, defaults to ['pocket.pdb'].
    radius : float | None
        Atom–atom cutoff (Å) for inclusion around center atoms (2.6 when None). Zero disables this search.
    radius_het2het : float | None
        Independent hetero‑hetero cutoff (Å), excluding C, H, and D (0 when None).
    include_h2o : bool
        Include waters in the selection.
    exclude_backbone : bool | None
        Remove main-chain atoms from amino acids (False when None). Retain proline rings, ACE caps, and the
        main chain between peptide-bonded extraction centers.
    add_linkh : bool
        Add link‑H atoms for cut bonds (carbon‑only) and append as HL/LKH HETATM records.
    selected_resn : str
        Additional residues to force‑include without radius expansion (comma/space separated).
    modified_residue : str
        Comma-separated residue names with integer charges to treat as amino
        acids for backbone truncation and charge assignment. A known catalog
        residue may omit its charge. E.g. ``'HD1:0,SEP'``.
    ligand_charge : float | str | dict[str,float] | None
        Either a total charge (float/str) for unknown residues (prefer unknown substrate),
        or a mapping like {'GPP': -3, 'SAM': -1}. In mapping mode, other unknown residues remain 0.
    verbose : bool
        Retained for API compatibility; output follows the global verbosity context.
    selection : str | None
        'radius' or 'rule'. When None: 'radius' if radius, radius_het2het or exclude_backbone is given,
        otherwise 'rule'. With 'rule', these three are not used.
    max_atoms, min_atoms : int
        Atom range of the model for selection='rule' (link H included with add_linkh).

    Returns
    -------
    dict
        Same structure as `extract(..., api=True)`.
    """
    if not complex_pdb:
        raise ValueError("complex_pdb must list at least one input structure.")
    if not output:
        output = ['pocket.pdb']
    if selection is None:
        by_radius = any(value is not None for value in (radius, radius_het2het, exclude_backbone))
        selection = "radius" if by_radius else "rule"
    if selection not in ("radius", "rule"):
        raise ValueError(f"selection must be 'radius' or 'rule', not {selection!r}")
    if selection == "rule" and min_atoms > max_atoms:
        raise ValueError(f"min_atoms {min_atoms} is larger than max_atoms {max_atoms}")
    ns = argparse.Namespace(
        complex_pdb=complex_pdb,
        substrate_pdb=center,
        output_pdb=output,
        radius=2.6 if radius is None else radius,
        radius_het2het=0.0 if radius_het2het is None else radius_het2het,
        include_h2o=include_h2o,
        exclude_backbone=bool(exclude_backbone),
        add_linkh=add_linkh,
        selected_resn=selected_resn,
        modified_residue=modified_residue,
        ligand_charge=ligand_charge,
        verbose=verbose,
        selection=selection,
        max_atoms=max_atoms,
        min_atoms=min_atoms,
    )
    return extract(ns, api=True)

cli.callback = completion_guard(cli.callback)
