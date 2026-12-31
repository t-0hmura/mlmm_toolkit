"""
ML/MM staged internal-coordinate scan with harmonic restraints.

Example:
    mlmm scan -i pocket.pdb --parm real.parm7 --model-pdb ml_region.pdb -q 0 --scan-lists "[(12,45,2.20)]"

For detailed documentation, see: docs/scan.md
"""

from __future__ import annotations

from mlmm.core.plotting import add_plot_option

from mlmm.cli.completion import completion_guard, record_completion

from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import gc
import ast
import logging
import math
import re
import shutil
import sys
import tempfile
import textwrap

logger = logging.getLogger(__name__)

import click
from mlmm.core.output import emit
import numpy as np
import time
import torch

from pysisyphus.helpers import geom_loader
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.constants import BOHR2ANG, ANG2BOHR

from mlmm.backends.mlmm_calc import mlmm
from mlmm.core.defaults import (
    BIAS_KW as _BIAS_KW_DEFAULT,
    BOND_KW as _BOND_KW_DEFAULT,
    GEOM_KW_DEFAULT,
    OUT_DIR_SCAN,
    THRESH_CHOICES,
)
from mlmm.workflows.opt import (
    GEOM_KW as _OPT_GEOM_KW,
    CALC_KW as _OPT_CALC_KW,
    OPT_BASE_KW as _OPT_BASE_KW,
    LBFGS_KW as _OPT_LBFGS_KW,
    RFO_KW as _OPT_RFO_KW,
    _parse_freeze_atoms,
    _normalize_geom_freeze,
)
from mlmm.workflows.restraints import HarmonicBiasCalculator
from mlmm.workflows.scan_common import (
    OutputCollisionError,
    make_scan_rfo,
    normalize_scan_opt_mode,
)
from mlmm.workflows.opt import _convert_yaml_layer_atoms_1to0
from mlmm.workflows._outcomes import optimizer_converged_bit
from mlmm.workflows.charge_prep import resolve_charge_spin_or_raise
from mlmm.core.utils import (
    apply_ref_pdb_override,
    apply_layer_freeze_constraints,
    convert_xyz_to_pdb,
    set_convert_file_enabled,
    apply_yaml_overrides,
    pretty_block,
    resolve_shared_optimizer_keys,
    strip_inherited_keys,
    yaml_section_has_key,
    filter_calc_for_echo,
    format_freeze_atoms_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    merge_freeze_atom_indices,
    prepare_input_structure,
    reject_altloc_integer_indices,
    load_pdb_atom_metadata,
    parse_scan_list_triples,
    parse_scan_list_quads,
    parse_scan_spec_stages,
    parse_scan_spec_quads,
    _load_scan_spec_root,
    is_scan_spec_file,
    PDB_ATOM_META_HEADER,
    format_pdb_atom_metadata,
    parse_indices_string,
    resolve_ml_layer_assignment,
    snapshot_geometry,
    echo_resolved_device,
    unbiased_energy_hartree,
    optimizer_terminal_status,
    optional_positive_int,
)
from mlmm.domain.scan_coordinates import (
    coordinate_atoms,
    coordinate_delta,
    coordinate_kind,
    coordinate_step_cap,
    coordinate_target,
    coordinate_unit,
    coordinate_value,
    format_coordinate,
)
from mlmm.domain.bond_changes import compare_structures, summarize_changes
from mlmm.cli.common_options import (
    add_ml_charge_spin_options,
    add_ml_layer_detection_options,
    add_print_every_option,
    add_precision_option, add_compile_option, add_backend_model_option, add_embedcharge_hessian_option, add_calc_file_option,
    add_workers_options,
    add_deterministic_option, add_allow_charge_mult_mismatch_option,
)
from mlmm.cli.common_options import add_dft_calculator_options
from mlmm.cli.decorators import load_merged_yaml_cfg, make_is_param_explicit, render_cli_exception


# Defaults (merge order: defaults ← YAML ← CLI)

# Geometry handling (Cartesian recommended for scans)
GEOM_KW: Dict[str, Any] = deepcopy(_OPT_GEOM_KW)

# ML/MM calculator defaults (shared with opt/path_*)
CALC_KW: Dict[str, Any] = deepcopy(_OPT_CALC_KW)

# Optimizer base (convergence, dumping, etc.)
OPT_BASE_KW: Dict[str, Any] = deepcopy(_OPT_BASE_KW)
OPT_BASE_KW.update({
    "out_dir": OUT_DIR_SCAN,
})

# LBFGS specifics
LBFGS_KW: Dict[str, Any] = deepcopy(_OPT_LBFGS_KW)
LBFGS_KW.update({
    "out_dir": OUT_DIR_SCAN,
})

# RFO specifics (--opt-mode hess)
RFO_KW: Dict[str, Any] = deepcopy(_OPT_RFO_KW)
RFO_KW.update({
    "out_dir": OUT_DIR_SCAN,
})

# Bias (harmonic well) defaults; can be overridden via YAML: section "bias"
BIAS_KW: Dict[str, Any] = deepcopy(_BIAS_KW_DEFAULT)

# Bond-change detection (as in path_search)
BOND_KW: Dict[str, Any] = deepcopy(_BOND_KW_DEFAULT)


def _coords3d_to_xyz_string(geom, energy: Optional[float] = None) -> str:
    s = geom.as_xyz()
    lines = s.splitlines()
    if energy is not None and len(lines) >= 2 and lines[0].strip().isdigit():
        lines[1] = f"{energy:.12f}" if math.isfinite(float(energy)) else ""
        s = "\n".join(lines)
    if not s.endswith("\n"):
        s += "\n"
    return s


def _schedule_for_stage(
    coords_bohr: np.ndarray,
    tuples: List[Tuple[Any, ...]],
    max_step_size_ang: float,
    max_angle_step_deg: float = 5.0,
    max_dihedral_step_deg: float = 10.0,
    *,
    other_leg: Optional[List[Tuple[Any, ...]]] = None,
) -> Tuple[int, List[float], List[float], List[float]]:
    r0 = [coordinate_value(coords_bohr, entry) for entry in tuples]
    rT = [coordinate_target(entry) for entry in tuples]
    deltas = [coordinate_delta(coordinate_kind(entry), target, initial)
              for entry, initial, target in zip(tuples, r0, rT)]
    intervals = []
    if other_leg is not None:
        for index, (entry, other) in enumerate(zip(tuples, other_leg)):
            if coordinate_kind(entry) == "dihedral":
                low, high = sorted((rT[index], coordinate_target(other)))
                if not low <= r0[index] <= high:
                    midpoint = 0.5 * low + 0.5 * high
                    r0[index] = midpoint + coordinate_delta("dihedral", r0[index], midpoint)
                deltas[index] = rT[index] - r0[index]
    for entry, delta in zip(tuples, deltas):
        cap = coordinate_step_cap(
            coordinate_kind(entry), max_step_size_ang,
            max_angle_step_deg, max_dihedral_step_deg,
        )
        if cap <= 0.0:
            raise click.BadParameter("All scan step-size limits must be > 0.")
        intervals.append(int(math.ceil(abs(delta) / cap)))
    N = max(intervals, default=0)
    if N == 0:
        return 0, r0, rT, [0.0] * len(tuples)
    step_widths = [d / N for d in deltas]
    return N, r0, rT, step_widths



def _has_bond_change(x, y, bond_cfg: Dict[str, Any]) -> Tuple[bool, str]:
    """
    Return for covalent bonds forming/breaking between `x` and `y`.
    """
    res = compare_structures(
        x, y,
        device=bond_cfg.get("device", "cuda"),
        bond_factor=float(bond_cfg.get("bond_factor", 1.20)),
        margin_fraction=float(bond_cfg.get("margin_fraction", 0.05)),
        delta_fraction=float(bond_cfg.get("delta_fraction", 0.05)),
        metal_delta_fraction=float(bond_cfg.get("metal_delta_fraction", 0.40)),
    )
    formed = len(getattr(res, "formed_covalent", [])) > 0
    broken = len(getattr(res, "broken_covalent", [])) > 0
    summary = summarize_changes(x, res, one_based=True)
    return (formed or broken), summary


def _snapshot_geometry(g) -> Any:
    """Create an independent pysisyphus Geometry snapshot from the given Geometry."""
    return snapshot_geometry(g, coord_type_default="cart")


@click.command(
    help="Internal-coordinate scan with harmonic restraints and relaxation (ML/MM).",
    context_settings={
        "help_option_names": ["-h", "--help"],
        "ignore_unknown_options": True,
        "allow_extra_args": True,
    },
)
@click.option(
    "-i", "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help=("Full-system PDB/mmCIF, or XYZ with --ref-pdb, used by the ML/MM "
          "calculator."),
)
@click.option(
    "--parm7",
    "--parm",
    "real_parm7",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Amber parm7 topology covering the entire enzyme complex.",
)
@click.option(
    "--model-pdb",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=False,
    help="PDB or mmCIF selection of ML-region atoms, without link H. "
         "--detect-layer still reads valid "
         "movable/frozen MM B-factors.",
)
@click.option(
    "--model-indices",
    "model_indices_str",
    type=str,
    default=None,
    show_default=False,
    help="Comma-separated atom indices for the ML region (ranges allowed like 1-5). "
         "Used when --model-pdb is omitted.",
)
@click.option(
    "--freeze-atoms",
    "freeze_atoms_cli",
    type=str,
    default=None,
    show_default=False,
    help="Comma-separated 1-based atom indices to freeze (e.g., '1,3,5').",
)
@click.option(
    "--movable-cutoff",
    "movable_cutoff",
    type=float,
    default=None,
    show_default="use freeze_atoms",
    help="Distance cutoff (Å) from ML region for movable MM atoms. MM atoms beyond this are frozen. "
         "Providing --movable-cutoff disables --detect-layer.",
)
@click.option(
    "-s", "--scan-lists",
    "scan_lists_raw",
    type=str,
    multiple=True,
    required=False,
    help="Distance targets (i,j,target), or scan ranges: distance (i,j,low,high), "
         "angle (i,j,k,low,high), or dihedral (i,j,k,l,low,high). "
         "Multiple inline literals define sequential stages.",
)
@click.option(
    "--target-mode", is_flag=True, default=False, show_default=True, hidden=True
)
@click.option("--one-based/--zero-based", "one_based", default=True, show_default=True,
              help="Interpret atom indices in --scan-lists as 1-based or 0-based.")
@click.option("--max-step-size", type=float, default=0.20, show_default=True,
              help="Maximum scanned distance change per step [Å].")
@click.option("--max-angle-step-size", type=click.FloatRange(min=0.0, min_open=True), default=5.0, show_default=True,
              help="Maximum scanned angle change per step [degree].")
@click.option("--max-dihedral-step-size", type=click.FloatRange(min=0.0, min_open=True), default=10.0, show_default=True,
              help="Maximum scanned dihedral change per step [degree].")
@click.option("--restraint-k", "--bias-k", "bias_k", type=float, default=None, show_default="300.0",
              help=(
                  "Restraint strength k [eV/Å^2 for distances; eV/rad^2 for angles]. "
                  "YAML bias.k applies when this option is omitted."
              ))
@click.option(
    "--max-cycles",
    type=click.IntRange(min=1),
    default=None,
    show_default="100000",
    hidden=True,
    help="Alias of --relax-max-cycles.",
)
@click.option(
    "--relax-max-cycles",
    type=click.IntRange(min=1),
    default=None,
    show_default="100000",
    help="Maximum optimizer cycles per biased step and per (pre|end)opt stage.",
)
@click.option(
    "--opt-mode",
    type=click.Choice(["grad", "hess"], case_sensitive=False),
    default="grad",
    show_default=True,
    help="Relaxation mode: grad (=LBFGS) or hess (=RFO).",
)
@click.option(
    "--dump/--no-dump",
    "dump",
    default=False,
    show_default=True,
    help="Write per-step optimizer trajectory files. "
         "scan_trj.xyz is always written. scan.pdb requires --convert-files.",
)
@click.option("-o", "--out-dir", type=str, default=OUT_DIR_SCAN, show_default=True,
              help="Base output directory.")
@click.option(
    "--thresh",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default=None,
    show_default="gau",
    help="Convergence preset for relaxations.",
)
@click.option(
    "--config",
    "config_yaml",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Base YAML configuration file applied before explicit CLI options.",
)
@click.option(
    "--ref-pdb",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Reference PDB topology to use when --input is XYZ (keeps XYZ coordinates).",
)
@click.option(
    "--preopt/--no-preopt",
    "preopt",
    default=False,
    show_default=True,
    help="Pre-optimize initial structure without bias before the scan.",
)
@click.option(
    "--endopt/--no-endopt",
    "endopt",
    default=False,
    show_default=True,
    help="After each stage, run an additional unbiased optimization of the stage result.",
)
@click.option(
    "--dry-run/--no-dry-run",
    "dry_run",
    default=False,
    show_default=True,
    help=(
        "Resolve and validate options (input, charge/spin, "
        "--scan-lists parse) and print the planned scan, then exit "
        "without running any optimization."
    ),
)
@click.option(
    "--convert-files/--no-convert-files",
    "convert_files",
    default=True,
    show_default=True,
    help="Convert XYZ/TRJ outputs into PDB companions based on the input format.",
)
@click.option(
    "-b", "--backend",
    type=click.Choice(["uma", "orb", "mace", "aimnet2", "dft"]),
    default=None,
    show_default="uma",
    help="High-level backend for the ONIOM model region.",
)
@click.option(
    "--embedcharge/--no-embedcharge",
    "embedcharge",
    default=False,
    show_default=True,
    help="Enable electrostatic embedding: native MACE-POLAR, xTB correction for other MLIPs, or native PySCF point charges for dft.",
)
@click.option(
    "--embedcharge-cutoff",
    "embedcharge_cutoff",
    type=float,
    default=None,
    show_default="none",
    help="Distance cutoff (Å) from the ML region for the embedded MM point charges, measured on the -i PDB (or the --ref-pdb structure when given) so that all states share one point-charge set. A cutoff lowers the cost, but the default (none: every MM atom except those one or two bonds from the ML region) is the correct electrostatic embedding and is recommended.",
)
@click.option(
    "--link-atom-method",
    "link_atom_method",
    type=click.Choice(["scaled", "fixed"], case_sensitive=False),
    default=None,
    show_default="scaled",
    help="Link-atom position mode: scaled (g-factor) or fixed (1.09/1.01 Å).",
)
@click.option(
    "--mm-backend",
    "mm_backend",
    type=click.Choice(["hessian_ff", "openmm"], case_sensitive=False),
    default=None,
    show_default="hessian_ff",
    help="MM backend: 'hessian_ff' (the MM engine bundled with mlmm-toolkit; default) or 'openmm'. hessian_ff computes the MM Hessian analytically; openmm uses finite differences.",
)
@click.option(
    "--openmm-cpu-fp64/--no-openmm-cpu-fp64",
    "openmm_cpu_fp64",
    default=None,
    show_default="no-openmm-cpu-fp64",
    help="When using '--mm-backend openmm' on CPU, switch to OpenMM's double-precision Reference platform instead of the single-precision CPU platform.",
)
@click.option(
    "--cmap/--no-cmap",
    "use_cmap",
    default=None,
    show_default="cmap",
    help="Preserve CMAP terms in both real and model MM layers when present in parm7.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json to the output directory.",
)
@add_ml_layer_detection_options()
@add_ml_charge_spin_options()
@add_print_every_option()
@add_precision_option()
@add_compile_option()
@add_workers_options()
@add_backend_model_option()
@add_embedcharge_hessian_option()
@add_calc_file_option()
@add_deterministic_option()
@add_allow_charge_mult_mismatch_option()
@add_dft_calculator_options()
@add_plot_option()
@click.pass_context
def cli(
    ctx: click.Context,
    input_path: Path,
    real_parm7: Path,
    model_pdb: Optional[Path],
    model_indices_str: Optional[str],
    model_indices_one_based: bool,
    detect_layer: bool,
    charge: Optional[int],
    ligand_charge: Optional[str],
    spin: Optional[int],
    freeze_atoms_cli: Optional[str],
    movable_cutoff: Optional[float],
    scan_lists_raw: Sequence[str],
    target_mode: bool,
    one_based: bool,
    max_step_size: float,
    max_angle_step_size: float,
    max_dihedral_step_size: float,
    bias_k: Optional[float],
    max_cycles: int,
    relax_max_cycles: Optional[int],
    opt_mode: str,
    dump: bool,
    out_dir: str,
    thresh: Optional[str],
    config_yaml: Optional[Path],
    ref_pdb: Optional[Path],
    preopt: bool,
    endopt: bool,
    dry_run: bool,
    convert_files: bool,
    backend: Optional[str],
    embedcharge: bool,
    embedcharge_cutoff: Optional[float],
    embedcharge_hessian: Optional[str],
    link_atom_method: Optional[str],
    mm_backend: Optional[str],
    openmm_cpu_fp64: Optional[bool],
    use_cmap: Optional[bool],
    out_json: bool,
    print_every: Optional[int],
    precision: Optional[str],
    compile_model: Optional[bool],
    workers: Optional[int],
    workers_per_node: Optional[int],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
) -> None:
    from mlmm.core.utils import (
        collect_option_values,
        current_cli_args,
        reject_option_like_extra_args,
    )

    _argv = current_cli_args(ctx)

    reject_option_like_extra_args(
        ctx.args,
        allowed_values=collect_option_values(_argv, ("-s", "--scan-lists")),
        consumed_values=scan_lists_raw,
    )
    _is_param_explicit = make_is_param_explicit(ctx)

    set_convert_file_enabled(convert_files)
    time_start = time.perf_counter()
    yaml_cfg, _ = load_merged_yaml_cfg(config_yaml)
    from mlmm.cli.decorators import resolve_model_indices_setting
    model_indices_str, model_indices_one_based = resolve_model_indices_setting(
        ctx, yaml_cfg, model_indices_str, model_indices_one_based
    )

    if (
        max_cycles is not None
        and relax_max_cycles is not None
        and int(max_cycles) != int(relax_max_cycles)
    ):
        raise click.BadParameter("--max-cycles and --relax-max-cycles conflict.")
    if relax_max_cycles is not None:
        max_cycles = int(relax_max_cycles)
    max_cycles = optional_positive_int(max_cycles, "--relax-max-cycles")
    # Validate input format: PDB/mmCIF directly, or XYZ with --ref-pdb.
    suffix = input_path.suffix.lower()
    if suffix not in (".pdb", ".cif", ".mmcif", ".xyz"):
        click.echo("ERROR: --input must be a PDB, mmCIF, or XYZ file.", err=True)
        sys.exit(2)
    if suffix == ".xyz" and ref_pdb is None:
        click.echo("ERROR: --ref-pdb is required when --input is an XYZ file.", err=True)
        sys.exit(2)

    try:
        with prepare_input_structure(input_path) as prepared_input:
            try:
                apply_ref_pdb_override(prepared_input, ref_pdb)
            except click.BadParameter as e:
                click.echo(f"ERROR: {e}", err=True)
                sys.exit(2)
            geom_input_path = prepared_input.geom_path
            source_path = prepared_input.source_path
            try:
                freeze_atoms_list = _parse_freeze_atoms(freeze_atoms_cli)
            except click.BadParameter as e:
                click.echo(f"ERROR: {e}", err=True)
                sys.exit(2)

            model_indices: Optional[List[int]] = None
            if model_indices_str:
                try:
                    model_indices = parse_indices_string(model_indices_str, one_based=model_indices_one_based)
                    reject_altloc_integer_indices(
                        prepared_input,
                        model_indices,
                        option_name="--model-indices / calc.model_indices",
                    )
                except click.BadParameter as e:
                    click.echo(f"ERROR: {e}", err=True)
                    sys.exit(2)

            geom_cfg = dict(GEOM_KW)
            calc_cfg = dict(CALC_KW)
            opt_cfg = dict(OPT_BASE_KW)
            lbfgs_cfg = dict(LBFGS_KW)
            rfo_cfg = dict(RFO_KW)
            bias_cfg = dict(BIAS_KW)
            bond_cfg = dict(BOND_KW)
            sopt_kind = normalize_scan_opt_mode(opt_mode)

            apply_yaml_overrides(
                yaml_cfg,
                [
                    (geom_cfg, (("geom",),)),
                    (calc_cfg, (("calc",), ("mlmm",))),
                    (opt_cfg, (("opt",),)),
                    (lbfgs_cfg, (("lbfgs",), ("opt", "lbfgs"))),
                    (rfo_cfg, (("rfo",), ("opt", "rfo"))),
                    (bias_cfg, (("bias",),)),
                    (bond_cfg, (("bond",),)),
                ],
            )
            detect_layer_effective = (
                bool(detect_layer)
                if _is_param_explicit("detect_layer")
                else bool(calc_cfg.get("use_bfactor_layers", True))
            )
            charge, spin = resolve_charge_spin_or_raise(
                prepared_input, charge, spin,
                ligand_charge=ligand_charge, prefix="[scan]",
                model_pdb=model_pdb,
                model_indices_spec=model_indices_str,
                detect_layer=detect_layer_effective,
                yaml_cfg=yaml_cfg,
            )

            try:
                geom_freeze = _normalize_geom_freeze(geom_cfg.get("freeze_atoms"))
            except click.BadParameter as e:
                click.echo(f"ERROR: {e}", err=True)
                sys.exit(2)
            geom_cfg["freeze_atoms"] = geom_freeze
            _convert_yaml_layer_atoms_1to0(calc_cfg)
            if freeze_atoms_list:
                merge_freeze_atom_indices(geom_cfg, freeze_atoms_list)
            try:
                reject_altloc_integer_indices(
                    prepared_input,
                    geom_cfg.get("freeze_atoms"),
                    option_name="--freeze-atoms / geom.freeze_atoms",
                )
            except click.BadParameter as e:
                click.echo(f"ERROR: {e}", err=True)
                sys.exit(2)
            freeze_atoms_final = list(geom_cfg.get("freeze_atoms") or [])
            calc_cfg["freeze_atoms"] = freeze_atoms_final

            if _is_param_explicit("out_dir"):
                opt_cfg["out_dir"] = out_dir
            # Per-step optimizer dumps are off for a scan unless the user asks: an
            # unconditional False made `--dump` a silent no-op on this command.
            opt_cfg["dump"] = False
            if _is_param_explicit("dump"):
                opt_cfg["dump"] = bool(dump)
            # Honor the documented precedence defaults < --config YAML < CLI:
            # only override the (already YAML-merged) max_cycles when the user
            # explicitly passed --max-cycles or --relax-max-cycles. Mirrors
            # opt.py's _is_param_explicit gating; an unconditional assignment
            # here silently clobbered the --config YAML tier.
            cli_opt_keys = set()
            if _is_param_explicit("max_cycles") or relax_max_cycles is not None:
                opt_cfg["max_cycles"] = max_cycles
                cli_opt_keys.add("max_cycles")
            if thresh is not None:
                opt_cfg["thresh"] = str(thresh)
                cli_opt_keys.add("thresh")
            if _is_param_explicit("print_every") and print_every is not None:
                opt_cfg["print_every"] = int(print_every)
                cli_opt_keys.add("print_every")
            sopt_cfg = lbfgs_cfg if sopt_kind == "lbfgs" else rfo_cfg
            sopt_defaults = LBFGS_KW if sopt_kind == "lbfgs" else RFO_KW
            sopt_paths = ((sopt_kind,), ("opt", sopt_kind))
            resolve_shared_optimizer_keys(
                opt_cfg,
                sopt_cfg,
                sopt_defaults,
                downstream_section=sopt_kind,
                opt_explicit={
                    key for key in opt_cfg
                    if yaml_section_has_key(yaml_cfg, (("opt",),), key)
                } | cli_opt_keys,
                downstream_explicit={
                    key for key in sopt_defaults
                    if yaml_section_has_key(yaml_cfg, sopt_paths, key)
                },
                skip=("dump", "out_dir", "prefix"),
            )

            if bias_k is not None:
                bias_cfg["k"] = float(bias_k)

            out_dir_path = Path(opt_cfg["out_dir"]).resolve()
            cli_scan_values = collect_option_values(
                _argv, ("-s", "--scan-lists")
            )
            spec_path = (
                Path(cli_scan_values[0])
                if len(cli_scan_values) == 1
                and is_scan_spec_file(cli_scan_values[0])
                else None
            )

            calc_cfg["model_charge"] = int(charge)
            calc_cfg["model_mult"] = int(spin)
            calc_cfg["input_pdb"] = str(source_path)
            calc_cfg["real_parm7"] = str(real_parm7)
            if backend is not None:
                calc_cfg["backend"] = str(backend).lower()
            from mlmm.backends import apply_precision_to_calc_cfg
            # Always run so a YAML-set workers>1 also gets the analytical-Hessian guard.
            from mlmm.backends import apply_workers_to_calc_cfg
            apply_workers_to_calc_cfg(calc_cfg, workers, workers_per_node)
            from mlmm.backends import apply_backend_model_to_calc_cfg
            # Unconditional: also pops a raw backend_model token from a --config YAML.
            apply_backend_model_to_calc_cfg(calc_cfg, backend_model)
            # --calc-file overrides --backend with a user ASE Calculator (custom backend).
            from mlmm.backends import apply_calc_file_to_calc_cfg
            apply_calc_file_to_calc_cfg(calc_cfg, calc_file, calc_factory)
            # Unconditional: also dispatches a --config YAML calc.precision
            # after the final backend has been selected.
            apply_precision_to_calc_cfg(calc_cfg, precision)
            from mlmm.core.compile_policy import apply_compile_option
            apply_compile_option(calc_cfg, compile_model)
            if _is_param_explicit("embedcharge"):
                calc_cfg["embedcharge"] = bool(embedcharge)
            if _is_param_explicit("embedcharge_cutoff"):
                calc_cfg["embedcharge_cutoff"] = embedcharge_cutoff
            if embedcharge_hessian is not None:
                calc_cfg["embedcharge_hessian"] = embedcharge_hessian.lower()
            if link_atom_method is not None:
                calc_cfg["link_atom_method"] = str(link_atom_method).lower()
            if mm_backend is not None:
                calc_cfg["mm_backend"] = str(mm_backend).lower()
            if openmm_cpu_fp64 is not None:
                calc_cfg["openmm_cpu_fp64"] = bool(openmm_cpu_fp64)
            if use_cmap is not None:
                calc_cfg["use_cmap"] = use_cmap
            from mlmm.core.dft_settings import finalize_dft_calculator_config
            finalize_dft_calculator_config(
                ctx, calc_cfg, output_dir=out_dir_path
            )

            # --dry-run writes nothing under out_dir, so layer files go to a scratch dir.
            layer_scratch = (
                tempfile.TemporaryDirectory(prefix="mlmm_scan_dry_run_")
                if dry_run
                else None
            )
            try:
                model_pdb_path, layer_info = resolve_ml_layer_assignment(
                    source_path=source_path,
                    out_dir_path=(
                        Path(layer_scratch.name)
                        if layer_scratch is not None
                        else out_dir_path
                    ),
                    collision_out_dir=out_dir_path,
                    model_pdb=model_pdb,
                    model_indices=model_indices,
                    detect_layer=detect_layer_effective,
                    hess_cutoff=calc_cfg.get("hess_cutoff"),
                    movable_cutoff=movable_cutoff,
                    calc_cfg=calc_cfg,
                    protected_inputs=(
                        input_path,
                        source_path,
                        geom_input_path,
                        real_parm7,
                        model_pdb,
                        ref_pdb,
                        spec_path,
                        config_yaml,
                        (
                            Path(calc_cfg["calc_file"])
                            if calc_cfg.get("calc_file")
                            else None
                        ),
                    ),
                )
            except click.ClickException as e:
                click.echo(f"ERROR: {e.message}", err=True)
                sys.exit(e.exit_code)

            freeze_atoms_final = apply_layer_freeze_constraints(
                geom_cfg,
                calc_cfg,
                layer_info,
                echo_fn=click.echo,
            )

            for key in ("input_pdb", "real_parm7", "model_pdb", "mm_fd_dir"):
                val = calc_cfg.get(key)
                if val:
                    calc_cfg[key] = str(Path(val).expanduser().resolve())
            echo_geom = format_freeze_atoms_for_echo(geom_cfg, key="freeze_atoms")
            echo_calc = format_freeze_atoms_for_echo(filter_calc_for_echo(calc_cfg), key="freeze_atoms")
            echo_opt = strip_inherited_keys({**opt_cfg, "out_dir": str(out_dir_path)}, OPT_BASE_KW, mode="same")
            # Show only optimizer-specific settings, not inherited from opt_cfg
            echo_sopt = strip_inherited_keys(sopt_cfg, opt_cfg)
            click.echo(pretty_block("geom", echo_geom))
            click.echo(pretty_block("calc", echo_calc))
            click.echo(pretty_block("opt", echo_opt))
            click.echo(pretty_block(sopt_kind, echo_sopt))
            click.echo(pretty_block("bias", bias_cfg))
            click.echo(pretty_block("bond", bond_cfg))

            pdb_atom_meta: List[Dict[str, Any]] = []
            if source_path.suffix.lower() == ".pdb":
                pdb_atom_meta = load_pdb_atom_metadata(source_path)

            if not cli_scan_values:
                raise click.BadParameter("--scan-lists is required.")

            stages: List[List[Tuple[Any, ...]]]
            scan_one_based = bool(one_based)
            scan_source = "--scan-lists"
            _bidir_reset_before: set = set()
            _bidir_snapshot_before: set = set()
            spec_root = _load_scan_spec_root(spec_path) if spec_path is not None else None
            try:
                distance_targets = all(
                    not is_scan_spec_file(value)
                    and all(len(entry) == 3 for entry in ast.literal_eval(value))
                    for value in cli_scan_values
                )
            except Exception:
                distance_targets = True
            if target_mode or distance_targets or (spec_root is not None and "stages" in spec_root):
                if spec_path is not None:
                    (
                        stages,
                        scan_one_based,
                        _bidir_snapshot_before,
                        _bidir_reset_before,
                    ) = parse_scan_spec_stages(
                        spec_path,
                        one_based_default=one_based,
                        atom_meta=pdb_atom_meta,
                        option_name="--scan-lists",
                        return_bidirectional_markers=True,
                        forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                        altloc_source=prepared_input.display_path,
                    )
                    scan_source = f"--scan-lists ({spec_path})"
                else:
                    stages = []
                    for idx, raw in enumerate(cli_scan_values, start=1):
                        parsed, _ = parse_scan_list_triples(
                            raw, one_based=scan_one_based, atom_meta=pdb_atom_meta,
                            option_name=f"--scan-lists #{idx}",
                            forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                            altloc_source=prepared_input.display_path,
                        )
                        stages.append(parsed)
            else:
                stages = []
                raw_values = list(cli_scan_values)
                for idx, raw in enumerate(raw_values, start=1):
                    if is_scan_spec_file(raw):
                        root = _load_scan_spec_root(Path(raw))
                        pairs = root.get("pairs")
                        expected_len = len(pairs) if isinstance(pairs, (list, tuple)) else 0
                        parsed, _, scan_one_based = parse_scan_spec_quads(
                            Path(raw), expected_len=expected_len,
                            one_based_default=one_based, atom_meta=pdb_atom_meta,
                            option_name="--scan-lists",
                            forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                            altloc_source=prepared_input.display_path,
                        )
                    else:
                        try:
                            obj = ast.literal_eval(raw)
                        except Exception as exc:
                            raise click.BadParameter(f"Invalid literal for --scan-lists #{idx}: {exc}")
                        if not isinstance(obj, (list, tuple)) or not obj:
                            raise click.BadParameter("Each --scan-lists range must contain at least one coordinate.")
                        parsed, _ = parse_scan_list_quads(
                            raw, expected_len=len(obj), one_based=one_based,
                            atom_meta=pdb_atom_meta, option_name=f"--scan-lists #{idx}",
                            forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                            altloc_source=prepared_input.display_path,
                        )
                    first_stage = len(stages)
                    _bidir_snapshot_before.add(first_stage)
                    _bidir_reset_before.add(first_stage + 1)
                    stages.append([(*coordinate_atoms(entry, is_range=True), float(entry[-2])) for entry in parsed])
                    stages.append([(*coordinate_atoms(entry, is_range=True), float(entry[-1])) for entry in parsed])
                scan_source = "--scan-lists ranges"
            K = len(stages)
            emit(f"[scan] Received {K} stage(s).", narrative=True)
            if not np.isfinite(float(max_step_size)) or float(max_step_size) <= 0.0:
                raise click.BadParameter(
                    "--max-step-size must be a finite positive value."
                )
            frozen_set = set(int(index) for index in freeze_atoms_final)
            for stage_index, tuples in enumerate(stages, start=1):
                for entry in tuples:
                    atoms = coordinate_atoms(entry)
                    if all(int(atom) in frozen_set for atom in atoms):
                        raise click.BadParameter(
                            "A scan restraint cannot contain only frozen atoms: "
                            f"stage {stage_index}, atoms {[int(atom) + 1 for atom in atoms]}."
                        )

            if dry_run:
                if model_pdb is not None:
                    model_region_source = "model_pdb"
                elif model_indices:
                    model_region_source = "model_indices"
                else:
                    model_region_source = "bfactor"
                click.echo(
                    pretty_block(
                        "dry_run_plan",
                        {
                            "input_geometry": str(geom_input_path),
                            "output_dir": str(out_dir_path),
                            "detect_layer": bool(detect_layer_effective),
                            "model_region_source": model_region_source,
                            "num_stages": len(stages),
                            "stages_0based": stages,
                            "preopt": bool(preopt),
                            "endopt": bool(endopt),
                            "bias_k": float(bias_cfg["k"]),
                            "max_step_size": float(max_step_size),
                            "max_cycles": max_cycles,
                            "backend": calc_cfg.get("backend", "uma"),
                            "embedcharge": bool(calc_cfg.get("embedcharge", False)),
                        },
                    )
                )
                click.echo("[scan] --dry-run: input, charge/spin, and --scan-lists parse OK.")
                click.echo(f"[scan] input geometry  : {geom_input_path}")
                click.echo(f"[scan] resolved charge : {int(charge):+d}")
                click.echo(f"[scan] resolved spin   : {int(spin)} (multiplicity)")
                click.echo(f"[scan] out_dir         : {out_dir_path}")
                click.echo(
                    f"[scan] --scan-lists    : {tuple(cli_scan_values)} "
                    f"→ {len(stages)} stage(s)"
                )
                click.echo(f"[scan] preopt={bool(preopt)}  endopt={bool(endopt)}")
                click.echo("[scan] No scan / preopt was executed.")
                layer_scratch.cleanup()
                emit_dry_run_complete()
                return

            if pdb_atom_meta:
                emit("[scan] PDB atom details for scanned pairs:", detail=True)
                legend = PDB_ATOM_META_HEADER
                emit(f"        legend: {legend}", detail=True)
                for stage_idx, tuples in enumerate(stages, start=1):
                    emit(f"  Stage {stage_idx}:", detail=True)
                    for coord_idx, entry in enumerate(tuples, start=1):
                        for atom_pos, atom_index in enumerate(coordinate_atoms(entry), start=1):
                            emit(
                                f"    coordinate {coord_idx} atom {atom_pos}: "
                                f"{format_pdb_atom_metadata(pdb_atom_meta, atom_index)}",
                                detail=True,
                            )
            stages_summary: List[Dict[str, Any]] = []

            out_dir_path.mkdir(parents=True, exist_ok=True)
            protected_paths = {
                Path(path).expanduser().resolve()
                for path in (
                    input_path,
                    source_path,
                    geom_input_path,
                    real_parm7,
                    model_pdb_path,
                    ref_pdb,
                    spec_path,
                    config_yaml,
                    (
                        Path(calc_cfg["calc_file"])
                        if calc_cfg.get("calc_file")
                        else None
                    ),
                )
                if path is not None
            }
            owned_dirs = [out_dir_path / "preopt"]
            owned_dirs.extend(
                child
                for child in out_dir_path.iterdir()
                if child.is_dir()
                and re.fullmatch(r"stage_\d+", child.name) is not None
            )
            for owned_dir in owned_dirs:
                owned_resolved = owned_dir.resolve()
                if any(
                    protected == owned_resolved
                    or owned_resolved in protected.parents
                    for protected in protected_paths
                ):
                    raise OutputCollisionError(
                        f"Output path '{owned_dir}' overlaps a protected input."
                    )
                if owned_dir.is_dir():
                    shutil.rmtree(owned_dir)
            for owned_file in (
                "scan_trj.xyz",
                "scan.pdb",
                "result.json",
                "summary.json",
            ):
                owned_path = out_dir_path / owned_file
                if owned_path.resolve() in protected_paths:
                    raise OutputCollisionError(
                        f"Output path '{owned_path}' overlaps a protected input."
                    )
                owned_path.unlink(missing_ok=True)
            freeze = list(geom_cfg.get("freeze_atoms") or [])
            coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
            geom = geom_loader(
                geom_input_path,
                coord_type=coord_type,
                freeze_atoms=freeze,
            )
            if freeze:
                try:
                    geom.freeze_atoms = np.array(freeze, dtype=int)
                except Exception:
                    logger.debug("Failed to set freeze_atoms on geometry", exc_info=True)

            base_calc = mlmm(**calc_cfg)

            echo_resolved_device()

            max_step_bohr = float(max_step_size) * ANG2BOHR

            def _make_optimizer(_out_dir: Path, _prefix: str):
                common = strip_inherited_keys(
                    dict(opt_cfg), OPT_BASE_KW, mode="same"
                )
                if sopt_kind == "rfo":
                    return make_scan_rfo(
                        geom,
                        rfo_cfg,
                        common,
                        max_step_bohr=max_step_bohr,
                        out_dir=_out_dir,
                        prefix=_prefix,
                        calc_cfg=calc_cfg,
                    )
                common["out_dir"] = str(_out_dir)
                common["prefix"] = _prefix
                args = {**lbfgs_cfg, **common}
                args["max_step"] = min(float(lbfgs_cfg.get("max_step", 0.30)), max_step_bohr)
                return LBFGS(geom, **args)

            preopt_converged: Optional[bool] = None
            if preopt:
                preopt_input = _snapshot_geometry(geom)
                pre_dir = out_dir_path / "preopt"
                pre_dir.mkdir(parents=True, exist_ok=True)
                geom.set_calculator(base_calc)
                click.echo(f"[preopt] Unbiased relaxation ({sopt_kind}) ...")
                optimizer0 = _make_optimizer(pre_dir, "preopt")
                try:
                    optimizer0.run()
                    preopt_converged = optimizer_converged_bit(optimizer0)
                except ZeroStepLength:
                    click.echo("[preopt] ZeroStepLength — continuing.", err=True)
                    preopt_converged = optimizer_converged_bit(optimizer0)
                except OptimizationError as e:
                    click.echo(f"[preopt] OptimizationError — {e}", err=True)
                    preopt_converged = False

                if preopt_converged is True and np.all(
                    np.isfinite(np.asarray(geom.coords3d))
                ):
                    pre_xyz = pre_dir / "result.xyz"
                    with open(pre_xyz, "w") as f:
                        f.write(_coords3d_to_xyz_string(geom))
                    click.echo(f"[write] Wrote '{pre_xyz}'.")
                    if convert_files:
                        try:
                            convert_xyz_to_pdb(pre_xyz, source_path.resolve(), pre_dir / "result.pdb")
                            click.echo(f"[convert] Wrote '{pre_dir / 'result.pdb'}'.")
                        except Exception as e:
                            click.echo(f"[convert] WARNING: Failed to convert preopt result to PDB: {e}", err=True)
                else:
                    preopt_converged = False
                    geom = _snapshot_geometry(preopt_input)
                    click.echo(
                        "[preopt] Preoptimization was not converged; restoring "
                        "the invocation input for the scan.",
                        err=True,
                    )

            biased = HarmonicBiasCalculator(base_calc, k=float(bias_cfg["k"]))
            geom.set_calculator(biased)

            all_trj_blocks: List[str] = []
            # Join the reversed first leg to the second at the saved center.
            _bidir_saved_coords = None
            _bidir_pass1_trj: List[str] = []
            _bidir_center_trj = ""

            for k, tuples in enumerate(stages, start=1):
                # Bidirectional support: snapshot before pass 1
                stage_idx_0 = k - 1  # 0-based
                if stage_idx_0 in _bidir_snapshot_before:
                    _bidir_saved_coords = geom.cart_coords.copy()
                    _bidir_pass1_trj = []
                    _bidir_center_trj = _coords3d_to_xyz_string(
                        geom, energy=unbiased_energy_hartree(geom, base_calc),
                    )
                # Bidirectional support: restore geometry before pass 2
                if stage_idx_0 in _bidir_reset_before and _bidir_saved_coords is not None:
                    emit("[bidir] Restoring initial geometry for reverse-direction pass.", narrative=True)
                    geom.cart_coords = _bidir_saved_coords

                stage_dir = out_dir_path / f"stage_{k:02d}"
                stage_dir.mkdir(parents=True, exist_ok=True)
                click.echo(f"\n--- Stage {k}/{K} ---")
                emit(f"Targets (1-based; Å for distance, degrees for angles): {[format_coordinate(entry) for entry in tuples]}", narrative=True)

                start_geom_for_stage = _snapshot_geometry(geom)

                R_bohr = np.array(geom.coords3d, dtype=float)
                other_leg = None
                if stage_idx_0 in _bidir_snapshot_before:
                    other_leg = stages[k]
                elif stage_idx_0 in _bidir_reset_before:
                    other_leg = stages[k - 2]
                Nsteps, r0, rT, step_widths = _schedule_for_stage(
                    R_bohr, tuples, float(max_step_size),
                    float(max_angle_step_size), float(max_dihedral_step_size),
                    other_leg=other_leg,
                )
                emit(f"[stage {k}] initial coordinate values = {['{:.3f}'.format(x) for x in r0]}", narrative=True)
                emit(f"[stage {k}] target coordinate values  = {['{:.3f}'.format(x) for x in rT]}", narrative=True)
                emit(f"[stage {k}] steps N = {Nsteps}", narrative=True)
                distance_rows = [
                    (initial, target, step)
                    for entry, initial, target, step in zip(tuples, r0, rT, step_widths)
                    if coordinate_kind(entry) == "distance"
                ]

                srec: Dict[str, Any] = {
                    "index": int(k),
                    "coordinates": [
                        {
                            "kind": coordinate_kind(entry),
                            "atoms_1based": [int(i) + 1 for i in coordinate_atoms(entry)],
                            "unit": coordinate_unit(coordinate_kind(entry)),
                            "initial": float(f"{initial:.6f}"),
                            "target": float(f"{target:.6f}"),
                            "step": float(f"{step:.6f}"),
                        }
                        for entry, initial, target, step in zip(tuples, r0, rT, step_widths)
                    ],
                    "pairs_1based": [tuple(int(i) + 1 for i in coordinate_atoms(entry)) for entry in tuples if coordinate_kind(entry) == "distance"],
                    "initial_distances_A": [float(f"{row[0]:.3f}") for row in distance_rows],
                    "target_distances_A": [float(f"{row[1]:.3f}") for row in distance_rows],
                    "per_pair_step_A": [float(f"{row[2]:.3f}") for row in distance_rows],
                    "num_steps": int(Nsteps),
                    "bond_change": {"changed": None, "summary": ""},
                    # additive terminal status of the last optimizer
                    # (stalled/converged/not_converged) plus its stop_reason.
                    # A stalled leaf keeps ``converged`` False, so aggregation
                    # already treats it as a non-successful required leaf.
                    "optimizer_status": None,
                    "stop_reason": None,
                    # per-step + endopt convergence so the stage leaf can
                    # fold them (a converged final step must not hide an earlier
                    # failed step).
                    "step_converged": [],
                    "endopt_converged": None,
                    "endopt_requested": bool(endopt),
                }
                stages_summary.append(srec)

                trj_blocks: List[str] = []
                stage_energies: List[Optional[float]] = []
                stage_trj_path = stage_dir / "scan_trj.xyz"
                stage_trj_path.write_text("")
                if Nsteps == 0:
                    if stage_idx_0 in _bidir_reset_before:
                        all_trj_blocks.extend(reversed(_bidir_pass1_trj))
                        all_trj_blocks.append(_bidir_center_trj)
                        _bidir_pass1_trj = []
                    if endopt:
                        geom.set_calculator(base_calc)
                        emit(f"[stage {k}] endopt (unbiased) ...", narrative=True)
                        end_optimizer = None
                        try:
                            end_optimizer = _make_optimizer(stage_dir, "endopt")
                            end_optimizer.run()
                        except ZeroStepLength:
                            click.echo(f"[stage {k}] endopt ZeroStepLength — continuing.", err=True)
                        except OptimizationError as e:
                            click.echo(f"[stage {k}] endopt OptimizationError — {e}", err=True)
                        finally:
                            geom.set_calculator(biased)
                        srec["converged"] = optimizer_converged_bit(end_optimizer) if end_optimizer is not None else None
                        srec["endopt_converged"] = srec["converged"]
                        if end_optimizer is not None:
                            srec["optimizer_status"] = optimizer_terminal_status(end_optimizer)
                            srec["stop_reason"] = getattr(end_optimizer, "stop_reason", "") or None

                    # No scan steps: empty energy trajectory
                    srec["energies_hartree"] = []

                    try:
                        changed, summary = _has_bond_change(start_geom_for_stage, geom, bond_cfg)
                        emit(f"[stage {k}] Covalent-bond changes (start vs final): {'Yes' if changed else 'No'}", narrative=True)
                        if changed and summary and summary.strip():
                            click.echo(textwrap.indent(summary.strip(), prefix="  "))
                        if not changed:
                            click.echo("  (no covalent changes detected)")
                        try:
                            srec["bond_change"]["changed"] = bool(changed)
                            srec["bond_change"]["summary"] = (summary.strip() if (summary and summary.strip()) else "")
                        except Exception:
                            logger.debug("Failed to store bond_change record", exc_info=True)
                    except Exception as e:
                        click.echo(f"[stage {k}] WARNING: Failed to evaluate bond changes: {e}", err=True)

                    final_xyz = stage_dir / "result.xyz"
                    final_energy_h = unbiased_energy_hartree(geom, base_calc)
                    with open(final_xyz, "w") as f:
                        f.write(_coords3d_to_xyz_string(geom, energy=final_energy_h))
                    click.echo(f"[write] Wrote '{final_xyz}'.")
                    srec["result_xyz"] = str(final_xyz)
                    srec["coordinates_valid"] = bool(np.isfinite(geom.cart_coords).all())
                    srec["final_energy_hartree"] = final_energy_h
                    if convert_files:
                        try:
                            convert_xyz_to_pdb(final_xyz, source_path.resolve(), stage_dir / "result.pdb")
                            click.echo(f"[convert] Wrote '{stage_dir / 'result.pdb'}'.")
                        except Exception as e:
                            click.echo(f"[convert] WARNING: Failed to convert stage result to PDB: {e}", err=True)
                    continue

                for s in range(1, Nsteps + 1):
                    step_targets = [r0_i + s * dw for (r0_i, dw) in zip(r0, step_widths)]
                    biased.set_restraints([
                        (*coordinate_atoms(entry), target)
                        for entry, target in zip(tuples, step_targets)
                    ])
                    geom.set_calculator(biased)

                    prefix = f"scan_s{s:04d}"
                    optimizer = _make_optimizer(stage_dir, prefix)
                    emit(f"\n[stage {k}] step {s}/{Nsteps}: relaxation ({sopt_kind}) ...", narrative=True)
                    try:
                        optimizer.run()
                        srec["step_converged"].append(optimizer_converged_bit(optimizer))
                    except ZeroStepLength:
                        click.echo(f"[stage {k}] step {s}: ZeroStepLength — continuing to next step.", err=True)
                        srec["step_converged"].append(optimizer_converged_bit(optimizer))
                    except OptimizationError as e:
                        click.echo(f"[stage {k}] step {s}: OptimizationError — {e}", err=True)
                        srec["step_converged"].append(False)

                    # The biased calculator remains attached during relaxation;
                    # report the bare ML/MM PES, not the restraint penalty.
                    step_energy_h = unbiased_energy_hartree(geom, base_calc)
                    trj_blocks.append(_coords3d_to_xyz_string(geom, energy=step_energy_h))
                    stage_energies.append(step_energy_h)
                    with open(stage_trj_path, "a") as _tf:
                        _tf.write(trj_blocks[-1])

                # Record convergence of the last optimizer (endopt if used, else last scan step)
                _last_opt = None
                if endopt:
                    geom.set_calculator(base_calc)
                    emit(f"[stage {k}] endopt (unbiased) ...", narrative=True)
                    try:
                        end_optimizer = _make_optimizer(stage_dir, "endopt")
                        end_optimizer.run()
                    except ZeroStepLength:
                        click.echo(f"[stage {k}] endopt ZeroStepLength — continuing.", err=True)
                    except OptimizationError as e:
                        click.echo(f"[stage {k}] endopt OptimizationError — {e}", err=True)
                    finally:
                        geom.set_calculator(biased)
                    _last_opt = end_optimizer
                    srec["endopt_converged"] = optimizer_converged_bit(end_optimizer) if end_optimizer is not None else None
                else:
                    _last_opt = optimizer
                srec["converged"] = optimizer_converged_bit(_last_opt) if _last_opt is not None else None
                if _last_opt is not None:
                    srec["optimizer_status"] = optimizer_terminal_status(_last_opt)
                    srec["stop_reason"] = getattr(_last_opt, "stop_reason", "") or None

                # Store per-step energies in stage record
                srec["energies_hartree"] = stage_energies

                try:
                    changed, summary = _has_bond_change(start_geom_for_stage, geom, bond_cfg)
                    emit(f"[stage {k}] Covalent-bond changes (start vs final): {'Yes' if changed else 'No'}", narrative=True)
                    if changed and summary and summary.strip():
                        click.echo(textwrap.indent(summary.strip(), prefix="  "))
                    if not changed:
                        click.echo("  (no covalent changes detected)")
                    try:
                        srec["bond_change"]["changed"] = bool(changed)
                        srec["bond_change"]["summary"] = (summary.strip() if (summary and summary.strip()) else "")
                    except Exception:
                        logger.debug("Failed to store bond_change record", exc_info=True)
                except Exception as e:
                    click.echo(f"[stage {k}] WARNING: Failed to evaluate bond changes: {e}", err=True)

                if trj_blocks:
                    click.echo(f"[write] Wrote '{stage_trj_path}'.")
                    # Bidirectional trajectory assembly:
                    # pass 1 (initial→start) is saved; pass 2 (initial→end)
                    # triggers assembly through the saved central frame.
                    if stage_idx_0 in _bidir_snapshot_before:
                        _bidir_pass1_trj = list(trj_blocks)
                    elif stage_idx_0 in _bidir_reset_before:
                        all_trj_blocks.extend(reversed(_bidir_pass1_trj))
                        all_trj_blocks.append(_bidir_center_trj)
                        all_trj_blocks.extend(trj_blocks)
                        _bidir_pass1_trj = []
                    else:
                        all_trj_blocks.extend(trj_blocks)
                    if convert_files:
                        try:
                            convert_xyz_to_pdb(stage_trj_path, source_path.resolve(), stage_dir / "scan.pdb")
                            click.echo(f"[convert] Wrote '{stage_dir / 'scan.pdb'}'.")
                        except Exception as e:
                            click.echo(f"[convert] WARNING: Failed to convert stage trajectory to PDB: {e}", err=True)

                final_xyz = stage_dir / "result.xyz"
                final_energy_h = unbiased_energy_hartree(geom, base_calc)
                with open(final_xyz, "w") as f:
                    f.write(_coords3d_to_xyz_string(geom, energy=final_energy_h))
                click.echo(f"[write] Wrote '{final_xyz}'.")
                srec["final_energy_hartree"] = final_energy_h
                if convert_files:
                    try:
                        convert_xyz_to_pdb(final_xyz, source_path.resolve(), stage_dir / "result.pdb")
                        click.echo(f"[convert] Wrote '{stage_dir / 'result.pdb'}'.")
                    except Exception as e:
                        click.echo(f"[convert] WARNING: Failed to convert stage result to PDB: {e}", err=True)

            # The normalized topology may be a temporary PDB for mmCIF or
            # oversized-PDB inputs. Convert while its preparation context is
            # still alive.
            if all_trj_blocks:
                combined_trj = out_dir_path / "scan_trj.xyz"
                with open(combined_trj, "w") as f:
                    f.write("".join(all_trj_blocks))
                click.echo(f"[write] Wrote '{combined_trj}'.")
                if convert_files:
                    try:
                        convert_xyz_to_pdb(
                            combined_trj,
                            source_path.resolve(),
                            out_dir_path / "scan.pdb",
                        )
                        click.echo(f"[convert] Wrote '{out_dir_path / 'scan.pdb'}'.")
                    except Exception as e:
                        click.echo(
                            f"[convert] WARNING: Failed to convert combined trajectory to PDB: {e}",
                            err=True,
                        )

        def _echo_human_summary(_stages: List[Dict[str, Any]], _max_step_size: float) -> None:
            """
            Print a readable end-of-run summary like the requested example.
            """
            def _fmt_target_value(x: float) -> str:
                # 2.600 -> "2.6", 1.500 -> "1.5"
                s = f"{x:.3f}".rstrip("0").rstrip(".")
                return s

            def _targets_triplet_str(pairs_1based: List[Tuple[int, int]], targets: List[float]) -> str:
                triples = [f"({i}, {j}, {_fmt_target_value(t)})" for (i, j), t in zip(pairs_1based, targets)]
                return "[" + ", ".join(triples) + "]"

            def _list_of_str_3f(values: List[float]) -> str:
                return "[" + ", ".join(f"'{v:.3f}'" for v in values) + "]"

            click.echo("\nSummary")
            click.echo("------------------")
            for s in _stages:
                idx = int(s.get("index", 0))
                coordinates = list(s.get("coordinates", []))
                if coordinates:
                    emit(
                        f"[stage {idx}] Targets: "
                        + str([(*item["atoms_1based"], item["target"]) for item in coordinates]),
                        narrative=True,
                    )
                    emit(
                        f"[stage {idx}] initial values = "
                        + str([f"{item['initial']:.3f} {item['unit']}" for item in coordinates]),
                        narrative=True,
                    )
                    emit(
                        f"[stage {idx}] per-coordinate step = "
                        + str([f"{item['step']:.3f} {item['unit']}" for item in coordinates]),
                        narrative=True,
                    )
                pairs_1b = list(s.get("pairs_1based", []))
                r0 = list(s.get("initial_distances_A", []))
                rT = list(s.get("target_distances_A", []))
                dA = list(s.get("per_pair_step_A", []))
                N = int(s.get("num_steps", 0))
                bchg = s.get("bond_change", {}) or {}
                changed = bool(bchg.get("changed"))
                summary_txt = (bchg.get("summary") or "").strip()

                if not coordinates:
                    emit(f"[stage {idx}] Targets (i,j,target Å, 1-based): { _targets_triplet_str(pairs_1b, rT) }", narrative=True)
                    emit(f"[stage {idx}] initial distances (Å) = { _list_of_str_3f(r0) }", narrative=True)
                    emit(f"[stage {idx}] target distances  (Å) = { _list_of_str_3f(rT) }", narrative=True)
                    emit(f"[stage {idx}] per_pair_step     (Å) = { _list_of_str_3f(dA) }", narrative=True)
                emit(f"[stage {idx}] steps N = {N}", narrative=True)
                emit(f"[stage {idx}] Covalent-bond changes (start vs final): {'Yes' if changed else 'No'}", narrative=True)
                if changed and summary_txt:
                    click.echo(textwrap.indent(summary_txt, prefix="  "))
                if not changed:
                    click.echo("  (no covalent changes detected)")
                click.echo("")  # blank line between stages

        _echo_human_summary(stages_summary, float(max_step_size))

        emit("\n====== Scan finished ======\n", narrative=True)

        from mlmm.core.utils import calculator_provenance, write_result_json
        from mlmm.workflows._outcomes import (
            LeafOutcome,
            aggregate_workflow_truth,
            attach_outcomes,
            combine_step_convergence as _combine_step_convergence,
            make_leaf,
        )
        json_stages = []
        _stage_leaves = []
        for srec in stages_summary:
            stage_entry: Dict[str, Any] = {
                "index": srec["index"],
                "n_steps": srec["num_steps"],
                "bond_changes": srec.get("bond_change", {}),
                "coordinates": srec.get("coordinates", []),
                "pairs_1based": srec.get("pairs_1based"),
                "initial_distances_angstrom": srec.get("initial_distances_A"),
                "target_distances_angstrom": srec.get("target_distances_A"),
            }
            # Final energy: use value captured directly from geometry object
            stage_entry["final_energy_hartree"] = srec.get("final_energy_hartree")
            # Per-step energy trajectory
            stage_entry["energies_hartree"] = srec.get("energies_hartree", [])
            # Surface the optimizer terminal status and stall
            # reason so a stalled scan stage is not silently dropped from
            # result.json (additive; absent for stages that never set it).
            if srec.get("optimizer_status"):
                stage_entry["optimizer_status"] = srec["optimizer_status"]
            if srec.get("stop_reason"):
                stage_entry["stop_reason"] = srec["stop_reason"]

            # the stage leaf is usable only when EVERY step converged
            # and (when requested) the endopt converged. A converged final step
            # must not hide an earlier failed step.
            _steps = list(srec.get("step_converged") or [])
            _stage_conv = _combine_step_convergence(_steps)
            if srec.get("endopt_requested"):
                _eo = srec.get("endopt_converged")
                _stage_conv = _combine_step_convergence(
                    _steps + [_eo if isinstance(_eo, bool) else None]
                )
            stage_entry["converged"] = _stage_conv
            json_stages.append(stage_entry)
            _fe = srec.get("final_energy_hartree")
            _energy_valid = (
                isinstance(_fe, (int, float, np.integer, np.floating))
                and np.isfinite(float(_fe))
            )
            if srec["num_steps"] == 0 and not srec.get("endopt_requested"):
                _artifact_valid = (srec.get("coordinates_valid") is True
                                   and Path(srec["result_xyz"]).is_file())
                _stage_leaves.append(LeafOutcome(
                    stage="scan", item_id=f"stage_{srec['index']}",
                    executed=True, converged=None,
                    usable=bool(_energy_valid and _artifact_valid),
                    reason=("energy_invalid" if not _energy_valid else
                            "artifact_invalid" if not _artifact_valid else
                            "no_optimization_requested"),
                ))
                continue
            _stage_leaves.append(
                make_leaf(
                    "scan",
                    f"stage_{srec['index']}",
                    executed=True,
                    converged=_stage_conv,
                    energy_valid=_energy_valid,
                )
            )
        _truth = aggregate_workflow_truth(
            _stage_leaves,
            [f"stage_{srec['index']}" for srec in stages_summary],
        )
        result_data: Dict[str, Any] = {
            "status": "completed",
            "scan_opt_mode": str(opt_mode).lower(),
            "scan_optimizer": sopt_kind,
            "energy_reference": "bare_mlmm_pes",
            "charge": calc_cfg.get("model_charge"),
            "spin": calc_cfg.get("model_mult"),
            **calculator_provenance(calc_cfg),
            "max_step_size_angstrom": float(max_step_size),
            "max_angle_step_size_degree": float(max_angle_step_size),
            "max_dihedral_step_size_degree": float(max_dihedral_step_size),
            "n_stages": len(stages_summary),
            "stages": json_stages,
            "files": {},
        }
        combined_trj_path = out_dir_path / "scan_trj.xyz"
        if combined_trj_path.exists():
            result_data["files"]["scan_trj_xyz"] = combined_trj_path.name
        if preopt:
            result_data["preopt"] = {
                "requested": True,
                "converged": preopt_converged,
            }
            preopt_leaf = make_leaf(
                "scan",
                "preopt",
                executed=True,
                converged=preopt_converged,
                energy_valid=preopt_converged is True,
            )
            _stage_leaves.insert(0, preopt_leaf)
            _truth = aggregate_workflow_truth(
                _stage_leaves,
                ["preopt", *[
                    f"stage_{srec['index']}" for srec in stages_summary
                ]],
            )
        for ext in (".pdb",):
            f = out_dir_path / f"scan{ext}"
            if f.exists():
                result_data["files"][f"scan_{ext[1:]}"] = f.name
        # Preserve stage and point diagnostics alongside the aggregate outcome.
        attach_outcomes(result_data, truth=_truth, stage_outcomes=_stage_leaves)
        record_completion(result_data, command='scan')
        if out_json:
            write_result_json(
                out_dir_path, result_data,
                command="scan",
                elapsed_seconds=time.perf_counter() - time_start,
            )

        emit(
            format_elapsed("[time] Elapsed Time for Scan", time_start),
            narrative=True,
        )

    except KeyboardInterrupt:
        click.echo("\nInterrupted by user.", err=True)
        sys.exit(130)
    except OutputCollisionError:
        raise
    except Exception as e:
        render_cli_exception(e, label="scan", out_dir=out_dir, command="scan", time_start=time_start)
    finally:
        # Release GPU memory so subsequent pipeline stages don't OOM.
        # `= None` decref's the heavy refs; `del` then removes names from
        # the local frame so torch.nn.Module hooks / closures cannot retain.
        base_calc = biased = geom = optimizer = optimizer0 = end_optimizer = None
        del base_calc, biased, geom, optimizer, optimizer0, end_optimizer
        gc.collect()  # break cyclic refs inside torch.nn.Module
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

cli.callback = completion_guard(cli.callback)

if __name__ == "__main__":
    cli()
