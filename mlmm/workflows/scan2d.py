"""ML/MM two-coordinate grid scan with harmonic restraints.

Example:
    mlmm scan2d -i input.pdb --parm real.parm7 --model-pdb ml_region.pdb \
        -q 0 --scan-lists "[(12,45,1.30,3.10),(10,55,1.20,3.20)]"

For detailed documentation, see: docs/scan2d.md
"""

from __future__ import annotations

from mlmm.core.plotting import add_plot_option, plot_enabled

from mlmm.cli.completion import completion_guard, record_completion

import functools
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import gc
import logging
import math
import shutil
import sys
import tempfile
import time

logger = logging.getLogger(__name__)

import click
from mlmm.core.output import emit
import numpy as np
import torch
import pandas as pd
from scipy.interpolate import Rbf
import plotly.graph_objects as go

from pysisyphus.helpers import geom_loader
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.constants import ANG2BOHR, AU2KCALPERMOL

from mlmm.backends.mlmm_calc import mlmm
from mlmm.core.defaults import BIAS_KW as _BIAS_KW_DEFAULT, GEOM_KW_DEFAULT, OUT_DIR_SCAN2D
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
from mlmm.workflows.opt import _convert_yaml_layer_atoms_1to0
from mlmm.workflows._outcomes import (
    attach_outcomes,
    make_scan_point,
    optimizer_converged_bit,
    scan_scientific_status,
    seed_eligible_mask,
)
from mlmm.workflows.charge_prep import resolve_charge_spin_or_raise
from mlmm.io.static_figure import AXIS_WIDTH, FONT_SIZE, INK, figure_text, new_figure, points, write_figure
from mlmm.core.utils import (
    apply_ref_pdb_override,
    apply_layer_freeze_constraints,
    set_convert_file_enabled,
    apply_yaml_overrides,
    pretty_block,
    strip_inherited_keys,
    filter_calc_for_echo,
    format_freeze_atoms_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    merge_freeze_atom_indices,
    prepare_input_structure,
    reject_altloc_integer_indices,
    load_pdb_atom_metadata,
    parse_scan_list_quads,
    parse_scan_spec_quads,
    is_scan_spec_file,
    axis_label_csv,
    axis_label_html,
    PDB_ATOM_META_HEADER,
    format_pdb_atom_metadata,
    parse_indices_string,
    resolve_ml_layer_assignment,
    ensure_dir,
    distance_A_from_coords,
    distance_tag,
    claim_unique_scan_stem,
    values_from_bounds,
    unbiased_energy_hartree,
    xyz_string_with_energy,
    snapshot_geometry,
    convert_and_annotate_xyz_to_pdb,
    echo_resolved_device,
)
from mlmm.cli.common_options import (
    add_ml_layer_detection_options,
    add_print_every_option,
    add_precision_option, add_compile_option, add_backend_model_option, add_embedcharge_hessian_option, add_calc_file_option,
    add_workers_options,
    add_deterministic_option, add_allow_charge_mult_mismatch_option,
)
from mlmm.cli.common_options import add_dft_calculator_options
from mlmm.cli.decorators import (
    load_merged_yaml_cfg,
    make_is_param_explicit,
    render_cli_exception,
)
from mlmm.workflows.scan_common import (
    add_scan_common_options,
    make_scan_lbfgs as _make_lbfgs,
    make_scan_rfo as _make_rfo,
    normalize_scan_opt_mode,
    OutputCollisionError,
    prepare_grid_scan_output,
    resolve_scan_optimizer_configs,
    scan_point_support,
)
from mlmm.domain.scan_coordinates import (
    coordinate_delta,
    coordinate_atoms,
    coordinate_bounds,
    coordinate_kind,
    coordinate_step_cap,
    coordinate_unit,
    coordinate_value,
    format_coordinate,
    unwrap_dihedral_plot_values,
)

# Shared defaults (copied from opt.py to keep ML/MM behavior consistent)
GEOM_KW: Dict[str, Any] = deepcopy(_OPT_GEOM_KW)
CALC_KW: Dict[str, Any] = deepcopy(_OPT_CALC_KW)
OPT_BASE_KW: Dict[str, Any] = deepcopy(_OPT_BASE_KW)
OPT_BASE_KW.update(
    {
        "out_dir": OUT_DIR_SCAN2D,
        "dump": False,        # Keep LBFGS runs light; per-grid TRJs are handled separately via --dump
    }
)
LBFGS_KW: Dict[str, Any] = deepcopy(_OPT_LBFGS_KW)
LBFGS_KW.update({"out_dir": OUT_DIR_SCAN2D})
RFO_KW: Dict[str, Any] = deepcopy(_OPT_RFO_KW)
RFO_KW.update({"out_dir": OUT_DIR_SCAN2D})
BIAS_KW: Dict[str, Any] = deepcopy(_BIAS_KW_DEFAULT)


_snapshot_geometry = functools.partial(snapshot_geometry, coord_type_default="cart")


def _rbf_support(points_x: np.ndarray, points_y: np.ndarray) -> tuple[int, int]:
    """Return the unique-point count and geometric rank for 2D interpolation."""

    return scan_point_support(
        np.column_stack(
            (
                np.asarray(points_x, dtype=float),
                np.asarray(points_y, dtype=float),
            )
        )
    )


def _contour_figure(xi, yi, energies, vmin, vmax, levels, xlabel, ylabel):
    """Draw the energy map with contour lines at ``levels``."""
    fig, ax = new_figure(680, 600)
    image = ax.pcolormesh(xi, yi, energies, cmap="plasma", vmin=vmin, vmax=vmax, shading="gouraud")
    image.set_rasterized(True)
    inside = [level for level in levels if np.nanmin(energies) < level < np.nanmax(energies)]
    if inside:
        ax.contour(xi, yi, energies, levels=inside, colors=INK, linewidths=points(1), linestyles="solid")
    for axis, values, label in ((ax.xaxis, xi, xlabel), (ax.yaxis, yi, ylabel)):
        axis.set_ticks(np.linspace(values[0], values[-1], 6))
        axis.set_major_formatter("{x:.2f}")
        axis.set_label_text(figure_text(label), fontsize=points(FONT_SIZE), color=INK)
    ax.set_xlim(xi[0], xi[-1])
    ax.set_ylim(yi[0], yi[-1])
    ax.set_axisbelow(False)
    bar = fig.colorbar(image, ax=ax, aspect=18, pad=0.03)
    bar.ax.set_title("(kcal/mol)", fontsize=points(16), color=INK, pad=points(12))
    bar.ax.tick_params(direction="in", length=points(8), width=points(1.5), color=INK, labelcolor=INK,
                       labelsize=points(14))
    bar.outline.set(linewidth=points(AXIS_WIDTH - 1), edgecolor=INK)
    return fig


def _contour_line_segments(
    x_grid: np.ndarray,
    y_grid: np.ndarray,
    z_grid: np.ndarray,
    levels: np.ndarray,
) -> Tuple[List[Optional[float]], List[Optional[float]]]:
    """Return marching-squares contour segments separated by ``None``.

    Plotly's ``Surface.contours.z.project`` draws directly on the scene floor.
    When an opaque coloured floor surface occupies the same depth, the two
    WebGL layers z-fight and produce camera-dependent white speckle. Explicit
    line segments let the caller place the contours slightly above that floor.
    """

    x_arr = np.asarray(x_grid, dtype=float)
    y_arr = np.asarray(y_grid, dtype=float)
    z_arr = np.asarray(z_grid, dtype=float)
    if x_arr.ndim != 2 or x_arr.shape != y_arr.shape or x_arr.shape != z_arr.shape:
        raise ValueError("Contour grids must be matching two-dimensional arrays.")

    edge_corners = ((0, 1), (1, 2), (2, 3), (3, 0))
    case_pairs = {
        1: ((3, 0),), 2: ((0, 1),), 3: ((3, 1),), 4: ((1, 2),),
        6: ((0, 2),), 7: ((3, 2),), 8: ((2, 3),), 9: ((0, 2),),
        11: ((1, 2),), 12: ((1, 3),), 13: ((0, 1),), 14: ((3, 0),),
    }
    line_x: List[Optional[float]] = []
    line_y: List[Optional[float]] = []

    for level_raw in np.asarray(levels, dtype=float).ravel():
        level = float(level_raw)
        if not np.isfinite(level):
            continue
        for row in range(z_arr.shape[0] - 1):
            for col in range(z_arr.shape[1] - 1):
                points = (
                    (x_arr[row, col], y_arr[row, col]),
                    (x_arr[row, col + 1], y_arr[row, col + 1]),
                    (x_arr[row + 1, col + 1], y_arr[row + 1, col + 1]),
                    (x_arr[row + 1, col], y_arr[row + 1, col]),
                )
                values = (
                    z_arr[row, col], z_arr[row, col + 1],
                    z_arr[row + 1, col + 1], z_arr[row + 1, col],
                )
                if not all(np.isfinite(value) for value in values):
                    continue

                case = sum((1 << index) for index, value in enumerate(values) if value > level)
                if case in (0, 15):
                    continue
                if case == 5:
                    pairs = (((0, 1), (2, 3)) if float(np.mean(values)) > level
                             else ((3, 0), (1, 2)))
                elif case == 10:
                    pairs = (((3, 0), (1, 2)) if float(np.mean(values)) > level
                             else ((0, 1), (2, 3)))
                else:
                    pairs = case_pairs.get(case, ())

                intersections: Dict[int, Tuple[float, float]] = {}
                for edge in {edge for pair in pairs for edge in pair}:
                    first, second = edge_corners[edge]
                    z_first, z_second = float(values[first]), float(values[second])
                    if z_first == z_second:
                        continue
                    fraction = (level - z_first) / (z_second - z_first)
                    if fraction < -1.0e-12 or fraction > 1.0 + 1.0e-12:
                        continue
                    fraction = min(1.0, max(0.0, fraction))
                    x_first, y_first = points[first]
                    x_second, y_second = points[second]
                    intersections[edge] = (
                        float(x_first + fraction * (x_second - x_first)),
                        float(y_first + fraction * (y_second - y_first)),
                    )

                for first_edge, second_edge in pairs:
                    if first_edge not in intersections or second_edge not in intersections:
                        continue
                    first_point = intersections[first_edge]
                    second_point = intersections[second_edge]
                    line_x.extend((first_point[0], second_point[0], None))
                    line_y.extend((first_point[1], second_point[1], None))

    return line_x, line_y


def _build_scan2d_result_payload(
    *,
    records: Sequence[Dict[str, Any]],
    calc_cfg: Dict[str, Any],
    pair1: Dict[str, Any],
    pair2: Dict[str, Any],
    files: Dict[str, str],
) -> Dict[str, Any]:
    """Build the machine-readable result from attempted current-run points."""

    from mlmm.core.utils import calculator_provenance

    grid_records = [
        rec for rec in records if not bool(rec.get("is_preopt", False))
    ]
    point_outcomes = [
        make_scan_point(
            f"i{rec.get('i')}_j{rec.get('j')}",
            executed=True,
            converged=rec.get("bias_converged"),
            energy=rec.get("energy_hartree"),
            artifact_written=bool(rec.get("artifact_written", False)),
        )
        for rec in grid_records
    ]
    eligible_energies = [
        float(rec["energy_hartree"])
        for rec, outcome in zip(grid_records, point_outcomes)
        if outcome.seed_eligible
    ]
    scientific_status, scientific_reasons = scan_scientific_status(
        point_outcomes
    )
    grid_geometry_files = [
        str(rec["geometry_file"])
        for rec in grid_records
        if rec.get("geometry_file")
    ]
    grid_points = []
    for rec in grid_records:
        try:
            distances = [float(rec["d1_A"]), float(rec["d2_A"])]
            targets = [float(rec["target_d1_A"]), float(rec["target_d2_A"])]
            indices = [int(rec["i"]), int(rec["j"])]
        except (KeyError, TypeError, ValueError):
            continue
        point = {
                "index": indices,
                "coordinate_values": distances,
                "coordinate_targets": targets,
                "coordinate_units": [pair1.get("unit", "angstrom"), pair2.get("unit", "angstrom")],
                "energy_hartree": rec.get("energy_hartree"),
                "converged": rec.get("bias_converged"),
                "geometry_file": rec.get("geometry_file"),
            }
        if pair1.get("kind", "distance") == pair2.get("kind", "distance") == "distance":
            point["distances_angstrom"] = list(distances)
            point["targets_angstrom"] = list(targets)
        grid_points.append(point)
    payload: Dict[str, Any] = {
        "status": "completed",
        "execution_status": "completed",
        "energy_reference": "bare_mlmm_pes",
        "n_grid_points": len(grid_records),
        "pair1": dict(pair1),
        "pair2": dict(pair2),
        **calculator_provenance(calc_cfg),
        "charge": calc_cfg.get("model_charge"),
        "spin": calc_cfg.get("model_mult"),
        "min_energy_hartree": (
            min(eligible_energies) if eligible_energies else None
        ),
        "grid_points": grid_points,
        "current_output_paths": [*files.values(), *grid_geometry_files],
        "files": dict(files),
        "n_points_attempted": len(point_outcomes),
        "n_points_usable": sum(
            1 for outcome in point_outcomes if outcome.seed_eligible
        ),
    }
    attach_outcomes(
        payload,
        point_outcomes=point_outcomes,
        scientific_status=scientific_status,
        scientific_status_reasons=scientific_reasons,
    )
    return payload


def _sort_values_by_reference(
    values: np.ndarray, ref: Optional[float], kind: str
) -> np.ndarray:
    """Visit the targets in order of distance from the reference."""
    if ref is None or not np.isfinite(ref):
        return values
    distances = (
        [abs(coordinate_delta(kind, value, ref)) for value in values]
        if kind == "dihedral"
        else np.abs(values - ref)
    )
    return values[np.argsort(distances, kind="stable")]


def _select_closest_state(
    states: Sequence[Dict[str, Any]],
    d1_target: float,
    d2_target: float,
    kind1: str,
    kind2: str,
    step1: float,
    step2: float,
):
    """
    Return the Geometry from `states` whose (d1_A, d2_A) is closest to the target.

    Each state is a dict with at least the keys "d1_A", "d2_A" and "geom".
    """
    if not states:
        return None
    best_state = min(
        states,
        key=lambda st: math.hypot(
            coordinate_delta(kind1, st["d1_A"], d1_target) / step1,
            coordinate_delta(kind2, st["d2_A"], d2_target) / step2,
        ),
    )
    return best_state.get("geom")


def _select_closest_state_1d(
    states: Sequence[Dict[str, Any]],
    d1_target: float,
    kind1: str,
):
    """
    Return the Geometry from `states` whose d1_A is closest to the target.

    Used for choosing the initial structure for the d1-only biased relaxation.
    """
    if not states:
        return None
    best_state = min(
        states,
        key=lambda st: abs(coordinate_delta(kind1, st["d1_A"], d1_target)),
    )
    return best_state.get("geom")


@click.command(
    help="2D internal-coordinate scan with harmonic restraints using ML/MM.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i",
    "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Input PDB/mmCIF, or XYZ with --ref-pdb.",
)
@click.option(
    "--parm7",
    "--parm",
    "real_parm7",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Amber parm7 topology for the enzyme.",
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
@click.option("-q", "--charge", type=int, required=False,
              help="ML-region total charge. Required unless --ligand-charge or YAML calc.model_charge gives it.")
@click.option("-l", "--ligand-charge", type=str, default=None, show_default=False,
              help="Total charge for unknown ligand residues or a per-resname mapping "
                   "(e.g., GPP:-3,SAM:1), used to derive the ML-region charge when -q "
                   "is omitted (requires PDB/mmCIF input or --ref-pdb).")
@click.option(
    "-m",
    "--multiplicity",
    "spin",
    type=click.IntRange(min=1),
    default=None,
    show_default="1",
    help="Spin multiplicity (2S+1) for the ML region.",
)
@click.option(
    "--freeze-atoms",
    "freeze_atoms_cli",
    type=str,
    default=None,
    show_default=False,
    help='Comma-separated 1-based atom indices to freeze (e.g., "1,3,5").',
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
    "scan_list_raw",
    type=str,
    required=True,
    help=(
        "Two scan ranges as an inline literal or YAML/JSON file: distance "
        "(i,j,low,high), angle (i,j,k,low,high), or dihedral "
        "(i,j,k,l,low,high). Distances use Å; angles and dihedrals use degrees."
    ),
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
    "--config",
    "config_yaml",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    show_default=False,
    help="Base YAML configuration file applied before explicit CLI options.",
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
@add_scan_common_options(
    out_dir_default=OUT_DIR_SCAN2D,
    baseline_help="Reference for relative energy (kcal/mol): 'min' or 'first' (i=0,j=0).",
    dump_help="Write inner d2 scan TRJs per d1 slice.",
)
@add_ml_layer_detection_options()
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
    scan_list_raw: str,
    one_based: bool,
    dry_run: bool,
    max_step_size: float,
    max_angle_step_size: float,
    max_dihedral_step_size: float,
    bias_k: float,
    relax_max_cycles: int,
    opt_mode: str,
    dump: bool,
    out_dir: str,
    thresh: Optional[str],
    config_yaml: Optional[Path],
    ref_pdb: Optional[Path],
    preopt: bool,
    baseline: str,
    zmin: Optional[float],
    zmax: Optional[float],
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
    _is_param_explicit = make_is_param_explicit(ctx)

    set_convert_file_enabled(convert_files)
    time_start = time.perf_counter()
    yaml_cfg, _ = load_merged_yaml_cfg(config_yaml)
    from mlmm.cli.decorators import resolve_model_indices_setting
    model_indices_str, model_indices_one_based = resolve_model_indices_setting(
        ctx, yaml_cfg, model_indices_str, model_indices_one_based
    )

    # Validate input format: PDB/mmCIF directly, or XYZ with --ref-pdb.
    suffix = input_path.suffix.lower()
    if suffix not in (".pdb", ".cif", ".mmcif", ".xyz"):
        click.echo("ERROR: --input must be a PDB, mmCIF, or XYZ file.", err=True)
        sys.exit(2)
    if suffix == ".xyz" and ref_pdb is None:
        click.echo("ERROR: --ref-pdb is required when --input is an XYZ file.", err=True)
        sys.exit(2)

    tmp_root = None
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
            except click.BadParameter as exc:
                click.echo(f"ERROR: {exc}", err=True)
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
                except click.BadParameter as exc:
                    click.echo(f"ERROR: {exc}", err=True)
                    sys.exit(2)

            geom_cfg = dict(GEOM_KW)
            calc_cfg = dict(CALC_KW)
            bias_cfg = dict(BIAS_KW)

            sopt_kind = normalize_scan_opt_mode(opt_mode)
            opt_cfg, sopt_cfg = resolve_scan_optimizer_configs(
                yaml_cfg,
                opt_defaults=OPT_BASE_KW,
                lbfgs_defaults=LBFGS_KW,
                rfo_defaults=RFO_KW,
                kind=sopt_kind,
                thresh=thresh,
                relax_max_cycles=relax_max_cycles,
                print_every=print_every,
                is_param_explicit=_is_param_explicit,
            )

            apply_yaml_overrides(
                yaml_cfg,
                [
                    (geom_cfg, (("geom",),)),
                    (calc_cfg, (("calc",), ("mlmm",))),
                    (bias_cfg, (("bias",),)),
                ],
            )
            detect_layer_effective = (
                bool(detect_layer)
                if _is_param_explicit("detect_layer")
                else bool(calc_cfg.get("use_bfactor_layers", True))
            )
            charge, spin = resolve_charge_spin_or_raise(
                prepared_input, charge, spin,
                ligand_charge=ligand_charge, prefix="[scan2d]",
                model_pdb=model_pdb,
                model_indices_spec=model_indices_str,
                detect_layer=detect_layer_effective,
                yaml_cfg=yaml_cfg,
            )

            try:
                geom_freeze = _normalize_geom_freeze(geom_cfg.get("freeze_atoms"))
            except click.BadParameter as exc:
                click.echo(f"ERROR: {exc}", err=True)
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
            except click.BadParameter as exc:
                click.echo(f"ERROR: {exc}", err=True)
                sys.exit(2)
            freeze_atoms_final = list(geom_cfg.get("freeze_atoms") or [])
            calc_cfg["freeze_atoms"] = freeze_atoms_final

            if _is_param_explicit("out_dir"):
                opt_cfg["out_dir"] = out_dir
            opt_cfg["dump"] = False
            if bias_k is not None:
                bias_cfg["k"] = float(bias_k)

            out_dir_path = Path(opt_cfg["out_dir"]).resolve()
            spec_path = (
                Path(scan_list_raw)
                if is_scan_spec_file(scan_list_raw)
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
                tempfile.TemporaryDirectory(prefix="mlmm_scan2d_dry_run_")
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

            ref_pdb_resolve = source_path.resolve()

            click.echo(pretty_block("geom", format_freeze_atoms_for_echo(geom_cfg, key="freeze_atoms")))
            echo_calc = format_freeze_atoms_for_echo(filter_calc_for_echo(calc_cfg), key="freeze_atoms")
            click.echo(pretty_block("calc", echo_calc))
            echo_opt = strip_inherited_keys({**opt_cfg, "out_dir": str(out_dir_path)}, OPT_BASE_KW, mode="same")
            click.echo(pretty_block("opt", echo_opt))
            # Show only optimizer-specific settings, not inherited from opt_cfg
            echo_sopt = strip_inherited_keys(sopt_cfg, opt_cfg)
            click.echo(pretty_block(sopt_kind, echo_sopt))
            click.echo(pretty_block("bias", bias_cfg))

            pdb_atom_meta: List[Dict[str, Any]] = []
            if source_path.suffix.lower() == ".pdb":
                pdb_atom_meta = load_pdb_atom_metadata(source_path)

            scan_one_based = bool(one_based)
            scan_source = "--scan-lists"
            if spec_path is not None:
                parsed, raw_pairs, scan_one_based = parse_scan_spec_quads(
                    spec_path,
                    expected_len=2,
                    one_based_default=one_based,
                    atom_meta=pdb_atom_meta,
                    option_name="--scan-lists",
                    forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                    altloc_source=prepared_input.display_path,
                )
                scan_source = f"--scan-lists ({spec_path})"
            else:
                parsed, raw_pairs = parse_scan_list_quads(
                    scan_list_raw,
                    expected_len=2,
                    one_based=scan_one_based,
                    atom_meta=pdb_atom_meta,
                    option_name="--scan-lists",
                    forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                    altloc_source=prepared_input.display_path,
                )
            axis1, axis2 = parsed
            kind1, kind2 = coordinate_kind(axis1, is_range=True), coordinate_kind(axis2, is_range=True)
            unit1 = "Å" if kind1 == "distance" else "deg"
            unit2 = "Å" if kind2 == "distance" else "deg"
            atoms1, atoms2 = coordinate_atoms(axis1, is_range=True), coordinate_atoms(axis2, is_range=True)
            low1, high1 = coordinate_bounds(axis1)
            low2, high2 = coordinate_bounds(axis2)
            def _axis_payload(kind_axis, atoms_axis, low, high):
                payload = {
                    "kind": kind_axis,
                    "atoms_1based": [int(i) + 1 for i in atoms_axis],
                    "unit": coordinate_unit(kind_axis),
                    "low": float(low), "high": float(high),
                }
                if kind_axis == "distance":
                    payload.update(i=int(atoms_axis[0] + 1), j=int(atoms_axis[1] + 1))
                return payload
            frozen_set = set(map(int, freeze_atoms_final))
            for axis, entry in enumerate(parsed, start=1):
                atoms = coordinate_atoms(entry, is_range=True)
                if all(int(atom) in frozen_set for atom in atoms):
                    raise click.BadParameter(
                        "A scan restraint cannot contain only frozen atoms: "
                        f"axis d{axis}, atoms {[int(atom) + 1 for atom in atoms]}."
                    )
            d1_label_csv = (axis_label_csv("d1", *atoms1, scan_one_based, pdb_atom_meta, raw_pairs[0])
                            if kind1 == "distance" else f"d1_{kind1}_{'_'.join(str(i + 1) for i in atoms1)}_deg")
            d2_label_csv = (axis_label_csv("d2", *atoms2, scan_one_based, pdb_atom_meta, raw_pairs[1])
                            if kind2 == "distance" else f"d2_{kind2}_{'_'.join(str(i + 1) for i in atoms2)}_deg")
            d1_label_html = axis_label_html(d1_label_csv)
            d2_label_html = axis_label_html(d2_label_csv)
            if dry_run:
                emit(
                    pretty_block(
                        "dry_run_plan",
                        {
                            "input_geometry": str(source_path),
                            "output_dir": str(out_dir_path),
                            "scan_source": scan_source,
                            "one_based": bool(scan_one_based),
                            "d1_0based": tuple(axis1),
                            "d2_0based": tuple(axis2),
                            "charge": int(charge),
                            "spin": int(spin),
                            "detect_layer": bool(detect_layer_effective),
                            "backend": calc_cfg.get("backend", "uma"),
                            "embedcharge": bool(calc_cfg.get("embedcharge", False)),
                        },
                    ),
                )
                click.echo("[scan2d] --dry-run: input, charge/spin, and --scan-lists parse OK.")
                click.echo(f"[scan2d] input geometry  : {geom_input_path}")
                click.echo(f"[scan2d] resolved charge : {int(charge):+d}")
                click.echo(f"[scan2d] resolved spin   : {int(spin)} (multiplicity)")
                click.echo(f"[scan2d] out_dir         : {out_dir_path}")
                click.echo(
                    f"[scan2d] --scan-lists    : {scan_list_raw} "
                    f"→ {len(parsed)} axis tuples"
                )
                click.echo(f"[scan2d] preopt={bool(preopt)}")
                click.echo("[scan2d] No 2D scan was executed.")
                layer_scratch.cleanup()
                emit_dry_run_complete()
                return
            click.echo(
                pretty_block(
                    "scan-list",
                    {"d1": format_coordinate(axis1, is_range=True), "d2": format_coordinate(axis2, is_range=True)},
                )
            )
            if pdb_atom_meta:
                emit("[scan2d] PDB atom details for scanned pairs:", detail=True)
                legend = PDB_ATOM_META_HEADER
                emit(f"        legend: {legend}", detail=True)
                for label, atoms in (("d1", atoms1), ("d2", atoms2)):
                    for pos, atom in enumerate(atoms, start=1):
                        emit(f"  {label} atom {pos}: {format_pdb_atom_metadata(pdb_atom_meta, atom)}", detail=True)

            # Directory layout: final outputs under out_dir/, optimizer scratch in a temporary directory
            tmp_root = Path(tempfile.mkdtemp(prefix="scan2d_tmp_"))
            final_dir, grid_dir = prepare_grid_scan_output(
                out_dir_path,
                fixed_names=(
                    "surface.csv",
                    "scan2d_map.png",
                    "scan2d_landscape.html",
                    "result.json",
                    "summary.json",
                ),
                protected_inputs=(
                    input_path,
                    source_path,
                    geom_input_path,
                    real_parm7,
                    model_pdb,
                    model_pdb_path,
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
            tmp_opt_dir = tmp_root / "opt"
            ensure_dir(tmp_opt_dir)

            freeze = list(geom_cfg.get("freeze_atoms") or [])
            coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
            geom_outer = geom_loader(
                geom_input_path,
                coord_type=coord_type,
                freeze_atoms=freeze,
            )
            if freeze:
                try:
                    geom_outer.freeze_atoms = np.array(freeze, dtype=int)
                except Exception:
                    logger.debug("Failed to set freeze_atoms on geometry", exc_info=True)

            base_calc = mlmm(**calc_cfg)
            biased = HarmonicBiasCalculator(base_calc, k=float(bias_cfg["k"]))
            _make_relax = (
                _make_lbfgs if sopt_kind == "lbfgs"
                else functools.partial(_make_rfo, calc_cfg=calc_cfg)
            )

            echo_resolved_device()

            raw_anchor = _snapshot_geometry(geom_outer)
            _preopt_conv: Optional[bool] = None
            if preopt:
                click.echo("[preopt] Unbiased relaxation of the initial structure ...")
                geom_outer.set_calculator(base_calc)
                optimizer0 = _make_relax(
                    geom_outer,
                    sopt_cfg,
                    opt_cfg,
                    max_step_bohr=float(max_step_size) * ANG2BOHR,
                    out_dir=tmp_opt_dir,
                    prefix="preopt",
                )
                try:
                    optimizer0.run()
                    _preopt_conv = optimizer_converged_bit(optimizer0)
                except ZeroStepLength:
                    click.echo("[preopt] ZeroStepLength — continuing.", err=True)
                    _preopt_conv = optimizer_converged_bit(optimizer0)
                except OptimizationError as exc:
                    click.echo(f"[preopt] OptimizationError — {exc}", err=True)
                    _preopt_conv = False

                if _preopt_conv is not True or not np.isfinite(
                    np.asarray(geom_outer.coords3d, dtype=float)
                ).all():
                    click.echo(
                        "[preopt] Result is not a finite converged structure; restoring "
                        "the unoptimized anchor for scan initialization.",
                        err=True,
                    )
                    _preopt_conv = False
                    geom_outer = _snapshot_geometry(raw_anchor)

            records: List[Dict[str, Any]] = []
            outer_states: List[Dict[str, Any]] = []
            inner_states: List[Dict[str, Any]] = []

            # Measure reference distances on the (pre)optimized structure
            d1_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis1, is_range=True)
            d2_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis2, is_range=True)
            if math.isfinite(d1_ref) and math.isfinite(d2_ref):
                click.echo(
                    f"[center] reference coordinate values: "
                    f"d1 = {d1_ref:.3f} {unit1}, d2 = {d2_ref:.3f} {unit2}"
                )

                # Unbiased energy of the (pre)optimized structure for inclusion in the PES
                preopt_energy_h = unbiased_energy_hartree(geom_outer, base_calc)

                # Write preoptimized structure into the grid directory with distance-based name
                d1_ref_tag = distance_tag(d1_ref)
                d2_ref_tag = distance_tag(d2_ref)
                preopt_xyz_path = grid_dir / f"preopt_i{d1_ref_tag}_j{d2_ref_tag}.xyz"
                preopt_artifact_written = False
                try:
                    xyz_pre = xyz_string_with_energy(geom_outer, energy=preopt_energy_h)
                    with open(preopt_xyz_path, "w") as handle:
                        handle.write(xyz_pre)
                    preopt_artifact_written = True

                    if convert_files:
                        convert_and_annotate_xyz_to_pdb(
                            preopt_xyz_path,
                            ref_pdb_resolve,
                            preopt_xyz_path.with_suffix(".pdb"),
                            model_pdb_path,
                            freeze_atoms_final,
                        )
                except Exception as exc:
                    click.echo(
                        f"[write] WARNING: failed to write or convert {preopt_xyz_path.name}: {exc}",
                        err=True,
                    )

                records.append(
                    {
                        "i": -1,
                        "j": -1,
                        "d1_A": float(d1_ref),
                        "d2_A": float(d2_ref),
                        "energy_hartree": preopt_energy_h,
                        "bias_converged": _preopt_conv,
                        "artifact_written": preopt_artifact_written,
                        "is_preopt": True,
                    }
                )
                preopt_accepted = (
                    preopt
                    and _preopt_conv is True
                    and math.isfinite(preopt_energy_h)
                    and preopt_artifact_written
                )
                if preopt and not preopt_accepted:
                    click.echo(
                        "[preopt] Result is not scientifically usable; restoring "
                        "the unoptimized anchor for scan initialization.",
                        err=True,
                    )
                    geom_outer = _snapshot_geometry(raw_anchor)
                    d1_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis1, is_range=True)
                    d2_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis2, is_range=True)

            else:
                if preopt:
                    click.echo(
                        "[preopt] Result has non-finite scan coordinates; restoring "
                        "the unoptimized anchor for scan initialization.",
                        err=True,
                    )
                    _preopt_conv = False
                    geom_outer = _snapshot_geometry(raw_anchor)
                    d1_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis1, is_range=True)
                    d2_ref = coordinate_value(np.asarray(geom_outer.coords3d), axis2, is_range=True)
                if not (math.isfinite(d1_ref) and math.isfinite(d2_ref)):
                    click.echo(
                        "[center] WARNING: failed to determine reference distances; using grid order as-is.",
                        err=True,
                    )
                d1_ref_tag = None
                d2_ref_tag = None

            if math.isfinite(d1_ref) and math.isfinite(d2_ref):
                inner_states.append({"d1_A": d1_ref, "d2_A": d2_ref, "geom": geom_outer})

            # Build distance grids and reorder so that scanning starts near the reference structure
            cap1 = coordinate_step_cap(kind1, max_step_size, max_angle_step_size, max_dihedral_step_size)
            cap2 = coordinate_step_cap(kind2, max_step_size, max_angle_step_size, max_dihedral_step_size)
            d1_values = values_from_bounds(low1, high1, cap1)
            d2_values = values_from_bounds(low2, high2, cap2)
            step1 = abs(d1_values[1] - d1_values[0]) if len(d1_values) > 1 else cap1
            step2 = abs(d2_values[1] - d2_values[0]) if len(d2_values) > 1 else cap2
            used_grid_stems: set[str] = set()

            d1_values = _sort_values_by_reference(d1_values, d1_ref, kind1)
            d2_values = _sort_values_by_reference(d2_values, d2_ref, kind2)

            N1, N2 = len(d1_values), len(d2_values)
            emit(f"[grid] d1 steps = {N1}  values({unit1})={list(map(lambda x: f'{x:.3f}', d1_values))}", narrative=True)
            emit(f"[grid] d2 steps = {N2}  values({unit2})={list(map(lambda x: f'{x:.3f}', d2_values))}", narrative=True)
            emit(f"[grid] total grid points = {N1 * N2}", narrative=True)

            max_step_bohr = float(max_step_size) * ANG2BOHR
            geom_initial = geom_outer

            for i_idx, d1_target in enumerate(d1_values):
                d1_tag = distance_tag(d1_target)
                click.echo(f"\n--- d1 step {i_idx + 1}/{N1} : target = {d1_target:.3f} {unit1} ---")

                # Choose the closest previously visited structure (in d1) as the
                # starting point for the d1-biased relaxation.
                start_outer = _select_closest_state_1d(outer_states, float(d1_target), kind1)
                if start_outer is None:
                    start_outer = geom_initial
                geom_outer = _snapshot_geometry(start_outer)

                geom_outer.set_calculator(biased)
                biased.set_restraints([(*atoms1, float(d1_target))])
                geom_outer.set_calculator(biased)

                opt1 = _make_relax(
                    geom_outer,
                    sopt_cfg,
                    opt_cfg,
                    max_step_bohr=max_step_bohr,
                    out_dir=tmp_opt_dir,
                    prefix=f"d1_{i_idx:03d}",
                )
                _outer_conv: Optional[bool] = None
                try:
                    opt1.run()
                    _outer_conv = optimizer_converged_bit(opt1)
                except ZeroStepLength:
                    click.echo(f"[d1 {i_idx}] ZeroStepLength — continuing to d2 scan.", err=True)
                    _outer_conv = optimizer_converged_bit(opt1)
                except OptimizationError as exc:
                    click.echo(f"[d1 {i_idx}] OptimizationError — {exc}", err=True)
                    _outer_conv = False

                coords_outer = np.asarray(geom_outer.coords3d, dtype=float)
                d1_cur_outer = coordinate_value(coords_outer, axis1, is_range=True)
                if _outer_conv is True and np.isfinite(coords_outer).all() and math.isfinite(d1_cur_outer):
                    outer_states.append({"d1_A": d1_cur_outer, "geom": geom_outer})
                    try:
                        d2_cur_outer = coordinate_value(coords_outer, axis2, is_range=True)
                    except ZeroDivisionError:
                        d2_cur_outer = float("nan")
                    if math.isfinite(d2_cur_outer):
                        inner_states.append(
                            {"d1_A": d1_cur_outer, "d2_A": d2_cur_outer, "geom": geom_outer}
                        )
                else:
                    geom_outer = start_outer

                trj_blocks = [] if dump else None

                for j_idx, d2_target in enumerate(d2_values):
                    d2_tag = distance_tag(d2_target)

                    # For each (d1, d2) grid point, choose as initial structure the
                    # previously visited geometry whose scanned distances are closest
                    # to the current targets.
                    start_inner = _select_closest_state(
                        inner_states, float(d1_target), float(d2_target), kind1, kind2,
                        step1, step2,
                    )
                    if start_inner is None:
                        # Fallback: use the d1-relaxed structure for this slice.
                        start_inner = geom_outer
                    geom_inner = _snapshot_geometry(start_inner)
                    geom_inner.set_calculator(biased)

                    biased.set_restraints([(*atoms1, float(d1_target)), (*atoms2, float(d2_target))])

                    opt2 = _make_relax(
                        geom_inner,
                        sopt_cfg,
                        opt_cfg,
                        max_step_bohr=max_step_bohr,
                        out_dir=tmp_opt_dir,
                        prefix=f"d1_{i_idx:03d}_d2_{j_idx:03d}",
                    )
                    # a normal (non-raising) run is NOT convergence — read
                    # the optimizer's explicit tri-state bit rather than assume True.
                    converged: Optional[bool] = None
                    try:
                        opt2.run()
                        converged = optimizer_converged_bit(opt2)
                    except ZeroStepLength:
                        click.echo(
                            f"[d1 {i_idx}, d2 {j_idx}] ZeroStepLength — recorded anyway.",
                            err=True,
                        )
                        converged = optimizer_converged_bit(opt2)
                    except OptimizationError as exc:
                        click.echo(f"[d1 {i_idx}, d2 {j_idx}] OptimizationError — {exc}", err=True)
                        converged = False

                    energy_h = unbiased_energy_hartree(geom_inner, base_calc)

                    d1_cur = coordinate_value(np.asarray(geom_inner.coords3d), axis1, is_range=True)
                    d2_cur = coordinate_value(np.asarray(geom_inner.coords3d), axis2, is_range=True)

                    # Distance-based filenames: e.g., point_i125_j324.xyz for d1=1.25 Å, d2=3.24 Å
                    point_stem = claim_unique_scan_stem(
                        f"point_i{d1_tag}_j{d2_tag}",
                        (i_idx, j_idx),
                        used_grid_stems,
                    )
                    xyz_path = grid_dir / f"{point_stem}.xyz"
                    _artifact_written = False
                    xyz_block = xyz_string_with_energy(geom_inner, energy=energy_h)
                    try:
                        with open(xyz_path, "w") as handle:
                            handle.write(xyz_block)
                        _artifact_written = True

                        # Convert grid-point XYZ to PDB (with B-factor annotation)
                        if convert_files:
                            convert_and_annotate_xyz_to_pdb(
                                xyz_path,
                                ref_pdb_resolve,
                                xyz_path.with_suffix(".pdb"),
                                model_pdb_path,
                                freeze_atoms_final,
                            )
                    except Exception as exc:
                        click.echo(
                            f"[write] WARNING: failed to write or convert {xyz_path.name}: {exc}",
                            err=True,
                        )

                    if (
                        converged is True
                        and math.isfinite(energy_h)
                        and math.isfinite(d1_cur)
                        and math.isfinite(d2_cur)
                        and _artifact_written
                    ):
                        inner_states.append(
                            {
                                "d1_A": float(d1_cur),
                                "d2_A": float(d2_cur),
                                "geom": _snapshot_geometry(geom_inner),
                            }
                        )

                    if dump and trj_blocks is not None:
                        trj_blocks.append(xyz_block)

                    records.append(
                        {
                            "i": int(i_idx),
                            "j": int(j_idx),
                            "d1_A": float(d1_cur),
                            "d2_A": float(d2_cur),
                            "target_d1_A": float(d1_target),
                            "target_d2_A": float(d2_target),
                            "energy_hartree": energy_h,
                            "bias_converged": converged,
                            "artifact_written": bool(_artifact_written),
                            "geometry_file": (
                                str(Path("grid") / xyz_path.name)
                                if _artifact_written
                                else None
                            ),
                            "is_preopt": False,
                        }
                    )

                if dump and trj_blocks:
                    trj_path = grid_dir / f"inner_path_d1_{i_idx:03d}_trj.xyz"
                    try:
                        with open(trj_path, "w") as handle:
                            handle.write("".join(trj_blocks))
                        click.echo(f"[write] Wrote '{trj_path}'.")

                        # Convert inner-path TRJ to multi-model PDB (with B-factor annotation)
                        if convert_files:
                            convert_and_annotate_xyz_to_pdb(
                                trj_path,
                                ref_pdb_resolve,
                                grid_dir / f"inner_path_d1_{i_idx:03d}.pdb",
                                model_pdb_path,
                                freeze_atoms_final,
                            )
                    except Exception as exc:
                        click.echo(
                            f"[write] WARNING: failed to write or convert '{trj_path}': {exc}",
                            err=True,
                        )

            df = pd.DataFrame.from_records(records)
            if df.empty:
                click.echo("No grid records produced; aborting.", err=True)
                sys.exit(1)

            # Seed/reference-minimum eligibility: only points whose
            # optimizer explicitly converged with a finite unbiased energy may
            # define the baseline or the reported minimum. Failed/nonconverged
            # rows are retained in surface.csv for diagnostics but excluded here.
            df["seed_eligible"] = seed_eligible_mask(records)
            _elig_df = df[df["seed_eligible"]]

            def _eligible_min() -> float:
                if not _elig_df.empty:
                    return float(_elig_df["energy_hartree"].min())
                click.echo(
                    "No converged finite grid point with a written geometry "
                    "is available; relative energies and interpolation are "
                    "disabled.",
                    err=True,
                )
                return float("nan")

            if baseline == "first":
                mask = (df["i"] == 0) & (df["j"] == 0) & df["seed_eligible"]
                if mask.sum() == 0:
                    click.echo("WARNING: baseline='first' but no eligible grid point (0,0); falling back to eligible min.", err=True)
                    ref = _eligible_min()
                else:
                    ref = float(df.loc[mask, "energy_hartree"].iloc[0])
            else:
                ref = _eligible_min()
            df["energy_kcal"] = (df["energy_hartree"] - ref) * AU2KCALPERMOL
            df["d1_label"] = d1_label_csv
            df["d2_label"] = d2_label_csv
            for axis_number, axis_kind in ((1, kind1), (2, kind2)):
                df[f"q{axis_number}"] = df[f"d{axis_number}_A"]
                df[f"q{axis_number}_unit"] = coordinate_unit(axis_kind)
                target_column = f"target_d{axis_number}_A"
                if target_column in df.columns:
                    df[f"target_q{axis_number}"] = df[target_column]

            surface_csv = final_dir / "surface.csv"
            # Keep internal-only eligibility columns out of the public CSV so a
            # genuinely converged run's surface.csv schema is unchanged.
            _csv_drop = [
                c
                for c in ("seed_eligible", "artifact_written", "geometry_file")
                if c in df.columns
            ]
            df.drop(columns=_csv_drop).to_csv(surface_csv, index=False)
            click.echo(f"[write] Wrote '{surface_csv}'.")

            # ===== Plots (RBF on a fixed 50×50 grid, unified layout, placed under final_dir) =====
            d1_points = df["d1_A"].to_numpy(dtype=float)
            d2_points = df["d2_A"].to_numpy(dtype=float)
            if kind1 == "dihedral":
                d1_targets = (
                    df["target_d1_A"].to_numpy(dtype=float)
                    if "target_d1_A" in df.columns
                    else None
                )
                d1_points = unwrap_dihedral_plot_values(d1_points, d1_targets)
            if kind2 == "dihedral":
                d2_targets = (
                    df["target_d2_A"].to_numpy(dtype=float)
                    if "target_d2_A" in df.columns
                    else None
                )
                d2_points = unwrap_dihedral_plot_values(d2_points, d2_targets)
            z_points = df["energy_kcal"].to_numpy(dtype=float)
            mask = (
                np.isfinite(d1_points)
                & np.isfinite(d2_points)
                & np.isfinite(z_points)
                & df["seed_eligible"].to_numpy(dtype=bool)
            )
            if not np.any(mask) and plot_enabled():
                click.echo("[plot] No finite data for plotting.")
            n_unique, support_rank = _rbf_support(
                d1_points[mask], d2_points[mask]
            )
            # Too few or collinear usable points: keep surface.csv, skip only the plots.
            plots_written = plot_enabled() and n_unique >= 3 and support_rank >= 2
            png2d = final_dir / "scan2d_map.png"
            if not plots_written:
                if n_unique and plot_enabled():
                    click.echo(
                        "[plot] NOTE: Plots skipped: a 2D energy surface needs at least "
                        "three non-collinear converged finite grid points; found "
                        f"{n_unique} unique point(s) with geometric rank {support_rank}.",
                        err=True,
                    )
            else:
                x_min, x_max = float(np.min(d1_points[mask])), float(np.max(d1_points[mask]))
                y_min, y_max = float(np.min(d2_points[mask])), float(np.max(d2_points[mask]))

                xi = np.linspace(x_min, x_max, 50)
                yi = np.linspace(y_min, y_max, 50)
                XI, YI = np.meshgrid(xi, yi)

                x_span, y_span = (x_max - x_min) or 1.0, (y_max - y_min) or 1.0
                rbf = Rbf(
                    (d1_points[mask] - x_min) / x_span,
                    (d2_points[mask] - y_min) / y_span,
                    z_points[mask],
                    function="multiquadric",
                )
                ZI = rbf((XI - x_min) / x_span, (YI - y_min) / y_span)

                vmin = float(np.nanmin(ZI)) if zmin is None else float(zmin)
                vmax = float(np.nanmax(ZI)) if zmax is None else float(zmax)
                if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
                    vmin, vmax = float(np.nanmin(ZI)), float(np.nanmax(ZI))

                # Choose neat contour/tick steps
                def _nice_step(span: float) -> float:
                    if span <= 0:
                        return 1.0
                    raw = span / 6.0
                    mag = 10 ** math.floor(math.log10(raw))
                    candidates = (0.5, 1, 2, 5, 10, 20)
                    # start with the first candidate
                    best = candidates[0] * mag
                    best_err = abs(best - raw)
                    for m in candidates[1:]:
                        s = m * mag
                        err = abs(s - raw)
                        if err < best_err:
                            best, best_err = s, err
                    return best

                c_step = _nice_step(vmax - vmin)
                c_start = math.floor(vmin / c_step) * c_step
                c_end = math.ceil(vmax / c_step) * c_step

                # ---- 2D contour plot (PNG with explicit size) ----
                png2d = final_dir / "scan2d_map.png"
                try:
                    fig2d = _contour_figure(
                        xi, yi, ZI, vmin, vmax,
                        np.arange(c_start, c_end + 0.5 * c_step, c_step),
                        d1_label_html, d2_label_html,
                    )
                    write_figure(fig2d, png2d)
                except Exception as e:
                    click.echo(
                        f"[plot] NOTE: PNG export skipped: {e}",
                        err=True,
                    )
                else:
                    click.echo(f"[plot] Wrote '{png2d}'.")

                # ---- 3D surface plus the authored coloured base-plane projection ----
                spread = vmax - vmin if (vmax > vmin) else 1.0
                z_bottom = vmin - spread
                z_top = vmax

                # Avoid ticks below zmin (= vmin) and snap to sensible values
                z_step = _nice_step(vmax - vmin)
                z_start_tick = math.ceil(vmin / z_step) * z_step  # First tick must be ≥ vmin
                z_ticks = np.arange(z_start_tick, z_top + 0.5 * z_step, z_step).tolist()

                surface3d = go.Surface(
                    x=XI,
                    y=YI,
                    z=ZI,
                    colorscale="plasma",
                    cmin=vmin,
                    cmax=vmax,
                    colorbar=dict(
                        title=dict(text="(kcal/mol)", side="top", font=dict(size=16, color="#1C1C1C")),
                        tickfont=dict(size=14, color="#1C1C1C"),
                        ticks="inside",
                        ticklen=10,
                        tickcolor="#1C1C1C",
                        outlinecolor="#1C1C1C",
                        outlinewidth=2,
                        lenmode="fraction",
                        len=1.11,
                        x=1.05,
                        y=0.53,
                        xanchor="left",
                        yanchor="middle",
                    ),
                    contours={
                        "z": {
                            "show": True,
                            "start": c_start,
                            "end": c_end,
                            "size": c_step,
                            "color": "black",
                        }
                    },
                    name="3D Surface",
                )

                plane_z = z_bottom + 0.005
                plane_proj = go.Surface(
                    x=XI,
                    y=YI,
                    z=np.full_like(ZI, plane_z),
                    surfacecolor=ZI,
                    colorscale="plasma",
                    cmin=vmin,
                    cmax=vmax,
                    showscale=False,
                    opacity=1.0,
                    name="2D Contour Projection (Bottom)",
                )

                contour_levels = np.arange(
                    c_start, c_end + 0.5 * c_step, c_step, dtype=float
                )
                contour_x, contour_y = _contour_line_segments(XI, YI, ZI, contour_levels)
                contour_z = z_bottom + 0.01
                bottom_contours = go.Scatter3d(
                    x=contour_x,
                    y=contour_y,
                    z=[contour_z if value is not None else None for value in contour_x],
                    mode="lines",
                    line=dict(color="black", width=3),
                    hoverinfo="skip",
                    showlegend=False,
                    name="2D Contour Lines (Bottom)",
                )

                # The generated artifact keeps the original scientific rendering.
                # Notebook-only white grid controls are injected only into the linked
                # Results card and therefore never modify this authored HTML.
                fig3d = go.Figure(data=[surface3d, plane_proj, bottom_contours])
                fig3d.update_layout(
                    title="Energy Landscape with 2D PES Scan",
                    width=800,
                    height=700,
                    scene=dict(
                        bgcolor="rgba(0,0,0,0)",
                        xaxis=dict(
                            title=d1_label_html,
                            range=[x_min, x_max],
                            showline=True,
                            linewidth=4,
                            linecolor="#1C1C1C",
                            mirror=True,
                            ticks="inside",
                            tickwidth=4,
                            tickcolor="#1C1C1C",
                            gridcolor="rgba(0,0,0,0.1)",
                            zerolinecolor="rgba(0,0,0,0.1)",
                            showbackground=False,
                        ),
                        yaxis=dict(
                            title=d2_label_html,
                            range=[y_min, y_max],
                            showline=True,
                            linewidth=4,
                            linecolor="#1C1C1C",
                            mirror=True,
                            ticks="inside",
                            tickwidth=4,
                            tickcolor="#1C1C1C",
                            gridcolor="rgba(0,0,0,0.1)",
                            zerolinecolor="rgba(0,0,0,0.1)",
                            showbackground=False,
                        ),
                        zaxis=dict(
                            title="Potential Energy (kcal/mol)",
                            range=[z_bottom, z_top],
                            tickmode="array",
                            tickvals=z_ticks,
                            showline=True,
                            linewidth=4,
                            linecolor="#1C1C1C",
                            mirror=True,
                            ticks="inside",
                            tickwidth=4,
                            tickcolor="#1C1C1C",
                            showgrid=True,
                            gridcolor="rgba(0,0,0,0.1)",
                            zerolinecolor="rgba(0,0,0,0.1)",
                            showbackground=False,
                        ),
                    ),
                    margin=dict(l=10, r=20, b=10, t=40),
                    paper_bgcolor="white",
                )

                html3d = final_dir / "scan2d_landscape.html"
                fig3d.write_html(
                    str(html3d),
                    config={"responsive": True, "displaylogo": False},
                    default_width="100%",
                    default_height="100%",
                )
                click.echo(f"[plot] Wrote '{html3d}'.")

            from mlmm.core.utils import write_result_json

            files = {"surface_csv": "surface.csv"}
            if plots_written:
                files["scan2d_landscape_html"] = "scan2d_landscape.html"
                if png2d.is_file():
                    files["scan2d_map_png"] = "scan2d_map.png"

            result_data = _build_scan2d_result_payload(
                records=records,
                calc_cfg=calc_cfg,
                pair1=_axis_payload(kind1, atoms1, low1, high1),
                pair2=_axis_payload(kind2, atoms2, low2, high2),
                files=files,
            )
            record_completion(result_data, command="scan2d")
            if out_json:
                write_result_json(
                    final_dir, result_data,
                    command="scan2d",
                    elapsed_seconds=time.perf_counter() - time_start,
                )

            emit(
                format_elapsed("[time] Elapsed Time for 2D Scan", time_start),
                narrative=True,
            )

    except KeyboardInterrupt:
        click.echo("\nInterrupted by user.", err=True)
        sys.exit(130)
    except OutputCollisionError:
        raise
    except Exception as exc:
        render_cli_exception(exc, label="2D scan", out_dir=out_dir, command="scan2d", time_start=time_start)
    finally:
        if tmp_root is not None:
            shutil.rmtree(tmp_root, ignore_errors=True)
        # Release GPU memory so subsequent pipeline stages don't OOM
        base_calc = geom_outer = geom_inner = optimizer0 = None
        gc.collect()  # break cyclic refs inside torch.nn.Module
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

cli.callback = completion_guard(cli.callback)
