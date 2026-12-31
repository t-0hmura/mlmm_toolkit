"""End-to-end ML/MM extraction, path, TS, IRC, frequency, and DFT workflow."""

from __future__ import annotations

from mlmm.core.plotting import add_plot_option, plot_enabled

from mlmm.cli.completion import completion_guard, record_completion

from collections.abc import Mapping
from copy import deepcopy
from functools import wraps
from dataclasses import dataclass, replace
from pathlib import Path
from types import MappingProxyType
from typing import List, Sequence, Optional, Set, Tuple, Dict, Any
import shutil
import tempfile

import gc
import logging
import shlex
import sys
import math
import click
from mlmm.core.output import emit
from mlmm.cli.common_options import (
    add_allow_charge_mult_mismatch_option,
    add_backend_model_option, add_embedcharge_hessian_option,
    add_calc_file_option,
    add_compile_option,
    add_coord_type_option,
    add_deterministic_option,
    add_precision_option,
    add_precision_post_option,
    add_print_every_option,
    add_workers_options,
)
from mlmm.cli.common_options import add_dft_calculator_options
from mlmm.cli.decorators import canonicalize_calculator_section, make_is_param_explicit
# presentation dependency (workflow -> cli). One advanced-help callback +
# one visibility loop, shared with the lazily-loaded subcommands.
from mlmm.cli.help_pages import _show_advanced_subcommand_help, _hide_advanced_options
import time
import json
import yaml
import numpy as np
import torch

from mlmm.cli.bool_compat import BoolCompatCommand

logger = logging.getLogger(__name__)


def _validate_postprocessing_dependencies(
    *, do_tsopt: bool, do_thermo: bool, do_dft: bool
) -> None:
    if (do_thermo or do_dft) and not do_tsopt:
        raise click.UsageError(
            "`all --thermo` and `all --dft` require `--tsopt`; an unoptimized "
            "MEP highest-energy image is not a validated transition state."
        )


def _require_both_irc_directions(merged_yaml_cfg: Any, *, do_tsopt: bool) -> None:
    """Reject a one-sided IRC: its open end is the TS, not a reactant or product."""
    irc_cfg = merged_yaml_cfg.get("irc") if isinstance(merged_yaml_cfg, Mapping) else None
    if not do_tsopt or not isinstance(irc_cfg, Mapping):
        return
    off = [name for name in ("forward", "backward") if name in irc_cfg and not irc_cfg[name]]
    if off:
        raise click.UsageError(
            "`all` needs both IRC directions to find the reactant and the product; "
            f"remove irc.{' and irc.'.join(off)}: false from the YAML or run `irc` on its own."
        )


def _reject_redundant_dft_postprocessing(
    *, effective_backend: str, do_dft: bool
) -> None:
    """Reject a post-DFT stage while the primary pipeline already uses DFT."""

    if do_dft and str(effective_backend).strip().lower() == "dft":
        raise click.UsageError(
            "`--dft` cannot be combined with the effective calculator backend "
            "`dft`. Finish the DFT pipeline first, then run `mlmm sp -b dft ...` "
            "in a separate process/job so the pipeline calculator and its VRAM "
            "are released before the final single point."
        )


def _resolve_post_optimizer_mode(
    *,
    opt_mode_norm: str,
    opt_mode_set: bool,
    opt_mode_post_norm: Optional[str],
    opt_mode_post_set: bool,
) -> str:
    """Resolve the shared TSOPT and post-IRC endpoint optimizer preset."""
    if opt_mode_post_set and opt_mode_post_norm in {"grad", "hess"}:
        return opt_mode_post_norm
    if opt_mode_set and opt_mode_norm in {"grad", "hess"}:
        return opt_mode_norm
    return "hess"

# Biopython for PDB parsing (post-processing helpers)
from Bio import PDB

# pysisyphus helpers/constants
from pysisyphus.helpers import geom_loader
from pysisyphus.constants import BOHR2ANG, AU2KCALPERMOL

# Local imports from the package
from mlmm.workflows.extract import (
    AtomLimitError,
    _substrate_residues_for_structs,
    add_selection_options,
    amino_acids_with_modified_residues,
    compute_charge_summary,
    extract_api,
    load_structure,
    log_charge_summary,
    resolve_selection,
)
from mlmm.workflows.charge_prep import (
    configured_model_charge_spin,
    infer_present_terminal_cap_ids,
)
from mlmm.workflows._hessian_device import explicit_hessian_device
from mlmm.workflows._microiteration import validate_quadmac
from mlmm.workflows import path_search as _path_search
from mlmm.workflows import path_opt as _path_opt
from mlmm.workflows import opt as _opt_cli
from mlmm.workflows import tsopt as _ts_opt
from mlmm.workflows import freq as _freq_cli
from mlmm.workflows import irc as _irc_cli

from mlmm.io.trj2fig import build_figure, run_trj2fig, transform_series
from mlmm.io.static_figure import write_figure
from mlmm.io.path_mode_cache import load_path_mode_cache, write_path_mode_cache
from mlmm.io.bio_pdb import ResumedResidueBuilder
from mlmm.io.pdb_indexing import INTERNAL_MODEL_IDS
from mlmm.io.summary import (
    emit_method_citations,
    format_endpoint_connectivity_warning,
    format_ts_check_warnings,
    format_result_warning,
    method_references,
    write_summary_log,
)
from mlmm.io.structure_formats import (
    attach_template_metadata,
    coordinate_template_for,
    register_coordinate_template,
    register_output_template_and_write_cif,
    restore_pdb_terminal_resnames,
    unregister_coordinate_template,
)
from mlmm.workflows.align_freeze import (
    align_and_refine_sequence_inplace,
    alignment_failed_pair_indices,
)
from mlmm.core.defaults import (
    GEOM_KW_DEFAULT,
    MICROITER_KW,
    MLMM_CALC_KW,
    OUT_DIR_ALL,
    SEGMENTS_DIRNAME,
    THRESH_CHOICES,
    WORK_DIRNAME,
    fresh_dmf_config,
)
from mlmm.core.utils import (
    _count_atoms_in_file,
    _parse_freeze_atoms,
    apply_yaml_overrides,
    apply_ref_pdb_override,
    build_energy_diagram,
    close_matplotlib_figures,
    convert_xyz_to_pdb,
    classify_bfactor_layer,
    ensure_dir,
    emit_dry_run_complete,
    format_elapsed,
    has_valid_layer_bfactors,
    prepare_input_structure,
    reject_altloc_integer_indices,
    PreparedInputStructure,
    load_yaml_dict,
    load_pdb_atom_metadata,
    parse_scan_list_triples,
    read_bfactors_from_pdb,
    read_xyz_as_blocks,
    read_xyz_first_last,
    resolve_ml_layer_assignment,
    verbose_level,
    yaml_section_has_key,
    xyz_blocks_first_last,
)
from mlmm.workflows._opt_freq_common import _normalize_geom_freeze
from mlmm.core.result_commit import (
    commit_exact_bytes,
    commit_json_exact,
    with_current_run_id,
)
from mlmm.workflows._run_session import (
    CalculatorLease,
    InvocationManifest,
    RunSession,
    claim_public_output as _claim_public_output,
    current_key_output_files as _current_key_output_files,
    current_output_paths as _current_output_paths,
    declare_public_output as _declare_public_output,
    public_output_key as _public_output_key,
    refresh_current_public_outputs as _refresh_current_public_outputs,
)
from mlmm.workflows._segment_resume import (
    build_resume_identity,
    file_sha256,
    invalidate_from_segment,
    resume_checkpoint,
    load_previous_manifest,
    next_resume_segment,
    parm7_content_sha256,
    preferred_endpoint_trajectories,
    retained_energy_diagrams,
    retained_post_segments,
    retained_public_artifact,
    validate_resume_identity,
    validate_resume_post_precision,
)
from mlmm.cli.decorators import load_merged_yaml_cfg
from mlmm.cli.preflight import validate_existing_files
from mlmm.workflows import scan as _scan_cli
from mlmm.domain.add_elem_info import assign_elements as _assign_elem_info
from mlmm.workflows.define_layer import define_layers as _define_layers
from mlmm.backends import fp64_rerun_available
from mlmm.backends.mlmm_calc import mlmm as _mlmm_calc
from mlmm.workflows.mm_parm import (
    Args as _AutoMMArgs,
    ambertools_command_paths as _ambertools_command_paths,
    missing_ambertools_commands as _missing_ambertools_commands,
    parse_ligand_charge as _mm_parse_ligand_charge,
    parse_ligand_mult as _mm_parse_ligand_mult,
    run_pipeline as _mm_run,
)



_CALC_CONFIG_ONLY_KEYS = frozenset(
    {
        "backend_model",
        "charge",
        "model_indices_one_based",
        "model_indices_str",
        "model_indices",
        "model_indices_base",
        "precision",
        "spin",
    }
)


def _freeze_calc_value(value: Any) -> Any:
    """Recursively freeze a resolved calculator value for request-local reuse."""

    if isinstance(value, Mapping):
        return MappingProxyType(
            {str(key): _freeze_calc_value(item) for key, item in value.items()}
        )
    if isinstance(value, (list, tuple)):
        return tuple(_freeze_calc_value(item) for item in value)
    if isinstance(value, set):
        return frozenset(_freeze_calc_value(item) for item in value)
    return deepcopy(value)


def _thaw_calc_value(value: Any) -> Any:
    """Return an independent mutable value from :func:`_freeze_calc_value`."""

    if isinstance(value, Mapping):
        return {str(key): _thaw_calc_value(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return [_thaw_calc_value(item) for item in value]
    if isinstance(value, frozenset):
        return {_thaw_calc_value(item) for item in value}
    return deepcopy(value)


@dataclass(frozen=True)
class _ResolvedCalculatorTemplate:
    """Immutable calculator configuration shared by one ``all`` invocation."""

    values: Mapping[str, Any]

    @classmethod
    def from_mapping(cls, values: Mapping[str, Any]) -> "_ResolvedCalculatorTemplate":
        cleaned = {
            str(key): value
            for key, value in values.items()
            if key not in _CALC_CONFIG_ONLY_KEYS
        }
        return cls(_freeze_calc_value(cleaned))

    def materialize(self) -> Dict[str, Any]:
        return _thaw_calc_value(self.values)


def _resolve_calculator_template(
    args_yaml: Optional[Path],
    *,
    backend: Optional[str],
    embedcharge: bool,
    embedcharge_explicit: bool,
    embedcharge_cutoff: Optional[float],
    link_atom_method: Optional[str],
    mm_backend: Optional[str],
    openmm_cpu_fp64: Optional[bool] = None,
    use_cmap: Optional[bool],
) -> _ResolvedCalculatorTemplate:
    """Materialize the effective calculator mapping exactly once.

    ``args_yaml`` is already the canonical merged output and includes translated
    precision, worker, model, and custom-calculator CLI values.  The remaining
    ``all``-level calculator flags are overlaid once with Click's explicitness
    semantics; child/post-stage evaluators only derive state identity from the
    returned immutable template.
    """

    resolved: Dict[str, Any] = deepcopy(MLMM_CALC_KW)
    if args_yaml is not None:
        effective = canonicalize_calculator_section(load_yaml_dict(args_yaml))
        calc_section = effective.get("calc")
        if calc_section is not None and not isinstance(calc_section, Mapping):
            raise click.ClickException("The effective 'calc' section must be a mapping.")
        if isinstance(calc_section, Mapping):
            resolved.update(deepcopy(dict(calc_section)))

    # ``--calc-file`` is the documented final calculator selector and switches
    # the effective YAML to ``backend: custom``.  Do not let an accompanying
    # ``--backend`` overlay split the run so child processes use the custom
    # calculator while in-process pre-alignment/endpoint stages use an MLIP.
    if backend is not None and not resolved.get("calc_file"):
        resolved["backend"] = str(backend).lower()
    if embedcharge_explicit:
        resolved["embedcharge"] = bool(embedcharge)
    if embedcharge_cutoff is not None:
        resolved["embedcharge_cutoff"] = float(embedcharge_cutoff)
    if link_atom_method is not None:
        resolved["link_atom_method"] = str(link_atom_method).lower()
    if mm_backend is not None:
        resolved["mm_backend"] = str(mm_backend).lower()
    if openmm_cpu_fp64 is not None:
        resolved["openmm_cpu_fp64"] = bool(openmm_cpu_fp64)
    if use_cmap is not None:
        resolved["use_cmap"] = bool(use_cmap)

    return _ResolvedCalculatorTemplate.from_mapping(resolved)


def _stage_calc_kwargs(
    template: _ResolvedCalculatorTemplate,
    *,
    input_pdb: Path | str,
    real_parm7: Path | str,
    model_pdb: Path | str,
    charge: int,
    spin: int,
    use_bfactor_layers: bool,
) -> Dict[str, Any]:
    """Derive an evaluator config by changing state identity only."""

    kwargs = template.materialize()
    dft_settings = kwargs.get("dft_settings")
    if str(kwargs.get("backend", "")).strip().lower() == "dft" and isinstance(
        dft_settings, Mapping
    ):
        transient_settings = dict(dft_settings)
        transient_settings["checkpoint_path"] = None
        kwargs["dft_settings"] = transient_settings
    kwargs.update(
        {
            "input_pdb": str(input_pdb),
            "real_parm7": str(real_parm7),
            "model_pdb": str(model_pdb),
            "model_charge": int(charge),
            "model_mult": int(spin),
            "use_bfactor_layers": bool(use_bfactor_layers),
        }
    )
    return kwargs


def _bind_calculator_state(
    template: _ResolvedCalculatorTemplate, *, charge: int, spin: int
) -> _ResolvedCalculatorTemplate:
    """Bind final model charge/multiplicity into the invocation template."""

    values = template.materialize()
    values["model_charge"] = int(charge)
    values["model_mult"] = int(spin)
    if str(values.get("backend", "")).strip().lower() == "dft":
        from mlmm.core.dft_settings import resolve_dft_settings

        values["dft_settings"] = resolve_dft_settings(values).to_dict()
    return _ResolvedCalculatorTemplate.from_mapping(values)


def _post_stage_calc_template(
    template: _ResolvedCalculatorTemplate, precision_post: Optional[str]
) -> _ResolvedCalculatorTemplate:
    """Return the template of TSOPT, IRC, endpoint optimization and freq.

    ``--precision-post`` replaces the precision of ``template`` as a child
    given ``--precision`` does; unset, the post stages share ``template``.
    """
    if precision_post is None:
        return template
    from mlmm.backends import apply_precision_to_calc_cfg

    values = template.materialize()
    apply_precision_to_calc_cfg(values, precision_post)
    return _ResolvedCalculatorTemplate.from_mapping(values)


def _resolve_mlip_provenance(
    *,
    backend: Optional[str],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
    precision: Optional[str] = None,
    merged_yaml_cfg: Optional[Dict[str, Any]] = None,
) -> Tuple[str, str, Optional[str]]:
    """Return effective backend, model, and canonical precision metadata."""
    merged = merged_yaml_cfg or {}
    calc_yaml = merged.get("calc") or merged.get("mlmm") or {}
    if not isinstance(calc_yaml, dict):
        calc_yaml = {}
    effective_calc_file = calc_file or calc_yaml.get("calc_file")
    if effective_calc_file:
        effective_factory = (
            calc_factory or calc_yaml.get("calc_factory") or "get_calculator"
        )
        return (
            "custom",
            f"{Path(str(effective_calc_file)).name}:{effective_factory}",
            None,
        )

    backend_name = str(
        backend or calc_yaml.get("backend") or MLMM_CALC_KW["backend"]
    ).lower()
    model_keys = {
        "uma": "uma_model",
        "orb": "orb_model",
        "mace": "mace_model",
        "aimnet2": "aimnet2_model",
    }
    model_key = model_keys.get(backend_name)
    model = backend_model or calc_yaml.get("backend_model")
    if model is None and model_key is not None:
        model = calc_yaml.get(model_key, MLMM_CALC_KW.get(model_key))
    from mlmm.core.utils import calculator_provenance

    provenance_cfg: Dict[str, Any] = {"backend": backend_name}
    if model_key is not None and model is not None:
        provenance_cfg[model_key] = model
    precision_keys = {
        "uma": "uma_precision",
        "orb": "orb_precision",
        "mace": "mace_dtype",
    }
    precision_key = precision_keys.get(backend_name)
    if precision_key is not None:
        raw_precision = precision
        if raw_precision is None:
            raw_precision = calc_yaml.get(precision_key, calc_yaml.get("precision"))
        if raw_precision is not None and str(raw_precision).lower() != "auto":
            provenance_cfg[precision_key] = raw_precision
    resolved = calculator_provenance(provenance_cfg)
    return backend_name, str(model or "-"), resolved["mlip_precision"]


class _EchoState:
    """Encapsulate CLI output state for section-spacing logic."""

    def __init__(self) -> None:
        self._started = False

    def reset(self) -> None:
        self._started = False

    def echo(self, *args, **kwargs) -> None:
        kwargs.setdefault("narrative", False)
        emit(*args, **kwargs)
        self._started = True

    def section(self, message: str, **kwargs) -> None:
        # Section banners form the narrative backbone of the pipeline log, so
        # they default to narrative (visible at default verbosity). The leading
        # blank carries the same flag to preserve spacing around a shown banner.
        narrative = kwargs.setdefault("narrative", True)
        if self._started:
            emit(narrative=narrative)
        emit(message, **kwargs)
        self._started = True


_echo_state = _EchoState()


def _echo(*args, **kwargs) -> None:
    """Echo a line with local output tracking for section spacing.

    Untagged by default (visible at ``-v 3`` inside ``all``). Use
    ``_echo_detail`` for default ``-v 2`` stage details and ``narrative=True``
    for milestone lines.
    """
    _echo_state.echo(*args, **kwargs)


def _echo_detail(*args, **kwargs) -> None:
    """Echo a level-2 detail line with local output tracking."""
    kwargs.setdefault("detail", True)
    _echo_state.echo(*args, **kwargs)


def _echo_section(message: str, **kwargs) -> None:
    """Echo a section header (narrative) with a leading blank line unless first."""
    _echo_state.section(message, **kwargs)


def _emit_final_summary(
    out_dir: Path | None,
    time_start: float,
    manifest: Optional[InvocationManifest] = None,
    citation_payload: Optional[Dict[str, Any]] = None,
    *,
    dry_run: bool = False,
) -> None:
    """Print a pipeline summary followed by its execution-specific footer.

    Reads ``summary.json`` if present and lifts the most-asked-for numbers
    (status, highest local barrier, reaction energy, reactive-segment count,
    output dir) so the user sees them at the bottom of the log without
    scrolling back through `[diagram] Wrote ...` / `[time] Elapsed Time
    for X:` clutter. A dry run ends with validation status only; other calls
    end with the whole-pipeline elapsed line.

    A stale ``summary.json`` from an earlier invocation reusing the same
    out_dir is never surfaced: when a ``manifest`` is supplied the summary is
    read only if the current run declared+claimed it as a public output.
    """
    summary: Dict[str, Any] = {}
    if out_dir is not None:
        summary_path = (Path(out_dir) / "summary.json").resolve(strict=False)
        current_summary = manifest is None or any(
            path == summary_path for path in manifest.paths("output.public.")
        )
        if current_summary and summary_path.exists():
            try:
                _loaded = json.loads(summary_path.read_text(encoding="utf-8"))
                if isinstance(_loaded, dict):
                    summary = _loaded
            except (OSError, json.JSONDecodeError):
                summary = {}
    if summary:
        _echo_section("====== Pipeline summary ======")
        summary_config = (
            summary.get("config") if isinstance(summary.get("config"), dict) else {}
        )
        execution_status = summary.get("execution_status")
        scientific_status = summary.get("scientific_status")
        if execution_status is not None:
            _echo(f"Execution status: {execution_status}", narrative=True)
        if scientific_status is not None:
            _echo(f"Scientific status: {scientific_status}", narrative=True)
        status_reasons = (
            summary.get("scientific_status_reasons") or []
            if scientific_status is not None
            else summary.get("status_reasons") or []
        )
        if scientific_status not in (None, "success"):
            reasons = list(status_reasons) or [None]
            for reason in reasons:
                _echo(
                    "RESULT WARNING: "
                    + format_result_warning(
                        reason,
                        refine_path=bool(
                            summary.get(
                                "refine_path", summary_config.get("refine_path")
                            )
                        ),
                        flatten=bool(
                            summary.get("flatten", summary_config.get("flatten"))
                        ),
                        suggest_fp64=fp64_rerun_available(
                            summary.get("mlip_backend"),
                            summary.get("mlip_precision_post"),
                        ),
                    ),
                    narrative=True,
                )
        for line in format_ts_check_warnings(summary.get("post_segments")):
            _echo(line, narrative=True)
        rls = summary.get("rate_limiting_step")
        if isinstance(rls, dict):
            barrier = rls.get("barrier_kcal")
            seg_idx = rls.get("segment")
            method = {
                "MLIP": "ML/MM",
                "MLIP_Gibbs": "ML/MM Gibbs",
            }.get(str(rls.get("method", "?")), rls.get("method", "?"))
            if barrier is not None:
                note = ""
                if method == "MEP" and summary_config.get("tsopt"):
                    note = "; estimate from the path"
                    if not any(
                        isinstance(post, dict) and post.get("index") == seg_idx
                        and _validated_ts_kind(post.get("tsopt"))[0]
                        for post in summary.get("post_segments") or []
                    ):
                        note += ", no TS was obtained"
                _echo(
                    f"Highest local barrier: {float(barrier):.2f} kcal/mol (segment {seg_idx}, method {method}{note})",
                    narrative=True,
                )
        rxn_e = summary.get("overall_reaction_energy_kcal")
        if rxn_e is not None:
            _echo(f"Reaction energy: {float(rxn_e):.2f} kcal/mol", narrative=True)
        n_reactive = summary.get("n_segments_reactive")
        if n_reactive is not None:
            _echo(f"Reactive segments: {n_reactive}", narrative=True)
        # Report the pipeline out-dir the user passed (-o), not the stage
        # sub-dir that summary.json happens to record (e.g. <out>/path_search).
        out_dir_show = str(out_dir) if out_dir is not None else summary.get("out_dir")
        if out_dir_show:
            _echo(f"Output dir: {out_dir_show}", narrative=True)
        _echo(narrative=True)
    if citation_payload:
        emit_method_citations(citation_payload)
    if dry_run:
        emit_dry_run_complete()
    else:
        _echo(
            format_elapsed("[time] Elapsed Time for Whole Pipeline", time_start),
            narrative=True,
        )


def _run_cli_main(
    cmd_name: str,
    cli_obj,
    args: Sequence[str],
    *,
    on_nonzero: str = "warn",
    on_exception: str = "raise",
    prefix: Optional[str] = None,
) -> Optional[int]:
    """Run a Click command with temporary argv and consistent error handling.

    Returns the child's exit code (``0`` on success). A caller that must gate a
    downstream artifact on the child's success (for example, FREQ thermochemistry
    parsing) reads this instead of inferring success from a written file.
    ``on_nonzero="result"`` lets completed scientific failures reach the caller's
    result checks, while execution errors still raise.
    """
    args = list(args)
    if (not plot_enabled()
            and any("--plot" in parameter.opts for parameter in getattr(cli_obj, "params", ()))
            and not any(value in {"--plot", "--no-plot"} for value in args)):
        args.append("--no-plot")
    saved = list(sys.argv)
    label = prefix or cmd_name
    # In-proc subcommand dispatch — flag the child's banner / device echo to
    # stay silent so a 4-stage `all` pipeline doesn't reprint the same lines
    # `mlmm-toolkit ver. X` / `[calc] Resolved device: cuda` once per stage.
    from mlmm.core.utils import set_child_mode
    set_child_mode(True)
    rc: Optional[int] = 0
    try:
        sys.argv = ["mlmm", cmd_name] + list(args)
        _echo("")
        cli_obj.main(args=list(args), standalone_mode=False)
    except SystemExit as e:
        code = getattr(e, "code", 1)
        if code not in (None, 0):
            rc = code
            if code in {2, 130}:
                raise
            from mlmm.cli.completion import record_child_failure
            verdict = getattr(e, "completion_result", None)
            record_child_failure(verdict)
            completed_failure = (
                code == 1 and isinstance(verdict, dict)
                and verdict.get("execution_status") == "completed"
                and verdict.get("scientific_status") == "failed"
            )
            if on_nonzero == "raise" or (on_nonzero == "result" and not completed_failure):
                raise click.ClickException(f"[{label}] {cmd_name} exit code {code}.")
            _echo(f"[{label}] WARNING: {cmd_name} exited with code {code}")
    except Exception as e:
        if isinstance(e, click.ClickException) and e.exit_code == 2:
            _echo(f"[{label}] ERROR: {cmd_name}: {e.format_message()}", err=True)
            raise SystemExit(2) from e
        from mlmm.cli.completion import record_child_failure
        record_child_failure()
        rc = 1
        if on_exception == "raise":
            raise click.ClickException(f"[{label}] {cmd_name} failed: {e}")
        _echo(f"[{label}] WARNING: {cmd_name} failed: {e}")
    finally:
        sys.argv = saved
        set_child_mode(False)
        # Release GPU memory between pipeline stages to prevent OOM.
        # Subcommand finally blocks unbind their heavy locals (= None).
        # gc.collect is needed to break cyclic refs inside torch.nn.Module,
        # then empty_cache reclaims the CUDA allocator cache.
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        _echo("")
    return rc



def _append_cli_arg(args: List[str], flag: str, value: Any | None) -> None:
    """Append ``flag`` and ``value`` (converted to string) to ``args`` when ``value`` is not ``None``."""
    if value is None:
        return
    args.extend([flag, str(value)])


def _append_toggle_arg(args: List[str], flag: str, value: Any | None) -> None:
    """Append Click bool-toggle option as ``--flag`` / ``--no-flag`` when value is not ``None``."""
    if value is None:
        return
    if not isinstance(value, bool):
        raise TypeError(f"Toggle flag '{flag}' requires bool value, got {type(value).__name__}.")
    base = flag if not flag.startswith("--no-") else f"--{flag[5:]}"
    neg = f"--no-{base[2:]}"
    args.append(base if value else neg)


def _resolve_override_dir(default: Path, override: Path | None) -> Path:
    """Return ``override`` when provided (respecting absolute paths); otherwise ``default``."""
    if override is None:
        return default
    if override.is_absolute():
        return override
    return default.parent / override


def _inject_coord_type_into_args_yaml(
    args_yaml: Optional[Path],
    coord_type: Optional[str],
    backend: Optional[str] = None,
    precision: Optional[str] = None,
    compile_model: Optional[bool] = None,
    workers: Optional[int] = None,
    workers_per_node: Optional[int] = None,
    backend_model: Optional[str] = None,
    embedcharge_hessian: Optional[str] = None,
    calc_file: Optional[str] = None,
    calc_factory: Optional[str] = None,
    freeze_atoms: Optional[Sequence[int]] = None,
    dft_settings: Optional[Mapping[str, Any]] = None,
) -> Optional[Path]:
    """Inject geometry and backend-native calculator overrides into args YAML.

    Used by ``mlmm all --coord-type cart|dlc`` and the backend/model/precision/compile
    options to propagate the choice through the all-pipeline args YAML. Only the opt/tsopt
    stages honour ``coord_type`` (DLC is meaningful there via microiteration);
    freq/scan/path stages are fixed to cartesian and ignore it. Returns the
    original ``args_yaml`` unchanged when there are no injected values.
    """
    cfg = {} if args_yaml is None else load_yaml_dict(args_yaml)
    if not isinstance(cfg, dict):
        cfg = {}
    cfg = canonicalize_calculator_section(cfg)
    existing_calc = cfg.get("calc")
    has_generic_calc_alias = isinstance(existing_calc, dict) and any(
        key in existing_calc
        for key in ("precision", "backend_model", "calc_file", "calc_factory")
    )
    if (
        coord_type is None
        and backend is None
        and precision is None
        and compile_model is None
        and workers is None
        and workers_per_node is None
        and backend_model is None
        and embedcharge_hessian is None
        and calc_file is None
        and freeze_atoms is None
        and dft_settings is None
        and not has_generic_calc_alias
    ):
        return args_yaml
    if coord_type is not None or freeze_atoms is not None:
        geom_cfg = cfg.get("geom")
        if not isinstance(geom_cfg, dict):
            geom_cfg = {}
        geom_cfg = dict(geom_cfg)
        if coord_type is not None:
            geom_cfg["coord_type"] = coord_type
        if freeze_atoms is not None:
            # Child commands read geom.freeze_atoms as a 1-based YAML field.
            # The caller has already merged YAML and CLI values into one
            # canonical 0-based set, so overwrite with that resolved set.
            geom_cfg["freeze_atoms"] = [int(index) + 1 for index in freeze_atoms]
        cfg["geom"] = geom_cfg
    if (
        backend is not None
        or precision is not None
        or compile_model is not None
        or workers is not None
        or workers_per_node is not None
        or backend_model is not None
        or embedcharge_hessian is not None
        or calc_file is not None
        or dft_settings is not None
        or has_generic_calc_alias
    ):
        calc_cfg = cfg.get("calc")
        if not isinstance(calc_cfg, dict):
            calc_cfg = {}
        calc_cfg = dict(calc_cfg)
        # Set the explicit CLI backend before translating generic model and
        # precision tokens.  The translators dispatch from calc.backend; without
        # this, a config-less ``all --backend orb|mace|aimnet2`` is mistaken for
        # UMA and the child silently runs its backend defaults.
        if backend is not None:
            calc_cfg["backend"] = str(backend).strip().lower()
        if dft_settings is not None:
            from mlmm.core.dft_settings import _CALCULATOR_DFT_FIELDS

            calc_cfg["backend"] = "dft"
            # Children take charge, multiplicity and embedding from their own
            # options; calc.dft accepts only the calculator fields.
            calc_cfg["dft"] = {
                key: deepcopy(value)
                for key, value in dict(dft_settings).items()
                if key in _CALCULATOR_DFT_FIELDS
            }
        # Translate --precision into the per-backend NATIVE kwarg
        # (uma_precision / orb_precision / mace_dtype) HERE and write THAT into
        # the args YAML. Writing the raw ``precision`` token instead leaks an
        # unknown kwarg into a sub-stage's Calculator(**calc_cfg) whenever that
        # stage's own --precision is unset (the stage does not re-translate the
        # YAML token), raising "Calculator.__init__ got an unexpected keyword
        # argument 'precision'". apply_precision_to_calc_cfg also pops any stray
        # raw ``precision`` key, keeping calc_cfg Calculator-clean.
        from mlmm.backends import apply_precision_to_calc_cfg, apply_backend_model_to_calc_cfg, apply_calc_file_to_calc_cfg, apply_workers_to_calc_cfg
        apply_workers_to_calc_cfg(calc_cfg, workers, workers_per_node)
        apply_backend_model_to_calc_cfg(calc_cfg, backend_model)
        apply_calc_file_to_calc_cfg(calc_cfg, calc_file, calc_factory)
        apply_precision_to_calc_cfg(calc_cfg, precision)
        if embedcharge_hessian is not None:
            calc_cfg["embedcharge_hessian"] = str(embedcharge_hessian).lower()
        if compile_model is not None:
            # As calc.compile_model; a different value in the given YAML is an error.
            from mlmm.core.compile_policy import apply_compile_option
            apply_compile_option(calc_cfg, compile_model)
        cfg["calc"] = calc_cfg

    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        suffix=".yaml",
        prefix="mlmm_all_coord_type_",
        delete=False,
    ) as tf:
        yaml.safe_dump(cfg, tf, sort_keys=False, allow_unicode=True)
        new_path = Path(tf.name).resolve()
    import atexit
    atexit.register(lambda p=new_path: p.unlink(missing_ok=True))
    return new_path


def _inject_embedcharge_reference(args_yaml: Optional[Path], reference: Path) -> Path:
    """Write an args YAML whose ``calc.embedcharge_reference`` names *reference*.

    With ``--embedcharge-cutoff``, every stage then measures the cutoff on the
    same structure and embeds the same point charges.
    """
    cfg = {} if args_yaml is None else load_yaml_dict(args_yaml)
    if not isinstance(cfg, dict):
        cfg = {}
    cfg = canonicalize_calculator_section(cfg)
    calc_cfg = dict(cfg.get("calc") or {})
    calc_cfg["embedcharge_reference"] = str(reference)
    cfg["calc"] = calc_cfg
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        suffix=".yaml",
        prefix="mlmm_all_embedcharge_",
        delete=False,
    ) as tf:
        yaml.safe_dump(cfg, tf, sort_keys=False, allow_unicode=True)
        new_path = Path(tf.name).resolve()
    import atexit
    atexit.register(lambda p=new_path: p.unlink(missing_ok=True))
    return new_path


def _resolve_all_freeze_atoms(
    merged_yaml_cfg: Optional[Mapping[str, Any]],
    freeze_atoms_text: Optional[str],
) -> List[int]:
    """Merge all-level CLI and YAML frozen atoms into a 0-based set."""

    geom_cfg = (
        merged_yaml_cfg.get("geom")
        if isinstance(merged_yaml_cfg, Mapping)
        else None
    )
    yaml_freeze = _normalize_geom_freeze(
        geom_cfg.get("freeze_atoms") if isinstance(geom_cfg, Mapping) else None
    )
    cli_freeze = _parse_freeze_atoms(freeze_atoms_text)
    return sorted(set(yaml_freeze) | set(cli_freeze))


def _validate_all_freeze_atom_bounds(
    freeze_atoms: Sequence[int],
    prepared_inputs: Sequence[PreparedInputStructure],
) -> None:
    """Validate the resolved full-system indices against every endpoint."""

    if not freeze_atoms:
        return
    highest = max(int(index) for index in freeze_atoms)
    for input_ordinal, prepared in enumerate(prepared_inputs, start=1):
        atom_count = _count_atoms_in_file(prepared.geom_path)
        if atom_count <= 0:
            raise click.BadParameter(
                f"Could not determine the atom count of input #{input_ordinal} "
                f"({prepared.display_path})."
            )
        if highest >= atom_count:
            raise click.BadParameter(
                "--freeze-atoms / YAML geom.freeze_atoms references atom "
                f"{highest + 1}, but input #{input_ordinal} "
                f"({prepared.display_path.name}) has {atom_count} atoms."
            )


def _write_ml_region_definition(
    pocket_pdb: Path, dest: Path, *, internal_ids: bool = False
) -> Path:
    """
    Write a link-free atom-selection PDB for downstream ML/MM commands.

    Extractor-only ``HL/LKH`` atoms are removed because the calculator generates
    link H from the parm7 bonds crossing this selection.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        lines = pocket_pdb.read_text(encoding="utf-8", errors="replace").splitlines(
            keepends=True
        )
    except FileNotFoundError:
        raise click.ClickException(f"[all] Pocket PDB not found while building ML region: {pocket_pdb}")
    kept: List[str] = []
    if internal_ids and lines[:1] != [INTERNAL_MODEL_IDS]:
        kept.append(INTERNAL_MODEL_IDS)
    source_template = coordinate_template_for(pocket_pdb)
    selected_records = []
    atom_index = 0
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            record = source_template.records[atom_index] if source_template is not None else None
            atom_index += 1
            if line[12:16].strip() == "HL" and line[17:20].strip() == "LKH":
                continue
            if record is not None:
                selected_records.append(record)
        kept.append(line)
    dest.write_text("".join(kept), encoding="utf-8")
    if source_template is not None:
        register_coordinate_template(dest, replace(source_template, records=tuple(selected_records)))
    return dest.resolve()


def _resolve_all_ml_region(input_pdb: Path, selection: Path, work_dir: Path) -> None:
    """Keep the all-stage selection in full-system order and numbering."""
    resolved, _ = resolve_ml_layer_assignment(
        source_path=input_pdb,
        out_dir_path=work_dir,
        model_pdb=selection,
        model_indices=None,
        detect_layer=False,
        hess_cutoff=None,
        movable_cutoff=None,
        calc_cfg={},
        protected_inputs=(),
    )
    if resolved != selection:
        shutil.copyfile(resolved, selection)
        unregister_coordinate_template(selection)


def _write_bfactor_ml_subset(src_pdb: Path, dest: Path) -> Optional[Path]:
    """Write only the ML-layer (B-factor ≈ 0) ATOM/HETATM records of *src_pdb* to *dest*.

    Used as the ``--model-pdb`` ML-region definition when extraction is skipped but
    the input carries B-factor layers (detect-layer). Without it ml_region.pdb is the
    FULL input (skip_extract copies the whole system), so any downstream stage whose
    detect-layer can't read B-factors (e.g. an XYZ geometry) falls back to --model-pdb
    and treats the ENTIRE system as the ML/QM region (sum_Z huge → electron-count
    error). Invalid or single-class B-factor metadata is rejected rather than
    falling back to the full system as the ML region.
    """
    try:
        bfactors = read_bfactors_from_pdb(src_pdb)
        if not has_valid_layer_bfactors(bfactors):
            raise click.ClickException(
                f"[all] {src_pdb} does not contain a valid ML/MM B-factor "
                "partition (both ML and MM atoms are required). Provide "
                "--model-pdb or --model-indices, or assign layers with "
                "mlmm define-layer."
            )
        ml_lines: List[str] = []
        for ln in open(src_pdb, "r", encoding="utf-8", errors="ignore"):
            if ln.startswith(("ATOM", "HETATM")):
                try:
                    bf = float(ln[60:66])
                except ValueError:
                    continue
                if classify_bfactor_layer(bf) == "ml":
                    ml_lines.append(ln)
        if not ml_lines:
            raise click.ClickException(
                f"[all] {src_pdb} carries no B-factor ML layer (no B≈0 atoms)."
            )
        dest.parent.mkdir(parents=True, exist_ok=True)
        with open(dest, "w", encoding="utf-8") as fh:
            if coordinate_template_for(src_pdb) is not None:
                fh.write(INTERNAL_MODEL_IDS)
            fh.writelines(ml_lines)
            fh.write("END\n")
        return dest.resolve()
    except click.ClickException:
        raise
    except Exception as exc:
        raise click.ClickException(
            f"[all] Could not build the B≈0 ML-region subset from {src_pdb}: {exc}"
        ) from exc


def _summarize_existing_bfactor_layers(pdb_path: Path) -> Dict[str, int]:
    """Count atoms per B-factor layer (ML=0 / MovableMM=10 / FrozenMM=20).

    Atoms whose B-factor is none of these landmark values are reported under
    ``"other"`` so users can spot non-layered inputs quickly.
    """
    counts = {"ml": 0, "movable": 0, "frozen": 0, "other": 0}
    try:
        with open(pdb_path, "r") as fh:
            for ln in fh:
                if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
                    continue
                try:
                    bf = float(ln[60:66])
                except ValueError:
                    counts["other"] += 1
                    continue
                layer = classify_bfactor_layer(bf)
                if layer in counts and layer != "other":
                    counts[layer] += 1
                else:
                    counts["other"] += 1
    except FileNotFoundError:
        pass
    return counts


def _ml_region_atom_summary(pdb_path: Path) -> Optional[Tuple[int, int]]:
    """Return ``(atom_count, sum_Z)`` for the ATOM/HETATM records of *pdb_path*.

    Mirrors ``validate_charge_spin`` (pysisyphus ``ATOMIC_NUMBERS``); element is taken
    from PDB columns 77-78 and falls back to ``guess_element`` when blank. Used only for
    a human-readable one-line diagnostic on the ML-region definition, so any failure
    returns ``None`` — a summary-compute error must never break the run.
    """
    try:
        from pysisyphus.elem_data import ATOMIC_NUMBERS
        from mlmm.domain.add_elem_info import guess_element

        n_atoms = 0
        sum_z = 0
        with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
            for ln in fh:
                if not ln.startswith(("ATOM", "HETATM")):
                    continue
                n_atoms += 1
                elem = ln[76:78].strip()
                if not elem:
                    resn = ln[17:20].strip()
                    elem = guess_element(ln[12:16], resn, ln.startswith("HETATM"))
                z = ATOMIC_NUMBERS.get(str(elem).lower()) if elem else None
                if z is not None:
                    sum_z += int(z)
        return n_atoms, sum_z
    except Exception:
        return None


def _ml_region_summary_suffix(pdb_path: Path) -> str:
    """Return ``" (atoms=N, sumZ=Z)"`` for *pdb_path*, or ``""`` if it cannot be computed."""
    summary = _ml_region_atom_summary(pdb_path)
    if summary is None:
        return ""
    return f" (atoms={summary[0]}, sumZ={summary[1]})"


def _element_fix_path(root: Path, source: Path, ordinal: int) -> Path:
    """Allocate a collision-free private element-repair path."""

    return (Path(root) / f"{int(ordinal):03d}_{Path(source).name}").resolve()


def _materialize_all_coordinate_inputs(
    prepared_inputs: Sequence[PreparedInputStructure],
    work_dir: Path,
) -> Tuple[Path, ...]:
    """Overlay XYZ coordinates on private PDB topology inputs."""

    coordinate_input_dir = work_dir / "coordinate_inputs"
    coordinate_destinations = {
        input_ordinal: (
            coordinate_input_dir / f"endpoint_{input_ordinal:02d}.pdb"
        ).resolve()
        for input_ordinal, prepared in enumerate(prepared_inputs, start=1)
        if prepared.geom_path.suffix.lower() == ".xyz"
    }
    protected_paths = {
        path.resolve()
        for prepared in prepared_inputs
        for path in (prepared.source_path, prepared.geom_path)
    }
    collisions = set(coordinate_destinations.values()) & protected_paths
    if collisions:
        collision = sorted(collisions, key=str)[0]
        raise click.BadParameter(
            "Input and --ref-pdb files must be outside the managed "
            f"all-workflow path {collision}."
        )

    coordinate_inputs: List[Path] = []
    for input_ordinal, prepared in enumerate(prepared_inputs, start=1):
        if prepared.geom_path.suffix.lower() != ".xyz":
            coordinate_inputs.append(prepared.source_path.resolve())
            continue
        ensure_dir(coordinate_input_dir)
        coordinate_pdb = coordinate_destinations[input_ordinal]
        convert_xyz_to_pdb(
            prepared.geom_path,
            prepared.source_path,
            coordinate_pdb,
        )
        coordinate_inputs.append(coordinate_pdb.resolve())
    return tuple(coordinate_inputs)


def _mm_charge_mapping(expr: Optional[str]) -> Dict[str, int]:
    """Return a ligand-charge mapping for mm_parm when ``expr`` uses RES=Q or RES:Q syntax."""
    if not expr:
        return {}
    if ("=" not in expr) and (":" not in expr):
        return {}
    try:
        return _mm_parse_ligand_charge(expr)
    except Exception as exc:  # pragma: no cover - defensive
        raise click.ClickException(f"[all] Invalid --ligand-charge mapping for mm_parm: {exc}")


def _mm_total_charge_shares(
    ligand_charge: Optional[str],
    extract_summary: Optional[Mapping[str, Any]],
    ml_region_pdb: Path,
    modified_residue: str = "",
) -> Dict[str, Optional[int]]:
    """Charge per residue name behind a ``--ligand-charge`` given as one number.

    The number is the total of the non-standard residues of the ML region.
    ``None`` marks residues whose own charge it does not fix.
    """
    try:
        total = float(ligand_charge)
    except (TypeError, ValueError):
        return {}
    if total == 0.0:
        return {}
    summary = extract_summary
    if summary is None:
        structure = load_structure(str(ml_region_pdb), "ml_region")
        summary = compute_charge_summary(
            structure,
            {residue.get_full_id() for residue in structure.get_residues()},
            set(),
            total,
            amino_acids=amino_acids_with_modified_residues(modified_residue),
        )
    charges: Dict[str, Set[float]] = {}
    for label, charge in (summary.get("unknown_residue_charges") or {}).items():
        # The label is the residue name, or "A:301 GPP" when copies differ.
        name = label.split()[min(1, len(label.split()) - 1)].upper()
        charges.setdefault(name, set()).add(float(charge))
    shares = {name: values for name, values in charges.items() if values != {0.0}}
    if len(shares) == 1:
        ((name, values),) = shares.items()
        if len(values) == 1 and next(iter(values)).is_integer():
            return {name: int(next(iter(values)))}
    return dict.fromkeys(shares)


def _mm_mult_mapping(expr: Optional[str]) -> Dict[str, int]:
    """Return a ligand-multiplicity mapping for mm_parm when ``expr`` uses RES=M or RES:M syntax."""
    if not expr:
        return {}
    try:
        return _mm_parse_ligand_mult(expr)
    except Exception as exc:  # pragma: no cover - defensive
        raise click.ClickException(f"[all] Invalid --auto-mm-ligand-mult mapping for mm_parm: {exc}")


def _build_mm_parm7(
    pdb: Path,
    ligand_charge_expr: Optional[str],
    ligand_mult_expr: Optional[str],
    out_dir: Path,
    ff_set: str,
    add_ter: bool,
    keep_temp: bool,
    auto_disulfide: bool = True,
    name: Optional[str] = None,
    total_charge_shares: Optional[Dict[str, Optional[int]]] = None,
) -> Tuple[Path, Path]:
    """Run mm_parm on ``pdb`` and return (parm7, rst7), named ``<name or pdb stem>``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = (out_dir / (name or pdb.stem)).resolve()
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    args = _AutoMMArgs(
        pdb=pdb.resolve(),
        out_prefix=str(out_prefix),
        ligand_charge=_mm_charge_mapping(ligand_charge_expr),
        ligand_mult=_mm_mult_mapping(ligand_mult_expr),
        keep_temp=bool(keep_temp),
        add_ter=bool(add_ter),
        auto_disulfide=bool(auto_disulfide),
        add_h=False,
        ph=7.0,
        ff_set=str(ff_set),
        out_prefix_given=True,
        total_charge_shares=total_charge_shares,
    )
    try:
        _mm_run(args)
    except SystemExit as exc:  # pragma: no cover - click exit translation
        code = getattr(exc, "code", 1)
        raise click.ClickException(f"[all] mm_parm exited with code {code}.")
    except Exception as exc:
        raise click.ClickException(f"[all] mm_parm failed: {exc}")

    parm7 = Path(f"{args.out_prefix}.parm7").resolve()
    rst7 = Path(f"{args.out_prefix}.rst7").resolve()
    if not parm7.exists():
        raise click.ClickException(f"[all] mm_parm did not produce parm7 at {parm7}")
    if not rst7.exists():
        raise click.ClickException(f"[all] mm_parm did not produce rst7 at {rst7}")
    return parm7, rst7


def _ts_imag_record(
    n_imag,
    imag_freqs_cm=None,
    frequency_zero_cutoff_cm=None,
) -> dict:
    """Build the `ts_imag` record for summary.json / summary.log.

    The formatter has always been able to render the frequency and to warn on a
    soft mode, but nothing populated it, so `nu_imag (max)` printed `-` and the
    warning never fired: a -15 cm^-1 soft mode and a -450 cm^-1 reaction
    coordinate were indistinguishable downstream. Carry the values through.
    """
    record: dict = {"n_imag": int(n_imag)}
    freqs = [float(x) for x in (imag_freqs_cm or [])]
    if freqs:
        record["imag_freqs_cm"] = freqs
        record["nu_imag_max_cm"] = min(freqs)          # most negative = the certifying mode
        record["min_abs_imag_cm"] = min(abs(f) for f in freqs)
    if frequency_zero_cutoff_cm is not None:
        record["frequency_zero_cutoff_cm"] = float(frequency_zero_cutoff_cm)
    return record


_TSOPT_SUMMARY_METADATA_KEYS = (
    "imaginary_frequencies_cm",
    "frequency_zero_cutoff_cm",
    "imaginary_mode_criterion",
    "imaginary_frequency_threshold_cm",
    "n_opt_cycles",
    "max_cycles",
    "stop_reason",
)


def _tsopt_summary_metadata(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Select TSOPT diagnostics that the parent ``all`` summary preserves."""

    return {key: payload.get(key) for key in _TSOPT_SUMMARY_METADATA_KEYS}


def _parse_scan_lists_literals(
    scan_lists_raw: Sequence[str],
    atom_meta: Optional[Sequence[Dict[str, Any]]] = None,
    one_based: bool = True,
    *,
    forbid_int_indices: bool = False,
    altloc_source: Optional[Path] = None,
) -> List[List[Tuple[Any, ...]]]:
    """Parse ``--scan-lists`` literals without re-basing atom indices.

    Parameters
    ----------
    one_based : bool, default True
        Honour the CLI ``--scan-one-based`` toggle so users can pass 0-based
        indices via ``all`` and have them forwarded unchanged to ``scan``.
    """
    stages: List[List[Tuple[Any, ...]]] = []
    for idx_stage, literal in enumerate(scan_lists_raw, start=1):
        candidate = Path(literal)
        if (
            candidate.suffix.lower() in {".yaml", ".yml", ".json"}
            and candidate.is_file()
        ):
            raise click.BadParameter(
                "mlmm all accepts inline scan targets; use standalone mlmm scan "
                "for YAML/JSON specifications."
            )
        tuples, _ = parse_scan_list_triples(
            literal,
            one_based=one_based,
            atom_meta=atom_meta,
            option_name=f"--scan-lists #{idx_stage}",
            return_one_based=one_based,
            forbid_int_indices=forbid_int_indices,
            altloc_source=altloc_source,
        )
        if not tuples:
            raise click.BadParameter(
                f"--scan-lists #{idx_stage} must contain at least one scan target."
            )
        stages.append(tuples)
    return stages


def _validate_all_dry_run_semantics(
    *,
    prepared_inputs: Sequence[PreparedInputStructure],
    center_spec: Optional[str],
    scan_lists_raw: Sequence[str],
    scan_one_based: bool,
    charge_override: Optional[int],
    yaml_model_charge: Optional[int],
    ligand_charge: Optional[str],
    spin: int,
    mm_ligand_mult: Optional[str],
) -> None:
    """Run execution-critical, side-effect-free ``all --dry-run`` checks."""
    if int(spin) < 1:
        raise click.BadParameter("Multiplicity must be an integer >= 1.")

    skip_extract = center_spec is None or not str(center_spec).strip()
    if skip_extract and all(
        value is None
        for value in (charge_override, yaml_model_charge, ligand_charge)
    ):
        raise click.ClickException(
            "[all] ML-region charge cannot be resolved when extraction is "
            "skipped. Provide -q/--charge, --ligand-charge, or "
            "calc.model_charge in YAML."
        )

    # These are also consumed later by mm_parm; reject malformed mappings now.
    _mm_charge_mapping(ligand_charge)
    _mm_mult_mapping(mm_ligand_mult)

    if center_spec is not None and str(center_spec).strip():
        try:
            structures = [
                load_structure(str(prepared.source_path), f"dry_run_{index}")
                for index, prepared in enumerate(prepared_inputs, start=1)
            ]
            _substrate_residues_for_structs(structures, str(center_spec))
        except Exception as exc:
            raise click.BadParameter(
                f"Invalid -c/--center selection {center_spec!r}: {exc}"
            ) from exc

    if scan_lists_raw:
        atom_meta = load_pdb_atom_metadata(prepared_inputs[0].source_path)
        _parse_scan_lists_literals(
            scan_lists_raw,
            atom_meta=atom_meta,
            one_based=bool(scan_one_based),
            forbid_int_indices=bool(getattr(prepared_inputs[0], "has_altloc_removed", False)),
            altloc_source=getattr(prepared_inputs[0], "display_path", ""),
        )


def _format_scan_stage(stage: List[Tuple[Any, ...]]) -> str:
    """Serialize a scan stage back into a Python-like literal string."""
    return repr([tuple(entry) for entry in stage])


def _round_charge_with_note(q: float) -> int:
    """
    Cast the extractor's ML-region charge (float) to an integer suitable for the path search.
    If it is not already an integer within 1e-6, round to the nearest integer with a console note.
    """
    q_rounded = int(round(float(q)))
    if not math.isfinite(q):
        raise click.BadParameter(f"Computed total charge is non-finite: {q!r}")
    if abs(float(q) - q_rounded) > 1e-6:
        click.echo(f"[all] NOTE: extractor ML-region charge = {q:g} → rounded to integer {q_rounded} for the path search.")
    return q_rounded


def _derive_charge_from_ligand_charge_when_extract_skipped(
    pdb_path: Path,
    ligand_charge: Optional[str],
    modified_residue: str = "",
) -> Optional[int]:
    """Derive the ML-region charge from a PDB using extract-style charge summary.

    *pdb_path* may be a full-complex PDB or a --model-pdb pocket.
    """
    if ligand_charge is None:
        return None
    try:
        parser = PDB.PDBParser(QUIET=True, structure_builder=ResumedResidueBuilder())
        complex_struct = parser.get_structure("complex", str(pdb_path))
        template = coordinate_template_for(pdb_path)
        if template is not None:
            attach_template_metadata(complex_struct, template)
        else:
            restore_pdb_terminal_resnames(complex_struct, pdb_path)
        selected_ids = {res.get_full_id() for res in complex_struct.get_residues()}
        amino_acids = amino_acids_with_modified_residues(modified_residue)
        keep_ncap_ids, keep_ccap_ids = infer_present_terminal_cap_ids(
            complex_struct,
            selected_ids,
            amino_acids,
        )
        summary = compute_charge_summary(
            complex_struct,
            selected_ids,
            set(),
            ligand_charge,
            keep_ncap_ids=keep_ncap_ids,
            keep_ccap_ids=keep_ccap_ids,
            amino_acids=amino_acids,
        )
        log_charge_summary("[all]", summary)
        q_total = float(summary.get("total_charge", 0.0))
        click.echo(f"[all] Charge summary from {pdb_path.name} (--ligand-charge without extraction):")
        click.echo(
            f"  Protein: {summary.get('protein_charge', 0.0):+g},  "
            f"Ligand: {summary.get('ligand_total_charge', 0.0):+g},  "
            f"Ions: {summary.get('ion_total_charge', 0.0):+g},  "
            f"Total: {q_total:+g}"
        )
        return _round_charge_with_note(q_total)
    except Exception as e:
        click.echo(
            f"[all] NOTE: failed to derive ML-region charge from --ligand-charge: {e}",
            err=True,
        )
        return None


def _derive_ml_charge_from_layered_pdb(
    pdb_path: Path,
    ligand_charge: Optional[str],
) -> Optional[int]:
    """Derive the ML-region (B≈0) charge from a B-factor-layered PDB when extraction
    is skipped (ts-only / no -c), reusing extract's ``compute_charge_summary`` WITH
    terminal-cap correction at the ML/MM boundary.

    Needed because ML ⊊ system in ONIOM: summing the whole input gives the total
    system charge (mis-applied as the ML model charge — the ts-only charge bug),
    while summing only the B≈0 atoms misses the backbone-cut terminal caps (off by
    the number of cut termini). The cut residues (peptide neighbor not in the ML
    set) are flagged as N-/C-caps, exactly as the extract path does. Validated:
    Returns ``None`` on any failure so the caller can
    fall back to the full-input derivation.
    """
    if ligand_charge is None:
        return None
    try:
        from mlmm.workflows.extract import compute_charge_summary

        parser = PDB.PDBParser(QUIET=True, structure_builder=ResumedResidueBuilder())
        st = parser.get_structure("complex", str(pdb_path))
        template = coordinate_template_for(pdb_path)
        if template is not None:
            attach_template_metadata(st, template)
        else:
            restore_pdb_terminal_resnames(st, pdb_path)
        for residue in st.get_residues():
            selected = [
                classify_bfactor_layer(atom.get_bfactor()) == "ml"
                for atom in residue.get_atoms()
            ]
            if any(selected) and not all(selected):
                raise click.ClickException(
                    "[all] B-factor ML selection splits residue "
                    f"{residue.get_resname()} {residue.id[1]}; provide "
                    "-q/--charge for this atom-level model selection."
                )
        ml_ids = {
            r.get_full_id()
            for r in st.get_residues()
            if any(
                classify_bfactor_layer(a.get_bfactor()) == "ml"
                for a in r.get_atoms()
            )
        }
        if not ml_ids:
            return None
        keep_ncap, keep_ccap = infer_present_terminal_cap_ids(st, ml_ids)
        summary = compute_charge_summary(
            st, ml_ids, set(), ligand_charge,
            keep_ncap_ids=keep_ncap, keep_ccap_ids=keep_ccap,
        )
        q_total = float(summary.get("total_charge", 0.0))
        click.echo(
            f"[all] ML-region charge from {pdb_path.name} "
            f"(detect-layer, extraction skipped; cap-corrected): "
            f"Protein: {summary.get('protein_charge', 0.0):+g},  "
            f"Ligand: {summary.get('ligand_total_charge', 0.0):+g},  "
            f"Total: {q_total:+g}"
        )
        return _round_charge_with_note(q_total)
    except click.ClickException:
        raise
    except Exception as e:
        click.echo(
            f"[all] NOTE: cap-aware ML-region charge derivation failed: {e}",
            err=True,
        )
        return None


def _pdb_needs_elem_fix(p: Path) -> bool:
    """
    Return True if the PDB has at least one ATOM/HETATM record whose element field (cols 77–78) is empty.
    This is a light-weight check to decide whether to run add_elem_info.
    """
    try:
        with p.open("r", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    if len(line) < 78 or not line[76:78].strip():
                        return True
        return False
    except Exception:
        # On I/O errors, skip fixing (use original)
        return False


# ---------- Post-processing helpers (minimal, reuse internals) ----------


# Severity order for composing the legacy completeness axis with the
# convergence-gated aggregate: scientific_status is never LESS severe than the
# legacy ``status`` (so a nonconverged leaf can only demote, never promote).
_STATUS_SEVERITY = {"success": 0, "partial": 1, "failed": 2}


def _is_reactive_segment(item: Any) -> bool:
    """Select TS-capable segments independently of bond-detection diagnostics."""
    return isinstance(item, dict) and item.get("kind", "seg") in {"seg", "tsopt"}


def _tsopt_result_validity(
    payload: Dict[str, Any], geometry: Any, final_structure: Path
) -> Dict[str, Any]:
    """Record finite TS data already produced by TSOPT.

    This validates the existing terminal structure and energy only.  It never
    requests another Hessian, energy evaluation, or optimization step.
    """

    raw_energy = payload.get("energy_hartree")
    try:
        energy = float(raw_energy)
    except (TypeError, ValueError):
        energy = None
    energy_valid = energy is not None and bool(np.isfinite(energy))
    try:
        coordinates = np.asarray(geometry.cart_coords, dtype=float)
        structure_valid = bool(
            final_structure.is_file()
            and coordinates.size
            and np.isfinite(coordinates).all()
        )
    except (AttributeError, OSError, TypeError, ValueError):
        structure_valid = False
    return {
        "energy_hartree": energy if energy_valid else None,
        "energy_valid": energy_valid,
        "structure_valid": structure_valid,
    }


def _validated_ts_kind(tsopt: Any) -> Tuple[Optional[str], Optional[int]]:
    """Classify an existing finite terminal TS result for workflow status."""

    if not isinstance(tsopt, dict):
        return None, None
    if (
        tsopt.get("optimization_status") != "converged"
        or tsopt.get("hessian_status") != "completed"
        or tsopt.get("energy_valid") is not True
        or tsopt.get("structure_valid") is not True
    ):
        return None, None
    try:
        n_imaginary = int(tsopt.get("n_imaginary_modes"))
    except (TypeError, ValueError):
        return None, None
    if n_imaginary == 1:
        return "first_order", n_imaginary
    if n_imaginary > 1:
        return "higher_order", n_imaginary
    return None, n_imaginary


def _write_endpoint_failure_summary_log(
    summary: dict, *, out_dir: Path, tsroot: Path,
    manifest: InvocationManifest, citation_payload: dict,
) -> None:
    """Publish the normal human-readable summary on the endpoint error route."""
    payload = {
        **summary, **(summary.get("config") or {}), **citation_payload,
        "root_out_dir": str(out_dir), "path_dir": str(tsroot),
        "path_module_dir": "-", "pipeline_mode": "tsopt-only",
        "pipeline_mode_label": "TS-only",
        "key_files": summary.get("key_output_files", {}),
    }
    local_log = tsroot / "summary.log"
    write_summary_log(local_log, payload)
    root_log = out_dir / "summary.log"
    _declare_public_output(manifest, out_dir, root_log)
    shutil.copy2(local_log, root_log)
    _claim_public_output(manifest, out_dir, root_log)


def _read_irc_outcome(irc_dir: Path) -> Dict[str, Any]:
    """Read stop diagnostics; no independent IRC acceptance verdict is made.

    The caller loads and validates current candidate coordinates. Missing or
    unreadable diagnostic metadata is reported without replacing endpoint
    optimization with an IRC convergence criterion.
    """
    result_path = irc_dir / "result.json"
    outcome: Dict[str, Any] = {"traj": None}
    try:
        data = json.loads(result_path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("IRC result is not a JSON object")
    except (OSError, ValueError) as exc:
        outcome["metadata_error"] = str(exc)
        logger.warning("Could not read IRC diagnostics %s: %s", result_path, exc)
        return outcome
    for direction in ("forward", "backward"):
        for suffix in ("requested", "integration_converged", "integration_stop_reason",
                       "downhill_departure_valid", "energy_increased", "short_branch"):
            key = f"{direction}_{suffix}"
            if key in data:
                outcome[key] = data[key]
        outcome[f"n_frames_{direction}"] = data.get(f"n_frames_{direction}")
    for key in ("energy_first_hartree", "energy_last_hartree"):
        if key in data:
            outcome[key] = data[key]
    files = data.get("files") if isinstance(data.get("files"), dict) else {}
    outcome["traj"] = files.get("finished_irc")
    return outcome


def _read_path_opt_segment_converged(seg_dir: Path) -> Optional[bool]:
    """Read a path-opt segment child's reported MEP convergence (tri-state).

    Reads the additive ``stage_outcomes`` leaf ``converged`` bit from the child's
    ``result.json`` — sourced from the optimizer for both GSM and DMF (IPOPT
    bit). Returns ``None`` when no readable signal exists (fail-closed: a
    missing or unreadable child result never promotes the segment to converged).
    """
    try:
        rj = seg_dir / "result.json"
        if not rj.exists():
            return None
        data = json.loads(rj.read_text(encoding="utf-8")) or {}
        for leaf in data.get("stage_outcomes") or []:
            if (
                isinstance(leaf, dict)
                and leaf.get("item_id") in {"gsm_mep", "dmf_mep"}
                and isinstance(leaf.get("converged"), bool)
            ):
                return bool(leaf["converged"])
        return None
    except Exception as exc:
        logger.debug("Failed to read path-opt segment convergence %s: %s", seg_dir, exc)
        return None


def _read_path_opt_preopt_converged(seg_dir: Path) -> Optional[bool]:
    """Read the requested endpoint-preoptimization aggregate from a child."""
    try:
        rj = seg_dir / "result.json"
        if not rj.exists():
            return None
        data = json.loads(rj.read_text(encoding="utf-8")) or {}
        value = data.get("preopt_converged")
        return value if isinstance(value, bool) else None
    except Exception as exc:
        logger.debug("Failed to read path-opt preopt convergence %s: %s", seg_dir, exc)
        return None


def _read_opt_endpoint_converged(opt_dir: Path) -> Optional[bool]:
    """Read an endpoint-opt child's reported convergence (tri-state).

    The ``opt`` subcommand writes the final optimizer's ``is_converged`` bit to
    its ``result.json`` as ``status`` = ``"converged"`` / ``"not_converged"``;
    the explicit ``"stalled"`` terminal state also means not converged
    (mirroring how :func:`_read_irc_outcome` reads the IRC child). Returns
    ``None`` when no readable signal exists (fail-closed: a missing / unreadable
    child result never promotes the endpoint to converged, so a nonconverged or
    unrun endpoint optimization cannot silently promote its segment to success).
    """
    try:
        rj = opt_dir / "result.json"
        if not rj.exists():
            return None
        data = json.loads(rj.read_text(encoding="utf-8")) or {}
        if not isinstance(data, dict):
            return None
        status = data.get("optimization_status")
        if status == "converged":
            return True
        if status in {"not_converged", "stalled"}:
            return False
        return None
    except Exception as exc:
        logger.debug("Failed to read endpoint-opt convergence %s: %s", opt_dir, exc)
        return None


def _pipeline_aggregate_truth(
    summary: dict,
    *,
    post_segments: Optional[list],
    config: Optional[dict],
    legacy_status: str,
    legacy_reasons: Optional[Sequence[str]] = None,
    mep_trajectory: Optional[Path] = None,
):
    """Compose requested workflow completion from per-segment results.

    With TSOPT requested, final TS and endpoint numerical optimizations replace
    their preliminary MEP/preoptimization convergence criteria. Unprocessed path
    intervals and missing requested results remain required. Without TSOPT, the
    MEP is the final optimization. Frequency counts, IRC stop conditions and
    endpoint topology remain diagnostics. The legacy completeness axis also
    accounts for requested thermochemistry and DFT results.
    """

    from mlmm.workflows._outcomes import (
        AggregateTruth,
        LeafOutcome,
        aggregate_workflow_truth,
        make_leaf,
    )

    segments = summary.get("segments") or []
    reactive = [s for s in segments if _is_reactive_segment(s)]
    cfg = config or {}
    post_requested = any(
        bool(cfg.get(name)) for name in ("tsopt", "thermo", "dft")
    )
    tsopt_requested = bool(cfg.get("tsopt"))
    legacy_reasons = list(legacy_reasons or [])

    post_by_idx: Dict[Any, dict] = {}
    if post_segments is not None:
        for ps in post_segments:
            if isinstance(ps, dict) and ps.get("index") is not None:
                post_by_idx[ps.get("index")] = ps

    validated_partial = False
    validated_partial_reasons: List[str] = []
    endpoint_execution_failed = False
    for segment in reactive:
        idx = segment.get("index")
        post = post_by_idx.get(idx)
        if not isinstance(post, dict):
            continue
        endpoint_opt = post.get("endpoint_opt")
        failures = (
            endpoint_opt.get("failures")
            if isinstance(endpoint_opt, dict)
            and isinstance(endpoint_opt.get("failures"), dict)
            else {}
        )
        stop = post.get("pipeline_stop")
        if failures or (
            isinstance(stop, dict)
            and stop.get("stage") == "endpoint_opt"
            and stop.get("reason") == "endpoint_execution_failed"
        ):
            endpoint_execution_failed = True

        ts_kind, n_imaginary = _validated_ts_kind(post.get("tsopt"))
        if ts_kind == "higher_order":
            validated_partial = True
            validated_partial_reasons.append(
                f"segment {idx}: TS imaginary-mode validation found "
                f"n_imag={n_imaginary}, expected 1"
            )
            continue
        if ts_kind != "first_order" or not isinstance(endpoint_opt, dict):
            continue

        endpoint_keys = ("reactant_converged", "product_converged")
        values = {key: endpoint_opt.get(key) for key in endpoint_keys}
        complete = [key for key, value in values.items() if value is True]
        incomplete = [key for key, value in values.items() if value is not True]
        if len(complete) != 1 or len(incomplete) != 1:
            continue
        key = incomplete[0]
        label = key.removesuffix("_converged")
        if values[key] is False:
            validated_partial = True
            validated_partial_reasons.append(
                f"all:segment_{idx}:endpoint_opt:{label}_not_converged"
            )
        elif label in failures:
            validated_partial = True
            validated_partial_reasons.append(
                f"all:segment_{idx}:endpoint_opt:{label}_execution_failed"
            )

    def _and3(a: Optional[bool], b: Optional[bool]) -> Optional[bool]:
        if a is False or b is False:
            return False
        if a is None or b is None:
            return None
        return True

    def _final_optimizations_complete(segment: dict) -> bool:
        post = post_by_idx.get(segment.get("index")) or {}
        ts = post.get("tsopt") or {}
        endpoints = post.get("endpoint_opt") or {}
        if not isinstance(ts, dict) or not isinstance(endpoints, dict):
            return False
        endpoint_keys = ("reactant_converged", "product_converged")
        return (
            ts.get("optimization_status") == "converged"
            and all(endpoints.get(key) is True for key in endpoint_keys)
        )

    preopt_superseded = (
        tsopt_requested and bool(reactive)
        and all(_final_optimizations_complete(segment) for segment in reactive)
    )

    leaves: List[Any] = []
    expected: List[str] = []
    if summary.get("preopt_requested") is True and not preopt_superseded:
        _preopt = summary.get("preopt_converged")
        _preopt_conv = _preopt if isinstance(_preopt, bool) else None
        leaves.append(
            make_leaf(
                "all",
                "preopt",
                required=True,
                executed=True,
                converged=_preopt_conv,
                reason=("ok" if _preopt_conv is True else "preopt_not_converged"),
            )
        )
        expected.append("preopt")
    represented = {f"segment_{item.get('index')}" for item in reactive}
    for item in summary.get("stage_outcomes") or []:
        if not isinstance(item, dict) or item.get("stage") != "path":
            continue
        item_id = str(item.get("item_id") or "")
        if not item.get("required", True) or not item_id or item_id in represented or item_id == "preopt":
            continue
        if preopt_superseded and item_id.startswith("preopt_endpoint_") and item.get("executed") is True:
            # Original per-endpoint convergence remains in stage_outcomes.
            continue
        leaves.append(LeafOutcome(
            stage="path", item_id=item_id, required=True,
            executed=item.get("executed"), converged=item.get("converged"),
            usable=item.get("usable") is True,
            reason=str(item.get("reason") or ""),
            artifacts=tuple(str(path) for path in item.get("artifacts") or []),
        ))
        expected.append(item_id)
    for s in reactive:
        idx = s.get("index")
        if idx is None:
            continue
        seg_id = f"segment_{idx}"
        expected.append(seg_id)
        post = post_by_idx.get(idx)
        reason = ""
        artifacts: List[str] = []
        if mep_trajectory is not None:
            artifacts.append(str(mep_trajectory))
        # The segment's own reported convergence, threaded from path_search's
        # SegmentReport. A missing field is None (fail-closed), never a silent
        # True.
        _seg_conv = s.get("converged")
        seg_converged: Optional[bool] = _seg_conv if isinstance(_seg_conv, bool) else None
        # ``kind=tsopt`` is the direct-TS branch: no MEP child runs and therefore
        # no MEP convergence field exists. Only that explicit kind bypasses the
        # MEP gate; unknown/future kinds remain fail-closed like path segments.
        mep_converged: Optional[bool] = (
            True if s.get("kind") == "tsopt" else seg_converged
        )
        if post is not None:
            # A requested final TS/endpoint optimization supersedes its MEP
            # seed's convergence. Original segment diagnostics stay unchanged.
            converged: Optional[bool] = True if tsopt_requested else mep_converged
            if converged is not True:
                reason = (
                    "mep_not_converged"
                    if converged is False
                    else "mep_convergence_unknown"
                )
            tsopt = post.get("tsopt")
            if not isinstance(tsopt, dict):
                # Fail closed only when TSOPT was actually requested: this record
                # is appended before the TS stage runs and legitimately carries no
                # `tsopt` key on a route that never ran it. Gated the same way the
                # sibling `endpoint_opt` branch below gates its missing case.
                if tsopt_requested:
                    converged = _and3(converged, None)
                    if not reason:
                        reason = "tsopt_missing"
            elif tsopt.get("optimization_status") != "converged":
                status = tsopt.get("optimization_status")
                converged = _and3(converged, False if status else None)
                if not reason:
                    reason = f"tsopt:{tsopt.get('reason') or ('optimization_' + str(status or 'unknown'))}"
            irc = post.get("irc")
            if isinstance(irc, dict) and irc.get("traj"):
                artifacts.append(str(irc["traj"]))
            eo = post.get("endpoint_opt")
            if isinstance(eo, dict):
                _failures = (
                    eo.get("failures")
                    if isinstance(eo.get("failures"), dict)
                    else {}
                )
                for _k in ("reactant_converged", "product_converged"):
                    _v = eo.get(_k)
                    converged = _and3(converged, _v if isinstance(_v, bool) else None)
                    if not (isinstance(_v, bool) and _v) and not reason:
                        _label = _k.removesuffix("_converged")
                        if _label in _failures:
                            reason = f"endpoint_opt:{_label}_execution_failed"
                        elif _v is False:
                            reason = f"endpoint_opt:{_label}_not_converged"
                        else:
                            reason = f"endpoint_opt:{_label}_convergence_unknown"
            elif tsopt_requested:
                converged = _and3(converged, None)
                if not reason:
                    reason = "endpoint_opt_missing"
        elif post_requested:
            # tsopt was requested but this segment's IRC/endpoint post-processing
            # has not run yet (the intermediate MEP summary is written before
            # post-processing). Fail closed rather than promote a reactive leaf on
            # the MEP trajectory's existence alone.
            converged = None
            reason = "post_missing"
        else:
            # Path-only final summary (no tsopt): the segment's own reported
            # convergence is the whole truth. A missing/unknown field fails closed
            # (None) — never default to True.
            converged = mep_converged
            if converged is not True and not reason:
                reason = "not_converged" if converged is False else "convergence_unknown"
        leaves.append(
            make_leaf(
                "all",
                seg_id,
                required=True,
                executed=(post is not None) if post_requested else True,
                converged=converged,
                reason=reason,
                artifacts=artifacts,
            )
        )

    # Keyed on SEGMENT leaves: the `preopt` leaf alone must not take a degenerate
    # summary down the per-segment path, whose fail-closed composition would turn
    # an ancillary preoptimization failure into a whole-run `failed`.
    if any(leaf.item_id != "preopt" for leaf in leaves):
        agg = aggregate_workflow_truth(leaves, expected)
        agg_sci = agg.scientific_status
        agg_exec = agg.execution_status
        agg_reasons = list(agg.status_reasons)
        observed = ([leaf.item_id for leaf in leaves if leaf.executed is True]
                    if post_requested else list(agg.observed_item_ids))
        if agg_sci == "failed" and any(
            s.get("kind") != "tsopt" and s.get("converged") is True
            for s in reactive
        ):
            # A converged MEP remains a usable partial result when a requested
            # downstream stage is missing or unusable.
            agg_sci = "partial"
    else:
        # No reactive-segment leaves to gate on (degenerate/endpoint-only
        # summary): mirror the legacy completeness axis rather than manufacture a
        # spurious failure.
        agg_sci = legacy_status
        agg_exec = "completed"
        agg_reasons = []
        observed = list(expected)
        preopt_leaf = next(
            (leaf for leaf in leaves if leaf.item_id == "preopt"), None
        )
        if preopt_leaf is not None and not preopt_leaf.usable:
            # A failed endpoint preoptimization is a real defect but not the whole
            # result -- the MEP and its diagram still shipped -- so it demotes to
            # `partial`, the same verdict it produces when a reactive segment is
            # present.
            if agg_sci != "failed":
                agg_sci = "partial"
            agg_reasons = [
                f"{preopt_leaf.stage}:{preopt_leaf.item_id}:"
                f"{preopt_leaf.reason or 'unusable'}"
            ]

    # Compose with the legacy completeness axis: keep the MORE severe verdict.
    if _STATUS_SEVERITY.get(legacy_status, 0) >= _STATUS_SEVERITY.get(agg_sci, 0):
        scientific = legacy_status
    else:
        scientific = agg_sci
    if validated_partial:
        scientific = "partial"
    execution = (
        "failed"
        if agg_exec == "failed" or endpoint_execution_failed
        else "completed"
    )
    reasons = legacy_reasons + [r for r in agg_reasons if r not in legacy_reasons]
    reasons.extend(
        reason for reason in validated_partial_reasons if reason not in reasons
    )

    return AggregateTruth(
        execution_status=execution,
        scientific_status=scientific,
        status_reasons=tuple(reasons),
        expected_item_ids=tuple(expected),
        observed_item_ids=tuple(observed),
    )


def _apply_pipeline_truth(
    summary: dict,
    *,
    post_segments: Optional[list],
    config: Optional[dict],
    legacy_status: str,
    legacy_reasons: Optional[Sequence[str]] = None,
    mep_trajectory: Optional[Path] = None,
) -> None:
    """Write the outcome axes onto ``summary`` in place.

    Publish execution/scientific outcomes and retain stage diagnostics.
    """

    truth = _pipeline_aggregate_truth(
        summary,
        post_segments=post_segments,
        config=config,
        legacy_status=legacy_status,
        legacy_reasons=legacy_reasons,
        mep_trajectory=mep_trajectory,
    )
    summary["execution_status"] = truth.execution_status
    summary["scientific_status"] = truth.scientific_status
    summary["expected_item_ids"] = list(truth.expected_item_ids)
    summary["observed_item_ids"] = list(truth.observed_item_ids)
    if truth.scientific_status != "success" and truth.status_reasons:
        summary["scientific_status_reasons"] = list(truth.status_reasons)
    else:
        summary.pop("scientific_status_reasons", None)

    from mlmm.cli.completion import record_completion
    summary.pop("status", None)
    summary.pop("status_reasons", None)
    summary.update(record_completion(summary, command="all"))


def _endpoint_not_converged_stop(
    seg_idx: int,
    react_conv: Optional[bool],
    prod_conv: Optional[bool],
    *,
    do_thermo: bool,
    do_dft: bool,
) -> Optional[Dict[str, Any]]:
    """Return the stop of a segment whose freq and DFT are skipped, or None.

    An endpoint whose optimization did not converge (``not_converged`` or
    ``stalled``) is not a confirmed minimum, so freq and DFT are not run for
    the TS, R and P of that segment, as for a TS that stops before IRC. One
    line is printed per skipped stage. The TS, IRC, endpoint and ML/MM results
    stay, the later segments are still processed, and the endpoint reason of
    the segment explains the partial result.
    """
    states = [
        state
        for state, converged in (("reactant", react_conv), ("product", prod_conv))
        if converged is False
    ]
    stages = [name for name, requested in (("thermo", do_thermo), ("dft", do_dft)) if requested]
    if not states or not stages:
        return None
    cause = (
        f"the {states[0]} endpoint optimization did not converge"
        if len(states) == 1
        else "the reactant and product endpoint optimizations did not converge"
    )
    for name in stages:
        _echo(f"[{name}] seg_{seg_idx:02d}: skipped because {cause}", err=True)
    return {"stage": "endpoint_opt", "segment": seg_idx, "reason": "endpoint_not_converged"}


def _derive_pipeline_status(
    summary: dict,
    *,
    post_segments: Optional[list],
    config: Optional[dict],
    primary_backend: Optional[str] = None,
) -> Tuple[str, List[str]]:
    """Return aggregate pipeline status and machine-readable reasons."""
    segments = summary.get("segments") or []
    has_diagrams = bool(summary.get("energy_diagrams"))
    if not segments and not has_diagrams:
        return "failed", ["no usable path segments or energy diagrams were produced"]

    reasons: List[str] = []
    if not has_diagrams:
        reasons.append("no usable energy diagram was produced")

    cfg = config or {}
    primary_label = (
        "DFT/MM"
        if str(primary_backend or "").strip().lower() == "dft"
        else "ML/MM"
    )
    requested = any(bool(cfg.get(name)) for name in ("tsopt", "thermo", "dft"))

    # A requested post stage with no reactive segment never runs at all. That
    # precondition is independent of whether the per-segment records exist yet,
    # so it is checked OUTSIDE the ``post_segments`` gate below: on the route
    # that returns early here, the intermediate summary is the one that ships,
    # and it otherwise reported ``success`` for stages that were skipped.
    if requested and not any(_is_reactive_segment(item) for item in segments):
        reasons.append(
            "requested post-processing did not run: no reactive segment was identified"
        )

    if post_segments is not None and requested:
        logs = [item for item in post_segments if isinstance(item, dict)]
        reactive_ids = {
            item.get("index")
            for item in segments
            if _is_reactive_segment(item) and item.get("index") is not None
        }
        if not logs and reactive_ids:
            reasons.append("requested post-processing produced no segment records")
        observed_ids = {
            item.get("index")
            for item in logs
            if item.get("index") is not None
        }
        for missing_idx in sorted(reactive_ids - observed_ids, key=str):
            reasons.append(
                f"segment {missing_idx}: requested post-processing record is missing"
            )
        for ordinal, item in enumerate(logs, start=1):
            prefix = f"segment {item.get('index', ordinal)}"
            tsopt_state = item.get("tsopt")
            if (
                isinstance(tsopt_state, dict)
                and tsopt_state.get("continue_irc") is False
            ):
                continue
            if cfg.get("tsopt"):
                if not isinstance(item.get("mlip"), dict):
                    reasons.append(
                        f"{prefix}: TSOPT/IRC refined {primary_label} energies are missing"
                    )
                if not item.get("irc_traj"):
                    reasons.append(f"{prefix}: IRC trajectory is missing")
            stop = item.get("pipeline_stop")
            if (
                isinstance(stop, dict)
                and stop.get("stage") == "endpoint_opt"
                and stop.get("reason") == "endpoint_not_converged"
            ):
                # freq and DFT were skipped because an endpoint optimization
                # did not converge; the endpoint reason explains the result.
                continue
            if cfg.get("thermo"):
                if not isinstance(item.get("gibbs_mlip"), dict):
                    reasons.append(
                        f"{prefix}: {primary_label} thermochemistry result is missing"
                    )
            if cfg.get("dft"):
                dft = item.get("dft")
                if not isinstance(dft, dict):
                    reasons.append(f"{prefix}: DFT result is missing")
                elif dft.get("scientific_status") == "failed":
                    failed_states = dft.get("failed_states") or []
                    detail = (
                        f" ({', '.join(map(str, failed_states))})"
                        if failed_states
                        else ""
                    )
                    reasons.append(f"{prefix}: DFT failed{detail}")
                if cfg.get("thermo") and not isinstance(
                    item.get("gibbs_dft_mlip"), dict
                ):
                    reasons.append(f"{prefix}: DFT//MLIP/MM thermochemistry result is missing")

    if cfg.get("dft") and cfg.get("dft_status") == "failed":
        reasons.append("DFT failed for one or more TS-only states")
    reasons = list(dict.fromkeys(reasons))
    return ("partial" if reasons else "success"), reasons


def _enrich_summary(
    summary: dict,
    *,
    pipeline_mode: str,
    mlip_backend: str,
    mlip_precision: Optional[str] = None,
    mlip_precision_post: Optional[str] = None,
    charge: int,
    spin: int,
    command: str = "",
    post_segments: Optional[list] = None,
    config: Optional[dict] = None,
    freeze_atoms: Optional[Sequence[int]] = None,
    out_dir: Optional[Path] = None,
    mlip_model: Optional[str] = None,
    manifest: Optional[InvocationManifest] = None,
    calculator_config: Optional[Dict[str, Any]] = None,
    mep_trajectory: Optional[Path] = None,
    post_dft_engine: Optional[str] = None,
) -> dict:
    """Add machine-readable metadata to summary dict for AI agent consumption.

    The resulting dict is written as summary.json and is the machine-readable
    pipeline output consumed by clients. Formatted tables
    and the filesystem tree remain specific to summary.log.
    """
    from mlmm import __version__
    from mlmm.core.utils import RESULT_JSON_SCHEMA_VERSION

    segments = summary.get("segments", [])
    reactive = [s for s in segments if _is_reactive_segment(s)]
    n_reactive = len(reactive)
    ts_only = pipeline_mode == "tsopt-only"

    status, status_reasons = _derive_pipeline_status(
        summary,
        post_segments=post_segments,
        config=config,
        primary_backend=(calculator_config or {}).get("backend"),
    )

    primary_is_dft = str(
        (calculator_config or {}).get("backend", "")
    ).strip().lower() == "dft"
    primary_method = "DFT/MM" if primary_is_dft else "MLIP"
    primary_gibbs_method = "DFT/MM_Gibbs" if primary_is_dft else "MLIP_Gibbs"

    post_by_idx = {
        item.get("index"): item
        for item in (post_segments or [])
        if isinstance(item, dict)
    }
    best_method = None
    method_key = None
    rls = None
    if reactive:
        # ``rate_limiting_step`` is a legacy schema key for the highest
        # independently referenced local barrier, not a kinetic RLS assignment.
        def _has_finite_barrier(block: Any) -> bool:
            if not isinstance(block, dict) or block.get("barrier_kcal") is None:
                return False
            try:
                return bool(np.isfinite(float(block["barrier_kcal"])))
            except (TypeError, ValueError):
                return False

        same_dft, same_thermo = _segments_share_settings(
            [post_by_idx.get(seg.get("index")) for seg in reactive]
        )
        for candidate_method, candidate_key in (
            ("DFT//MLIP/MM_Gibbs", "gibbs_dft_mlip"),
            # ``dft`` is the ML-region DFT energy alone; rank the subtractive
            # ML(DFT)/MM total instead.
            ("DFT", "dft_mlmm"),
            (primary_gibbs_method, "gibbs_mlip"),
            (primary_method, "mlip"),
        ):
            if ("dft" in candidate_key and not same_dft) or (
                "gibbs" in candidate_key and not same_thermo
            ):
                continue
            if all(
                _has_finite_barrier(
                    (post_by_idx.get(seg.get("index")) or {}).get(candidate_key)
                )
                for seg in reactive
            ):
                best_method = candidate_method
                method_key = candidate_key
                break
        if best_method is None:
            best_method = primary_method if ts_only else "MEP"

        max_barrier = -1e9
        for s in reactive:
            refined = (
                (post_by_idx.get(s.get("index")) or {}).get(method_key)
                if method_key
                else None
            )
            if isinstance(refined, dict) and refined.get("barrier_kcal") is not None:
                b = float(refined["barrier_kcal"])
                method = best_method
            else:
                # A TS-only segment already holds the TS-minus-reactant barrier;
                # a segment without a finite barrier (failed run) is skipped.
                b = s.get("barrier_kcal")
                if b is None or not np.isfinite(float(b)):
                    continue
                b = float(b)
                method = (
                    primary_method
                    if ts_only and s.get("kind") == "tsopt"
                    else "MEP"
                )
            if b > max_barrier:
                max_barrier = b
                rls = {
                    "segment": s.get("index"),
                    "barrier_kcal": round(b, 2),
                    "method": method,
                }
                if not (ts_only and s.get("kind") == "tsopt"):
                    rls["mep_barrier_kcal"] = round(
                        float(s.get("barrier_kcal", 0) or 0), 2
                    )

    overall_rxn_e = None
    overall_rxn_method = None
    diagrams_by_name = {
        str(diag.get("name", "")): diag
        for diag in summary.get("energy_diagrams", [])
        if isinstance(diag, dict)
    }
    ranks = {
        "MEP": 0,
        primary_method: 1,
        primary_gibbs_method: 2,
        "DFT": 3,
        "DFT//MLIP/MM_Gibbs": 4,
    }
    max_rank = ranks.get(best_method or "MEP", 0)
    for diagram_name, method in (
        ("energy_diagram_G_DFT_plus_MLIP_all", "DFT//MLIP/MM_Gibbs"),
        ("energy_diagram_DFT_all", "DFT"),
        ("energy_diagram_G_MLIP_all", primary_gibbs_method),
        ("energy_diagram_MLIP_all", primary_method),
        ("energy_diagram_MEP", "MEP"),
        ("MEP", "MEP"),
    ):
        if ranks[method] > max_rank:
            continue
        energies = (diagrams_by_name.get(diagram_name) or {}).get(
            "energies_kcal", []
        )
        if method == "DFT" and len(energies) >= 2:
            # The DFT diagram holds the ML-region DFT energy; take the
            # ML(DFT)/MM totals of the same first R and last P.
            try:
                e_first = float(
                    post_by_idx[reactive[0].get("index")]["dft_mlmm"]["energies_au"][0]
                )
                e_last = float(
                    post_by_idx[reactive[-1].get("index")]["dft_mlmm"]["energies_au"][-1]
                )
                energies = [0.0, (e_last - e_first) * AU2KCALPERMOL]
            except (TypeError, KeyError, IndexError, ValueError):
                energies = []
        if len(energies) >= 2:
            try:
                first, last = float(energies[0]), float(energies[-1])
            except (TypeError, ValueError):
                continue
            if np.isfinite(first) and np.isfinite(last):
                overall_rxn_e = round(last - first, 2)
                overall_rxn_method = method
                break

    summary["mlmm_toolkit_version"] = __version__
    summary["schema_version"] = RESULT_JSON_SCHEMA_VERSION
    summary["pipeline_mode"] = pipeline_mode
    # The legacy overloaded ``status`` is not published; it only joins the
    # leaf aggregate below. Expose the execution/scientific split plus
    # expected/observed segment IDs so a consumer can tell "the pipeline ran"
    # from "the science is complete and usable". ``scientific_status`` is
    # computed from explicit final per-segment optimization outcomes and
    # requested output completeness. IRC stop conditions and
    # frequency/topology diagnostics remain separately available without
    # imposing another optimizer acceptance criterion.
    _apply_pipeline_truth(
        summary,
        post_segments=post_segments,
        config=config,
        legacy_status=status,
        legacy_reasons=status_reasons,
        mep_trajectory=mep_trajectory,
    )
    if calculator_config is not None:
        from mlmm.core.utils import calculator_provenance

        summary.update(calculator_provenance(calculator_config))
    primary_dft = bool(
        calculator_config is not None
        and str(calculator_config.get("backend", "")).strip().lower() == "dft"
    )
    if not primary_dft:
        summary["mlip_backend"] = mlip_backend
        summary["mlip_precision"] = mlip_precision
        # Record the resolved MLIP model used by the high-level ML/MM calculator.
        if mlip_model is not None:
            summary["mlip_model"] = mlip_model
    # Precision of TSOPT, IRC, endpoint optimization and freq (--precision-post).
    summary["mlip_precision_post"] = (
        summary.get("mlip_precision")
        if primary_dft or mlip_precision_post is None
        else mlip_precision_post
    )
    if str(mlip_backend).lower() == "uma" and not summary.get("mlip_task"):
        summary["mlip_task"] = MLMM_CALC_KW["uma_task_name"]
    if summary.get("mlip_model") is not None and not summary.get("mlip_model_label"):
        from mlmm.core.utils import mlip_model_label as _format_mlip_model_label

        summary["mlip_model_label"] = _format_mlip_model_label(
            mlip_backend, summary.get("mlip_model"), summary.get("mlip_task")
        )
    summary["charge"] = charge
    summary["spin"] = spin
    if manifest is not None:
        summary["run_id"] = manifest.run_id
    summary["n_segments_reactive"] = n_reactive
    if rls:
        summary["rate_limiting_step"] = rls
    else:
        summary.pop("rate_limiting_step", None)
    if overall_rxn_e is not None:
        summary["overall_reaction_energy_kcal"] = overall_rxn_e
        summary["overall_reaction_energy_method"] = overall_rxn_method
    else:
        summary.pop("overall_reaction_energy_kcal", None)
        summary.pop("overall_reaction_energy_method", None)
    if command:
        summary["command"] = command
    if config:
        summary["config"] = config
    citation_config = config or {}
    summary["references"] = method_references(
        {
            "pipeline_mode": pipeline_mode,
            "opt_mode": citation_config.get("opt_mode"),
            "opt_mode_post": citation_config.get("opt_mode_post"),
            "path_opt_mode": citation_config.get("path_opt_mode"),
            "post_opt_mode": citation_config.get("post_opt_mode"),
            "ts_opt_mode": citation_config.get("ts_opt_mode"),
            "endpoint_opt_mode": citation_config.get("endpoint_opt_mode"),
            "quadmac": citation_config.get("quadmac"),
            "mep_mode": citation_config.get("mep_mode"),
            "dmf_correlated": citation_config.get("dmf_correlated"),
            "preopt": citation_config.get("preopt"),
            "path_optimizers": summary.get("path_optimizers"),
            "post_segments": post_segments or [],
            "post_dft_engine": post_dft_engine,
            "mlip_backend": summary.get("mlip_backend"),
            "mlip_model": summary.get("mlip_model"),
            "mlip_task": summary.get("mlip_task"),
        }
    )
    if freeze_atoms:
        summary["freeze_atoms"] = sorted({int(index) for index in freeze_atoms})
    if post_segments:
        summary["post_segments"] = _json_safe(post_segments)
        for segment in summary["post_segments"]:
            ts = segment.get("tsopt") if isinstance(segment, dict) else None
            if not isinstance(ts, dict):
                continue
            modes = segment.get("ts_imag")
            if not isinstance(modes, dict):
                continue
            for key in ("n_imaginary_modes", "n_negative_modes", "optimization_status", "saddle_validation"):
                if key in ts:
                    modes[key] = ts[key]

    # Key output file paths for AI agent consumption
    if "out_dir" in summary:
        # Real pipeline root. Fall back to the legacy module_dir.parent for
        # any caller that does not pass out_dir explicitly.
        root = Path(out_dir) if out_dir is not None else Path(summary["out_dir"]).parent
        if manifest is not None:
            # Producer-declared, current-run outputs only (no discovery): a
            # stale file from an earlier invocation is never surfaced.
            current_paths = _current_output_paths(manifest, root)
            key_files: Dict[str, Any] = _current_key_output_files(manifest, root)
        else:
            current_paths = []
            key_files = {}
            # Root-level deliverables (MEP products + authored/mirrored summaries live at root)
            for name, desc in [
                ("summary.log", "Human-readable results summary"),
                ("summary.json", "Machine-readable results summary"),
                ("mep_trj.xyz", "Full MEP trajectory"),
                ("mep_trj.pdb", "Full MEP as PDB"),
                ("mep_trj.cif", "Full MEP with original mmCIF identifiers"),
                ("energy_diagram_MEP.png", "MEP energy plot"),
                ("mep_plot.png", "MEP energy plot (trj2fig)"),
                ("irc_plot_all.png", "Aggregated IRC plot"),
            ]:
                if (root / name).exists():
                    key_files.setdefault(name, desc)
            # Per-segment deliverables under segments/seg_NN/
            seg_parent = root / SEGMENTS_DIRNAME
            if seg_parent.exists():
                for child in sorted(seg_parent.iterdir()):
                    if child.is_dir() and child.name.startswith("seg_"):
                        seg_files = [f.name for f in sorted(child.iterdir()) if f.is_file()]
                        key_files[child.name] = {
                            "description": f"Per-segment results for {child.name}",
                            "files": seg_files,
                        }
        if current_paths:
            summary["current_output_paths"] = current_paths
        else:
            summary.pop("current_output_paths", None)
        if key_files:
            summary["key_output_files"] = key_files
        else:
            summary.pop("key_output_files", None)

    try:
        from mlmm.core.utils import _collect_environment_info
        summary.setdefault("environment", _collect_environment_info())
    except Exception:
        pass

    return summary


def _json_safe(obj):
    """Recursively convert Path objects to strings for JSON serialization."""
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(item) for item in obj]
    return obj


def _required_xyz_block_energies(
    blocks: Sequence[Sequence[str]],
    *,
    path: Path,
    context: str,
) -> List[float]:
    """Return one finite Hartree energy per XYZ block or fail the segment."""
    from mlmm.io.xyz_trajectory import parse_xyz_energy_comment

    energies: List[float] = []
    for frame_index, block in enumerate(blocks, start=1):
        comment = block[1] if len(block) >= 2 else ""
        energy, provenance = parse_xyz_energy_comment(comment)
        if energy is None or not np.isfinite(energy):
            raise click.ClickException(
                f"[all] {context} trajectory {path} has no unambiguous finite "
                f"energy in frame {frame_index} ({provenance}); write "
                "E=<value> with an optional unit."
            )
        energies.append(float(energy))
    return energies


def _commit_summary_json(
    primary: Path,
    summary: Dict[str, Any],
    *,
    mirrors: Sequence[Path] = (),
) -> Path:
    """Publish one aggregate summary generation without relabeling stale data."""

    identified = with_current_run_id(summary)
    summary.clear()
    summary.update(identified)
    return commit_json_exact(primary, summary, mirrors=mirrors)


def _persist_run_manifest(manifest: InvocationManifest, out_dir: Path) -> Path:
    """Persist current-run ownership under the private ``_work`` tree."""

    return manifest.write_internal(
        Path(out_dir) / WORK_DIRNAME / "_run_manifest.json"
    )


def _publish_manifest_summary(
    primary: Path,
    summary: Dict[str, Any],
    *,
    manifest: InvocationManifest,
    out_dir: Path,
    mirrors: Sequence[Path] = (),
) -> Path:
    """Atomically publish, claim, and record one aggregate summary generation.

    The primary destination is the run's public ``summary.json``; the mirrors
    are internal ``_work`` copies and are never tracked as public outputs.
    """

    destination = Path(primary).resolve(strict=False)
    key = _public_output_key(out_dir, destination)
    if key not in manifest.expected:
        manifest.declare(key, [destination])
    summary["run_id"] = manifest.run_id
    published = _commit_summary_json(destination, summary, mirrors=mirrors)
    manifest.claim_one(key)
    _persist_run_manifest(manifest, out_dir)
    return published


def _finalize_current_summary(
    primary: Path,
    summary: Dict[str, Any],
    *,
    manifest: InvocationManifest,
    out_dir: Path,
    mirrors: Sequence[Path] = (),
) -> Path:
    """Republish a summary after every late public producer has finished.

    ``all`` writes and promotes a few public artifacts after its first
    ``summary.json`` generation (notably ``summary.log`` and aggregate plots).
    Refresh ownership after those producers, then publish the final path list.
    A second generation is needed only when the first publication itself adds
    ``summary.json`` to a previously empty manifest.
    """

    def refresh_metadata() -> tuple[list[str], Dict[str, Any]]:
        current_paths = _current_output_paths(manifest, out_dir)
        key_files = _current_key_output_files(manifest, out_dir)
        if current_paths:
            summary["current_output_paths"] = current_paths
        else:
            summary.pop("current_output_paths", None)
        if key_files:
            summary["key_output_files"] = key_files
        else:
            summary.pop("key_output_files", None)
        return current_paths, key_files

    before = refresh_metadata()
    published = _publish_manifest_summary(
        primary,
        summary,
        manifest=manifest,
        out_dir=out_dir,
        mirrors=mirrors,
    )
    after = refresh_metadata()
    if after != before:
        published = _publish_manifest_summary(
            primary,
            summary,
            manifest=manifest,
            out_dir=out_dir,
            mirrors=mirrors,
        )
    if "path.summary" in manifest.expected:
        manifest.refresh_recorded("path.summary")
    _refresh_current_public_outputs(manifest, out_dir)
    _persist_run_manifest(manifest, out_dir)
    return published


def _copy_structures_to_seg_dir(
    state_structs, out_dir, seg_idx, input_suffix, manifest=None,
):
    """Copy named state structures to out_dir/segments/seg_XX/."""
    seg_dir = out_dir / SEGMENTS_DIRNAME / f"seg_{seg_idx:02d}"
    seg_dir.mkdir(parents=True, exist_ok=True)
    name_map = {"R": "reactant", "TS": "ts", "P": "product"}

    def declare_destination(path: Path) -> None:
        if manifest is not None:
            _declare_public_output(manifest, out_dir, path)

    def claim_destination(path: Path) -> None:
        if manifest is not None:
            _claim_public_output(manifest, out_dir, path)

    def copy_destination(src_path: Path, dst_path: Path) -> None:
        declare_destination(dst_path)
        shutil.copy2(src_path, dst_path)
        claim_destination(dst_path)

    for key, src_xyz in state_structs.items():
        src = Path(src_xyz)
        if not src.exists():
            continue
        dst_name = f"{seg_dir.name}_{name_map.get(key, key.lower())}"
        if input_suffix in {".pdb", ".cif", ".mmcif"}:
            src_pdb = src.with_suffix(".pdb")
            if src_pdb.exists():
                dst_pdb = seg_dir / f"{dst_name}.pdb"
                copy_destination(src_pdb, dst_pdb)
                template = coordinate_template_for(src_pdb)
                if template is not None:
                    dst_cif = dst_pdb.with_suffix(".cif")
                    declare_destination(dst_cif)
                    register_output_template_and_write_cif(dst_pdb, template)
                    claim_destination(dst_cif)
                elif src_pdb.with_suffix(".cif").exists():
                    copy_destination(
                        src_pdb.with_suffix(".cif"),
                        dst_pdb.with_suffix(".cif"),
                    )
            else:
                copy_destination(src, seg_dir / f"{dst_name}.xyz")
        else:
            copy_destination(src, seg_dir / f"{dst_name}.xyz")
    return seg_dir


def _ensure_hei_pocket_pdb(seg_root: Path, seg_idx: int, topology: Optional[Path]) -> Path:
    """Return ``hei_seg_NN.pdb`` with the mmCIF template of *topology* when it has none.

    A copied or resumed HEI PDB carries no template; it takes the one of
    *topology* (same atoms), so the R/TS/P of mmCIF inputs are published as .cif too.
    """
    hei_pdb = seg_root / f"hei_seg_{seg_idx:02d}.pdb"
    if hei_pdb.exists() and topology is not None and coordinate_template_for(hei_pdb) is None:
        template = coordinate_template_for(topology)
        if template is not None:
            register_coordinate_template(hei_pdb, template)
    return hei_pdb


def _read_summary(summary_json: Path) -> List[Dict[str, Any]]:
    """
    Read path_search/summary.json and return segments list (empty if not found).
    """
    try:
        if not summary_json.exists():
            return []
        data = json.loads(summary_json.read_text(encoding="utf-8")) or {}
        segs = data.get("segments", []) or []
        if not isinstance(segs, list):
            return []
        return segs
    except Exception:
        return []


def _pdb_models_to_coords_and_elems(pdb_path: Path) -> Tuple[List[np.ndarray], List[str]]:
    """
    Return ([coords_model1, coords_model2, ...] in Å), [elements] from a multi-model PDB.
    """
    parser = PDB.PDBParser(QUIET=True)
    st = parser.get_structure("seg", str(pdb_path))
    models = list(st.get_models())
    if not models:
        raise click.ClickException(f"[post] No MODEL found in PDB: {pdb_path}")
    # atom order taken from first model
    atoms0 = [a for a in models[0].get_atoms()]
    elems: List[str] = []
    for a in atoms0:
        el = (a.element or "").strip()
        if not el:
            # fall back: derive from atom name
            nm = a.get_name().strip()
            el = "".join([c for c in nm if c.isalpha()])[:2].title() or "C"
        elems.append(el)
    coords_list: List[np.ndarray] = []
    for m in models:
        atoms = [a for a in m.get_atoms()]
        if len(atoms) != len(atoms0):
            raise click.ClickException(f"[post] Atom count mismatch across models in {pdb_path}")
        coords = np.array([a.get_coord() for a in atoms], dtype=float)
        coords_list.append(coords)
    return coords_list, elems


def _geom_from_angstrom(elems: Sequence[str],
                        coords_ang: np.ndarray,
                        freeze_atoms: Sequence[int]) -> Any:
    """
    Create a Geometry from Å coordinates using _path_search._new_geom_from_coords (expects Bohr).
    """
    coords_bohr = np.asarray(coords_ang, dtype=float) / BOHR2ANG
    return _path_search._new_geom_from_coords(elems, coords_bohr, coord_type="cart", freeze_atoms=freeze_atoms)


def _orient_irc_endpoint_geometries(
    g_left: Any,
    g_right: Any,
    g_mep_left: Any,
    g_mep_right: Any,
    bond_cfg: Optional[Mapping[str, Any]] = None,
    *,
    bond_differences: Optional[Dict[str, str]] = None,
) -> Tuple[Any, Any, str, str, bool, Dict[str, Any]]:
    """Orient IRC endpoints; topology decides only an unambiguous XOR."""

    bond_cfg = dict(_path_search.BOND_KW if bond_cfg is None else bond_cfg)
    check_errors: List[str] = []

    def _compare(x: Any, y: Any) -> Tuple[bool, str]:
        try:
            changed, summary = _path_search._has_bond_change(x, y, bond_cfg)
            return not changed, summary if changed else ""
        except Exception as exc:
            check_errors.append(str(exc))
            return False, ""

    def _rmsd_cart(g1: Any, g2: Any) -> float:
        c1 = np.asarray(g1.coords).reshape(-1, 3)
        c2 = np.asarray(g2.coords).reshape(-1, 3)
        n = min(len(c1), len(c2))
        return float(np.sqrt(np.mean((c1[:n] - c2[:n]) ** 2)))

    match_LL, left_diff = _compare(g_left, g_mep_left)
    match_LR, _ = _compare(g_left, g_mep_right)
    match_RL, _ = _compare(g_right, g_mep_left)
    match_RR, right_diff = _compare(g_right, g_mep_right)
    if bond_differences is not None:
        bond_differences.update(reactant_vs_mep=left_diff, product_vs_mep=right_diff)
    direct_match = bool(match_LL and match_RR)
    swapped_match = bool(match_LR and match_RL)
    reverse_irc = False
    assignment: Dict[str, Any] = {
        "match_matrix": {
            "left_to_mep_left": bool(match_LL),
            "left_to_mep_right": bool(match_LR),
            "right_to_mep_left": bool(match_RL),
            "right_to_mep_right": bool(match_RR),
        },
        "reversed": False,
    }

    if direct_match ^ swapped_match:
        assignment["method"] = "bond_topology"
        assignment["connectivity_validated"] = True
        reverse_irc = swapped_match
    else:
        assignment["method"] = (
            "rmsd_topology_tie"
            if direct_match and swapped_match
            else "rmsd_topology_unmatched"
        )
        assignment["connectivity_validated"] = bool(
            direct_match and swapped_match
        )
        try:
            direct_score = float(
                _rmsd_cart(g_left, g_mep_left)
                + _rmsd_cart(g_right, g_mep_right)
            )
            swapped_score = float(
                _rmsd_cart(g_left, g_mep_right)
                + _rmsd_cart(g_right, g_mep_left)
            )
            assignment["rmsd_direct"] = direct_score
            assignment["rmsd_swapped"] = swapped_score
            reverse_irc = swapped_score < direct_score
        except Exception as exc:
            assignment["method"] = "unresolved"
            assignment["connectivity_validated"] = False
            assignment["reason"] = f"rmsd_failed:{exc}"
        if not assignment["connectivity_validated"]:
            # A failed bond-change check is not a topology mismatch.
            assignment.setdefault(
                "reason",
                f"bond_change_check_failed:{check_errors[0]}"
                if check_errors
                else "neither endpoint pairing matched the MEP bond topology",
            )

    if reverse_irc:
        g_left, g_right = g_right, g_left
        left_tag, right_tag = "backward", "forward"
    else:
        left_tag, right_tag = "forward", "backward"
    assignment["reversed"] = bool(reverse_irc)
    return (
        g_left,
        g_right,
        left_tag,
        right_tag,
        reverse_irc,
        assignment,
    )


def _validate_optimized_endpoint_pair(
    g_reactant: Any,
    g_product: Any,
    g_mep_reactant: Any,
    g_mep_product: Any,
    bond_cfg: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Validate optimized R/P topology against the assigned MEP endpoints."""

    bond_differences: Dict[str, str] = {}
    try:
        *_, probe = _orient_irc_endpoint_geometries(
            g_reactant,
            g_product,
            g_mep_reactant,
            g_mep_product,
            bond_cfg=bond_cfg,
            bond_differences=bond_differences,
        )
    except Exception as exc:
        return {
            "source": "optimized_endpoints",
            "method": "unresolved",
            "connectivity_validated": False,
            "reason": f"optimized_endpoint_validation_failed:{exc}",
        }
    matrix = probe.get("match_matrix") if isinstance(probe, dict) else None
    # The XOR the producer uses: an all-True matrix is a `rmsd_topology_tie`, in
    # which the optimized endpoints are topologically indistinguishable from both
    # MEP endpoints and nothing was actually discriminated.
    direct = bool(
        isinstance(matrix, dict)
        and matrix.get("left_to_mep_left") is True
        and matrix.get("right_to_mep_right") is True
        and matrix.get("left_to_mep_right") is not True
        and matrix.get("right_to_mep_left") is not True
    )
    # Carry the probe's own resolution label rather than asserting the strongest
    # one: a `rmsd_topology_tie` or `rmsd_topology_unmatched` resolution published
    # as `bond_topology` misstates how the pairing was established.
    probe_method = probe.get("method") if isinstance(probe, dict) else None
    result: Dict[str, Any] = {
        "source": "optimized_endpoints",
        "method": (
            "bond_topology"
            if direct
            else (str(probe_method) if probe_method else "unresolved")
        ),
        "connectivity_validated": direct,
        "match_matrix": matrix,
    }
    if not direct:
        result.update(bond_differences)
        # A failed bond-change check is not a topology mismatch.
        probe_reason = str(probe.get("reason") or "") if isinstance(probe, dict) else ""
        result["reason"] = (
            probe_reason
            if probe_reason.startswith("bond_change_check_failed:")
            else "optimized reactant/product did not match their assigned MEP "
            "endpoint bond topologies"
        )
    return result
def _save_role_scf_checkpoint(
    calculator: Any,
    geometry: Any,
    destination: Path,
    *,
    manifest: InvocationManifest,
    key: str,
) -> Path:
    if isinstance(geometry, (str, Path)):
        geometry = geom_loader(Path(geometry), coord_type="cart")
    destination = Path(destination).resolve()
    metadata = destination.with_suffix(destination.suffix + ".json")
    if key not in manifest.expected:
        manifest.declare(key, [destination])
    metadata_key = f"{key}.metadata"
    if metadata_key not in manifest.expected:
        manifest.declare(metadata_key, [metadata])
    calculator.save_scf_checkpoint(destination, geometry)
    for declared_key, candidates in manifest.expected.items():
        if destination in candidates or metadata in candidates:
            manifest.claim_one(declared_key)
    claimed = manifest.path(key)
    return claimed


def _irc_and_match(seg_idx: int,
                   seg_dir: Path,
                   ref_pdb_for_seg: Path,
                   seg_pocket_pdb: Path,
                   g_ts: Any,
                   q_int: int,
                   spin: int,
                   *,
                   resolved_calc_template: _ResolvedCalculatorTemplate,
                   ts_xyz_path: Optional[Path] = None,
                   endpoint_trajectory: Optional[Path] = None,
                   expects_mep_endpoints: bool = False,
                   real_parm7: Optional[Path] = None,
                   model_pdb: Optional[Path] = None,
                   detect_layer: bool = False,
                   backend: Optional[str] = None,
                   embedcharge: bool = False,
                   embedcharge_cutoff: Optional[float] = None,
                   embedcharge_explicit: bool = False,
                   link_atom_method: Optional[str] = None,
                   mm_backend: Optional[str] = None,
                   openmm_cpu_fp64: Optional[bool] = None,
                   use_cmap: Optional[bool] = None,
                   irc_step_size: Optional[float] = None,
                   irc_max_cycles: Optional[int] = None,
                   irc_never_stop: Optional[bool] = None,
                   irc_root: Optional[int] = None,
                   session: Optional[RunSession] = None,
                   args_yaml: Optional[Path] = None,
                   manifest: Optional[InvocationManifest] = None,
                   artifact_prefix: str = "irc",
                   public_root: Optional[Path] = None,
                   hessian_calc_mode: Optional[str] = None,
                   hess_device: Optional[str] = None,
                   precision: Optional[str] = None,
                   bond_cfg: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    """
    Run EulerPC IRC from a TS geometry, then map the IRC endpoints to (left, right)
    by comparing bond states with the MEP segment endpoints (when a segment trajectory is provided).

    Endpoint matching logic (when MEP endpoints exist):
      - Compute bond change sets at IRC's two endpoints (`bond_changes.compare_structures`).
      - Score each pairing (IRC.fwd, IRC.bwd) ↔ (MEP.left, MEP.right) by symmetric-diff
        bond change count, pick the orientation with minimum total diff.
      - On tie, prefer the orientation whose forward endpoint shares more atoms
        with the MEP reactant side (= side selected by `seg_idx`-based ordering convention).

    For TSOPT-only mode, the original (first, last)
    IRC endpoints are kept as (left, right).

    GPU memory handling: caller-supplied TS geometry can retain TS-stage
    allocator pages. Collection and cache release at function entry make that
    memory available before IRC initialization.
    """
    manifest = manifest or InvocationManifest()

    # Free GPU memory carried over from the preceding TS-opt stage before IRC.
    # The per-stage runner also clears its calculator, but orchestrator locals
    # can retain tensors at the TS-to-IRC boundary.
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    irc_dir = seg_dir / "irc"
    ensure_dir(irc_dir)
    ts_scf_checkpoint: Optional[Path] = None
    if str(resolved_calc_template.materialize().get("backend", "")).lower() == "dft":
        _dft_settings = resolved_calc_template.materialize().get("dft_settings", {})
        if isinstance(_dft_settings, Mapping) and _dft_settings.get(
            "save_scf_checkpoint", False
        ):
            candidate = (
                Path(ref_pdb_for_seg).parent / "_work" / "dft_scf" / "state.chk"
            )
            if candidate.is_file() and candidate.with_suffix(
                candidate.suffix + ".json"
            ).is_file():
                ts_scf_checkpoint = candidate

    # Build irc CLI arguments
    if ts_xyz_path is not None and Path(ts_xyz_path).is_file():
        # The cached TS Hessian is matched by topology-PDB path, so IRC reads
        # the same topology file as tsopt.
        topology_pdb = getattr(g_ts, "_tsopt_topology_pdb", None) or ref_pdb_for_seg
        irc_args: List[str] = [
            "-i", str(ts_xyz_path),
            "--ref-pdb", str(topology_pdb),
        ]
    else:
        irc_args = ["-i", str(ref_pdb_for_seg)]
    irc_args.extend([
        "--parm", str(real_parm7),
        "--model-pdb", str(model_pdb),
        "-q", str(int(q_int)),
        "-m", str(int(spin)),
        "--out-dir", str(irc_dir),
    ])
    irc_args.append("--detect-layer" if detect_layer else "--no-detect-layer")
    if irc_step_size is not None:
        irc_args.extend(["--step-size", str(float(irc_step_size))])
    if irc_max_cycles is not None:
        irc_args.extend(["--max-cycles", str(int(irc_max_cycles))])
    if irc_never_stop is not None:
        irc_args.append(
            "--never-stop" if irc_never_stop else "--no-never-stop"
        )
    if irc_root is not None:
        irc_args.extend(["--root", str(int(irc_root))])
    if hessian_calc_mode:
        irc_args.extend(["--hessian-calc-mode", str(hessian_calc_mode)])
    _append_cli_arg(irc_args, "--hess-device", hess_device)
    from mlmm.workflows._all_helpers import append_backend_forwarding_args
    append_backend_forwarding_args(
        irc_args,
        backend=backend,
        embedcharge=embedcharge,
        embedcharge_cutoff=embedcharge_cutoff,
        embedcharge_explicit=embedcharge_explicit,
        link_atom_method=link_atom_method,
        mm_backend=mm_backend,
        openmm_cpu_fp64=openmm_cpu_fp64,
        use_cmap=use_cmap,
        args_yaml=args_yaml,
        precision=precision,
    )
    if ts_scf_checkpoint is not None:
        irc_args.extend([
            "--no-save-scf-checkpoint",
            "--scf-checkpoint",
            str(ts_scf_checkpoint),
        ])
    # request the child's machine-readable result.json so the aggregate
    # can gate on reported per-direction IRC convergence instead of trajectory-
    # file existence. A never_stop / max-cycle direction still writes its
    # trajectory, but the child reports it as nonconverged and we must not promote
    # it.
    irc_args.append("--out-json")

    trajectory_key = f"{artifact_prefix}.trajectory"
    plot_key = f"{artifact_prefix}.plot"
    pdb_key = f"{artifact_prefix}.pdb"
    irc_config = load_yaml_dict(args_yaml).get("irc") or {}
    prefix = _irc_cli._validated_irc_prefix(irc_config.get("prefix", ""))
    filename_prefix = f"{prefix}_" if prefix else ""
    trajectory_destination = irc_dir / f"{filename_prefix}finished_irc_trj.xyz"
    plot_destination = irc_dir / "irc_plot.png"
    pdb_destination = irc_dir / f"{filename_prefix}finished_irc.pdb"
    result_manifest = InvocationManifest()
    result_manifest.declare("irc.result", [irc_dir / "result.json"])
    manifest.declare(trajectory_key, [trajectory_destination])
    manifest.declare(plot_key, [plot_destination])
    manifest.declare(pdb_key, [pdb_destination])
    if public_root is not None:
        for destination in (
            trajectory_destination,
            plot_destination,
            pdb_destination,
        ):
            _declare_public_output(manifest, public_root, destination)

    _echo_detail(f"[irc] Running EulerPC IRC → out={irc_dir}")
    try:
        _run_cli_main("irc", _irc_cli.cli, irc_args, on_nonzero="raise", prefix="irc")
    except BaseException:
        # Make the consequence explicit instead of dying mid-recovery with a
        # bare stack: IRC is a hard prerequisite for this segment's IRC
        # endpoint Hessians and the subsequent freq/thermo/DFT, so those are
        # not produced for this segment when IRC fails.
        _echo(
            f"[all] IRC failed for segment {seg_idx}; freq/thermochemistry/DFT "
            f"post-processing for this segment is skipped (the pipeline will "
            f"now abort with the IRC error above).",
            err=True,
        )
        raise

    # Claim only current-run child products.  This also exposes the segment IRC
    # trajectory to the parent Results manifest instead of leaving it as an
    # untracked file under segments/seg_NN/irc/.
    finished_trj = manifest.claim_one(trajectory_key)
    finished_pdb = pdb_destination
    irc_plot = plot_destination
    if public_root is not None:
        _claim_public_output(manifest, public_root, finished_trj)

    # Convert to PDB if not already done
    if not finished_pdb.exists():
        _path_search._maybe_convert_to_pdb(finished_trj, ref_pdb_path=seg_pocket_pdb, out_path=finished_pdb)
    manifest.claim_optional(pdb_key)
    if public_root is not None:
        _claim_public_output(manifest, public_root, finished_pdb)

    if plot_enabled():
        try:
            run_trj2fig(
                finished_trj,
                [irc_plot],
                unit="kcal",
                reference="init",
                reverse_x=False,
            )
            close_matplotlib_figures()
        except Exception as e:
            _echo(f"[irc] WARNING: failed to plot finished IRC trajectory: {e}", err=True)
    current_plot = manifest.claim_optional(plot_key)
    if public_root is not None:
        _claim_public_output(manifest, public_root, irc_plot)

    elems, c_first, c_last = read_xyz_first_last(finished_trj)
    if not np.isfinite(c_first).all() or not np.isfinite(c_last).all():
        raise click.ClickException("IRC endpoint candidates contain nonfinite coordinates.")

    g_left = _path_search._new_geom_from_coords(
        elems, c_first / BOHR2ANG, coord_type="cart", freeze_atoms=[])
    g_right = _path_search._new_geom_from_coords(
        elems, c_last / BOHR2ANG, coord_type="cart", freeze_atoms=[])
    irc_outcome = _read_irc_outcome(irc_dir)
    current_result = result_manifest.claim_optional("irc.result") is not None
    first_energy = _finite_float(irc_outcome.pop("energy_first_hartree", None))
    last_energy = _finite_float(irc_outcome.pop("energy_last_hartree", None))
    ts_energy = _finite_float(getattr(g_ts, "_tsopt_result", {}).get("energy_hartree"))
    lease = None
    try:
        if (
            ts_scf_checkpoint is not None or not current_result
            or any(energy is None for energy in (first_energy, last_energy, ts_energy))
        ):
            _irc_calc_kwargs = _stage_calc_kwargs(
                resolved_calc_template,
                input_pdb=ref_pdb_for_seg,
                real_parm7=real_parm7,
                model_pdb=model_pdb,
                charge=q_int,
                spin=spin,
                use_bfactor_layers=detect_layer,
            )
            calc = _mlmm_calc(**_irc_calc_kwargs)
            lease = CalculatorLease(calc)
            if session is not None:
                session.resources.add(lease.release)
            lease.attach(g_ts)
            lease.attach(g_left)
            lease.attach(g_right)
            if ts_scf_checkpoint is not None:
                calc.load_scf_checkpoint(ts_scf_checkpoint, g_ts)
            for geom in (g_ts, g_left, g_right):
                _ = float(geom.energy)
        else:
            g_left.energy = first_energy
            g_right.energy = last_energy
            g_ts.energy = ts_energy

        left_tag = "forward"
        right_tag = "backward"
        reverse_irc = False
        endpoint_assignment: Dict[str, Any] = {
            "method": "raw",
            "reversed": False,
            "connectivity_validated": (
                False if expects_mep_endpoints else None
            ),
        }

        gL_end = gR_end = None
        if endpoint_trajectory is not None:
            try:
                mep_elems, first, last = read_xyz_first_last(endpoint_trajectory)
                gL_end = _geom_from_angstrom(mep_elems, first, [])
                gR_end = _geom_from_angstrom(mep_elems, last, [])
            except Exception as exc:
                endpoint_assignment["method"] = "unresolved"
                endpoint_assignment["reason"] = f"mep_endpoint_load_failed:{exc}"
                click.echo(f"[post] WARNING: failed to load segment endpoints: {exc}", err=True)
        elif expects_mep_endpoints:
            endpoint_assignment["reason"] = "mep_endpoint_trajectory_missing"

        # Map IRC endpoints to left/right using bond-change analysis
        if gL_end is not None and gR_end is not None:
            (
                g_left,
                g_right,
                left_tag,
                right_tag,
                reverse_irc,
                endpoint_assignment,
            ) = _orient_irc_endpoint_geometries(
                g_left,
                g_right,
                gL_end,
                gR_end,
                bond_cfg=bond_cfg,
            )

        return {
            "left_min_geom": g_left,
            "right_min_geom": g_right,
            "ts_geom": g_ts,
            "left_tag": left_tag,
            "right_tag": right_tag,
            "irc_trj": str(finished_trj) if finished_trj.exists() else None,
            "irc_plot": str(current_plot) if current_plot is not None else None,
            "reverse_irc": reverse_irc,
            "endpoint_assignment": endpoint_assignment,
            "mep_left_geom": gL_end,
            "mep_right_geom": gR_end,
            "calculator_lease": lease,
            # The child's per-direction propagation result. Raw endpoint
            # stationarity is diagnostic; finite retained candidates proceed to
            # endpoint optimization regardless of the recorded stop reason.
            "irc_outcome": irc_outcome,
            "scf_checkpoint": ts_scf_checkpoint,
        }
    except BaseException:
        if lease is not None:
            lease.release()
        raise


def _save_single_geom_for_tools(g: Any, ref_pdb: Path, out_dir: Path, name: str) -> Tuple[Path, Path]:
    """
    Write XYZ (primary, full precision) + PDB (companion) for a single geometry.
    Returns (xyz_path, pdb_path).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    # XYZ — full precision
    xyz_out = out_dir / f"{name}.xyz"
    with open(xyz_out, "w") as f:
        f.write(g.as_xyz() + "\n")
    # TRJ with energy (for PDB conversion and trajectory viewers)
    xyz_trj = out_dir / f"{name}_trj.xyz"
    _path_search._write_xyz_trj_with_energy([g], [float(g.energy)], xyz_trj)
    # PDB companion
    pdb_out = out_dir / f"{name}.pdb"
    _path_search._maybe_convert_to_pdb(xyz_trj, ref_pdb_path=ref_pdb, out_path=pdb_out)
    return xyz_out, pdb_out


def _tsopt_reference_mode_is_applicable(opt_mode: Optional[str]) -> bool:
    """Whether the selected TS optimizer consumes a Hessian reference mode."""
    mode = str(opt_mode or "hess").strip().lower()
    return mode not in {"grad", "dimer", "lbfgs"}


def _tsopt_continuation_decision(
    payload: Dict[str, Any], *, skip_final_freq: bool
) -> Dict[str, Any]:
    """Return normal-control-flow ownership for the TS-to-IRC boundary."""

    optimization_status = str(
        payload.get("optimization_status") or "unknown"
    )
    hessian_status = str(payload.get("hessian_status") or "unknown")
    saddle_validation = str(payload.get("saddle_validation") or "unavailable")
    stopped_on_energy_plateau = payload.get("stopped_on_energy_plateau") is True

    raw_n_imag = payload.get("n_imaginary_modes")
    try:
        n_imaginary = None if raw_n_imag is None else int(raw_n_imag)
    except (TypeError, ValueError):
        n_imaginary = None

    raw_n_negative = payload.get("n_negative_modes")
    try:
        n_negative = None if raw_n_negative is None else int(raw_n_negative)
    except (TypeError, ValueError):
        n_negative = None
    if n_negative is not None and n_negative < 0:
        n_negative = None

    raw_mode_index = payload.get("reaction_mode_index")
    try:
        reaction_mode_index = (
            None if raw_mode_index is None else int(raw_mode_index)
        )
    except (TypeError, ValueError):
        reaction_mode_index = None

    raw_mode_frequency = payload.get("reaction_mode_frequency_cm")
    try:
        reaction_mode_frequency = (
            None if raw_mode_frequency is None else float(raw_mode_frequency)
        )
    except (TypeError, ValueError):
        reaction_mode_frequency = None
    if reaction_mode_frequency is not None and not np.isfinite(reaction_mode_frequency):
        reaction_mode_frequency = None

    reaction_mode_overlap = payload.get("reaction_mode_overlap")
    reaction_mode_source = payload.get("reaction_mode_source")
    continue_irc = False
    reason = "tsopt_status_unknown"
    mode_fallback = False
    mode_fallback_reason = None
    if optimization_status != "converged":
        reason = f"ts_optimization_{optimization_status}"
    elif skip_final_freq and not stopped_on_energy_plateau:
        reason = "terminal_hessian_explicitly_skipped"
    elif hessian_status != "completed":
        reason = f"terminal_hessian_{hessian_status}"
    elif n_imaginary is None:
        reason = "imaginary_mode_count_unavailable"
    elif n_imaginary <= 0:
        reason = "no_imaginary_reaction_mode"
    elif stopped_on_energy_plateau and n_imaginary != 1:
        reason = "plateau_not_first_order_saddle"
    else:
        continue_irc = True
        # Preserve the frequency producer's classification and all counts.
        # Raw signs do not impose an additional acceptance threshold here.
        reason = (
            "higher_order_saddle"
            if saddle_validation == "higher_order" or n_imaginary > 1
            else "first_order_saddle" if saddle_validation == "first_order" and n_imaginary == 1
            else "saddle_order_unavailable"
        )
        reaction_mode_index_valid = bool(
            reaction_mode_index is not None
            and 0 <= int(reaction_mode_index) < int(n_imaginary)
        )
        if (
            not reaction_mode_index_valid
            or reaction_mode_frequency is None
            or reaction_mode_frequency >= 0.0
        ):
            if reaction_mode_index is None:
                mode_fallback_reason = "reaction_mode_index_missing"
            elif not reaction_mode_index_valid:
                mode_fallback_reason = "reaction_mode_index_not_negative_root"
            else:
                mode_fallback_reason = "reaction_mode_frequency_missing_or_nonnegative"
            reaction_mode_index = 0
            reaction_mode_frequency = None
            for value in payload.get("imaginary_frequencies_cm") or ():
                try:
                    candidate_frequency = float(value)
                except (TypeError, ValueError):
                    continue
                if np.isfinite(candidate_frequency) and candidate_frequency < 0.0:
                    reaction_mode_frequency = candidate_frequency
                    break
            reaction_mode_overlap = None
            reaction_mode_source = "lowest-imaginary"
            mode_fallback = True

    return {
        "continue_irc": continue_irc,
        "reason": reason,
        "optimization_status": optimization_status,
        **({"stopped_on_energy_plateau": True} if stopped_on_energy_plateau else {}),
        "saddle_validation": saddle_validation,
        "hessian_status": hessian_status,
        "hessian_error": payload.get("hessian_error"),
        "n_imaginary_modes": n_imaginary,
        "n_negative_modes": n_negative,
        "reaction_mode_index": reaction_mode_index,
        "reaction_mode_frequency_cm": reaction_mode_frequency,
        "reaction_mode_overlap": reaction_mode_overlap,
        "reaction_mode_source": reaction_mode_source,
        "reaction_mode_fallback": mode_fallback,
        "reaction_mode_fallback_reason": mode_fallback_reason,
        "flatten_enabled": bool(
            payload.get("flatten_enabled", payload.get("flatten_requested", False))
        ),
        "skip_final_freq": bool(skip_final_freq),
    }


def _run_tsopt_on_hei(hei_pdb: Path,
                      charge: int,
                      spin: int,
                      real_parm7: Path,
                      model_pdb: Path,
                      detect_layer: bool,
                      args_yaml: Optional[Path],
                      out_dir: Path,
                      opt_mode_default: str,
                      *,
                      resolved_calc_template: _ResolvedCalculatorTemplate,
                      overrides: Optional[Dict[str, Any]] = None,
                      backend: Optional[str] = None,
                      embedcharge: bool = False,
                      embedcharge_cutoff: Optional[float] = None,
                      embedcharge_explicit: bool = False,
                      link_atom_method: Optional[str] = None,
                      mm_backend: Optional[str] = None,
                      openmm_cpu_fp64: Optional[bool] = None,
                      use_cmap: Optional[bool] = None,
                      ref_pdb: Optional[Path] = None,
                      start_xyz: Optional[Path] = None,
                      precision: Optional[str] = None) -> Tuple[Path, Optional[Path], Any]:
    """
    Run tsopt CLI on a HEI structure; return
    ``(final_ts_pdb_path, final_ts_xyz_path, ts_geom)``.

    When *ref_pdb* (layered PDB with B-factor layer info) and *start_xyz* (the
    full-precision copy of *hei_pdb*) are given, the XYZ is used as input and
    *ref_pdb* is passed via ``--ref-pdb`` so that the calculator correctly
    detects ML/MM layers from B-factors.
    """
    overrides = overrides or {}
    # Prefer HEI XYZ (full precision) + layered ref-pdb (B-factor layer info)
    if ref_pdb is not None and start_xyz is not None:
        input_file = start_xyz
        topology_pdb = ref_pdb
    else:
        input_file = hei_pdb
        topology_pdb = hei_pdb
    prepared_input = prepare_input_structure(input_file)
    if input_file.suffix.lower() == ".xyz" and ref_pdb is not None:
        apply_ref_pdb_override(prepared_input, ref_pdb)
    try:
        ts_dir = _resolve_override_dir(out_dir / "ts", overrides.get("out_dir"))
        ensure_dir(ts_dir)

        ts_scf_checkpoint: Optional[Path] = None
        parent_calc_cfg = resolved_calc_template.materialize()
        parent_dft_settings = parent_calc_cfg.get("dft_settings", {})
        if (
            str(parent_calc_cfg.get("backend", "")).strip().lower() == "dft"
            and isinstance(parent_dft_settings, Mapping)
            and parent_dft_settings.get("save_scf_checkpoint", False)
        ):
            ts_scf_checkpoint = ts_dir / "_work" / "dft_scf" / "state.chk"
            initial_checkpoint = parent_dft_settings.get("checkpoint_path")
            role_settings = dict(parent_dft_settings)
            # The role path below is explicit. Cleanup must not overwrite a
            # user-supplied checkpoint that was used only as an initial guess.
            role_settings["checkpoint_path"] = None
            parent_calc_cfg["dft_settings"] = role_settings
            parent_calc_cfg.update(
                {
                    "input_pdb": str(topology_pdb),
                    "real_parm7": str(real_parm7),
                    "model_pdb": str(model_pdb),
                    "model_charge": int(charge),
                    "model_mult": int(spin),
                    "use_bfactor_layers": bool(detect_layer),
                }
            )
            hei_geom = geom_loader(prepared_input.geom_path, coord_type="cart")
            checkpoint_calc = _mlmm_calc(**parent_calc_cfg)
            try:
                if initial_checkpoint:
                    checkpoint_calc.load_scf_checkpoint(
                        Path(initial_checkpoint), hei_geom
                    )
                hei_geom.set_calculator(checkpoint_calc)
                _ = float(hei_geom.energy)
                checkpoint_calc.save_scf_checkpoint(
                    ts_scf_checkpoint, hei_geom
                )
            finally:
                hei_geom.calculator = None
                close_checkpoint_calc = getattr(checkpoint_calc, "close", None)
                if callable(close_checkpoint_calc):
                    close_checkpoint_calc()

        opt_mode = overrides.get("opt_mode", opt_mode_default)

        ts_args: List[str] = [
            "-i", str(prepared_input.geom_path),
        ]
        if input_file.suffix.lower() == ".xyz" and ref_pdb is not None:
            ts_args.extend(["--ref-pdb", str(ref_pdb)])
        ts_args.extend([
            "--parm", str(real_parm7),
            "--model-pdb", str(model_pdb),
            "-q", str(int(charge)),
            "-m", str(int(spin)),
            "--out-dir", str(ts_dir),
        ])
        ts_args.append("--detect-layer" if detect_layer else "--no-detect-layer")

        if opt_mode is not None:
            ts_args.extend(["--opt-mode", str(opt_mode)])

        reference_mode = overrides.get("reference_mode")
        if reference_mode is not None and _tsopt_reference_mode_is_applicable(opt_mode):
            ts_args.extend(["--ref-mode", str(reference_mode)])
        elif reference_mode is not None:
            _echo(
                "[tsopt] MEP reference-mode handoff is not applicable to the "
                "Dimer optimizer; continuing without --ref-mode."
            )

        _append_cli_arg(ts_args, "--max-cycles", overrides.get("max_cycles"))
        _append_cli_arg(ts_args, "--print-every", overrides.get("print_every"))
        _append_toggle_arg(ts_args, "--dump", overrides.get("dump"))
        _append_toggle_arg(ts_args, "--convert-files", overrides.get("convert_files"))
        _append_cli_arg(ts_args, "--thresh", overrides.get("thresh"))
        _append_toggle_arg(ts_args, "--flatten", overrides.get("flatten"))
        _append_toggle_arg(ts_args, "--quadmac", overrides.get("quadmac"))
        _append_toggle_arg(ts_args, "--stop-plateau", overrides.get("stop_plateau"))
        _append_cli_arg(
            ts_args, "--stop-plateau-thresh", overrides.get("stop_plateau_thresh")
        )
        _append_cli_arg(
            ts_args, "--stop-plateau-window", overrides.get("stop_plateau_window")
        )

        hess_mode = overrides.get("hessian_calc_mode")
        if hess_mode:
            ts_args.extend(["--hessian-calc-mode", str(hess_mode)])
        _append_cli_arg(ts_args, "--hess-device", overrides.get("hess_device"))

        if args_yaml is not None:
            ts_args.extend(["--config", str(args_yaml)])

        from mlmm.workflows._all_helpers import append_backend_forwarding_args
        append_backend_forwarding_args(
            ts_args,
            backend=backend,
            embedcharge=embedcharge,
            embedcharge_cutoff=embedcharge_cutoff,
            embedcharge_explicit=embedcharge_explicit,
            link_atom_method=link_atom_method,
            mm_backend=mm_backend,
            openmm_cpu_fp64=openmm_cpu_fp64,
            use_cmap=use_cmap,
            precision=precision,
        )
        if ts_scf_checkpoint is not None:
            ts_args.extend(
                [
                    "--save-scf-checkpoint",
                    "--scf-checkpoint",
                    str(ts_scf_checkpoint),
                ]
            )
        _append_toggle_arg(
            ts_args, "--skip-final-freq", overrides.get("skip_final_freq")
        )
        ts_args.append("--out-json")

        _echo_detail(f"[tsopt] Running tsopt on HEI → out={ts_dir}")
        _run_cli_main("tsopt", _ts_opt.cli, ts_args, on_nonzero="result", prefix="tsopt")

        result_path = ts_dir / "result.json"
        if not result_path.exists():
            raise click.ClickException(
                f"[tsopt] Missing machine-readable TS validation result: {result_path}"
            )
        try:
            tsopt_result = json.loads(result_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise click.ClickException(
                f"[tsopt] Could not read TS validation result '{result_path}': {exc}"
            ) from exc
        tsopt_continuation = _tsopt_continuation_decision(
            tsopt_result,
            skip_final_freq=bool(overrides.get("skip_final_freq")),
        )

        # Prefer XYZ (full precision) for geometry loading; PDB for topology
        final_xyz = ts_dir / "final_geometry.xyz"
        ts_pdb = ts_dir / "final_geometry.pdb"
        if not ts_pdb.exists() and final_xyz.exists():
            _path_search._maybe_convert_to_pdb(final_xyz, topology_pdb, ts_pdb)
        if not final_xyz.exists() and not ts_pdb.exists():
            raise click.ClickException("[tsopt] TS outputs not found.")
        geom_src = final_xyz if final_xyz.exists() else ts_pdb
        g_ts = geom_loader(geom_src, coord_type="cart")
        g_ts._tsopt_result = tsopt_result
        g_ts._tsopt_result_path = result_path
        g_ts._tsopt_continuation = tsopt_continuation
        g_ts._tsopt_topology_pdb = Path(topology_pdb)

        energy = _finite_float(tsopt_result.get("energy_hartree"))
        if energy is not None:
            g_ts.energy = energy
        elif not tsopt_continuation.get("continue_irc"):
            # A stopped TS still needs an energy for its diagnostic trajectory.
            calc_kwargs = _stage_calc_kwargs(
                resolved_calc_template,
                input_pdb=topology_pdb,
                real_parm7=real_parm7,
                model_pdb=model_pdb,
                charge=charge,
                spin=spin,
                use_bfactor_layers=detect_layer,
            )
            lease = CalculatorLease(_mlmm_calc(**calc_kwargs))
            try:
                lease.attach(g_ts)
                _ = float(g_ts.energy)
            finally:
                lease.release()

        return ts_pdb, final_xyz if final_xyz.exists() else None, g_ts
    finally:
        prepared_input.cleanup()


def _ensure_hei_path_tangent(
    mep_trj: Path,
    hei_path: Path,
    mode_path: Path,
) -> Tuple[Optional[Path], Dict[str, Any]]:
    """Reuse or build a restart-safe CPU/file cache of HEI path modes."""
    status: Dict[str, Any] = {
        "enabled": True,
        "status": "unavailable",
        "cache_file": str(mode_path),
        "candidate_count": 0,
        "candidate_labels": [],
        "reason": None,
    }
    if not mep_trj.exists() or not hei_path.exists():
        status["reason"] = "MEP trajectory or HEI structure is missing"
        return None, status
    try:
        from ase.io import read as ase_read
        from mlmm.io.structure_formats import read_structure_atoms

        images = list(ase_read(str(mep_trj), index=":"))
        hei = read_structure_atoms(hei_path)
        if len(images) < 2:
            raise ValueError("MEP trajectory contains fewer than two images")
        hei_numbers = np.asarray(hei.numbers)
        if any(
            len(image) != len(hei)
            or not np.array_equal(np.asarray(image.numbers), hei_numbers)
            for image in images
        ):
            raise ValueError("MEP/HEI atom count or atom order differs")

        cache_hei_path = mode_path.with_name(
            mode_path.stem.replace("hei_mode_", "hei_") + ".xyz"
        )
        validation_hei = cache_hei_path if cache_hei_path.exists() else (
            hei_path if hei_path.suffix.lower() == ".xyz" else None
        )
        if mode_path.exists() and mode_path.with_suffix(".json").exists():
            try:
                cache = load_path_mode_cache(
                    mode_path,
                    trajectory_path=mep_trj,
                    hei_path=validation_hei,
                    expected_size=3 * len(hei),
                    atom_numbers=hei_numbers,
                )
                status.update({
                    "status": "reused",
                    "candidate_count": len(cache.labels),
                    "candidate_labels": list(cache.labels),
                    "reason": None,
                })
                _echo(
                    "[tsopt] Reused HEI path-mode cache "
                    f"({len(cache.labels)} candidates, CPU/file) → {cache.path}"
                )
                return cache.path, status
            except Exception as exc:
                status["reason"] = f"existing cache rejected: {exc}"
                _echo(
                    f"[tsopt] Existing HEI path-mode cache rejected; recomputing: {exc}"
                )

        hei_pos = np.asarray(hei.positions, dtype=float)
        distances = [
            float(np.linalg.norm(np.asarray(image.positions) - hei_pos))
            for image in images
        ]
        index = int(np.argmin(distances))
        energies = None
        raw_blocks = read_xyz_as_blocks(mep_trj)
        if len(raw_blocks) == len(images):
            parsed_energies = []
            for block in raw_blocks:
                from mlmm.io.xyz_trajectory import parse_xyz_energy_comment

                comment = block[1] if len(block) >= 2 else ""
                energy, _provenance = parse_xyz_energy_comment(comment)
                parsed_energies.append(energy)
            if all(
                energy is not None and np.isfinite(energy)
                for energy in parsed_energies
            ):
                energies = parsed_energies

        cache = write_path_mode_cache(
            mode_path,
            [np.asarray(image.positions, dtype=float) for image in images],
            index,
            energies=energies,
            trajectory_path=mep_trj,
            hei_path=hei_path,
            atom_numbers=hei_numbers,
            primary_text_path=mode_path.with_suffix(".txt"),
            source="all-fallback",
        )
        if cache is None:
            raise ValueError("no finite, non-duplicate path-mode candidate could be built")
        status.update({
            "status": "created",
            "candidate_count": len(cache.labels),
            "candidate_labels": list(cache.labels),
            "reason": None,
            "image_index": index,
        })
        _echo(
            "[tsopt] Derived HEI path-mode cache "
            f"({len(cache.labels)} candidates, CPU/file) → {cache.path}"
        )
        return cache.path, status
    except Exception as exc:
        status["reason"] = str(exc)
        _echo(
            f"[tsopt] WARNING: Could not derive HEI path modes: {exc}",
            err=True,
        )
        return None, status


def _select_hei_reference_mode(
    enabled: bool,
    mep_trj: Optional[Path],
    hei_path: Path,
    mode_path: Path,
) -> Tuple[Optional[Path], Dict[str, Any]]:
    """Return path-mode candidates plus an explicit handoff status record."""
    if not enabled:
        # `all --no-tsopt-from-mep-tan` is a real opt-out: do not retain a
        # path-mode handoff generated by a child path workflow.  Standalone
        # path-search/path-opt still own their scientific artifacts, but the
        # composite workflow leaves no cache that could be mistaken for an
        # enabled TS handoff.
        for candidate in {
            mode_path,
            mode_path.with_suffix(".npz"),
            mode_path.with_suffix(".json"),
            mode_path.with_suffix(".txt"),
        }:
            try:
                candidate.unlink()
            except FileNotFoundError:
                pass
            except OSError as exc:
                logger.debug("Failed to remove disabled path-mode cache %s: %s", candidate, exc)
        return None, {
            "enabled": False,
            "status": "disabled",
            "cache_file": None,
            "candidate_count": 0,
            "candidate_labels": [],
            "reason": "--no-tsopt-from-mep-tan",
        }
    if mep_trj is None:
        return None, {
            "enabled": True,
            "status": "unavailable",
            "cache_file": str(mode_path),
            "candidate_count": 0,
            "candidate_labels": [],
            "reason": "MEP trajectory was not claimed by the current run",
        }
    return _ensure_hei_path_tangent(mep_trj, hei_path, mode_path)

def _write_segment_energy_diagram(
    prefix: Path,
    labels: List[str],
    energies_eh: List[float],
    title_note: str,
    ylabel: str = "ΔE (kcal/mol)",
) -> Optional[Dict[str, Any]]:
    """
    Write energy diagram (PNG only) using utils.build_energy_diagram.
    """
    if not energies_eh:
        return None
    e0 = energies_eh[0]
    energies_kcal = [(e - e0) * AU2KCALPERMOL for e in energies_eh]
    png = prefix.with_suffix(".png")
    image_written = False
    image_error: Optional[str] = None
    try:
        fig = build_energy_diagram(
            energies=energies_kcal,
            labels=labels,
            ylabel=ylabel,
            baseline=True,
            showgrid=False,
            title=title_note,
        )
        image_written = write_figure(fig, png) is not None
    except Exception as e:
        image_error = str(e)
        click.echo(f"[diagram] NOTE: PNG export skipped: {e}", err=True)
    else:
        if image_written:
            emit(f"[diagram] Wrote energy diagram → {png.name}", detail=True)

    payload: Dict[str, Any] = {
        "name": prefix.stem,
        "labels": labels,
        "energies_kcal": energies_kcal,
        "ylabel": ylabel,
        "energies_au": list(energies_eh),
    }
    payload["image"] = str(png) if image_written else None
    payload["image_written"] = image_written
    if image_error:
        payload["image_error"] = image_error
    if title_note:
        payload["title"] = title_note
    return payload


def _build_global_segment_labels(segment_ids: Sequence[int]) -> List[str]:
    """
    Build R/TS/P labels for an aggregated multi-segment MEP diagram.

    Pattern:
      - n = 1: ["R", "TS1", "P"]
      - n >= 2: R, TS1, IM1_1, IM1_2, TS2, IM2_1, IM2_2, ..., TSN, P
    """
    ids = [int(value) for value in segment_ids]
    if not ids:
        return []
    if len(ids) == 1:
        return ["R", f"TS{ids[0]}", "P"]

    labels: List[str] = []
    for position, seg_idx in enumerate(ids):
        if position == 0:
            labels.extend(["R", f"TS{seg_idx}", f"IM{seg_idx}_1"])
        elif position == len(ids) - 1:
            previous = ids[position - 1]
            labels.extend([f"IM{previous}_2", f"TS{seg_idx}", "P"])
        else:
            previous = ids[position - 1]
            labels.extend(
                [f"IM{previous}_2", f"TS{seg_idx}", f"IM{seg_idx}_1"]
            )
    return labels


def _merge_irc_trajectories_to_single_plot(
    trj_and_flags: Sequence[Tuple[Path, bool]],
    out_png: Path,
) -> None:
    """Plot the IRC energies in reaction order across all segments."""
    if not plot_enabled():
        return
    energies: List[float] = []
    try:
        for trajectory, reverse in trj_and_flags:
            if not trajectory.is_file():
                continue
            blocks = read_xyz_as_blocks(trajectory, strict=True)
            segment = _required_xyz_block_energies(blocks, path=trajectory, context="IRC")
            energies.extend(reversed(segment) if reverse else segment)
        if not energies:
            return
        values, ylabel, _ = transform_series(energies, "init", "kcal", False)
        ensure_dir(out_png.parent)
        if write_figure(build_figure(values, ylabel, False), out_png) is not None:
            _echo(f"[irc_all] Wrote aggregated IRC plot → {out_png}")
    except Exception as exc:
        _echo(f"[irc_all] WARNING: failed to plot aggregate IRC energies: {exc}", err=True)



def _run_freq_for_state(pdb_path: Path,
                        q_int: int,
                        spin: int,
                        real_parm7: Path,
                        model_pdb: Path,
                        detect_layer: bool,
                        out_dir: Path,
                        args_yaml: Optional[Path],
                        overrides: Optional[Dict[str, Any]] = None,
                        backend: Optional[str] = None,
                        embedcharge: bool = False,
                        embedcharge_cutoff: Optional[float] = None,
                        embedcharge_explicit: bool = False,
                        link_atom_method: Optional[str] = None,
                        mm_backend: Optional[str] = None,
                        openmm_cpu_fp64: Optional[bool] = None,
                        use_cmap: Optional[bool] = None,
                        xyz_path: Optional[Path] = None,
                        scf_checkpoint: Optional[Path] = None,
                        topology_pdb: Optional[Path] = None,
                        precision: Optional[str] = None) -> Dict[str, Any]:
    """
    Run freq CLI; return parsed thermo dict (may be empty).
    When *xyz_path* is given, use it for full-precision coordinates with
    *topology_pdb* (default *pdb_path*) as topology reference (--ref-pdb).
    """
    fdir = out_dir
    ensure_dir(fdir)
    overrides = overrides or {}

    dump_use = overrides.get("dump")
    # `all --thermo` assembles its Gibbs diagram from the child freq stage's
    # thermoanalysis.yaml, which freq writes only under --dump. Default the
    # child to dump so requesting thermochemistry actually yields it; an
    # explicit --no-dump still reaches the child through *overrides*.
    if dump_use is None:
        dump_use = True

    # Prefer XYZ (full precision) with --ref-pdb for topology
    if xyz_path is not None and xyz_path.exists():
        args = ["-i", str(xyz_path), "--ref-pdb", str(topology_pdb or pdb_path)]
    else:
        args = ["-i", str(pdb_path)]
    args.extend([
        "--parm", str(real_parm7),
        "--model-pdb", str(model_pdb),
        "-q", str(int(q_int)),
        "-m", str(int(spin)),
        "--out-dir", str(fdir),
    ])
    args.append("--detect-layer" if detect_layer else "--no-detect-layer")

    _append_cli_arg(args, "--max-write", overrides.get("max_write"))
    _append_cli_arg(args, "--amplitude-ang", overrides.get("amplitude_ang"))
    _append_cli_arg(args, "--n-frames", overrides.get("n_frames"))
    if overrides.get("sort") is not None:
        args.extend(["--sort", str(overrides.get("sort"))])
    _append_cli_arg(args, "--temperature", overrides.get("temperature"))
    _append_cli_arg(args, "--pressure", overrides.get("pressure"))
    _append_toggle_arg(args, "--dump", dump_use)
    _append_toggle_arg(args, "--convert-files", overrides.get("convert_files"))

    hess_mode = overrides.get("hessian_calc_mode")
    if hess_mode:
        args.extend(["--hessian-calc-mode", str(hess_mode)])
    _append_cli_arg(args, "--hess-device", overrides.get("hess_device"))

    from mlmm.workflows._all_helpers import append_backend_forwarding_args
    append_backend_forwarding_args(
        args,
        backend=backend,
        embedcharge=embedcharge,
        embedcharge_cutoff=embedcharge_cutoff,
        embedcharge_explicit=embedcharge_explicit,
        link_atom_method=link_atom_method,
        mm_backend=mm_backend,
        openmm_cpu_fp64=openmm_cpu_fp64,
        use_cmap=use_cmap,
        args_yaml=args_yaml,
        precision=precision,
    )
    if scf_checkpoint is not None:
        args.extend([
            "--no-save-scf-checkpoint",
            "--scf-checkpoint",
            str(scf_checkpoint),
        ])
    _freq_rc = _run_cli_main("freq", _freq_cli.cli, args, on_nonzero="warn", on_exception="raise", prefix="freq")
    # a nonzero freq exit means the thermochemistry is NOT usable, even if
    # a thermoanalysis.yaml (from a prior run or a partial write) exists with
    # finite fields. Never infer FREQ success from the filename or a finite
    # number — return {} so no Gibbs diagram/dict can be built from it.
    if _freq_rc not in (None, 0):
        _echo(
            f"[freq] WARNING: freq exited with code {_freq_rc}; thermochemistry is "
            "unusable and will not enter any Gibbs diagram.",
            err=True,
        )
        return {}
    if not bool(dump_use):
        return {}
    # parse thermoanalysis.yaml if any
    y = fdir / "thermoanalysis.yaml"
    if y.exists():
        try:
            return yaml.safe_load(y.read_text(encoding="utf-8")) or {}
        except Exception:
            return {}
    return {}


def _thermo_gibbs_ha(payload: Any) -> Optional[float]:
    """Return ``sum_EE_and_thermal_free_energy_ha`` only when finite; else None.

    A missing/nonfinite FREQ free-energy field must never be replaced by
    a MLIP electronic energy in a Gibbs-named result. The caller builds a Gibbs
    diagram/dict only when EVERY requested state returns a finite value here.
    """

    if not isinstance(payload, dict):
        return None
    val = payload.get("sum_EE_and_thermal_free_energy_ha")
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _thermo_correction_ha(payload: Any) -> Optional[float]:
    """Return ``thermal_correction_free_energy_ha`` only when finite; else None.

    A missing/nonfinite thermal correction must never be replaced by 0.0
    in a DFT//MLIP/MM Gibbs result (that would silently report the electronic DFT
    energy as a Gibbs free energy).
    """

    if not isinstance(payload, dict):
        return None
    val = payload.get("thermal_correction_free_energy_ha")
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _run_opt_for_state(
    pdb_path: Path,
    q_int: int,
    spin: int,
    real_parm7: Path,
    model_pdb: Path,
    detect_layer: bool,
    out_dir: Path,
    args_yaml: Optional[Path],
    opt_mode_default: str,
    *,
    resolved_calc_template: _ResolvedCalculatorTemplate,
    convert_files: Optional[bool] = None,
    dump: Optional[bool] = None,
    backend: Optional[str] = None,
    embedcharge: bool = False,
    embedcharge_cutoff: Optional[float] = None,
    embedcharge_explicit: bool = False,
    link_atom_method: Optional[str] = None,
    mm_backend: Optional[str] = None,
    openmm_cpu_fp64: Optional[bool] = None,
    use_cmap: Optional[bool] = None,
    thresh: Optional[str] = None,
    print_every: Optional[int] = None,
    reject_uphill: Optional[bool] = None,
    stop_plateau: Optional[bool] = None,
    stop_plateau_thresh: Optional[float] = None,
    stop_plateau_window: Optional[int] = None,
    xyz_path: Optional[Path] = None,
    scf_checkpoint: Optional[Path] = None,
    outcome: Optional[Dict[str, Any]] = None,
    topology_pdb: Optional[Path] = None,
    precision: Optional[str] = None,
    tag: Optional[str] = None,
    hess_device: Optional[str] = None,
    quadmac: Optional[bool] = None,
) -> Tuple[Any, Path, Optional[bool]]:
    """
    Run opt CLI for a single endpoint and return
    ``(optimized Geometry, final geometry path, converged)``.

    ``converged`` is the fail-closed tri-state convergence bit of the endpoint
    opt child, read from its ``result.json``: an endpoint whose
    optimization did not explicitly converge is still retained as a geometry /
    artifact but must not promote its segment to a usable success. ``--out-json``
    is forced on so that the convergence bit is always emitted.
    An optimization that stops early with ZeroStepLength or OptimizationError
    keeps its last geometry and is not converged; the warning names ``tag``
    (default: the input file name).
    Both the result and finite terminal geometry must belong to this invocation;
    missing, unreadable or stale output raises before any refined consumer runs.
    When ``outcome`` is supplied, it is populated from the child result with
    terminal status, executed cycle count, configured cycle limit, and stop reason.

    When *xyz_path* is given, pass it as ``-i`` with ``--ref-pdb pdb_path`` to
    preserve full coordinate precision.
    """
    opt_dir = out_dir
    ensure_dir(opt_dir)
    if outcome is not None:
        outcome.clear()

    # Use XYZ (full precision) when available; fall back to PDB
    if xyz_path is not None and xyz_path.exists():
        prepared_input = prepare_input_structure(xyz_path)
        apply_ref_pdb_override(prepared_input, topology_pdb or pdb_path)
        input_label = xyz_path.name
    else:
        prepared_input = prepare_input_structure(pdb_path)
        input_label = pdb_path.name
    try:
        opt_mode = str(opt_mode_default or "hess").lower()
        args = [
            "-i", str(prepared_input.geom_path),
        ]
        # Add --ref-pdb when input is XYZ
        if prepared_input.geom_path.suffix.lower() == ".xyz":
            args.extend(["--ref-pdb", str(prepared_input.source_path)])
        args.extend([
            "--parm", str(real_parm7),
            "--model-pdb", str(model_pdb),
            "-q", str(int(q_int)),
            "-m", str(int(spin)),
            "--out-dir", str(opt_dir),
            "--opt-mode", opt_mode,
            # Emit result.json so the endpoint opt child's explicit
            # convergence bit can gate the segment (never inferred from files).
            "--out-json",
        ])
        args.append("--detect-layer" if detect_layer else "--no-detect-layer")
        _append_toggle_arg(args, "--convert-files", convert_files)
        _append_toggle_arg(args, "--dump", dump)
        _append_cli_arg(args, "--thresh", thresh)
        _append_cli_arg(args, "--print-every", print_every)
        _append_toggle_arg(args, "--reject-uphill", reject_uphill)
        _append_toggle_arg(args, "--stop-plateau", stop_plateau)
        _append_cli_arg(args, "--stop-plateau-thresh", stop_plateau_thresh)
        _append_cli_arg(args, "--stop-plateau-window", stop_plateau_window)
        if opt_mode in ("hess", "rfo"):
            _append_cli_arg(args, "--hess-device", hess_device)
        _append_toggle_arg(args, "--quadmac", quadmac)

        if args_yaml is not None:
            args.extend(["--config", str(args_yaml)])

        from mlmm.workflows._all_helpers import append_backend_forwarding_args
        append_backend_forwarding_args(
            args,
            backend=backend,
            embedcharge=embedcharge,
            embedcharge_cutoff=embedcharge_cutoff,
            embedcharge_explicit=embedcharge_explicit,
            link_atom_method=link_atom_method,
            mm_backend=mm_backend,
            openmm_cpu_fp64=openmm_cpu_fp64,
            use_cmap=use_cmap,
            precision=precision,
        )
        if scf_checkpoint is not None:
            args.extend([
                "--save-scf-checkpoint",
                "--scf-checkpoint",
                str(scf_checkpoint),
            ])

        _echo_detail(f"[endpoint-opt] Running opt on {input_label} (mode={opt_mode}) → out={opt_dir}")
        endpoint_manifest = InvocationManifest()
        endpoint_manifest.declare("result", [opt_dir / "result.json"])
        endpoint_manifest.declare("final", [opt_dir / "final_geometry.xyz", opt_dir / "final_geometry.pdb"])
        with _opt_cli.keep_last_geometry_on_early_stop(tag or input_label):
            _run_cli_main("opt", _opt_cli.cli, args, on_nonzero="result", on_exception="raise", prefix="endpoint-opt")

        # Read the endpoint opt child's explicit convergence bit from its
        # result.json (fail-closed tri-state) so a nonconverged endpoint cannot
        # silently promote its segment to a usable success.
        result_path = endpoint_manifest.claim_one("result")
        endpoint_converged = _read_opt_endpoint_converged(opt_dir)
        if endpoint_converged is None:
            raise click.ClickException(f"[endpoint-opt] No valid terminal opt result under {opt_dir}")
        endpoint_payload = json.loads(result_path.read_text(encoding="utf-8"))
        if outcome is not None:
            outcome.update(
                {
                    "optimization_status": endpoint_payload.get("optimization_status"),
                    "converged": endpoint_converged,
                    "n_opt_cycles": endpoint_payload.get("n_opt_cycles"),
                    "max_cycles": endpoint_payload.get("max_cycles"),
                }
            )
            if endpoint_payload.get("stop_reason"):
                outcome["stop_reason"] = endpoint_payload["stop_reason"]

        final_pdb = opt_dir / "final_geometry.pdb"
        # Prefer XYZ (full precision) for geometry loading
        final_geom_path = endpoint_manifest.claim_one("final")

        g_opt = geom_loader(final_geom_path, coord_type="cart")
        if not np.isfinite(g_opt.cart_coords).all():
            raise click.ClickException(f"[endpoint-opt] Nonfinite final coordinates under {opt_dir}")
        endpoint_energy = _finite_float(endpoint_payload.get("energy_hartree"))
        if endpoint_energy is not None:
            g_opt.energy = endpoint_energy
            return g_opt, final_geom_path, endpoint_converged
        calc_input_pdb = final_pdb if final_pdb.exists() else pdb_path
        _opt_calc_kwargs = _stage_calc_kwargs(
            resolved_calc_template,
            input_pdb=calc_input_pdb,
            real_parm7=real_parm7,
            model_pdb=model_pdb,
            charge=q_int,
            spin=spin,
            use_bfactor_layers=detect_layer,
        )
        calc = _mlmm_calc(**_opt_calc_kwargs)
        g_opt.set_calculator(calc)
        try:
            endpoint_energy = float(g_opt.energy)
        finally:
            g_opt.calculator = None
            close_calc = getattr(calc, "close", None)
            if callable(close_calc):
                try:
                    close_calc()
                except Exception as exc:  # pragma: no cover - defensive
                    logger.debug("Endpoint probe calculator close failed: %s", exc)
            del calc
            gc.collect()
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

        if not np.isfinite(endpoint_energy):
            raise click.ClickException(f"[endpoint-opt] Nonfinite final energy under {opt_dir}")
        return g_opt, final_geom_path, endpoint_converged
    finally:
        prepared_input.cleanup()


def _dft_succeeded(result: Dict[str, Any]) -> bool:
    """Return True only if DFT converged and produced a valid energy."""
    return bool(result) and not result.get("_dft_failed", True)


def _common_dft_settings(settings: Sequence[Any]) -> Optional[Dict[str, Any]]:
    """Return the first DFT record if the energy settings match."""
    if not settings or any(not isinstance(value, dict) or not value for value in settings):
        return None
    ignored = {"max_cycle", "lowmem", "scf_stepwise_grid", "engine"}
    comparable = [{k: v for k, v in value.items() if k not in ignored} for value in settings]
    return settings[0] if all(value == comparable[0] for value in comparable[1:]) else None


def _scan_terminal_seeds_usable(result: dict, paths: Sequence[Path]) -> bool:
    """Validate terminal scan seeds despite earlier constrained-step failures."""
    stages = result.get("stages")
    if not isinstance(stages, list) or len(stages) != len(paths) or not paths:
        return False
    leaves = {item.get("item_id"): item for item in (result.get("stage_outcomes") or [])
              if isinstance(item, dict)}
    for index, (stage, path) in enumerate(zip(stages, paths), start=1):
        if not isinstance(stage, dict) or stage.get("index") != index:
            return False
        leaf = leaves.get(f"stage_{index}", {})
        no_optimization = (
            stage.get("n_steps") == 0 and stage.get("converged") is None
            and leaf.get("usable") is True
            and leaf.get("reason") == "no_optimization_requested"
        )
        if stage.get("converged") is not True and not no_optimization:
            return False
        energy = stage.get("final_energy_hartree")
        if (isinstance(energy, bool) or not isinstance(energy, (int, float))
                or not np.isfinite(energy)):
            return False
        try:
            with prepare_input_structure(path) as prepared:
                geometry = geom_loader(prepared.geom_path, coord_type="cart")
                coordinates = np.asarray(geometry.cart_coords)
                if not coordinates.size or not np.isfinite(coordinates).all():
                    return False
        except Exception:
            return False
    return True


def _segments_share_settings(post_segments: Sequence[Any]) -> Tuple[bool, bool]:
    """Whether the segments share (DFT settings, temperature and pressure).

    ``--resume-segment`` keeps the earlier segments, so a later one can differ.
    """
    def same(values: List[Any]) -> bool:
        known = [value for value in values if value]
        return all(value == known[0] for value in known)

    dft = [((segment or {}).get("dft") or {}).get("settings") for segment in post_segments]
    return (
        not all(dft) or _common_dft_settings(dft) is not None,
        same([(segment or {}).get("thermo_conditions") for segment in post_segments]),
    )


def _dft_energy_ha(result: Dict[str, Any]) -> Optional[float]:
    """Extract DFT energy in hartree, or None if DFT failed or the value is not finite.

    Non-finite is reported as None at this single chokepoint so that every consumer's
    ``is not None`` check is sufficient; a NaN/inf must never reach a diagram, summary.json
    or logged state energies.
    """
    if not _dft_succeeded(result):
        return None
    return _finite_float((result.get("energy") or {}).get("hartree"))


def _finite_float(value: Any) -> Optional[float]:
    try:
        fval = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(fval):
        return None
    return fval


def _format_state_values(values: Dict[str, Optional[float]], *, precision: int) -> str:
    parts: List[str] = []
    for label in ("R", "TS", "P"):
        val = values.get(label)
        if val is None:
            parts.append(f"{label}=n/a")
        else:
            parts.append(f"{label}={val:.{precision}f}")
    return " ".join(parts)


def _scale_energy_values(
    values_ha: Dict[str, Optional[float]],
    scale: float,
) -> Dict[str, Optional[float]]:
    return {label: (val * scale if val is not None else None) for label, val in values_ha.items()}


def _relative_energy_values_kcal(values_ha: Dict[str, Optional[float]]) -> Optional[Dict[str, Optional[float]]]:
    ref = values_ha.get("R")
    if ref is None:
        return None
    return {
        label: ((val - ref) * AU2KCALPERMOL if val is not None else None)
        for label, val in values_ha.items()
    }


def _echo_state_energies(
    tag: str,
    seg_idx: int,
    label: str,
    values: Dict[str, Optional[float]],
    *,
    unit: str,
    precision: int,
) -> None:
    if not any(val is not None for val in values.values()):
        return
    _echo_detail(
        f"[{tag}] Segment {seg_idx:02d} {label} ({unit}): "
        f"{_format_state_values(values, precision=precision)}"
    )


def _thermo_correction_values(
    payloads: Dict[str, Dict[str, Any]],
    key: str,
) -> Dict[str, Optional[float]]:
    return {
        label: _finite_float((payloads.get(label) or {}).get(key))
        for label in ("R", "TS", "P")
    }


def _dft_total_mlmm_energy_ha(result: Dict[str, Any]) -> Optional[float]:
    if not _dft_succeeded(result):
        return None
    return _finite_float((result.get("mlmm_energy") or {}).get("E_total_ml_dft_mm_hartree"))


def _run_dft_for_state(pdb_path: Path,
                       q_int: int,
                       spin: int,
                       real_parm7: Path,
                       model_pdb: Path,
                       detect_layer: bool,
                       out_dir: Path,
                       args_yaml: Optional[Path],
                       func_basis: Optional[str] = None,
                       overrides: Optional[Dict[str, Any]] = None,
                       embedcharge: bool = False,
                       embedcharge_cutoff: Optional[float] = None,
                       embedcharge_explicit: bool = False,
                       link_atom_method: Optional[str] = None,
                       mm_backend: Optional[str] = None,
                       openmm_cpu_fp64: Optional[bool] = None,
                       use_cmap: Optional[bool] = None,
                       xyz_path: Optional[Path] = None) -> Dict[str, Any]:
    """
    Run dft CLI; return parsed result.yaml dict (may be empty).
    When *xyz_path* is given, use it for full-precision coordinates with
    *pdb_path* as topology reference (--ref-pdb).
    """
    ddir = out_dir
    ensure_dir(ddir)
    overrides = overrides or {}

    func_basis_use = overrides.get("func_basis", func_basis)

    # Prefer XYZ (full precision) with --ref-pdb for topology
    if xyz_path is not None and xyz_path.exists():
        args = ["-i", str(xyz_path), "--ref-pdb", str(pdb_path)]
    else:
        args = ["-i", str(pdb_path)]
    args.extend([
        "--parm", str(real_parm7),
        "--model-pdb", str(model_pdb),
        "-q", str(int(q_int)),
        "-m", str(int(spin)),
        "--out-dir", str(ddir),
    ])
    _append_cli_arg(args, "--func-basis", func_basis_use)
    args.append("--detect-layer" if detect_layer else "--no-detect-layer")

    _append_cli_arg(args, "--max-cycle", overrides.get("max_cycle"))
    _append_cli_arg(args, "--conv-tol", overrides.get("conv_tol"))
    _append_cli_arg(args, "--grid-level", overrides.get("grid_level"))
    _append_cli_arg(args, "--engine", overrides.get("engine"))
    _append_toggle_arg(args, "--lowmem", overrides.get("lowmem"))
    _append_toggle_arg(args, "--scf-stepwise-grid", overrides.get("scf_stepwise_grid"))
    _append_cli_arg(args, "--dft-nprocs", overrides.get("nprocs"))
    _append_cli_arg(args, "--dft-mem", overrides.get("memory"))
    _append_toggle_arg(args, "--convert-files", overrides.get("convert_files"))

    from mlmm.workflows._all_helpers import append_backend_forwarding_args
    append_backend_forwarding_args(
        args,
        backend=None,
        embedcharge=embedcharge,
        embedcharge_cutoff=embedcharge_cutoff,
        embedcharge_explicit=embedcharge_explicit,
        link_atom_method=link_atom_method,
        mm_backend=mm_backend,
        openmm_cpu_fp64=openmm_cpu_fp64,
        use_cmap=use_cmap,
        args_yaml=args_yaml,
    )
    # Run DFT as a real subprocess to avoid libcusolver conflict with torch.
    # The MLIP stack (UMA / ORB / MACE via torch) and gpu4pyscf both link
    # against libcusolver but pin different versions; running DFT in the same
    # Python process triggers a dynamic-loader clash. A fresh interpreter is
    # the only reliable isolation.
    # Free GPU memory before spawning the DFT subprocess so it can claim VRAM.
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    import subprocess as _sp
    cmd = [sys.executable, "-m", "mlmm", "dft"] + list(args)
    _echo(f"\n[dft] subprocess: {' '.join(cmd)}")
    run_log = ddir / "run.log"
    log_offset = run_log.stat().st_size if run_log.is_file() else 0
    proc = _sp.run(cmd, capture_output=True, text=True)
    # The DFT CLI writes its own run log, but a parser error is printed after
    # that log closes. Append only the subprocess lines the child's log lacks,
    # and make stderr visible in the parent at its default verbosity.
    try:
        with run_log.open("rb") as handle:
            handle.seek(log_offset)
            logged = set(handle.read().decode("utf-8", errors="replace").splitlines())
    except OSError:
        logged = set()
    with run_log.open("a", encoding="utf-8") as handle:
        for stream in (proc.stdout, proc.stderr):
            missing = [line for line in (stream or "").rstrip().splitlines() if line not in logged]
            if missing:
                handle.write("\n".join(missing) + "\n")
    if proc.stdout:
        _echo(proc.stdout.rstrip())
    if proc.stderr:
        _echo(proc.stderr.rstrip(), err=True, narrative=True)
    if proc.returncode != 0:
        _echo(f"[dft] WARNING: dft exited with code {proc.returncode}", err=True)
    y = out_dir / "result.yaml"
    if y.exists():
        try:
            data = yaml.safe_load(y.read_text(encoding="utf-8")) or {}
        except Exception as exc:
            logger.debug("Failed to parse DFT result YAML %s: %s", y, exc)
            data = {}
    else:
        data = {}
    converged = (data.get("energy") or {}).get("converged", False)
    data["_dft_converged"] = bool(converged)
    data["_dft_failed"] = not bool(converged) or proc.returncode != 0
    return data



_ALL_PRIMARY_HELP_OPTIONS = frozenset(
    {
        "-i",
        "--input",
        "-c",
        "--center",
        "-l",
        "--ligand-charge",
        "-q",
        "--charge",
        "-m",
        "--multiplicity",
        "--out-dir",
        "--tsopt",
        "--thermo",
        "--dft",
        "--func-basis",
        "--config",
        "-s",
        "--scan-lists",
        "--scan-max-step-size",
        "-b",
        "--backend",
        "--mep-mode",
        "--max-nodes",
        "--opt-mode",
        "--opt-mode-post",
        "--thresh",
        "--parm7",
        "--model-pdb",
        "--detect-layer",
        "--selection",
        "--max-atoms",
        "-r",
        "--radius",
        "--selected-resn",
        "--refine-path",
        "--resume",
        "--resume-segment",
        "-o",
        "--print-every",
        "--help-advanced",
    }
)


def _configure_all_help_visibility(command: click.Command) -> None:
    """Hide advanced options from default --help while keeping them functional.

    Routes through the single ``help_pages`` visibility implementation so
    ``all`` and the lazily-loaded subcommands share one callback + one loop.
    """
    _hide_advanced_options(command, _ALL_PRIMARY_HELP_OPTIONS)


@click.command(
    cls=BoolCompatCommand,
    help="Run ML-region selection → optional staged scan → MEP search in one command.\n"
         "If exactly one input is provided: (a) with --scan-lists, run staged scan and use stage results as inputs for the MEP search; "
         "(b) with --tsopt and no --scan-lists, run TSOPT-only mode.",
    context_settings={
        "help_option_names": ["-h", "--help"],
        "ignore_unknown_options": True,
        "allow_extra_args": True,
    },
)
@click.option(
    "--help-advanced",
    is_flag=True,
    is_eager=True,
    expose_value=False,
    callback=_show_advanced_subcommand_help,
    help="Show all options (including advanced settings) and exit.",
)
# ===== Inputs =====
@click.option(
    "-i", "--input", "input_paths",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    multiple=True, required=True,
    help=("Two or more full PDB/mmCIF structures, or XYZ files sharing "
          "one matching --ref-pdb, in reaction order (reactant [intermediates ...] "
          "product); one full structure is allowed with --scan-lists or "
          "--tsopt. A single '-i' may be followed by multiple space-separated "
          "files (for example, '-i A.pdb B.pdb C.pdb').")
)
@click.option(
    "-c", "--center", "center_spec",
    type=str, required=False, default=None,
    help=("Extraction centers (normally substrate + catalytic residues): "
          "a PDB/mmCIF path or a list mixing residue numbers and names, such as 'SAM,A:123'. "
          "A number without an insertion code matches only residues with a blank insertion code. "
          "The model is built around all matches. "
          "When omitted, extraction is skipped and full structures are used directly.")
)
@click.option(
    "-o", "--out-dir", "out_dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=Path(OUT_DIR_ALL), show_default=True,
    help="Top-level output directory."
)
# ===== Extractor knobs (subset of extract.parse_args) =====
@add_selection_options
@click.option(
    "-r", "--radius", type=click.FloatRange(min=0.0), default=2.6, show_default=True,
    help=(
        "Inclusion cutoff (Å) around center atoms. 0 disables radius-based expansion."
    ),
)
@click.option("--radius-het2het", type=click.FloatRange(min=0.0), default=0.0, show_default=True,
              help="Independent hetero-hetero cutoff (Å) for non-C/H pairs.")
@click.option("--include-h2o/--no-include-h2o", "include_h2o", default=True, show_default=True,
              help="Include waters (HOH/WAT/H2O/DOD/TIP/TIP3/SOL) in the pocket.")
@click.option("--exclude-backbone/--no-exclude-backbone", "exclude_backbone", default=False, show_default=True,
              help=("Exclude amino-acid backbone atoms from the ML region, except between "
                    "peptide-bonded extraction centers."))
@click.option("--add-linkh/--no-add-linkh", "add_linkh", default=False, show_default=True,
              help=("Add extractor-only link H to scratch pocket PDBs. The ML/MM "
                    "model selection remains link-free; runtime link H are generated "
                    "from parm7 boundary bonds."))
@click.option(
    "--selected-resn", type=str, default="", show_default=True,
    help=(
        "Force-include residues without radius expansion using IDs ('123', 'A:123A'), names ('SAM'), "
        "or chain-qualified names ('A:SAM', 'A:SAM:123'); comma/space separated."
    ),
)
@click.option("--modified-residue", type=str, default="", show_default=True,
              help=("Comma-separated modified-residue names with integer charges "
                    "for backbone truncation and charge assignment. A known "
                    "catalog residue may omit its charge. Example: 'HD1:0,SEP'."))
@click.option("-l", "--ligand-charge", type=str, default=None,
              help=("Either a total charge (number) to distribute across unknown residues "
                    "or a mapping like 'GPP:-3,MMT:-1'."))
@click.option(
    "-q",
    "--charge",
    "charge_override",
    type=int,
    default=None,
    help=(
        "Net charge of the ML region. Overrides the charge derived by the workflow."
    ),
)
@click.option(
    "--parm7",
    "--parm",
    "parm7_override",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Pre-built AMBER parm7 topology file. When provided, mm_parm generation is skipped.",
)
@click.option(
    "--model-pdb",
    "model_pdb_override",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help=("PDB or mmCIF selection of ML-region atoms, without link H. For mmCIF "
          "input, use author identifiers or the selection from extract. It takes precedence "
          "over ML membership from -c/--center or input B-factors."),
)
@click.option("--auto-mm-ff-set", "mm_ff_set",
              type=click.Choice(["ff19SB", "ff14SB"], case_sensitive=False),
              default="ff19SB", show_default=True,
              help="Force-field set forwarded to mm_parm (ff19SB uses OPC3; ff14SB uses TIP3P).")
@click.option("--auto-mm-add-ter/--no-auto-mm-add-ter", "mm_add_ter",
              default=True, show_default=True,
              help="Control mm_parm TER insertion around ligand/water/ion blocks and disconnected peptide blocks.")
@click.option("--auto-mm-no-add-ter", "mm_no_add_ter", is_flag=True, default=False, show_default=True, hidden=True,
              help="Alias of --no-auto-mm-add-ter.")
@click.option("--auto-mm-keep-temp", "mm_keep_temp", is_flag=True, default=False, show_default=True,
              help="Keep the mm_parm temporary working directory (for debugging).")
@click.option(
    "--auto-mm-ligand-mult",
    "mm_ligand_mult",
    type=str,
    default=None, show_default="1",
    help=("Spin multiplicity mapping forwarded to mm_parm (e.g., 'GPP:1,SAM:1'). "
          "Automatic ligand charges require multiplicity 1.")
)
@click.option("--auto-mm-disulfide/--no-auto-mm-disulfide", "mm_auto_disulfide",
              default=True, show_default=True,
              help="Forwarded to mm_parm: detect disulfides from SG-SG geometry across "
                   "CYS/CYX and bond them (renaming a bonded CYS to CYX). With "
                   "--no-auto-mm-disulfide only residues already named CYX are bonded "
                   "and CYS is left untouched.")
@click.option("--auto-mm-no-disulfide", "mm_no_disulfide", is_flag=True, default=False, show_default=True, hidden=True,
              help="Alias of --no-auto-mm-disulfide.")
# ===== Path search knobs (subset of path_search.cli) =====
@click.option("-m", "--multiplicity", "spin", type=click.IntRange(min=1), default=1, show_default=True, help="Multiplicity (2S+1).")
@click.option(
    "--freeze-atoms",
    "freeze_atoms_text",
    type=str,
    default=None,
    help=(
        "Comma-separated 1-based full-system atom indices to freeze throughout "
        "scan, MEP, TSOPT, endpoint optimization, IRC, and frequency stages "
        "(for example, '1,3,5'). "
        "Merged with YAML geom.freeze_atoms and the automatically detected "
        "Frozen-MM layer."
    ),
)
@click.option(
    "--mep-mode",
    type=click.Choice(["gsm", "dmf"], case_sensitive=False),
    default="gsm",
    show_default=True,
    help="MEP optimizer: Growing String Method (gsm) or Direct Max Flux (dmf).",
)
@click.option(
    "--dmf-backend",
    type=click.Choice(["cpu", "gpu"], case_sensitive=False),
    default="gpu",
    show_default=True,
    help=(
        "DMF compute backend (--mep-mode dmf only): gpu (dmf.torch / CUDA) "
        "or cpu (dmf / NumPy). On a GPU out-of-memory error, retry with cpu."
    ),
)
@click.option("--max-nodes", type=int, default=_path_opt.GS_KW["max_nodes"], show_default=True,
              help="Max internal nodes per GSM/DMF segment (max_nodes+2 images including endpoints).")
@click.option(
    "--max-depth",
    type=click.IntRange(min=0),
    default=None,
    show_default="10",
    help=(
        "Maximum recursive subdivision levels; requires --refine-path. "
        "0 disables subdivision. With a positive limit, an interval still undivided at the limit "
        "is named seg_NNN_maxdepth and may contain several steps."
    ),
)
@click.option(
    "--gsm-param",
    type=click.Choice(["equi", "energy"], case_sensitive=False),
    default=None,
    show_default="equi",
    help=(
        "GSM node parameterization after string growth. The energy scheme "
        "concentrates nodes in high-energy regions and may be tried when an "
        "equidistant path skips the reaction-coordinate region near the HEI."
    ),
)
@click.option("--max-cycles-gsm", type=click.IntRange(min=1), default=None, show_default="300",
              help="Maximum GSM string-optimizer cycles for the MEP stage.")
@click.option("--dmf-max-iterations", "--max-cycles-dmf", "max_cycles_dmf", type=click.IntRange(min=1), default=None, show_default="3000",
              help="Maximum IPOPT iterations for the DMF MEP stage.")
@click.option("--climb/--no-climb", default=True, show_default=True,
              help="Enable climbing image for standard GSM segments (bridge segments always disable climbing).")
@click.option(
    "--opt-mode",
    type=click.Choice(["grad", "hess"], case_sensitive=False),
    default="grad",
    show_default=True,
    help=(
        "Optimizer mode forwarded to scan/tsopt and used for single optimizations: "
        "grad (=LBFGS/Dimer) or hess (=RFO for scan/opt; RS-P-RFO for tsopt)."
    ),
)
@click.option(
    "--opt-mode-post",
    type=click.Choice(["grad", "hess"], case_sensitive=False),
    default="hess",
    show_default=True,
    help=(
        "Optimizer mode for TSOPT and post-IRC endpoint optimizations. "
        "Takes precedence over --opt-mode for these stages."
    ),
)
@click.option("--dump/--no-dump", default=False, show_default=True,
              help="Dump MEP / single-structure trajectories during the run, forwarding the same flag to scan/tsopt/freq.")
@click.option(
    "--refine-path/--no-refine-path",
    "refine_path",
    default=False,
    show_default=True,
    help=(
        "By default, run a single-pass path-opt with the selected GSM/DMF method between each adjacent pair and "
        "concatenate the segments. Use --refine-path to run recursive "
        "path-search on the full ordered series: it proposes multistep reaction paths and "
        "also refines a single-step MEP, which can improve a poor HEI or TS estimate."
    ),
)
@click.option(
    "--thresh",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default=None,
    show_default="gau",
    help=(
        "Convergence preset for single-structure optimizations and scan "
        "relaxations. The MEP stage keeps its own "
        "--thresh-gsm / --dmf-tol."
    ),
)
@click.option(
    "--thresh-gsm",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default=None,
    show_default="gau_loose",
    help=(
        "Convergence preset for the GSM string optimizer of the MEP stage."
    ),
)
@click.option(
    "--dmf-tol",
    "--thresh-dmf",
    "thresh_dmf",
    type=str,
    default=None,
    show_default="tight",
    help=(
        "IPOPT dual-infeasibility tolerance for the DMF MEP stage: "
        "tight (0.04) | middle (0.10) | loose (0.20) or a positive float."
    ),
)
@click.option(
    "--thresh-post",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default="baker",
    show_default=True,
    help=(
        "Convergence preset for TS and post-IRC endpoint optimizations."
    ),
)
@click.option("--config", "config_yaml", type=click.Path(path_type=Path, exists=True, dir_okay=False),
              default=None, help="Base YAML configuration file applied before explicit CLI options.")
@click.option(
    "--resume/--no-resume",
    default=False,
    show_default=True,
    help="Resume from the first unfinished segment using the verified MEP in --out-dir.",
)
@click.option(
    "--resume-segment",
    type=click.IntRange(min=1),
    default=None,
    show_default="disabled",
    help=(
        "Reuse the verified MEP in --out-dir and rerun post-processing from "
        "segment N. Repeat the original path/extraction/calculator options; "
        "post-processing options other than --precision-post may be changed."
    ),
)
@click.option("--show-config/--no-show-config", "show_config", default=False, show_default=True,
              help="Print resolved configuration and continue execution.")
@click.option("--dry-run/--no-dry-run", "dry_run", default=False, show_default=True,
              help="Run input preparation and preflight checks in a temporary directory, "
                   "print the execution plan, and skip calculation stages.")
@click.option("--preopt/--no-preopt", "pre_opt", default=True, show_default=True,
              help="Run initial single-structure optimizations of input structures.")
@click.option("--hessian-calc-mode",
              type=click.Choice(["Analytical", "FiniteDifference"], case_sensitive=False),
              default=None, show_default="FiniteDifference",
              help="How the backend computes the Hessian in tsopt, irc and freq.")
@click.option(
    "--detect-layer/--no-detect-layer",
    "detect_layer",
    default=True,
    show_default=True,
    help="Automatically detect ML/MM layers from input PDB B-factors "
         "(ML=0, MovableMM=10, FrozenMM=20) in downstream tools.",
)
# ===== Post-processing toggles =====
@click.option("--tsopt/--no-tsopt", "do_tsopt", default=False, show_default=True,
              help="Run TS optimization and IRC per reactive segment (or TSOPT-only mode for a single structure) and build energy diagrams.")
@click.option(
    "--tsopt-from-mep-tan/--no-tsopt-from-mep-tan",
    default=True,
    show_default=True,
    help=(
        "Use the MEP tangent at the highest-energy image to choose which Hessian "
        "mode RS-P-RFO (hess) follows as the reaction mode. Not used with Dimer "
        "(grad)."
    ),
)
@click.option("--thermo/--no-thermo", "do_thermo", default=False, show_default=True,
              help="Run freq on (R,TS,P) per reactive segment (or TSOPT-only mode) and build a Gibbs free-energy diagram (ML/MM).")
@click.option("--dft/--no-dft", "do_dft", default=False, show_default=True,
              help="Run DFT single-point on (R,TS,P) and build a DFT energy diagram. With --thermo, also generate a DFT//MLIP/MM Gibbs diagram.")
@click.option("--tsopt-max-cycles", type=click.IntRange(min=1), default=None,
              show_default="100000",
              help="Override tsopt --max-cycles.")
@click.option(
    "--flatten/--no-flatten",
    "flatten",
    default=False,
    show_default=True,
    help=(
        "Enable the extra-imaginary-mode flattening loop in tsopt; --no-flatten forces flatten_max_iter=0. "
        "Not used for the IRC endpoint optimizations, because it can move R or P to another minimum "
        "that the IRC does not connect to the TS."
    ),
)
@click.option(
    "--quadmac/--no-quadmac",
    "quadmac",
    default=None,
    show_default="no-quadmac",
    help=(
        "Move the ML and movable MM atoms together in the macro steps of the TS and IRC "
        "endpoint optimizations (QuadMac; needs the hess post-optimization mode). Can remove "
        "leftover imaginary modes that involve the MM atoms."
    ),
)
@click.option(
    "--reject-uphill/--no-reject-uphill",
    "reject_uphill",
    default=False,
    show_default=True,
    help=(
        "Reject uphill RFO steps during post-IRC endpoint "
        "re-optimization only (tolerance: 1e-4 Hartree). Does not affect "
        "TS optimization or path search."
    ),
)
@click.option(
    "--stop-plateau/--no-stop-plateau",
    "stop_plateau",
    default=False,
    show_default="enabled for TS, disabled for endpoints",
    help=(
        "Control the plateau stop in TS and endpoint optimization. "
        "TS optimization requires both force criteria and verifies saddle order "
        "with an exact terminal Hessian."
    ),
)
@click.option(
    "--stop-plateau-thresh",
    "stop_plateau_thresh",
    type=float,
    default=None,
    show_default="1e-4",
    help="Energy range (hartree) below which --stop-plateau treats the window as flat.",
)
@click.option(
    "--stop-plateau-window",
    "stop_plateau_window",
    type=int,
    default=None,
    show_default="50",
    help="Number of consecutive cycles --stop-plateau inspects.",
)
@click.option(
    "--irc-step-size",
    type=float,
    default=None,
    show_default="0.10",
    help=(
        "Override IRC --step-size (Bohr). If an IRC stops after only a few "
        "frames, retry with a smaller value such as 0.05."
    ),
)
@click.option(
    "--irc-max-cycles",
    type=click.IntRange(min=1),
    default=None,
    show_default="125",
    help="Cycle cap for each post-TS IRC.",
)
@click.option(
    "--hess-device",
    type=click.Choice(["auto", "cuda", "cpu"], case_sensitive=False),
    default="auto",
    show_default=True,
    help="Device for Hessian storage and matrix operations in tsopt, irc, "
         "freq and RFO endpoint optimization. Does not change the calculator device.",
)
@click.option(
    "--irc-never-stop/--no-irc-never-stop",
    "irc_never_stop",
    default=None,
    show_default="no-irc-never-stop",
    help=(
        "Forward IRC never-stop mode to every post-TS IRC. It ignores "
        "gradient and energy endpoint criteria and traces to the cycle cap; "
        "numerical/integration failures still stop. Default follows "
        "irc.never_stop (off)."
    ),
)
@click.option(
    "--skip-final-freq/--no-skip-final-freq",
    "skip_final_freq",
    default=False,
    show_default=True,
    help=(
        "Skip post-convergence frequency analysis in tsopt. The optimizer's "
        "saddle check still runs when enabled. When frequency analysis is skipped, "
        "that segment stops before IRC and other segments continue."
    ),
)
@click.option("--tsopt-out-dir", type=click.Path(path_type=Path, file_okay=False), default=None,
              show_default="<segment>/ts",
              help="Override tsopt output subdirectory (relative paths are resolved against the default).")
@click.option("--freq-out-dir", type=click.Path(path_type=Path, file_okay=False), default=None,
              show_default="<segment dir>/freq",
              help="Override freq output base directory (relative paths resolved against the default).")
@click.option("--freq-max-write", type=int, default=None,
              show_default="10",
              help="Override freq --max-write value.")
@click.option("--freq-amplitude-ang", type=float, default=None,
              show_default="0.8",
              help="Override freq --amplitude-ang (Å).")
@click.option("--freq-n-frames", type=int, default=None,
              show_default="20",
              help="Override freq --n-frames value.")
@click.option("--freq-sort", type=click.Choice(["value", "abs"], case_sensitive=False), default=None,
              show_default="value",
              help="Override freq mode sorting.")
@click.option("--freq-temperature", type=float, default=None,
              show_default="298.15",
              help="Override freq thermochemistry temperature (K).")
@click.option("--freq-pressure", type=float, default=None,
              show_default="1.0",
              help="Override freq thermochemistry pressure (atm).")
@click.option("--dft-out-dir", type=click.Path(path_type=Path, file_okay=False), default=None,
              show_default="<segment dir>/dft",
              help="Override dft output base directory (relative paths resolved against the default).")
@click.option("--func-basis", "--dft-func-basis", "dft_func_basis", type=str, default=None,
              show_default="wb97m-v/def2-svp",
              help="Override dft --func-basis value.")
@click.option("--scf-max-cycles", "--dft-max-cycle", "dft_max_cycle", type=click.IntRange(min=1), default=None,
              show_default="100",
              help="Override the DFT SCF iteration limit.")
@click.option("--scf-tol", "--dft-conv-tol", "dft_conv_tol", type=float, default=None,
              show_default="1e-09",
              help="Override the DFT SCF convergence tolerance.")
@click.option("--dft-grid-level", type=int, default=None,
              show_default="3",
              help="Override dft --grid-level value.")
@click.option("--dft-engine", "--engine", "dft_engine", type=click.Choice(["gpu", "cpu"], case_sensitive=False), default=None,
              show_default="gpu",
              help="Override the DFT execution engine.")
# ===== Staged scan specification for single-structure route =====
@click.option(
    "-s", "--scan-lists",
    "scan_lists_raw",
    type=str, multiple=True, required=False,
    help=('Scan targets: distance (i,j,target), angle (i,j,k,target), or '
          'dihedral (i,j,k,l,target). Multiple inline literals define sequential '
          'stages. Distances use Å; angles and dihedrals use degrees. Indices '
          'refer to the original full PDB (1-based) or PDB atom selectors.'),
)
@click.option("--scan-out-dir", type=click.Path(path_type=Path, file_okay=False), default=None,
              show_default="<out-dir>/_work/scan",
              help="Override the scan output directory (default: <out-dir>/_work/scan). Relative paths are resolved against the default parent.")
@click.option("--scan-one-based/--scan-zero-based", default=None,
              show_default="True (one-based)",
              help="Override scan indexing interpretation (one-based or zero-based).")
@click.option("--scan-max-step-size", type=float, default=None,
              show_default="0.2",
              help="Override scan --max-step-size (Å).")
@click.option("--scan-restraint-k", "--scan-bias-k", "scan_bias_k", type=float, default=None,
              show_default="300.0",
              help="Override scan harmonic bias strength k (eV/Å^2).")
@click.option("--scan-relax-max-cycles", type=click.IntRange(min=1), default=None,
              show_default="100000",
              help="Override scan relaxation max cycles per step.")
@click.option("--scan-preopt/--no-scan-preopt", "scan_preopt_override", default=None,
              show_default="inherits --preopt",
              help="Override scan --preopt flag.")
@click.option("--scan-endopt/--no-scan-endopt", "scan_endopt_override", default=None,
              show_default="False",
              help="Override scan --endopt flag.")
@click.option("--convert-files/--no-convert-files", "convert_files", default=True, show_default=True,
              help="Convert XYZ/TRJ outputs to PDB format using reference topology; forwarded to all subcommands. "
                   "--no-convert-files cannot be combined with --tsopt, --thermo, or --dft.")
@click.option(
    "--ref-pdb",
    "ref_pdb_cli",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help=(
        "Reference PDB for topology/B-factor layer information when -i provides XYZ inputs."
    ),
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
    help=(
        "Enable electrostatic embedding: native MACE-POLAR, xTB correction "
        "for other MLIPs, or native PySCF point charges for DFT/MM."
    ),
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
@add_coord_type_option(choices=("cart", "dlc"))
@add_print_every_option()
@add_precision_option(post_option=True)
@add_precision_post_option()
@add_compile_option()
@add_workers_options()
@add_backend_model_option()
@add_embedcharge_hessian_option()
@add_calc_file_option()
@add_deterministic_option()
@add_allow_charge_mult_mismatch_option()
@add_dft_calculator_options(include_method=False, include_engine=False)
@add_plot_option()
@click.pass_context
def cli(
    ctx: click.Context,
    input_paths: Sequence[Path],
    center_spec: Optional[str],
    out_dir: Path,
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
    charge_override: Optional[int],
    parm7_override: Optional[Path],
    model_pdb_override: Optional[Path],
    mm_ff_set: str,
    mm_add_ter: bool,
    mm_no_add_ter: bool,
    mm_auto_disulfide: bool,
    mm_no_disulfide: bool,
    mm_keep_temp: bool,
    mm_ligand_mult: Optional[str],
    spin: int,
    freeze_atoms_text: Optional[str],
    mep_mode: str,
    dmf_backend: str,
    max_nodes: int,
    max_depth: Optional[int],
    gsm_param: Optional[str],
    max_cycles_gsm: Optional[int],
    max_cycles_dmf: Optional[int],
    climb: bool,
    opt_mode: str,
    opt_mode_post: Optional[str],
    dump: bool,
    refine_path: bool,
    thresh: Optional[str],
    thresh_gsm: Optional[str],
    thresh_dmf: Optional[str],
    thresh_post: str,
    config_yaml: Optional[Path],
    resume: bool,
    resume_segment: Optional[int],
    show_config: bool,
    dry_run: bool,
    pre_opt: bool,
    hessian_calc_mode: Optional[str],
    detect_layer: bool,
    do_tsopt: bool,
    tsopt_from_mep_tan: bool,
    do_thermo: bool,
    do_dft: bool,
    scan_lists_raw: Sequence[str],
    scan_out_dir: Optional[Path],
    scan_one_based: Optional[bool],
    scan_max_step_size: Optional[float],
    scan_bias_k: Optional[float],
    scan_relax_max_cycles: Optional[int],
    scan_preopt_override: Optional[bool],
    scan_endopt_override: Optional[bool],
    convert_files: bool,
    ref_pdb_cli: Optional[Path],
    backend: Optional[str],
    embedcharge: bool,
    embedcharge_cutoff: Optional[float],
    embedcharge_hessian: Optional[str],
    link_atom_method: Optional[str],
    mm_backend: Optional[str],
    openmm_cpu_fp64: Optional[bool],
    use_cmap: Optional[bool],
    tsopt_max_cycles: Optional[int],
    flatten: bool,
    quadmac: Optional[bool],
    reject_uphill: bool,
    stop_plateau: bool,
    stop_plateau_thresh: Optional[float],
    stop_plateau_window: Optional[int],
    irc_step_size: Optional[float],
    irc_max_cycles: Optional[int],
    hess_device: str,
    irc_never_stop: Optional[bool],
    skip_final_freq: bool,
    tsopt_out_dir: Optional[Path],
    freq_out_dir: Optional[Path],
    freq_max_write: Optional[int],
    freq_amplitude_ang: Optional[float],
    freq_n_frames: Optional[int],
    freq_sort: Optional[str],
    freq_temperature: Optional[float],
    freq_pressure: Optional[float],
    dft_out_dir: Optional[Path],
    dft_func_basis: Optional[str],
    dft_max_cycle: Optional[int],
    dft_conv_tol: Optional[float],
    dft_grid_level: Optional[int],
    dft_engine: Optional[str],
    print_every: Optional[int],
    cli_coord_type: Optional[str],
    precision: Optional[str],
    precision_post: Optional[str],
    compile_model: Optional[bool],
    workers: Optional[int],
    workers_per_node: Optional[int],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
) -> None:
    """
    The **all** command composes `extract` → (optional `scan` on pocket) → MEP search (single-pass `path-opt` by default,
    or recursive `path_search` with ``--refine-path``) and hides ref-template bookkeeping.
    It also accepts the sloppy `-i A B C` style like `path_search` does. With single input:
      - with --scan-lists: run staged scan on the pocket and use stage results as inputs for path-opt (or path_search),
      - with --tsopt and no --scan-lists: run TSOPT-only mode (no MEP search).
    """
    from mlmm.core.utils import (
        collect_option_values,
        current_cli_args,
        reject_option_like_extra_args,
    )

    _argv = current_cli_args(ctx)

    reject_option_like_extra_args(
        ctx.args,
        allowed_values=collect_option_values(
            _argv, ("-i", "--input", "-s", "--scan-lists")
        ),
        consumed_values=[*input_paths, *scan_lists_raw],
    )
    # Turn on pipeline-scoped default-verbosity suppression for this `all` run
    # (reset per-invocation in DefaultGroup.parse_args). Standalone leaf/report
    # commands are unaffected and keep full output at default verbosity.
    from mlmm.core import utils as _mlmm_utils
    from mlmm.core.utils import set_pipeline_mode

    # Register one invocation owner before the first process-global mutation so
    # every exit path (success, failure, Ctrl-C) restores the exact prior state
    # and releases owned resources in LIFO order via ctx.call_on_close.
    session = RunSession()
    ctx.call_on_close(session.close)
    session.own_run_id_environment()
    ctx.meta["mlmm_run_session"] = session
    manifest = session.manifest
    prior_pipeline_mode = bool(_mlmm_utils._PIPELINE_MODE)
    prior_echo_started = bool(_echo_state._started)

    def _restore_invocation_state() -> None:
        _echo_state._started = prior_echo_started
        set_pipeline_mode(prior_pipeline_mode)

    session.resources.add(_restore_invocation_state)

    set_pipeline_mode(True)
    _echo_state.reset()

    time_start = time.perf_counter()
    command_str = shlex.join(["mlmm", *map(str, _argv)])

    _is_param_explicit = make_is_param_explicit(ctx)
    hess_device_forward = hess_device if _is_param_explicit("hess_device") else None
    explicit_hessian_device(hess_device_forward)
    if resume and resume_segment is not None:
        raise click.UsageError("Use either --resume or --resume-segment.")
    resuming = resume or resume_segment is not None
    resume_flag = "--resume" if resume else "--resume-segment"
    if resuming and dry_run:
        raise click.UsageError(
            f"{resume_flag} performs a verified in-place continuation and "
            "cannot be combined with --dry-run."
        )
    if resuming and not (do_tsopt or do_thermo or do_dft):
        raise click.UsageError(
            f"{resume_flag} requires at least one post-processing stage: "
            "--tsopt, --thermo, or --dft."
        )
    if not convert_files and (do_tsopt or do_thermo or do_dft):
        raise click.UsageError(
            "--no-convert-files cannot be combined with --tsopt, --thermo, or --dft: "
            "post-processing reads the PDB files of each stage."
        )
    # Post-IRC endpoint re-optimization uphill-rejection toggle. ``None`` unless
    # the flag was explicitly passed, so the default path inherits the child
    # optimizer's default-off setting.
    _reject_uphill_eff = (
        bool(reject_uphill) if _is_param_explicit("reject_uphill") else None
    )
    # Keep each child's default unless the workflow option is explicit.
    _stop_plateau_eff = (
        bool(stop_plateau) if _is_param_explicit("stop_plateau") else None
    )
    print_every_override = (
        int(print_every)
        if _is_param_explicit("print_every") and print_every is not None
        else None
    )
    explicit_params = frozenset(
        parameter.name
        for parameter in ctx.command.params
        if parameter.name and _is_param_explicit(parameter.name)
    )
    dump_override_requested = _is_param_explicit("dump")
    opt_mode_set = _is_param_explicit("opt_mode")
    opt_mode_post_set = _is_param_explicit("opt_mode_post")
    embedcharge_explicit = _is_param_explicit("embedcharge")
    if mm_no_add_ter:
        if _is_param_explicit("mm_add_ter") and mm_add_ter:
            raise click.UsageError(
                "Conflicting values were supplied through aliases: "
                "--auto-mm-add-ter, --auto-mm-no-add-ter."
            )
        mm_add_ter = False
    if mm_no_disulfide:
        if _is_param_explicit("mm_auto_disulfide") and mm_auto_disulfide:
            raise click.UsageError(
                "Conflicting values were supplied through aliases: "
                "--auto-mm-disulfide, --auto-mm-no-disulfide."
            )
        mm_auto_disulfide = False

    args_yaml = config_yaml
    merged_yaml_cfg, _ = load_merged_yaml_cfg(config_yaml)
    # Every bond judgment of the run reads the YAML bond section, as scan and
    # path-search do.
    _bond_cfg_shared = dict(_path_search.BOND_KW)
    apply_yaml_overrides(merged_yaml_cfg, [(_bond_cfg_shared, (("bond",),))])
    yaml_model_charge, yaml_model_spin = configured_model_charge_spin(
        merged_yaml_cfg
    )
    if not _is_param_explicit("spin") and yaml_model_spin is not None:
        spin = int(yaml_model_spin)
    effective_freeze_atoms = _resolve_all_freeze_atoms(
        merged_yaml_cfg,
        freeze_atoms_text,
    )
    freeze_atoms_cli_explicit = _is_param_explicit("freeze_atoms_text")
    _dmf_yaml_cfg = (
        merged_yaml_cfg.get("dmf", {})
        if isinstance(merged_yaml_cfg, dict)
        else {}
    )
    dmf_backend_effective = str(
        dmf_backend
        if "dmf_backend" in explicit_params
        else (
            _dmf_yaml_cfg.get("backend", dmf_backend)
            if isinstance(_dmf_yaml_cfg, dict)
            else dmf_backend
        )
    ).lower()
    dmf_correlated_effective = bool(
        fresh_dmf_config(_dmf_yaml_cfg).get("correlated", False)
    )
    _injected_coord = (
        str(cli_coord_type).lower()
        if _is_param_explicit("cli_coord_type") and cli_coord_type is not None
        else None
    )
    if (
        args_yaml is not None
        or _injected_coord is not None
        or precision is not None
        or compile_model is not None
        or workers is not None
        or workers_per_node is not None
        or backend_model is not None
        or embedcharge_hessian is not None
        or calc_file is not None
        or freeze_atoms_cli_explicit
    ):
        prior_args_yaml = args_yaml
        args_yaml = _inject_coord_type_into_args_yaml(
            args_yaml, _injected_coord,
            backend=backend,
            precision=precision, compile_model=compile_model,
            workers=workers, workers_per_node=workers_per_node, backend_model=backend_model,
            embedcharge_hessian=embedcharge_hessian,
            calc_file=(str(Path(calc_file).resolve()) if calc_file else None), calc_factory=calc_factory,
            freeze_atoms=(effective_freeze_atoms if freeze_atoms_cli_explicit else None),
        )
        if args_yaml is not None and args_yaml != prior_args_yaml:
            session.resources.add(lambda p=args_yaml: p.unlink(missing_ok=True))
    (
        mlip_backend_resolved,
        mlip_model_resolved,
        mlip_precision_resolved,
    ) = _resolve_mlip_provenance(
        backend=backend,
        backend_model=backend_model,
        calc_file=calc_file,
        calc_factory=calc_factory,
        precision=precision,
        merged_yaml_cfg=merged_yaml_cfg,
    )
    # Precision of TSOPT, IRC, endpoint optimization and freq (--precision-post).
    mlip_precision_post_resolved = (
        mlip_precision_resolved
        if precision_post is None
        else _resolve_mlip_provenance(
            backend=backend,
            backend_model=backend_model,
            calc_file=calc_file,
            calc_factory=calc_factory,
            precision=precision_post,
            merged_yaml_cfg=merged_yaml_cfg,
        )[2]
    )
    resolved_calc_template = _resolve_calculator_template(
        args_yaml,
        backend=backend,
        embedcharge=embedcharge,
        embedcharge_explicit=embedcharge_explicit,
        embedcharge_cutoff=embedcharge_cutoff,
        link_atom_method=link_atom_method,
        mm_backend=mm_backend,
        openmm_cpu_fp64=openmm_cpu_fp64,
        use_cmap=use_cmap,
    )
    _resolved_dft_values = resolved_calc_template.materialize()
    # A YAML-only calc.compile_model is checked here too (type and backend).
    from mlmm.core.compile_policy import apply_compile_option
    apply_compile_option(_resolved_dft_values, compile_model)
    from mlmm.core.dft_settings import (
        DFT_CLI_META_KEY,
        finalize_dft_calculator_config,
    )
    _post_dft_resource_cli: Dict[str, Any] = {}
    _primary_dft_active = (
        str(_resolved_dft_values.get("backend", "")).strip().lower() == "dft"
    )
    if _primary_dft_active:
        _primary_dft_meta = ctx.meta.setdefault(DFT_CLI_META_KEY, {})
        for _option_name, _setting_name, _value in (
            ("dft_func_basis", "func_basis", dft_func_basis),
            ("dft_max_cycle", "max_cycle", dft_max_cycle),
            ("dft_conv_tol", "conv_tol", dft_conv_tol),
            ("dft_grid_level", "grid_level", dft_grid_level),
            ("dft_engine", "engine", dft_engine),
        ):
            if _is_param_explicit(_option_name) and _value is not None:
                _primary_dft_meta[_setting_name] = _value
    if (
        str(_resolved_dft_values.get("backend", "")).strip().lower() != "dft"
        and do_dft
    ):
        _dft_cli_meta = ctx.meta.get(DFT_CLI_META_KEY, {})
        for _resource_name in ("lowmem", "scf_stepwise_grid", "nprocs", "memory"):
            if _resource_name in _dft_cli_meta:
                _post_dft_resource_cli[_resource_name] = _dft_cli_meta.pop(
                    _resource_name
                )
    finalize_dft_calculator_config(ctx, _resolved_dft_values)
    resolved_calc_template = _ResolvedCalculatorTemplate.from_mapping(
        _resolved_dft_values
    )
    # Reject an unsupported --precision-post before any stage runs.
    _post_stage_calc_template(resolved_calc_template, precision_post)
    _reject_redundant_dft_postprocessing(
        effective_backend=str(_resolved_dft_values.get("backend", "")),
        do_dft=do_dft,
    )
    if str(_resolved_dft_values.get("backend", "")).lower() == "dft":
        _child_dft_settings = dict(_resolved_dft_values["dft_settings"])
        _child_dft_settings["save_scf_checkpoint"] = False
        _child_dft_settings["checkpoint_path"] = None
        prior_args_yaml = args_yaml
        args_yaml = _inject_coord_type_into_args_yaml(
            args_yaml,
            None,
            dft_settings=_child_dft_settings,
        )
        if args_yaml is not None and args_yaml != prior_args_yaml:
            session.resources.add(lambda p=args_yaml: p.unlink(missing_ok=True))
    from mlmm.core.utils import calculator_provenance as _calculator_provenance

    _resolved_calc_values = resolved_calc_template.materialize()
    _resolved_provenance = _calculator_provenance(_resolved_calc_values)
    _mlip_model_label_resolved = _resolved_provenance["mlip_model_label"]
    _mlip_task_resolved = _resolved_provenance["mlip_task"]
    _primary_diagram_label = (
        "DFT/MM" if mlip_backend_resolved == "dft" else "ML/MM"
    )
    # Child argv must reflect the effective calculator state, not Click's raw
    # Boolean default. In particular, YAML may enable embedding while the CLI
    # supplies only a higher-priority cutoff override.
    embedcharge = bool(_resolved_calc_values.get("embedcharge", False))
    _effective_embedcharge_cutoff = _resolved_calc_values.get(
        "embedcharge_cutoff"
    )
    embedcharge_cutoff = (
        None
        if _effective_embedcharge_cutoff is None
        else float(_effective_embedcharge_cutoff)
    )
    if not _is_param_explicit("detect_layer"):
        detect_layer = bool(
            _resolved_calc_values.get("use_bfactor_layers", True)
        )

    mm_ff_set = "ff14SB" if str(mm_ff_set).lower().startswith("ff14") else "ff19SB"

    # --- Robustly accept a single "-i" followed by multiple paths (like path_search.cli) ---
    argv_all = _argv
    i_vals = collect_option_values(argv_all, ("-i", "--input"))
    if i_vals:
        i_parsed = validate_existing_files(
            i_vals,
            option_name="-i/--input",
            hint="When using '-i', list only existing file paths (multiple paths may follow a single '-i').",
        )
        input_paths = tuple(i_parsed)

    scan_vals = collect_option_values(argv_all, ("-s", "--scan-lists"))
    if scan_vals:
        scan_lists_raw = tuple(scan_vals)

    is_single = (len(input_paths) == 1)
    has_scan = bool(scan_lists_raw)
    if has_scan and not is_single:
        raise click.BadParameter(
            "--scan-lists requires exactly one input structure; provide one "
            "reactant for a staged scan or omit --scan-lists for an endpoint path."
        )
    single_tsopt_mode = (is_single and (not has_scan) and do_tsopt)

    if (len(input_paths) < 2) and (not (is_single and (has_scan or do_tsopt))):
        raise click.BadParameter(
            "Provide at least two structures with -i/--input in reaction order, "
            "or use one structure with --scan-lists or --tsopt."
        )

    # Normalize mmCIF and oversized PDB inputs once and keep the bridge alive
    # for the complete in-process pipeline. Computational stages continue to
    # consume safe internal PDB files; public outputs regain original IDs via
    # the registered coordinate template.
    _prepared_all_inputs: List[Any] = []
    _original_input_paths = tuple(Path(path) for path in input_paths)
    _original_ref_pdb_cli = ref_pdb_cli
    for path in _original_input_paths:
        suffix = path.suffix.lower()
        if suffix not in {".pdb", ".cif", ".mmcif", ".xyz"}:
            raise click.BadParameter(
                f"Unsupported input format '{suffix}' for {path.name}; use "
                ".pdb/.cif/.mmcif or .xyz with --ref-pdb."
            )
        prepared = prepare_input_structure(path)
        if suffix == ".xyz":
            if ref_pdb_cli is None:
                prepared.cleanup()
                raise click.BadParameter("XYZ input requires --ref-pdb topology.")
            apply_ref_pdb_override(prepared, ref_pdb_cli)
        _prepared_all_inputs.append(prepared)
        # Own the temp-tree cleanup on the session so it runs on the real
        # success/exception path too (not only the dry-run/validation branches).
        session.resources.own_cleanup(prepared)
    input_paths = tuple(
        prepared.source_path for prepared in _prepared_all_inputs
    )

    _prepared_ref_pdb = None
    if ref_pdb_cli is not None:
        _prepared_ref_pdb = prepare_input_structure(ref_pdb_cli)
        session.resources.own_cleanup(_prepared_ref_pdb)
        ref_pdb_cli = _prepared_ref_pdb.source_path

    _prepared_model_pdb = None
    if model_pdb_override is not None:
        _prepared_model_pdb = prepare_input_structure(model_pdb_override)
        session.resources.own_cleanup(_prepared_model_pdb)
        model_pdb_override = _prepared_model_pdb.source_path

    reject_altloc_integer_indices(
        _prepared_all_inputs,
        effective_freeze_atoms,
        option_name="--freeze-atoms / geom.freeze_atoms",
    )
    _validate_all_freeze_atom_bounds(
        effective_freeze_atoms,
        _prepared_all_inputs,
    )

    # `--max-depth` is consumed only by the recursive splitter, so accepting it
    # on the single-pass route would silently drop the request while the config
    # echo still reported the value.
    if max_depth is not None and not refine_path:
        raise click.UsageError("--max-depth requires --refine-path.")
    selection = resolve_selection(ctx, selection, max_atoms, min_atoms)

    if single_tsopt_mode:
        all_mode = "tsopt-only"
    elif has_scan:
        all_mode = "scan-to-path-search" if refine_path else "scan-to-path-opt"
    else:
        all_mode = "path-search" if refine_path else "path-opt"
    all_mode_label = "ts-only" if single_tsopt_mode else ("scan-lists" if has_scan else "mep")
    all_mode_display = "TS-only" if single_tsopt_mode else ("Scan" if has_scan else "MEP")
    if verbose_level() >= 2:
        _echo(
            f"[mode] all ({all_mode_label}) inputs={len(input_paths)} "
            f"extract={'yes' if center_spec is not None and str(center_spec).strip() else 'no'} "
            f"scan={'yes' if has_scan else 'no'} tsopt={'yes' if do_tsopt else 'no'} "
            f"thermo={'yes' if do_thermo else 'no'} dft={'yes' if do_dft else 'no'} "
            f"dry_run={'yes' if dry_run else 'no'} internal={all_mode}",
            narrative=True,
        )

    _require_both_irc_directions(merged_yaml_cfg, do_tsopt=bool(do_tsopt))
    _validate_postprocessing_dependencies(
        do_tsopt=do_tsopt,
        do_thermo=do_thermo,
        do_dft=do_dft,
    )

    _mode_alias = {
        "grad": "grad",
        "hess": "hess",
    }
    opt_mode_norm = _mode_alias.get(str(opt_mode).strip().lower(), "grad")
    mep_mode_kind = str(mep_mode).strip().lower()
    if refine_path and not single_tsopt_mode and mep_mode_kind == "gsm":
        _notice_gs_cfg = dict(_path_search.GS_KW)
        _notice_search_cfg = dict(_path_search.SEARCH_KW)
        apply_yaml_overrides(merged_yaml_cfg, [
            (_notice_gs_cfg, (("gs",),)),
            (_notice_search_cfg, (("search",),)),
        ])
        if _is_param_explicit("gsm_param") and gsm_param is not None:
            _notice_gs_cfg["param"] = gsm_param
        if str(_notice_gs_cfg.get("param", "")).lower() == "energy":
            if str(_notice_search_cfg.get("refine_mode") or "peak").lower() == "peak":
                _echo(
                    "[all] WARNING: The combination of --refine-path, --gsm-param energy, "
                    "and search.refine_mode: peak may cause endpoint optimization during "
                    "path refinement to fail. search.refine_mode: minima is recommended "
                    "for this combination.",
                    err=True,
                )
            else:
                _echo(
                    "[all] With --refine-path and --gsm-param energy, "
                    "search.refine_mode: minima is recommended.",
                    narrative=True,
                )
    effective_dmf_cfg = fresh_dmf_config(_dmf_yaml_cfg)
    if _is_param_explicit("thresh_dmf") and thresh_dmf is not None:
        effective_dmf_cfg["tol"] = str(thresh_dmf)
    if mep_mode_kind == "dmf" or _is_param_explicit("thresh_dmf"):
        _path_opt.resolve_dmf_solve_tol(effective_dmf_cfg, prefix="[all]")
    path_optimizer_mode = opt_mode_norm
    opt_mode_post_norm = (
        None
        if opt_mode_post is None
        else _mode_alias.get(str(opt_mode_post).strip().lower(), "hess")
    )
    post_optimizer_mode = _resolve_post_optimizer_mode(
        opt_mode_norm=opt_mode_norm,
        opt_mode_set=opt_mode_set,
        opt_mode_post_norm=opt_mode_post_norm,
        opt_mode_post_set=opt_mode_post_set,
    )
    tsopt_opt_mode_default = post_optimizer_mode
    endpoint_opt_mode_default = post_optimizer_mode
    if quadmac and not do_tsopt:
        raise click.UsageError("--quadmac requires --tsopt.")
    quadmac_enabled = False
    if do_tsopt:
        _microiter_cfg = dict(MICROITER_KW)
        _stage_geom_cfg = dict(GEOM_KW_DEFAULT)
        apply_yaml_overrides(
            merged_yaml_cfg, [(_microiter_cfg, (("microiter",),)), (_stage_geom_cfg, (("geom",),))]
        )
        quadmac_enabled = validate_quadmac(
            _microiter_cfg["quadmac"] if quadmac is None else quadmac,
            microiter=True,
            hessian_optimizer=post_optimizer_mode == "hess",
            optimizer_message="QuadMac requires --opt-mode-post hess.",
            calc_cfg=_resolved_calc_values,
            coord_type=_injected_coord or _stage_geom_cfg["coord_type"],
        )

    def _summary_config(
        *, dft_status: Optional[str] = None, dft_stage_done: bool = False
    ) -> Dict[str, Any]:
        """The ``config`` block of the aggregate summary, built the same on every exit.

        TS-only summaries also carry ``dft_status`` once the TS-only DFT stage
        has been reached; MEP summaries also carry ``preopt`` and ``dmf_backend``.
        """
        post_mode = tsopt_opt_mode_default if do_tsopt else None
        config: Dict[str, Any] = {
            "refine_path": bool(refine_path),
            "flatten": bool(flatten),
            "tsopt": do_tsopt,
            "thermo": do_thermo,
            "dft": do_dft,
        }
        if quadmac_enabled:
            config["quadmac"] = True
        if single_tsopt_mode and dft_stage_done:
            config["dft_status"] = dft_status
        config["opt_mode"] = opt_mode_norm
        config["opt_mode_post"] = post_mode
        if not single_tsopt_mode:
            config["preopt"] = bool(pre_opt)
        config["path_opt_mode"] = None if single_tsopt_mode else path_optimizer_mode
        config["post_opt_mode"] = post_mode
        config["ts_opt_mode"] = post_mode
        config["endpoint_opt_mode"] = endpoint_opt_mode_default if do_tsopt else None
        config["mep_mode"] = mep_mode_kind
        config["dmf_correlated"] = dmf_correlated_effective
        if not single_tsopt_mode:
            config["dmf_backend"] = dmf_backend_effective
        return config

    def _publish_root_summary(
        payload: Dict[str, Any],
        *,
        warn_on_failure: bool = False,
        echo: bool = False,
        mirrors: Sequence[Path] = (),
        finalize: bool = False,
    ) -> bool:
        """Write ``<out>/summary.json``; every root summary goes through here.

        Declares the public destination, stamps the run ID, writes *payload*
        atomically together with its internal ``_work`` *mirrors* (identical
        bytes) and claims the file. ``finalize`` marks the last write of an
        exit: ``current_output_paths`` and ``key_output_files`` are refreshed
        from the outputs published so far (``summary.log``, plots) first. With
        ``warn_on_failure`` a failed write is reported and False is returned
        for the caller to act on; otherwise the error propagates.
        """

        destination = out_dir / "summary.json"
        publish = _finalize_current_summary if finalize else _publish_manifest_summary
        try:
            publish(
                destination,
                payload,
                manifest=manifest,
                out_dir=out_dir,
                mirrors=mirrors,
            )
        except Exception as exc:
            if not warn_on_failure:
                raise
            _echo(
                f"[all] WARNING: Failed to copy summary.json to {destination}: {exc}",
                err=True,
            )
            return False
        if echo:
            _echo_detail(f"[all] Copied summary.json → {destination}")
        return True

    citation_post_segments: List[Dict[str, Any]] = []
    ts_only_dft_engine: Optional[str] = None
    path_optimizers: set[str] = set()

    def _all_method_citation_payload() -> Dict[str, Any]:
        return {
            "pipeline_mode": all_mode,
            "path_opt_mode": path_optimizer_mode,
            "preopt": bool(pre_opt),
            "path_optimizers": sorted(path_optimizers),
            "post_opt_mode": tsopt_opt_mode_default,
            "ts_opt_mode": tsopt_opt_mode_default,
            "endpoint_opt_mode": endpoint_opt_mode_default,
            "quadmac": quadmac_enabled,
            "mep_mode": mep_mode_kind,
            "dmf_correlated": dmf_correlated_effective,
            "post_segments": citation_post_segments,
            "post_dft_engine": ts_only_dft_engine,
            "mlip_backend": mlip_backend_resolved,
            "mlip_model": mlip_model_resolved,
            "mlip_task": _mlip_task_resolved,
        }

    from mlmm.workflows._all_helpers import (
        build_path_child_argv as _build_path_child_argv,
        build_scan_child_argv as _build_scan_child_argv,
        build_tsopt_overrides as _build_tsopt_overrides,
        build_freq_overrides as _build_freq_overrides,
        build_dft_overrides as _build_dft_overrides,
        resolve_dft_func_basis_forwarding as _resolve_dft_func_basis_forwarding,
        resolve_post_thresh_forwarding as _resolve_post_thresh_forwarding,
    )
    post_thresh_forward = _resolve_post_thresh_forwarding(
        explicit_params,
        thresh_post=thresh_post,
        yaml_cfg=merged_yaml_cfg,
    )
    (
        dft_func_basis_use,
        dft_method_fallback,
    ) = _resolve_dft_func_basis_forwarding(
        explicit_params,
        dft_func_basis=dft_func_basis,
        yaml_cfg=merged_yaml_cfg,
    )
    tsopt_overrides = _build_tsopt_overrides(
        tsopt_max_cycles=tsopt_max_cycles,
        dump=dump,
        dump_override_requested=dump_override_requested,
        tsopt_out_dir=tsopt_out_dir,
        hessian_calc_mode=hessian_calc_mode,
        hess_device=hess_device_forward,
        opt_mode_post_norm=opt_mode_post_norm,
        opt_mode_post_set=opt_mode_post_set,
        opt_mode_set=opt_mode_set,
        tsopt_opt_mode_default=tsopt_opt_mode_default,
        convert_files=convert_files,
        convert_files_explicit=("convert_files" in explicit_params),
        thresh_post_forward=post_thresh_forward,
        flatten_explicit=_is_param_explicit("flatten"),
        flatten=flatten,
        quadmac=quadmac,
        skip_final_freq=skip_final_freq,
        skip_final_freq_explicit=("skip_final_freq" in explicit_params),
        stop_plateau=_stop_plateau_eff,
        stop_plateau_thresh=stop_plateau_thresh,
        stop_plateau_window=stop_plateau_window,
    )
    if "thresh_post" not in explicit_params and any(
        yaml_section_has_key(merged_yaml_cfg, ((section,),), "thresh")
        for section in ("rsirfo", "hessian_dimer")
    ):
        tsopt_overrides.pop("thresh", None)
    if print_every_override is not None:
        tsopt_overrides["print_every"] = print_every_override
    if do_tsopt:
        _ts_opt.validate_ts_optimizer_settings(
            merged_yaml_cfg,
            tsopt_overrides.get("opt_mode", tsopt_opt_mode_default),
            tsopt_overrides,
        )

    tsopt_reference_mode_applicable = _tsopt_reference_mode_is_applicable(
        tsopt_overrides.get("opt_mode", tsopt_opt_mode_default)
    )
    tsopt_reference_mode_enabled = bool(
        tsopt_from_mep_tan and tsopt_reference_mode_applicable
    )
    from mlmm.workflows.freq import _validated_thermo_condition

    if freq_temperature is not None:
        freq_temperature = _validated_thermo_condition(
            freq_temperature, name="temperature"
        )
    if freq_pressure is not None:
        freq_pressure = _validated_thermo_condition(
            freq_pressure, name="pressure_atm"
        )
    freq_overrides = _build_freq_overrides(
        freq_max_write=freq_max_write,
        freq_amplitude_ang=freq_amplitude_ang,
        freq_n_frames=freq_n_frames,
        freq_sort=freq_sort,
        freq_temperature=freq_temperature,
        freq_pressure=freq_pressure,
        dump_override_requested=dump_override_requested,
        dump=dump,
        require_thermo_artifact=do_thermo,
        hessian_calc_mode=hessian_calc_mode,
        hess_device=hess_device_forward,
        convert_files=convert_files,
        convert_files_explicit=("convert_files" in explicit_params),
    )
    dft_overrides = _build_dft_overrides(
        dft_max_cycle=dft_max_cycle,
        dft_conv_tol=dft_conv_tol,
        dft_grid_level=dft_grid_level,
        dft_engine=dft_engine,
        dft_func_basis_forward=dft_func_basis_use,
        convert_files=convert_files,
        convert_files_explicit=("convert_files" in explicit_params),
    )
    dft_overrides.update(_post_dft_resource_cli)
    _post_dft_cli_names = (
        "dft_out_dir",
        "dft_func_basis",
        "dft_max_cycle",
        "dft_conv_tol",
        "dft_grid_level",
        "dft_engine",
    )
    _shared_dft_cli_names = {
        "dft_func_basis", "dft_max_cycle", "dft_conv_tol",
        "dft_grid_level", "dft_engine",
    }
    _unused_post_dft = [
        name for name in _post_dft_cli_names
        if _is_param_explicit(name)
        and not (_primary_dft_active and name in _shared_dft_cli_names)
    ]
    if _unused_post_dft and not do_dft:
        raise click.BadParameter(
            "Post-DFT option(s) require --dft: "
            + ", ".join("--" + name.replace("_", "-") for name in _unused_post_dft)
        )
    _preview_provenance = _resolved_provenance
    if (
        str(_resolved_calc_values.get("backend", "")).strip().lower() == "dft"
        and charge_override is not None
    ):
        _preview_template = _bind_calculator_state(
            resolved_calc_template,
            charge=int(charge_override),
            spin=int(spin),
        )
        _preview_provenance = _calculator_provenance(
            _preview_template.materialize()
        )
    _primary_preview = {
        key: _preview_provenance.get(key)
        for key in (
            "mlip_backend",
            "mlip_model_label",
            "primary_method",
            "primary_method_label",
            "dft_settings",
            "dft_resources",
        )
        if key in _preview_provenance
    }
    if (
        str(_resolved_calc_values.get("backend", "")).strip().lower() == "dft"
        and charge_override is None
    ):
        _preview_identity = dict(_primary_preview["dft_settings"])
        _preview_identity["charge"] = None
        _primary_preview["dft_settings"] = _preview_identity
        _primary_preview["state_resolution"] = "input preparation"
    _post_settings = None
    if do_dft:
        from mlmm.core.dft_settings import (
            drop_defaults_given_in_pyscf as _drop_defaults_given_in_pyscf,
            resolve_dft_settings as _resolve_post_dft_settings,
            standalone_dft_settings_mapping as _standalone_post_mapping,
        )
        from mlmm.workflows.dft import DFT_KW as _POST_DFT_KW

        _post_validation = dict(_POST_DFT_KW)
        apply_yaml_overrides(
            merged_yaml_cfg,
            [(_post_validation, (("dft",),))],
        )
        _post_validation.update(dft_overrides)
        _post_validation["func_basis"] = dft_func_basis_use
        _post_validation.pop("convert_files", None)
        _post_settings = _resolve_post_dft_settings(
            {
                "backend": "dft",
                "model_charge": int(charge_override or 0),
                "model_mult": int(spin),
                "embedcharge": embedcharge,
                "embedcharge_cutoff": embedcharge_cutoff,
                "dft": _drop_defaults_given_in_pyscf(
                    _standalone_post_mapping(_post_validation),
                    {*(merged_yaml_cfg.get("dft") or {}), *dft_overrides},
                ),
            }
        )
    _post_dft_preview = (
        {
            "enabled": True,
            "engine": _post_settings.engine,
            "dft_settings": {
                **_post_settings.scientific_identity(),
                "charge": (
                    None if charge_override is None else int(charge_override)
                ),
            },
            "dft_resources": {
                "memory_mode": _post_settings.memory_mode,
                "nprocs": _post_settings.nprocs,
                "nprocs_source": _post_settings.nprocs_source,
                "memory_mb": _post_settings.memory_mb,
                "memory_source": _post_settings.memory_source,
            },
            "out_dir_override": (
                None if dft_out_dir is None else str(dft_out_dir)
            ),
        }
        if _post_settings is not None
        else None
    )

    post_convert_files_forward = (
        convert_files if "convert_files" in explicit_params else None
    )

    if show_config or (dry_run and verbose_level() >= 3):
        config_payload: Dict[str, Any] = {
            "yaml": {
                "config": str(config_yaml) if config_yaml else None,
                "effective_args_yaml": str(args_yaml) if args_yaml else None,
            },
            "all": {
                "inputs": [str(p) for p in input_paths],
                "center": center_spec,
                "charge_override": charge_override,
                "skip_extract": bool(center_spec is None or str(center_spec).strip() == ""),
                "out_dir": str(out_dir),
                "spin": int(spin),
                "freeze_atoms": [index + 1 for index in effective_freeze_atoms],
                "mep_mode": mep_mode_kind,
                "dmf_backend": dmf_backend_effective,
                "max_nodes": int(max_nodes),
                "max_depth": (None if max_depth is None else int(max_depth)),
                "gsm_param": (
                    str(gsm_param).lower()
                    if "gsm_param" in explicit_params and gsm_param is not None
                    else None
                ),
                "max_cycles_gsm": (None if max_cycles_gsm is None else int(max_cycles_gsm)),
                "max_cycles_dmf": (None if max_cycles_dmf is None else int(max_cycles_dmf)),
                "print_every": print_every_override,
                "climb": bool(climb),
                "opt_mode": str(opt_mode_norm),
                "opt_mode_post": str(post_optimizer_mode),
                "path_opt_mode": str(path_optimizer_mode),
                "post_opt_mode": str(post_optimizer_mode),
                "path_search_opt_mode": path_optimizer_mode,
                "ts_opt_mode": str(tsopt_opt_mode_default),
                "endpoint_opt_mode": str(endpoint_opt_mode_default),
                "dump": bool(dump),
                "refine_path": bool(refine_path),
                "thresh": thresh,
                "thresh_gsm": thresh_gsm,
                "thresh_dmf": thresh_dmf,
                "thresh_post": thresh_post,
                "flatten": bool(flatten),
                "quadmac": quadmac_enabled,
                "pre_opt": bool(pre_opt),
                "detect_layer": bool(detect_layer),
                "tsopt": bool(do_tsopt),
                "tsopt_from_mep_tan": bool(tsopt_from_mep_tan),
                "thermo": bool(do_thermo),
                "dft": bool(do_dft),
            },
            "overrides": {
                "tsopt": tsopt_overrides,
                "freq": freq_overrides,
            },
            "primary_calculator": _primary_preview,
            "post_dft": _post_dft_preview,
        }
        if merged_yaml_cfg:
            config_payload["effective_yaml"] = merged_yaml_cfg
        _echo_section("====== [all] Effective configuration ======")
        # `--show-config` is an explicit output request; dry-run's automatic
        # config dump is level-3 debug context so -v 1/2 stay compact.
        emit(
            yaml.safe_dump(config_payload, sort_keys=False, allow_unicode=True).rstrip(),
            narrative=show_config,
        )

    if dry_run:
        # Dry-run performs cheap structure/topology/layer validation, but never
        # invokes AmberTools or loads an ML model.
        _validate_all_dry_run_semantics(
            prepared_inputs=_prepared_all_inputs,
            center_spec=center_spec,
            scan_lists_raw=scan_lists_raw,
            scan_one_based=(True if scan_one_based is None else bool(scan_one_based)),
            charge_override=charge_override,
            yaml_model_charge=yaml_model_charge,
            ligand_charge=ligand_charge,
            spin=spin,
            mm_ligand_mult=mm_ligand_mult,
        )
        if parm7_override is not None:
            import parmed as pmd
            from mlmm.backends.mlmm_calc import validate_parmed_atom_order

            top = pmd.load_file(str(parm7_override))
            for prepared in _prepared_all_inputs:
                structure_path = prepared.source_path
                structure = pmd.load_file(str(structure_path))
                validate_parmed_atom_order(
                    structure,
                    top,
                    input_label=str(prepared.display_path),
                    topology_label=str(parm7_override),
                    input_pdb=structure_path,
                )
        elif _missing_ambertools_commands(_ambertools_command_paths()):
            raise click.ClickException(
                "[all] AmberTools commands tleap, antechamber, and parmchk2 are "
                "required when --parm is not supplied."
            )
        if (
            center_spec is None
            and detect_layer
            and model_pdb_override is None
        ):
            bfactors = read_bfactors_from_pdb(
                _prepared_all_inputs[0].source_path
            )
            if not has_valid_layer_bfactors(bfactors):
                raise click.ClickException(
                    "[all] Automatic layer detection requires a valid 0/10/20 "
                    "B-factor partition with both ML and MM atoms when extraction "
                    "is skipped and --model-pdb is absent."
                )

        # Mirror the real extraction/model-state preparation in a temporary
        # tree. With a supplied parm7 this also runs the exact runtime link-H
        # electron-parity check, without loading an ML model or running an
        # optimizer.
        _dry_owner = tempfile.TemporaryDirectory(prefix="mlmm_all_dry_")
        session.resources.own_cleanup(_dry_owner)
        _dry_root = Path(_dry_owner.name)
        _dry_sources: List[Path] = []
        for _index, _prepared in enumerate(_prepared_all_inputs, start=1):
            _source = _prepared.source_path
            if _pdb_needs_elem_fix(_source):
                _fixed = _dry_root / f"input_{_index:02d}.pdb"
                _assign_elem_info(str(_source), str(_fixed), overwrite=False)
                _dry_sources.append(_fixed)
            else:
                _dry_sources.append(_source)

        _dry_skip_extract = center_spec is None or not str(center_spec).strip()
        _dry_model_source: Path
        _dry_charge: Optional[int] = None
        if not _dry_skip_extract:
            _dry_models = [
                _dry_root / f"model_{index:02d}.pdb"
                for index in range(1, len(_dry_sources) + 1)
            ]
            try:
                _dry_extract = extract_api(
                    complex_pdb=[str(path) for path in _dry_sources],
                    center=str(center_spec),
                    output=[str(path) for path in _dry_models],
                    radius=float(radius),
                    radius_het2het=float(radius_het2het),
                    include_h2o=bool(include_h2o),
                    exclude_backbone=bool(exclude_backbone),
                    add_linkh=bool(add_linkh),
                    selected_resn=selected_resn or "",
                    modified_residue=modified_residue or "",
                    ligand_charge=ligand_charge,
                    verbose=False,
                    selection=selection,
                    max_atoms=int(max_atoms),
                    min_atoms=int(min_atoms),
                )
            except AtomLimitError as exc:
                raise click.UsageError(str(exc)) from exc
            except Exception as exc:
                raise click.ClickException(
                    f"[all] --dry-run extract pre-check failed: {exc}"
                ) from exc
            _dry_model_source = _write_ml_region_definition(
                model_pdb_override or _dry_models[0], _dry_root / "ml_region.pdb"
            )
            _dry_charge_summary = (
                _dry_extract.get("charge_summary", {})
                if isinstance(_dry_extract, dict)
                else {}
            )
            _dry_total = _dry_charge_summary.get("total_charge")
            if _dry_total is None:
                raise click.ClickException(
                    "[all] --dry-run extractor produced no total charge."
                )
            _dry_charge = _round_charge_with_note(float(_dry_total))
            if model_pdb_override is not None and charge_override is None:
                _dry_charge = _derive_charge_from_ligand_charge_when_extract_skipped(
                    model_pdb_override, ligand_charge or "", modified_residue or ""
                )
        elif model_pdb_override is not None:
            _dry_model_source = _write_ml_region_definition(
                model_pdb_override, _dry_root / "ml_region.pdb"
            )
        elif detect_layer:
            _dry_subset = _write_bfactor_ml_subset(
                _dry_sources[0], _dry_root / "ml_region.pdb"
            )
            if _dry_subset is None:
                raise click.ClickException(
                    "[all] --dry-run could not build the B-factor ML subset."
                )
            _dry_model_source = _dry_subset
        else:
            _dry_model_source = _write_ml_region_definition(
                _dry_sources[0], _dry_root / "ml_region.pdb",
                internal_ids=coordinate_template_for(_dry_sources[0]) is not None,
            )

        _resolve_all_ml_region(_dry_sources[0], _dry_model_source, _dry_root)

        if charge_override is not None:
            _dry_charge = int(charge_override)
        elif _dry_charge is None and ligand_charge is not None:
            if _dry_skip_extract and detect_layer and model_pdb_override is None:
                _dry_charge = _derive_ml_charge_from_layered_pdb(
                    _dry_sources[0], ligand_charge
                )
            else:
                _dry_charge = _derive_charge_from_ligand_charge_when_extract_skipped(
                    _dry_model_source, ligand_charge
                )
        if _dry_charge is None and yaml_model_charge is not None:
            _dry_charge = int(yaml_model_charge)
        if _dry_charge is None:
            raise click.ClickException(
                "[all] --dry-run could not resolve the ML-region charge."
            )

        if parm7_override is not None:
            from mlmm.workflows.dft import _prepare_ml_region_workspace

            _dry_workspace = _prepare_ml_region_workspace(
                input_pdb=_dry_sources[0],
                coordinate_path=(
                    _prepared_all_inputs[0].geom_path
                    if _prepared_all_inputs[0].geom_path.suffix.lower() == ".xyz"
                    else None
                ),
                real_parm7=parm7_override,
                model_pdb=_dry_model_source,
                link_mlmm=_resolved_calc_values.get("link_mlmm"),
                link_atom_method=str(
                    _resolved_calc_values.get("link_atom_method") or "scaled"
                ).lower(),
                use_cmap=bool(_resolved_calc_values.get("use_cmap", True)),
                calc_kwargs={
                    **_resolved_calc_values,
                    "model_charge": int(_dry_charge),
                    "model_mult": int(spin),
                },
            )
            # MLMMCore.prepare_atoms(), called above, already runs the exact
            # link-H-aware charge/multiplicity parity check.
            _dry_workspace.cleanup()
        _echo(
            "[all] Dry-run validation passed: structure normalization, layer "
            "metadata, extraction/scan syntax, charge/spin, topology atom "
            "count/order, and required tools were checked. "
            "No calculation stage was executed.",
            narrative=True,
        )
        planned_stages: List[str] = []
        if not _dry_skip_extract:
            planned_stages.append("extract")
        if parm7_override is None:
            planned_stages.append("mm_parm")
        if has_scan:
            planned_stages.append("scan")
        if not single_tsopt_mode:
            planned_stages.append("path_search" if refine_path else "path_opt")
        if do_tsopt:
            planned_stages.extend(["tsopt", "irc"])
        if do_thermo:
            planned_stages.append("freq")
        if do_dft:
            planned_stages.append("dft")
        _echo(
            "[all] Planned stages: " + (
                " -> ".join(planned_stages) if planned_stages else "validation only"
            ) + ".",
            narrative=True,
        )
        _emit_final_summary(out_dir, time_start, manifest, dry_run=True)
        # Prepared-input temp trees are session-owned (own_cleanup, above); the
        # run's ctx.call_on_close(session.close) frees them on this dry-run
        # return as well, so no branch-local cleanup is needed here.
        return

    out_dir = out_dir.resolve()
    work_dir = out_dir / WORK_DIRNAME  # pipeline-wide scratch (safe to rm -rf)
    session.resources.own_exclusive_lock(work_dir / ".run.lock")
    if not resuming:
        summary_path = out_dir / "summary.json"
        ctx.meta["all_summary_generation"] = (summary_path, manifest.run_id)
        _commit_summary_json(summary_path, {"status": "running", "run_id": manifest.run_id})
    previous_manifest_payload: Optional[Dict[str, Any]] = None
    previous_root_summary: Optional[Dict[str, Any]] = None
    if resuming:
        previous_manifest_payload = load_previous_manifest(
            work_dir / "_run_manifest.json", out_dir=out_dir
        )
        prior_summary_path = out_dir / "summary.json"
        try:
            loaded_prior_summary = json.loads(
                prior_summary_path.read_text(encoding="utf-8")
            )
        except (OSError, json.JSONDecodeError) as exc:
            raise click.ClickException(
                f"Cannot read the saved summary required for resume: "
                f"{prior_summary_path}: {exc}"
            ) from exc
        if not isinstance(loaded_prior_summary, dict):
            raise click.ClickException(
                f"Saved summary is not a JSON object: {prior_summary_path}"
            )
        previous_root_summary = loaded_prior_summary
    input_paths = _materialize_all_coordinate_inputs(
        _prepared_all_inputs,
        work_dir,
    )
    # Declare the run's public root deliverables up front so their pre-run
    # baseline is captured before any producer writes.  A stale file from an
    # earlier invocation that this run does not rewrite stays unclaimed and is
    # excluded from the current-run key_output_files.
    for _public_name in (() if resuming else (
        "summary.log",
        "summary.json",
        "mep_trj.xyz",
        "mep.xyz",
        "mep_trj.pdb",
        "mep_trj.cif",
        "ml_region.pdb",
        "ml_region_without_linkH.xyz",
        "ml_region_with_linkH.xyz",
        "ml_region_without_linkH.pdb",
        "ml_region_with_linkH.pdb",
        "energy_diagram_MEP.png",
        "mep_plot.png",
        "irc_plot_all.png",
        "energy_diagram_MLIP_all.png",
        "energy_diagram_G_MLIP_all.png",
        "energy_diagram_DFT_all.png",
        "energy_diagram_G_DFT_plus_MLIP_all.png",
    )):
        _declare_public_output(manifest, out_dir, out_dir / _public_name)

    def _write_public_segment_diagram(
        prefix: Path,
        **diagram_kwargs: Any,
    ) -> Optional[Dict[str, Any]]:
        """Write a per-segment energy diagram as a current-run public output.

        Mirrors p2r's ``_write_public_energy_diagram``: the exact ``.png``
        destination is producer-declared (and claimed) before it is written so
        the current run's segment diagrams reappear in summary.json's
        ``key_output_files`` (which now surfaces only declared current-run
        outputs, no directory discovery). Every prefix routed here is a
        descendant of ``<out_dir>/<SEGMENTS_DIRNAME>/seg_NN/`` (verified at each
        call site), so it satisfies the public-output layout requirement; the
        root aggregate/MEP diagrams are written outside this layout and are not
        routed through this helper.
        """
        destination = Path(prefix).with_suffix(".png")
        if manifest is not None:
            _declare_public_output(manifest, out_dir, destination)
        payload = _write_segment_energy_diagram(prefix, **diagram_kwargs)
        if manifest is not None:
            _claim_public_output(manifest, out_dir, destination)
        return payload

    pockets_dir = work_dir / "pockets"
    # MEP-engine raw output is scratch under _work/; only its moved products reach root.
    path_dir = work_dir / ("path_search" if refine_path else "path_opt")
    summary_mirrors = () if resuming else (path_dir / "summary.json",)
    scan_dir = _resolve_override_dir(work_dir / "scan", scan_out_dir)  # for single-structure scan mode
    # One monotonic Stage numbering for the whole pipeline: Stage 1 extraction
    # (+ lettered preparation sub-stages 1b/1c/1d), 2 MEP search, 3 merge,
    # 4 post-processing. Banners read "Stage N/{stage_total}". Stage 4 only
    # runs when at least one of tsopt/thermo/dft is requested, so the
    # denominator drops to 3 on a default run to avoid an "N/4" that never
    # reaches 4.
    stage_total = 4 if (do_tsopt or do_thermo or do_dft) else 3
    ensure_dir(out_dir)
    if not single_tsopt_mode:
        ensure_dir(path_dir)  # path_search might be skipped only in tsopt-only mode
    preparation_out_dir = out_dir
    if resuming:
        preparation_out_dir = Path(
            tempfile.mkdtemp(prefix="resume_preparation_", dir=work_dir)
        ).resolve()
        session.resources.add(
            lambda path=preparation_out_dir: shutil.rmtree(path, ignore_errors=True)
        )

    def _shown_path(path: Path) -> Path:
        # A resumed run rebuilds the preparation in a temporary folder only to
        # check it; show the saved file in out_dir, which the run keeps.
        resolved = Path(path).resolve()
        if resuming and resolved.is_relative_to(preparation_out_dir):
            return out_dir / resolved.relative_to(preparation_out_dir)
        return Path(path)

    # Preflight: add_elem_info only for inputs lacking element fields
    # → Create fixed copies under a temporary folder inside out_dir (used ONLY for extraction)
    elem_tmp_dir = work_dir / "add_elem_info"
    inputs_for_extract: List[Path] = []
    elem_fix_echo=False
    for input_ordinal, p in enumerate(input_paths, start=1):
        if _pdb_needs_elem_fix(p):
            if elem_fix_echo==False:
                _echo_section("====== [all] Preflight — add_elem_info (only when element fields are missing) ======")
                elem_fix_echo=True
            ensure_dir(elem_tmp_dir)
            out_p = _element_fix_path(elem_tmp_dir, p, input_ordinal)
            try:
                _assign_elem_info(str(p), str(out_p), overwrite=False)
                _echo(f"[all] add_elem_info: fixed elements → {out_p}")
                inputs_for_extract.append(out_p)
            except SystemExit as e:
                code = getattr(e, "code", 1)
                _echo(f"[all] WARNING: add_elem_info exited with code {code} for {p}; using original.", err=True)
                inputs_for_extract.append(p.resolve())
            except Exception as e:
                _echo(f"[all] WARNING: add_elem_info failed for {p}: {e} — using original file.", err=True)
                inputs_for_extract.append(p.resolve())
        else:
            inputs_for_extract.append(p.resolve())

    extract_inputs = tuple(inputs_for_extract)
    skip_extract = center_spec is None or str(center_spec).strip() == ""

    # OOM hazard guard for programmatic/config-driven layer-detection disablement.
    # ML region to the entire input PDB, causing downstream ML/MM ONIOM to scale ML over
    # all atoms (OOM on enzyme-sized systems). Hard-fail with an actionable message
    # rather than silently running the doomed configuration.
    if skip_extract and (not detect_layer) and model_pdb_override is None:
        raise click.ClickException(
            "[all] Skipping extraction (no -c/--center) with B-factor layer detection "
            "disabled requires "
            "--model-pdb. Otherwise the ML region collapses to the entire input PDB and "
            "downstream ML/MM ONIOM will treat every atom as ML (OOM hazard on enzyme-sized "
            "systems). Provide --model-pdb <ml_region.pdb>, or enable B-factor layer detection to use "
            "B-factor layer information from the input PDB."
        )

    # When inputs are XYZ and --ref-pdb is provided, use it for topology-requiring steps
    ref_pdb_for_topology: Optional[Path] = None
    if ref_pdb_cli is not None:
        ref_pdb_for_topology = ref_pdb_cli.resolve()
        _echo(f"[all] --ref-pdb provided: {ref_pdb_for_topology}")

    resolved_charge: Optional[int] = None
    pocket_outputs: List[Path] = []

    if skip_extract:
        _echo_section(
            f"====== [all] Stage 1/{stage_total} — Extraction skipped (no -c/--center); using full structures as pockets ======"
        )
        pocket_outputs = [p.resolve() for p in extract_inputs]
        _echo("[all] Pocket inputs (full structures):")
        for op in pocket_outputs:
            _echo(f"  - {op}")
        # Charge derivation when extraction is skipped:
        #  - --model-pdb provided → derive over that ML pocket PDB.
        #  - detect-layer with a layered input that actually has MM atoms (ML ⊊
        #    system) → derive the ML-region (B≈0) charge WITH cap correction.
        #    Deriving over the full input would misapply the whole-system charge
        #    to the ML region, and an electron-parity check cannot detect every
        #    such mismatch. Reuse extract's cap-corrected charge summary.
        #  - otherwise (the whole input is the model) → full input PDB.
        resolved_charge = None
        if model_pdb_override is not None:
            resolved_charge = _derive_charge_from_ligand_charge_when_extract_skipped(
                model_pdb_override, ligand_charge
            )
        elif detect_layer and charge_override is None:
            _layer_counts = _summarize_existing_bfactor_layers(extract_inputs[0])
            if _layer_counts.get("movable", 0) > 0 or _layer_counts.get("frozen", 0) > 0:
                resolved_charge = _derive_ml_charge_from_layered_pdb(
                    extract_inputs[0], ligand_charge
                )
        if resolved_charge is None and charge_override is None:
            resolved_charge = _derive_charge_from_ligand_charge_when_extract_skipped(
                extract_inputs[0], ligand_charge
            )
    else:
        _echo_section(
            f"====== [all] Stage 1/{stage_total} — Active-site pocket extraction ======"
        )
        ensure_dir(pockets_dir)
        pocket_stems = [p.stem for p in extract_inputs]
        for idx, p in enumerate(extract_inputs, start=1):
            suffix = f"_{idx:02d}" if pocket_stems.count(p.stem) > 1 else ""
            pocket_outputs.append(
                (pockets_dir / f"pocket_{p.stem}{suffix}.pdb").resolve()
            )

        try:
            ex_res = extract_api(
                complex_pdb=[str(p) for p in extract_inputs],
                center=center_spec,
                output=[str(p) for p in pocket_outputs],
                radius=float(radius),
                radius_het2het=float(radius_het2het),
                include_h2o=bool(include_h2o),
                exclude_backbone=bool(exclude_backbone),
                add_linkh=bool(add_linkh),
                selected_resn=selected_resn or "",
                modified_residue=modified_residue or "",
                ligand_charge=ligand_charge,
                verbose=True,  # extractor INFO now gated by the unified global -v level
                selection=selection,
                max_atoms=int(max_atoms),
                min_atoms=int(min_atoms),
            )
        except AtomLimitError as e:
            raise click.UsageError(str(e))
        except Exception as e:
            raise click.ClickException(f"[all] Extractor failed: {e}")

        _echo("[all] Pocket files:")
        for op in pocket_outputs:
            _echo(f"  - {op}")

        try:
            cs = ex_res.get("charge_summary", {})
            q_total = float(cs.get("total_charge", 0.0))
            q_prot = float(cs.get("protein_charge", 0.0))
            q_lig = float(cs.get("ligand_total_charge", 0.0))
            q_ion = float(cs.get("ion_total_charge", 0.0))
            _echo("")
            _echo("[all] Charge summary from extractor (model #1):")
            _echo(
                f"  Protein: {q_prot:+g},  Ligand: {q_lig:+g},  Ions: {q_ion:+g},  Total: {q_total:+g}"
            )
            resolved_charge = _round_charge_with_note(q_total)
        except Exception as e:
            raise click.ClickException(f"[all] Could not obtain ML-region charge from extractor: {e}")
        if model_pdb_override is not None and charge_override is None:
            # --model-pdb replaces the extracted region, so the charge is its own.
            resolved_charge = _derive_charge_from_ligand_charge_when_extract_skipped(
                model_pdb_override, ligand_charge or "", modified_residue or ""
            )

    if charge_override is not None:
        q_int = int(charge_override)
        override_msg = (
            "[all] WARNING: -q/--charge override supplied; "
            f"forcing ML-region charge to {q_int:+d}"
        )
        if resolved_charge is not None:
            override_msg += f" (would otherwise use {int(resolved_charge):+d} from workflow)"
        _echo(override_msg)
    else:
        if resolved_charge is None:
            if yaml_model_charge is None:
                raise click.ClickException(
                    "[all] ML-region charge could not be resolved. Provide "
                    "-q/--charge, --ligand-charge, or calc.model_charge in YAML."
                )
            q_int = int(yaml_model_charge)
            _echo(
                "[all] ML-region charge from YAML "
                f"calc.model_charge: {q_int:+d}"
            )
        else:
            q_int = int(resolved_charge)

    resolved_calc_template = _bind_calculator_state(
        resolved_calc_template,
        charge=q_int,
        spin=spin,
    )
    _resolved_calc_values = resolved_calc_template.materialize()
    _resolved_provenance = _calculator_provenance(_resolved_calc_values)
    _mlip_model_label_resolved = _resolved_provenance["mlip_model_label"]
    _mlip_task_resolved = _resolved_provenance["mlip_task"]
    if str(_resolved_calc_values.get("backend", "")).lower() == "dft":
        _child_dft_settings = dict(_resolved_calc_values["dft_settings"])
        _child_dft_settings["save_scf_checkpoint"] = False
        _child_dft_settings["checkpoint_path"] = None
        prior_args_yaml = args_yaml
        args_yaml = _inject_coord_type_into_args_yaml(
            args_yaml,
            None,
            dft_settings=_child_dft_settings,
        )
        if args_yaml is not None and args_yaml != prior_args_yaml:
            session.resources.add(lambda p=args_yaml: p.unlink(missing_ok=True))

    # Stage 1b: ML-region definition (copy first pocket) and mm_parm on the first full input
    _echo_section("====== [all] Stage 1b — ML/MM preparation — ML region + parm7 ======")
    first_pocket = pocket_outputs[0]
    first_full_input = extract_inputs[0]
    pocket_for_ml_region = first_pocket
    pdb_for_mm_parm = first_full_input

    # ML region definition: use --model-pdb if provided, otherwise generate from pocket.
    # When extraction was skipped + detect-layer, the "pocket" is the whole input, so
    # write only the B≈0 ML atoms — otherwise ml_region.pdb is the full system and a
    # downstream stage that cannot read B-factors would treat the full input as
    # the ML region and produce an invalid electron count.
    if model_pdb_override is not None:
        model_pdb_source = model_pdb_override.resolve()
        # Safeguard (a): when detect-layer is active, an override --model-pdb should be an
        # ML-only region (B≈0 atoms only). If it is instead a FULL layered system (B≈0 ML
        # atoms alongside MovableMM=10 / FrozenMM=20 atoms), downstream ML-region checks
        # count the ENTIRE system (huge sum_Z → electron-count error). Warn, then
        # materialize the link-free public selection copy below.
        if detect_layer:
            _layers = _summarize_existing_bfactor_layers(model_pdb_source)
            if _layers.get("ml", 0) > 0 and (_layers.get("movable", 0) + _layers.get("frozen", 0)) > 0:
                _echo(
                    f"[all] WARNING: --model-pdb {model_pdb_source} looks like a full layered system "
                    f"(ML={_layers['ml']}, MovableMM={_layers['movable']}, FrozenMM={_layers['frozen']}); "
                    f"downstream ML-region checks will count the ENTIRE system. Pass an ML-only PDB "
                    f"(B≈0 atoms only) as --model-pdb, or omit --model-pdb to auto-generate one."
                )
        ml_region_pdb = _write_ml_region_definition(
            model_pdb_source,
            preparation_out_dir / "ml_region.pdb",
        )
        _echo_detail(
            f"[all] ML region selection (--model-pdb {model_pdb_source}) → "
            f"{_shown_path(ml_region_pdb)}{_ml_region_summary_suffix(ml_region_pdb)}"
        )
    else:
        ml_region_pdb = None
        if skip_extract and detect_layer:
            ml_region_pdb = _write_bfactor_ml_subset(
                pocket_for_ml_region, preparation_out_dir / "ml_region.pdb"
            )
            if ml_region_pdb is not None:
                _echo_detail(f"[all] ML region definition (B≈0 subset from layered input) → {_shown_path(ml_region_pdb)}{_ml_region_summary_suffix(ml_region_pdb)}")
        if ml_region_pdb is None:
            ml_region_pdb = _write_ml_region_definition(
                pocket_for_ml_region, preparation_out_dir / "ml_region.pdb",
                internal_ids=skip_extract and coordinate_template_for(first_full_input) is not None,
            )  # reusable deliverable (--model-pdb input for follow-up runs)
            _echo_detail(f"[all] ML region definition → {_shown_path(ml_region_pdb)}{_ml_region_summary_suffix(ml_region_pdb)}")

    # An explicit ML region also defines the one of the scan and the path stages,
    # and so does the extracted one when the stages do not read the B-factor layers.
    _stages_read_layers = detect_layer and _resolved_calc_values.get("movable_cutoff") is None
    model_pdb_args = (
        [] if model_pdb_override is None and _stages_read_layers
        else ["--model-pdb", str(ml_region_pdb)]
    )

    _resolve_all_ml_region(first_full_input, ml_region_pdb, work_dir)

    # mm_parm: use --parm if provided, otherwise run tleap
    if parm7_override is not None:
        real_parm7_path = parm7_override.resolve()
        _echo_detail(f"[all] parm7 (--parm override) → {real_parm7_path}")
    elif resuming:
        # Reuse the parm7 the completed MEP was computed with instead of
        # rebuilding it: a rebuilt parm7 need not reproduce its ligand charges
        # bit for bit. Inputs and mm-parm options are checked through the
        # resume identity; the saved file is checked against its recorded hash.
        real_parm7_path = (
            out_dir / "mm_parm" / f"{_original_input_paths[0].stem}.parm7"
        ).resolve()
        _recorded_identity = (previous_root_summary or {}).get("resume_identity")
        _recorded_request = (
            _recorded_identity.get("path_request")
            if isinstance(_recorded_identity, dict)
            else None
        )
        _recorded_parm7_sha = (
            _recorded_request.get("parm7_sha256")
            if isinstance(_recorded_request, dict)
            else None
        )
        if not real_parm7_path.is_file() or (
            _recorded_parm7_sha is not None
            and parm7_content_sha256(real_parm7_path) != _recorded_parm7_sha
        ):
            raise click.ClickException(
                f"Saved parm7 does not match the completed MEP: {real_parm7_path}"
            )
        _echo_detail(f"[all] parm7 (saved by the completed MEP) → {real_parm7_path}")
    else:
        _echo_detail(f"[all] mm_parm source PDB → {pdb_for_mm_parm}")
        mm_dir = preparation_out_dir / "mm_parm"  # reusable deliverable (parm7/rst7 = --parm input for follow-up runs)
        missing_ambertools = _missing_ambertools_commands(
            _ambertools_command_paths()
        )
        if missing_ambertools:
            raise click.ClickException(
                "[preflight] Missing required command(s) for mm_parm "
                f"(AmberTools): {', '.join(missing_ambertools)}. "
                "Install them in the active environment or make them available "
                "on PATH."
            )
        real_parm7_path, real_rst7_path = _build_mm_parm7(
            pdb=pdb_for_mm_parm,
            ligand_charge_expr=ligand_charge,
            ligand_mult_expr=mm_ligand_mult,
            out_dir=mm_dir,
            ff_set=mm_ff_set,
            add_ter=mm_add_ter,
            keep_temp=mm_keep_temp,
            auto_disulfide=mm_auto_disulfide,
            # Public name follows the user's input, not the element-repair copy.
            name=_original_input_paths[0].stem,
            total_charge_shares=_mm_total_charge_shares(
                ligand_charge,
                ex_res.get("charge_summary")
                if not skip_extract and model_pdb_override is None
                else None,
                ml_region_pdb,
                modified_residue or "",
            ),
        )
        _echo_detail(f"[all] mm_parm outputs → parm7: {real_parm7_path.name}, rst7: {real_rst7_path.name}")

    # Write both model systems before any ML backend is loaded. The ML selection
    # is link-free; link H atoms are generated exclusively from parm7 bonds that
    # cross the ML/MM boundary.
    from mlmm.workflows.dft import (
        DFT_RESULT_SETTINGS_KEY,
        _prepare_ml_region_workspace,
        write_ml_region_pdb_pair,
        write_ml_region_xyz_pair,
    )

    structure_calc_cfg = resolved_calc_template.materialize()
    structure_calc_cfg.update(
        {
            "model_charge": int(q_int),
            "model_mult": int(spin),
        }
    )
    region_workspace = _prepare_ml_region_workspace(
        input_pdb=pdb_for_mm_parm,
        coordinate_path=(
            _prepared_all_inputs[0].geom_path
            if _prepared_all_inputs[0].geom_path.suffix.lower() == ".xyz"
            else None
        ),
        real_parm7=real_parm7_path,
        model_pdb=ml_region_pdb,
        link_mlmm=structure_calc_cfg.get("link_mlmm"),
        link_atom_method=str(
            structure_calc_cfg.get("link_atom_method") or "scaled"
        ).lower(),
        use_cmap=bool(structure_calc_cfg.get("use_cmap", True)),
        calc_kwargs=structure_calc_cfg,
    )
    try:
        ml_without_link, ml_with_link = write_ml_region_xyz_pair(
            region_workspace,
            preparation_out_dir,
        )
        n_model_atoms = len(region_workspace.atoms_model)
        n_link_atoms = len(region_workspace.link_pairs)
        link_source = (
            "manual link_mlmm"
            if structure_calc_cfg.get("link_mlmm") is not None
            else "parm7 boundary bonds"
        )
        _echo_detail(
            f"[all] ML structure without link H ({n_model_atoms} atoms) → "
            f"{_shown_path(ml_without_link)}"
        )
        _echo_detail(
            f"[all] ML structure with link H ({n_model_atoms} + {n_link_atoms}; "
            f"links from {link_source}) → {_shown_path(ml_with_link)}"
        )
        if _original_input_paths[0].suffix.lower() == ".pdb":
            ml_without_link_pdb, ml_with_link_pdb = write_ml_region_pdb_pair(
                region_workspace,
                preparation_out_dir,
                xyz_paths=(ml_without_link, ml_with_link),
                source_template=coordinate_template_for(pdb_for_mm_parm),
            )
            _echo_detail(
                "[all] PDB companions for the two ML structures → "
                f"{_shown_path(ml_without_link_pdb)}, {_shown_path(ml_with_link_pdb)}"
            )
        if region_workspace.link_pairs:
            _echo_detail(
                "[all] Link-H boundary pairs (1-based full-system parm7 ML-MM): "
                + ", ".join(
                    f"{ml_idx}-{mm_idx}"
                    for ml_idx, mm_idx in region_workspace.link_pairs
                )
            )
    finally:
        region_workspace.cleanup()

    # define-layer: assign 3-layer B-factors to each full-system PDB
    _echo_section("====== [all] Stage 1c — define-layer — assign 3-layer B-factors to full-system PDBs ======")
    layered_dir = preparation_out_dir / "layered"  # deliverable (B-factor-layered PDBs for inspection / reuse)
    ensure_dir(layered_dir)
    layer_source_dir = work_dir / "layer_sources"
    layered_inputs: List[Path] = []

    def _coordinate_layer_source(full_path: Path, index: int) -> Path:
        """Return a PDB with this endpoint's coordinates and shared metadata."""
        if full_path.suffix.lower() == ".pdb":
            return full_path
        if ref_pdb_for_topology is None:
            raise click.ClickException(
                f"[all] {full_path.name} requires --ref-pdb for layer assignment."
            )
        ensure_dir(layer_source_dir)
        source_pdb = layer_source_dir / f"endpoint_{index + 1:02d}.pdb"
        convert_xyz_to_pdb(full_path, ref_pdb_for_topology, source_pdb)
        return source_pdb

    # With extraction skipped, honor input B-factors only when every atom in
    # every input PDB carries valid 3-layer landmark values (0/10/20).
    # Ordinary crystallographic B-factors (e.g. >= 15) must run define-layer
    # so pre-alignment does not misclassify them as FrozenMM=20.
    _input_layer_counts: List[Dict[str, int]] = []
    if skip_extract and detect_layer:
        for idx, full_pdb in enumerate(extract_inputs):
            pdb_for_layer = _coordinate_layer_source(full_pdb, idx)
            _input_layer_counts.append(
                _summarize_existing_bfactor_layers(pdb_for_layer)
            )
    _all_inputs_have_bfactor_layers = bool(_input_layer_counts) and all(
        c["other"] == 0 and (c["ml"] + c["movable"] + c["frozen"]) > 0
        for c in _input_layer_counts
    )
    honor_input_bfactors = bool(
        skip_extract and detect_layer and _all_inputs_have_bfactor_layers
    )
    if skip_extract and detect_layer and not _all_inputs_have_bfactor_layers:
        _echo_detail(
            "[all] Input PDB B-factors are not layer-encoded (0/10/20 only); "
            "running define-layer automatically."
        )
    if honor_input_bfactors:
        _echo_detail(
            "[all] Extraction skipped and --detect-layer is on; honoring input PDB "
            "B-factor layer encoding (ML=0/MovableMM=10/FrozenMM=20)."
        )
        for idx, full_pdb in enumerate(extract_inputs):
            pdb_for_layer = _coordinate_layer_source(full_pdb, idx)
            counts = _summarize_existing_bfactor_layers(pdb_for_layer)
            _echo_detail(
                f"[all] define-layer [{idx}]: {full_pdb.name} (input B-factor layers honored)  "
                f"(ML={counts['ml']}, MovableMM={counts['movable']}, FrozenMM={counts['frozen']})"
            )
            layered_inputs.append(pdb_for_layer)
    else:
        layer_sources = [
            _coordinate_layer_source(full_pdb, idx)
            for idx, full_pdb in enumerate(extract_inputs)
        ]
        layer_stems = [source.stem for source in layer_sources]
        for idx, (full_pdb, pdb_for_layer) in enumerate(
            zip(extract_inputs, layer_sources)
        ):
            # When --ref-pdb is given and input is not PDB, use ref_pdb for define-layer
            suffix = (
                f"_{idx + 1:02d}"
                if layer_stems.count(pdb_for_layer.stem) > 1
                else ""
            )
            out_layered = (
                layered_dir / f"{pdb_for_layer.stem}{suffix}_layered.pdb"
            )
            try:
                layer_info = _define_layers(
                    input_pdb=pdb_for_layer,
                    output_pdb=out_layered,
                    model_pdb=ml_region_pdb,
                )
                _echo_detail(f"[all] define-layer [{idx}]: {full_pdb.name} → {out_layered.name}  "
                             f"(ML={len(layer_info.get('ml_indices', []))}, "
                             f"MovableMM={len(layer_info.get('movable_mm_indices', []))}, "
                             f"FrozenMM={len(layer_info.get('frozen_indices', []))})")
                layered_inputs.append(out_layered)
            except Exception as e:
                _echo(f"[all] WARNING: define-layer failed for {full_pdb.name}: {e}", err=True)
                _echo("[all] Falling back to original PDB (no B-factor layers).", err=True)
                layered_inputs.append(full_pdb)

    _layer_summary_counts = _summarize_existing_bfactor_layers(layered_inputs[0])

    _resume_path_request = {
        "center": None if center_spec is None else str(center_spec),
        "radius": float(radius),
        "radius_het2het": float(radius_het2het),
        "include_h2o": bool(include_h2o),
        "exclude_backbone": bool(exclude_backbone),
        "add_linkh": bool(add_linkh),
        "selected_resn": str(selected_resn or ""),
        "modified_residue": str(modified_residue or ""),
        # Recorded only when the rule selects the model, so that runs saved without these keys
        # still resume.
        **({"selection": selection, "max_atoms": int(max_atoms), "min_atoms": int(min_atoms)}
           if selection == "rule" and center_spec is not None else {}),
        "ligand_charge": None if ligand_charge is None else str(ligand_charge),
        "parm7_sha256": parm7_content_sha256(real_parm7_path),
        "model_region_sha256": file_sha256(ml_region_pdb),
        "layered_input_sha256": [file_sha256(path) for path in layered_inputs],
        "mm_ff_set": str(mm_ff_set),
        "mm_add_ter": bool(mm_add_ter),
        "mm_auto_disulfide": bool(mm_auto_disulfide),
        "mm_ligand_mult": None if mm_ligand_mult is None else str(mm_ligand_mult),
        "detect_layer": bool(detect_layer),
        "freeze_atoms": [int(value) for value in effective_freeze_atoms],
        "scan_lists": [str(value) for value in scan_lists_raw],
        "scan_one_based": True if scan_one_based is None else bool(scan_one_based),
        "scan_max_step_size": scan_max_step_size,
        "scan_bias_k": scan_bias_k,
        "scan_relax_max_cycles": scan_relax_max_cycles,
        "scan_preopt": scan_preopt_override,
        "scan_endopt": scan_endopt_override,
        "refine_path": bool(refine_path),
        "mep_mode": str(mep_mode_kind),
        "dmf_backend": str(dmf_backend_effective),
        "max_nodes": int(max_nodes),
        "max_depth": max_depth,
        "gsm_param": gsm_param,
        "max_cycles_gsm": max_cycles_gsm,
        "max_cycles_dmf": max_cycles_dmf,
        "climb": bool(climb),
        "opt_mode": str(opt_mode_norm),
        "preopt": bool(pre_opt),
        "thresh": thresh,
        "thresh_gsm": thresh_gsm,
        "thresh_dmf": thresh_dmf,
        "coord_type": None if cli_coord_type is None else str(cli_coord_type),
        "config_sha256": None if config_yaml is None else file_sha256(config_yaml),
    }
    _resume_calculator_identity = {
        key: deepcopy(_resolved_provenance.get(key))
        for key in (
            "mlip_backend", "mlip_model", "mlip_task", "mlip_precision",
            "primary_method", "dft_settings",
            "embedding_policy",
        )
        if key in _resolved_provenance
    }
    _resume_calculator_identity.update(
        {
            "embedcharge": bool(embedcharge),
            "embedcharge_cutoff": embedcharge_cutoff,
            "link_atom_method": _resolved_calc_values.get("link_atom_method"),
            "mm_backend": _resolved_calc_values.get("mm_backend"),
            "use_cmap": _resolved_calc_values.get("use_cmap"),
        }
    )
    if _resolved_calc_values.get("openmm_cpu_fp64"):
        _resume_calculator_identity["openmm_cpu_fp64"] = True
    if _resolved_calc_values.get("calc_file"):
        _custom_source = Path(_resolved_calc_values["calc_file"]).expanduser().resolve()
        _resume_calculator_identity["calc_file"] = {
            "path": str(_custom_source),
            "sha256": file_sha256(_custom_source),
        }
    resume_identity = build_resume_identity(
        inputs=_original_input_paths,
        ref_pdb=_original_ref_pdb_cli,
        pipeline_mode="path-search" if refine_path else "path-opt",
        path_request=_resume_path_request,
        calculator_identity=_resume_calculator_identity,
        charge=q_int,
        spin=spin,
    )

    if resuming:
        assert previous_manifest_payload is not None
        assert previous_root_summary is not None
        prior_segments = previous_root_summary.get("segments") or []
        available_indices = [
            int(item.get("index", 0) or 0)
            for item in prior_segments
            if isinstance(item, dict)
        ]
        if resume:
            reactive_indices = [
                int(item["index"]) for item in prior_segments if _is_reactive_segment(item)
            ]
            resume_segment = next_resume_segment(previous_root_summary, reactive_indices)
        validate_resume_identity(
            previous_root_summary.get("resume_identity"),
            resume_identity,
            segment=None if resume else int(resume_segment),
            available_segments=available_indices,
        )
        # The kept segments were post-processed at the saved run's precision.
        validate_resume_post_precision(
            previous_root_summary,
            (
                _resolved_provenance.get("mlip_precision")
                if mlip_backend_resolved == "dft"
                else mlip_precision_post_resolved
            ),
            segment=int(resume_segment),
        )

        recorded_path_request = previous_root_summary["resume_identity"][
            "path_request"
        ]
        saved_model_region = out_dir / "ml_region.pdb"
        if (
            not saved_model_region.is_file()
            or file_sha256(saved_model_region)
            != recorded_path_request["model_region_sha256"]
        ):
            raise click.ClickException(
                f"Saved ML-region file does not match the completed MEP: "
                f"{saved_model_region}"
            )
        saved_layered_inputs: List[Path] = []
        for generated, expected_digest in zip(
            layered_inputs,
            recorded_path_request["layered_input_sha256"],
            strict=True,
        ):
            generated_resolved = generated.resolve()
            saved = (
                out_dir / "layered" / generated.name
                if generated_resolved.is_relative_to(preparation_out_dir)
                else generated_resolved
            )
            if not saved.is_file() or file_sha256(saved) != expected_digest:
                raise click.ClickException(
                    f"Saved layered input does not match the completed MEP: {saved}"
                )
            # The saved copy has the same content; keep the mmCIF template of the regenerated input.
            template = coordinate_template_for(generated_resolved)
            if template is not None and coordinate_template_for(saved) is None:
                register_coordinate_template(saved, template)
            saved_layered_inputs.append(saved.resolve())
        # The saved parm7 is already in use (checked where the parm7 is chosen).
        ml_region_pdb = saved_model_region.resolve()
        layered_inputs = saved_layered_inputs
        _layer_summary_counts = _summarize_existing_bfactor_layers(layered_inputs[0])

        produced = previous_manifest_payload["produced"]
        source_prefixes = (
            "path.hei.", "path.hei_ref.", "path.hei_gjf.", "path.mep.",
        )
        for artifact_key, entry in produced.items():
            keep_source = (
                artifact_key == "path.summary"
                or artifact_key.startswith(source_prefixes)
                or (
                    artifact_key.startswith("path.segment.")
                    and artifact_key.endswith(".endpoint_trajectory")
                )
            )
            artifact_path = Path(entry["path"])
            keep_public = (
                artifact_key.startswith("output.public.")
                and retained_public_artifact(
                    artifact_path,
                    out_dir=out_dir,
                    resume_segment=int(resume_segment),
                )
            )
            if not (keep_source or keep_public):
                continue
            manifest.adopt_existing(
                artifact_key,
                artifact_path,
                sha256_expected=entry["stamp"]["sha256"],
            )
        if "path.summary" not in manifest.produced:
            raise click.ClickException(
                "The saved run manifest does not contain the path summary required for resume."
            )
        selected_hei_key = f"path.hei.{int(resume_segment):02d}"
        if (
            (not resume or int(resume_segment) in reactive_indices)
            and selected_hei_key not in manifest.produced
        ):
            raise click.ClickException(
                f"The saved MEP has no verified HEI artifact for segment "
                f"{int(resume_segment):02d}."
            )
        saved_mep = out_dir / "mep_trj.xyz"
        if not saved_mep.is_file():
            raise click.ClickException(
                f"The saved MEP trajectory required for resume is missing: {saved_mep}"
            )
        _publish_root_summary(resume_checkpoint(previous_root_summary, int(resume_segment)))
        ctx.meta["all_summary_generation"] = (out_dir / "summary.json", manifest.run_id)
        invalidate_from_segment(out_dir, int(resume_segment))
        for _public_name in (
            "summary.log", "summary.json", "irc_plot_all.png",
            "energy_diagram_MLIP_all.png", "energy_diagram_G_MLIP_all.png",
            "energy_diagram_DFT_all.png",
            "energy_diagram_G_DFT_plus_MLIP_all.png",
        ):
            _declare_public_output(manifest, out_dir, out_dir / _public_name)
        _persist_run_manifest(manifest, out_dir)
        _echo(
            f"[all] Reusing the verified MEP and resuming post-processing at "
            f"segment {int(resume_segment):02d}.",
            narrative=True,
        )

    # Retire the old output name only after locking and validating the run.
    (out_dir / "mep.pdb").unlink(missing_ok=True)

    # With --embedcharge-cutoff, every stage measures the cutoff on one
    # structure (--ref-pdb, else the first input) and embeds the same charges.
    if embedcharge and embedcharge_cutoff is not None and layered_inputs:
        _embedcharge_reference = (ref_pdb_for_topology or Path(layered_inputs[0])).resolve()
        args_yaml = _inject_embedcharge_reference(args_yaml, _embedcharge_reference)
        session.resources.add(lambda p=args_yaml: p.unlink(missing_ok=True))
        resolved_calc_template = _ResolvedCalculatorTemplate.from_mapping(
            {**resolved_calc_template.materialize(), "embedcharge_reference": str(_embedcharge_reference)}
        )
        _echo(f"[all] --embedcharge-cutoff is measured on {_embedcharge_reference}")

    # TSOPT, IRC, endpoint optimization and freq use --precision-post; unset,
    # they share resolved_calc_template.
    resolved_calc_template_post = _post_stage_calc_template(
        resolved_calc_template, precision_post
    )

    def _post_process_segment(
        record: Optional[Dict[str, Any]],
        *,
        seg_idx: int,
        seg_dir: Path,
        seg_tag: Optional[str],
        ts_start: Path,
        ts_start_xyz: Optional[Path],
        ref_pdb: Optional[Path],
        irc_model_pdb: Path,
        struct_template: Path,
        segment_tsopt_overrides: Dict[str, Any],
        freq_root: Path,
        dft_root: Path,
    ) -> Dict[str, Any]:
        """Post-process one reactive segment: TS optimization, IRC, endpoint
        optimization, then the requested thermochemistry and DFT stages.

        A MEP segment passes its ``seg_tag`` and fills its ``post_segments``
        entry ``record`` in place. The TS-only route is the same path for one
        segment without a MEP: ``seg_tag`` and ``record`` are None, the IRC
        endpoints are ordered by energy instead of against the MEP, and the
        caller builds its own record from the returned values.

        Returns the stage values with ``status``: ``"stopped_before_irc"``
        (the TS optimization does not allow IRC), ``"endpoint_failed"`` (an
        endpoint optimization raised; the calculator is already released) or
        ``"done"``. With ``"done"``, ``endpoint_stop`` is the stop record when
        an endpoint optimization did not converge and freq and DFT were
        skipped, otherwise None.
        """
        ts_only = seg_tag is None
        ts_label = "TS" if ts_only else f"TS{seg_idx}"
        stage_label = "Single TSOPT" if ts_only else f"Segment {seg_idx:02d}"
        where = "in TSOPT-only mode" if ts_only else f"for segment {seg_idx:02d}"
        post: Dict[str, Any] = {}

        ts_pdb, ts_xyz, g_ts = _run_tsopt_on_hei(
            ts_start,
            q_int,
            spin,
            real_parm7_path,
            ml_region_pdb,
            detect_layer,
            args_yaml,
            seg_dir,
            tsopt_opt_mode_default,
            resolved_calc_template=resolved_calc_template_post,
            precision=precision_post,
            overrides=segment_tsopt_overrides,
            backend=backend,
            embedcharge=embedcharge,
            embedcharge_cutoff=embedcharge_cutoff,
            embedcharge_explicit=embedcharge_explicit,
            link_atom_method=link_atom_method,
            mm_backend=mm_backend,
            openmm_cpu_fp64=openmm_cpu_fp64,
            use_cmap=use_cmap,
            ref_pdb=ref_pdb,
            start_xyz=ts_start_xyz,
        )

        tsopt_payload = dict(getattr(g_ts, "_tsopt_result", {}) or {})
        tsopt_decision = dict(
            getattr(g_ts, "_tsopt_continuation", {})
            or _tsopt_continuation_decision(
                tsopt_payload,
                skip_final_freq=bool(
                    segment_tsopt_overrides.get("skip_final_freq", False)
                ),
            )
        )
        tsopt_result_path = getattr(g_ts, "_tsopt_result_path", None)
        tsopt_record: Dict[str, Any] = {
            **tsopt_decision,
            **_tsopt_result_validity(tsopt_payload, g_ts, ts_pdb),
            "result_json": (
                None if tsopt_result_path is None else str(tsopt_result_path)
            ),
            "final_structure": str(ts_pdb),
            **_tsopt_summary_metadata(tsopt_payload),
        }
        post.update(
            g_ts=g_ts,
            tsopt_payload=tsopt_payload,
            tsopt_decision=tsopt_decision,
            tsopt_record=tsopt_record,
        )

        if not bool(tsopt_decision.get("continue_irc")):
            if not ts_only and tsopt_decision.get("n_imaginary_modes") == 0:
                _echo(
                    "[all] The TS candidate appears to have moved away from the saddle point "
                    "(n_imag=0). Try rerunning the MEP search with --max-nodes 50 or higher "
                    "to improve the path resolution near the HEI.",
                    err=True,
                )
            post["status"] = "stopped_before_irc"
            return post

        reaction_mode_fallback = bool(tsopt_decision.get("reaction_mode_fallback"))
        reaction_mode_source = (
            tsopt_decision.get("reaction_mode_source") or "unspecified"
        )
        if reaction_mode_fallback:
            _echo(
                "[all] WARNING: reference-aligned negative-mode selection was "
                "unavailable or invalid; IRC falls back to exact-PHVA root 0. "
                "Reaction-mode identity is unverified "
                f"({tsopt_decision.get('reaction_mode_fallback_reason')}).",
                err=True,
            )
        if int(tsopt_decision.get("n_imaginary_modes") or 0) > 1:
            mode_identity = (
                (
                    "aligned with the supplied reference direction"
                    if ts_only
                    else "aligned with the MEP/reference direction"
                )
                if not reaction_mode_fallback
                and reaction_mode_source == "mep-reference-overlap"
                else f"selected by {reaction_mode_source}"
            )
            _echo(
                "[all] WARNING: continuing diagnostic IRC from a numerically "
                "converged higher-order saddle using negative exact-PHVA mode "
                f"{tsopt_decision.get('reaction_mode_index')} {mode_identity}; "
                "this is not first-order TS certification.",
                err=True,
            )

        # Use the manifest-verified XYZ that supplied the displayed MEP PDB.
        mep_key = f"path.mep.{seg_idx:02d}.trajectory"
        endpoint_trajectory = (
            manifest.path(mep_key) if not ts_only and mep_key in manifest.produced else None
        )
        irc_res = _irc_and_match(seg_idx=seg_idx,
                                 seg_dir=seg_dir,
                                 endpoint_trajectory=endpoint_trajectory,
                                 expects_mep_endpoints=not ts_only,
                                 ref_pdb_for_seg=ts_pdb,
                                 seg_pocket_pdb=irc_model_pdb,
                                 g_ts=g_ts,
                                 q_int=q_int,
                                 spin=spin,
                                 resolved_calc_template=resolved_calc_template_post,
                                 precision=precision_post,
                                 ts_xyz_path=ts_xyz,
                                 real_parm7=real_parm7_path,
                                 model_pdb=ml_region_pdb,
                                 detect_layer=detect_layer,
                                 backend=backend,
                                 embedcharge=embedcharge,
                                 embedcharge_cutoff=embedcharge_cutoff,
                                 embedcharge_explicit=embedcharge_explicit,
                                 link_atom_method=link_atom_method,
                                 mm_backend=mm_backend,
                                 openmm_cpu_fp64=openmm_cpu_fp64,
                                 use_cmap=use_cmap,
                                 irc_step_size=irc_step_size,
                                 irc_max_cycles=irc_max_cycles,
                                 irc_never_stop=irc_never_stop,
                                 irc_root=tsopt_decision.get("reaction_mode_index"),
                                 session=session,
                                 args_yaml=args_yaml,
                                 manifest=manifest,
                                 artifact_prefix=f"post.{seg_idx:02d}.irc",
                                 public_root=out_dir,
                                 hessian_calc_mode=hessian_calc_mode,
                                 hess_device=hess_device_forward,
                                 bond_cfg=_bond_cfg_shared)
        _persist_run_manifest(manifest, out_dir)
        gL = irc_res["left_min_geom"]
        gR = irc_res["right_min_geom"]
        gT = irc_res["ts_geom"]
        calculator_lease = irc_res.get("calculator_lease")
        irc_plot_path = irc_res.get("irc_plot")
        irc_trj_path = irc_res.get("irc_trj")
        if irc_trj_path:
            try:
                irc_trj_for_all.append((Path(irc_trj_path), bool(irc_res.get("reverse_irc", False))))
            except Exception:
                logger.debug("Failed to append IRC trajectory path", exc_info=True)

        if ts_only:
            eL = float(gL.energy)
            eR_raw = float(gR.energy)
            # Set provisional roles for endpoint optimization and diagnostics.
            flipped = eL < eR_raw
            g_react_irc, g_prod_irc = (gR, gL) if flipped else (gL, gR)
            endpoint_assignment = {
                "policy": "higher_energy_endpoint_as_reactant",
                "chemical_direction_known": False,
                "left_role": "reactant" if eL >= eR_raw else "product",
                "right_role": "product" if eL >= eR_raw else "reactant",
                "left_energy_hartree": float(eL),
                "right_energy_hartree": float(eR_raw),
                "tie_rule": "on equal energy (eL == eR) the left endpoint is the reactant",
                "connectivity_validated": (
                    (irc_res.get("endpoint_assignment") or {}).get(
                        "connectivity_validated"
                    )
                ),
            }
            if (
                flipped
                and plot_enabled()
                and irc_trj_path
                and Path(irc_trj_path).is_file()
                and irc_plot_path
            ):
                _merge_irc_trajectories_to_single_plot(
                    [(Path(irc_trj_path), True)], Path(irc_plot_path)
                )
        else:
            # _irc_and_match already oriented left/right to the MEP endpoints;
            # ``reverse_irc`` records that the IRC direction was swapped.
            flipped = bool(irc_res.get("reverse_irc", False))
            g_react_irc, g_prod_irc = gL, gR
            endpoint_assignment = irc_res.get("endpoint_assignment")
        post.update(
            irc_res=irc_res,
            irc_plot_path=irc_plot_path,
            irc_trj_path=irc_trj_path,
            endpoint_assignment=endpoint_assignment,
        )

        # Save IRC endpoints (XYZ primary), run endpoint-opt, then save optimized structures
        struct_dir = seg_dir / "structures"
        ensure_dir(struct_dir)
        x_react_irc, p_react_irc = _save_single_geom_for_tools(g_react_irc, struct_template, struct_dir, "reactant_irc")
        xT, pT = _save_single_geom_for_tools(gT, struct_template, struct_dir, "ts")
        x_prod_irc, p_prod_irc = _save_single_geom_for_tools(g_prod_irc, struct_template, struct_dir, "product_irc")

        scf_checkpoints: Dict[str, Path] = {}
        working_scf_checkpoint = irc_res.get("scf_checkpoint")
        if working_scf_checkpoint is not None and calculator_lease is not None:
            for role, geometry_path in (("R", x_react_irc), ("P", x_prod_irc)):
                scf_checkpoints[role] = _save_role_scf_checkpoint(
                    calculator_lease.calculator,
                    geometry_path,
                    seg_dir / "_work" / "dft_scf" / f"{role}.chk",
                    manifest=manifest,
                    key=f"post.{seg_idx:02d}.scf_checkpoint.{role}",
                )
            scf_checkpoints["TS"] = Path(working_scf_checkpoint)

        if calculator_lease is not None and working_scf_checkpoint is None:
            calculator_lease.release()

        endpoint_opt_dir = seg_dir / "endpoint_opt"
        ensure_dir(endpoint_opt_dir)
        endpoint_failures: Dict[str, Any] = {}

        # Map the IRC left/right (forward/backward) Hessians to R/P.
        from mlmm.io.hessian_cache import (
            clear as _clear_hess_cache,
            discard as _hess_discard,
            load as _hess_load,
            store as _hess_store,
        )
        react_hk, prod_hk = (
            ("irc_right", "irc_left") if flipped else ("irc_left", "irc_right")
        )
        endpoint_prefix = "" if ts_only else f"seg_{seg_idx:02d}_"
        optimized: Dict[str, Tuple[Any, Optional[bool], Dict[str, Any]]] = {}
        endpoint_opt_start = time.perf_counter()
        for state, role, g_irc, p_irc, x_irc, hess_key in (
            ("reactant", "R", g_react_irc, p_react_irc, x_react_irc, react_hk),
            ("product", "P", g_prod_irc, p_prod_irc, x_prod_irc, prod_hk),
        ):
            _hess_discard("irc_endpoint")
            _c = _hess_load(hess_key)
            if _c:
                _hess_store("irc_endpoint", _c["hessian"], active_dofs=_c.get("active_dofs"), meta=_c.get("meta"), identity=_c.get("identity"))
            # Fail-closed endpoint-opt convergence (None if the opt could not run).
            g_opt = g_irc
            opt_conv: Optional[bool] = None
            opt_outcome: Dict[str, Any] = {}
            try:
                g_opt, _, opt_conv = _run_opt_for_state(
                    p_irc, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                    endpoint_opt_dir / role, args_yaml, endpoint_opt_mode_default,
                    resolved_calc_template=resolved_calc_template_post,
                    precision=precision_post,
                    convert_files=post_convert_files_forward,
                    dump=dump,
                    backend=backend,
                    embedcharge=embedcharge,
                    embedcharge_cutoff=embedcharge_cutoff,
                    embedcharge_explicit=embedcharge_explicit,
                    link_atom_method=link_atom_method,
                    mm_backend=mm_backend,
                    openmm_cpu_fp64=openmm_cpu_fp64,
                    use_cmap=use_cmap,
                    thresh=post_thresh_forward,
                    print_every=print_every_override,
                    reject_uphill=_reject_uphill_eff,
                    stop_plateau=_stop_plateau_eff,
                    stop_plateau_thresh=stop_plateau_thresh,
                    stop_plateau_window=stop_plateau_window,
                    xyz_path=x_irc,
                    scf_checkpoint=scf_checkpoints.get(role),
                    outcome=opt_outcome,
                    topology_pdb=getattr(gT, "_tsopt_topology_pdb", None),
                    tag=f"{endpoint_prefix}{state}",
                    hess_device=hess_device_forward,
                    quadmac=quadmac,
                )
            except Exception as e:
                _echo(
                    f"[post] WARNING: {state.capitalize()} endpoint optimization failed {where}: {e}",
                    err=True,
                )
                opt_conv = None
                opt_outcome.update(
                    {
                        "optimization_status": "error",
                        "converged": None,
                        "error_type": type(e).__name__,
                        "error": str(e),
                    }
                )
                endpoint_failures[state] = {
                    "error_type": type(e).__name__, "error": str(e),
                }
            optimized[state] = (g_opt, opt_conv, opt_outcome)
        _echo(format_elapsed("[time] Elapsed Time for Endpoint Opt", endpoint_opt_start), detail=True)
        g_react, react_conv, react_outcome = optimized["reactant"]
        g_prod, prod_conv, prod_outcome = optimized["product"]

        if ts_only and react_conv is True and prod_conv is True:
            eL, eR = (float(g_react.energy), float(g_prod.energy))
            if flipped:
                eL, eR = eR, eL
            optimized_flipped = eL < eR
            if flipped != optimized_flipped:
                g_react, g_prod = g_prod, g_react
                react_outcome, prod_outcome = prod_outcome, react_outcome
                role_outputs = [
                    (x_react_irc, x_prod_irc),
                    (p_react_irc, p_prod_irc),
                    (p_react_irc.with_suffix(".cif"), p_prod_irc.with_suffix(".cif")),
                    (struct_dir / "reactant_irc_trj.xyz", struct_dir / "product_irc_trj.xyz"),
                ]
                if dump:
                    role_outputs.append((endpoint_opt_dir / "R", endpoint_opt_dir / "P"))
                with tempfile.TemporaryDirectory(dir=struct_dir) as swap_dir:
                    for reactant_path, product_path in role_outputs:
                        if reactant_path.exists() and product_path.exists():
                            temporary = Path(swap_dir) / reactant_path.name
                            reactant_path.rename(temporary)
                            product_path.rename(reactant_path)
                            temporary.rename(product_path)
            flipped = optimized_flipped
            endpoint_assignment.update(
                left_role="product" if flipped else "reactant",
                right_role="reactant" if flipped else "product",
                left_energy_hartree=eL,
                right_energy_hartree=eR,
            )
        post.update(
            react_conv=react_conv,
            prod_conv=prod_conv,
            react_outcome=react_outcome,
            prod_outcome=prod_outcome,
        )

        if endpoint_failures:
            # The parent's IRC input is not the failed child's terminal iterate.
            for state, irc_path, child_dir in (
                ("reactant", x_react_irc, endpoint_opt_dir / "R"),
                ("product", x_prod_irc, endpoint_opt_dir / "P"),
            ):
                if state in endpoint_failures:
                    endpoint_failures[state].update({
                        "irc_structure": str(irc_path),
                        "geometry_role": "parent_irc_input_not_child_iterate",
                        "child_work_dir": str(child_dir),
                    })
            endpoint_stop = {
                "stage": "endpoint_opt", "segment": seg_idx,
                "reason": "endpoint_execution_failed", "failures": endpoint_failures,
                "diagnostic_dir": str(endpoint_opt_dir), "ts_structure": str(pT),
            }
            commit_json_exact(endpoint_opt_dir / "failure.json", endpoint_stop)
            # Release the parent calculator before the caller records the stop.
            if calculator_lease is not None:
                calculator_lease.release()
            for geom in (gL, gR, gT, g_react, g_prod):
                if geom is not None:
                    geom.calculator = None
            gc.collect()
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            post.update(
                status="endpoint_failed",
                endpoint_failures=endpoint_failures,
                endpoint_stop=endpoint_stop,
            )
            return post

        if not ts_only:
            mep_left_geom = irc_res.get("mep_left_geom")
            mep_right_geom = irc_res.get("mep_right_geom")
            if mep_left_geom is None or mep_right_geom is None:
                connectivity = {
                    "source": "optimized_endpoints",
                    "method": "unresolved",
                    "connectivity_validated": False,
                    "reason": "mep_endpoint_reference_missing",
                }
            else:
                connectivity = _validate_optimized_endpoint_pair(
                    g_react,
                    g_prod,
                    mep_left_geom,
                    mep_right_geom,
                    _bond_cfg_shared,
                )
            warning = format_endpoint_connectivity_warning(connectivity)
            if warning:
                message = f"[all] WARNING: Segment {seg_idx:02d}: {warning[0]}"
                _echo("\n".join([message, *warning[1:]]), err=True)
        if not dump and react_conv is True and prod_conv is True:
            shutil.rmtree(endpoint_opt_dir, ignore_errors=True)
            _echo_detail("[endpoint-opt] Clean endpoint-opt working dir.")

        x_react, p_react = _save_single_geom_for_tools(g_react, struct_template, struct_dir, "reactant")
        x_prod, p_prod = _save_single_geom_for_tools(g_prod, struct_template, struct_dir, "product")

        if not ts_only:
            # Copy R/TS/P structures to out_dir/seg_XX/
            try:
                _state_structs = {"R": x_react, "TS": xT, "P": x_prod}
                _input_suffix = (
                    _original_input_paths[0].suffix.lower()
                    if _original_input_paths
                    else ".xyz"
                )
                _seg_out = _copy_structures_to_seg_dir(
                    _state_structs, out_dir, seg_idx, _input_suffix,
                    manifest=manifest,
                )
                _echo(f"[all] Wrote R/TS/P for segment {seg_idx:02d} → {_seg_out}", narrative=True)
            except Exception as e:
                _echo(f"[all] WARNING: Failed to copy R/TS/P structures for segment {seg_idx:02d}: {e}", err=True)

        # Segment-level ML/MM energy diagram (R, TS, P)
        e_react = float(g_react.energy)
        eT = float(gT.energy)
        e_prod = float(g_prod.energy)
        if working_scf_checkpoint is not None and calculator_lease is not None:
            for role, geometry_path, destination in (
                ("R", x_react, seg_dir / "_work" / "dft_scf" / "R.chk"),
                ("P", x_prod, seg_dir / "_work" / "dft_scf" / "P.chk"),
                ("TS", xT, Path(working_scf_checkpoint)),
            ):
                scf_checkpoints[role] = _save_role_scf_checkpoint(
                    calculator_lease.calculator,
                    geometry_path,
                    destination,
                    manifest=manifest,
                    key=f"post.{seg_idx:02d}.scf_checkpoint.{role}",
                )
            _persist_run_manifest(manifest, out_dir)

        bond_summary: Optional[str] = None
        if ts_only:
            bond_cfg = dict(_bond_cfg_shared)
            try:
                changed, bond_summary = _path_search._has_bond_change(
                    g_react, g_prod, bond_cfg
                )
                if not changed:
                    bond_summary = "(no covalent changes detected)"
            except Exception as exc:
                _echo(
                    f"[all] WARNING: bond-change detection failed ({exc}); "
                    "bond changes are unavailable.",
                    err=True,
                )
                bond_summary = "(bond-change analysis unavailable)"
        else:
            tsopt_seg_energies.append((e_react, eT, e_prod))
        mlip_diag = _write_public_segment_diagram(
            seg_dir / "energy_diagram_MLIP",
            labels=["R", ts_label, "P"],
            energies_eh=[e_react, eT, e_prod],
            title_note=f"({_primary_diagram_label}, TSOPT/IRC)",
        )
        g_mlip_diag = None
        dft_diag = None
        g_dft_mlip_diag = None

        # ── Release GPU memory before freq/thermo/DFT ──
        if calculator_lease is not None:
            calculator_lease.release()
        for _g in (gL, gR, gT, g_react, g_prod):
            if _g is not None and hasattr(_g, "calculator"):
                _g.calculator = None
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        # Thermochemistry (ML/MM frequencies) and Gibbs diagram
        thermo_payloads: Dict[str, Dict[str, Any]] = {}
        endpoint_imaginary_modes: Dict[str, Optional[int]] = {}
        GR = GT = GP = None
        eR_dft = eT_dft = eP_dft = None
        eR_dft_mlmm = eT_dft_mlmm = eP_dft_mlmm = None
        dft_all_ok = not do_dft
        dft_result_settings = None
        GR_dftMLIP = GT_dftMLIP = GP_dftMLIP = None

        endpoint_stop = _endpoint_not_converged_stop(
            seg_idx, react_conv, prod_conv, do_thermo=do_thermo, do_dft=do_dft
        )

        if do_thermo and endpoint_stop is None:
            _echo_detail(f"[thermo] {stage_label}: freq on TS/R/P")
            tT = _run_freq_for_state(
                pT, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                freq_root / "TS", args_yaml, overrides=freq_overrides,
                precision=precision_post,
                backend=backend,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=xT,
                scf_checkpoint=scf_checkpoints.get("TS"),
                topology_pdb=getattr(gT, "_tsopt_topology_pdb", None),
            )
            _clear_hess_cache()  # TS Hessian consumed; R/P need exact computation
            tR = _run_freq_for_state(
                p_react, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                freq_root / "R", args_yaml, overrides=freq_overrides,
                precision=precision_post,
                backend=backend,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=x_react,
                scf_checkpoint=scf_checkpoints.get("R"),
                topology_pdb=getattr(gT, "_tsopt_topology_pdb", None),  # one set of layers for G of R, TS and P
            )
            tP = _run_freq_for_state(
                p_prod, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                freq_root / "P", args_yaml, overrides=freq_overrides,
                precision=precision_post,
                backend=backend,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=x_prod,
                scf_checkpoint=scf_checkpoints.get("P"),
                topology_pdb=getattr(gT, "_tsopt_topology_pdb", None),
            )
            thermo_payloads = {"R": tR, "TS": tT, "P": tP}
            counts = {
                role: payload.get("num_imag_freq") if isinstance(payload, dict) else None
                for role, payload in (("R", tR), ("P", tP))
            }
            if any(type(count) is int for count in counts.values()):
                endpoint_imaginary_modes = {
                    role: count if type(count) is int else None
                    for role, count in counts.items()
                }
                if not ts_only:
                    record["endpoint_imaginary_modes"] = endpoint_imaginary_modes
                for role, count in endpoint_imaginary_modes.items():
                    if count is not None and count > 0:
                        _echo(
                            f"[thermo] WARNING: {stage_label} endpoint {role} has "
                            f"{count} imaginary modes.",
                            err=True,
                        )
            GR = _thermo_gibbs_ha(tR)
            GT = _thermo_gibbs_ha(tT)
            GP = _thermo_gibbs_ha(tP)
            if not ts_only:
                _echo_state_energies(
                    "thermo",
                    seg_idx,
                    "ZPE correction",
                    _scale_energy_values(
                        _thermo_correction_values(thermo_payloads, "zpe_correction_ha"),
                        AU2KCALPERMOL,
                    ),
                    unit="kcal/mol",
                    precision=2,
                )
                _echo_state_energies(
                    "thermo",
                    seg_idx,
                    "thermal energy correction",
                    _scale_energy_values(
                        _thermo_correction_values(thermo_payloads, "thermal_correction_energy_ha"),
                        AU2KCALPERMOL,
                    ),
                    unit="kcal/mol",
                    precision=2,
                )
                _echo_state_energies(
                    "thermo",
                    seg_idx,
                    "thermal free-energy correction",
                    _scale_energy_values(
                        _thermo_correction_values(thermo_payloads, "thermal_correction_free_energy_ha"),
                        AU2KCALPERMOL,
                    ),
                    unit="kcal/mol",
                    precision=2,
                )
            # build the Gibbs diagram ONLY when every requested state returned a
            # finite FREQ free energy. A failed/partial FREQ must NOT be
            # substituted by the MLIP electronic energy into a Gibbs-named result.
            if all(value is not None for value in (GR, GT, GP)):
                try:
                    if not ts_only:
                        g_mlip_seg_energies.append((GR, GT, GP))
                        _g_rel = _relative_energy_values_kcal({"R": GR, "TS": GT, "P": GP})
                        if _g_rel is not None:
                            _echo_state_energies(
                                "thermo",
                                seg_idx,
                                "G_ML/MM relative",
                                _g_rel,
                                unit="kcal/mol",
                                precision=2,
                            )
                    g_mlip_diag = _write_public_segment_diagram(
                        seg_dir / "energy_diagram_G_MLIP",
                        labels=["R", ts_label, "P"],
                        energies_eh=[GR, GT, GP],
                        title_note=f"(Gibbs, {_primary_diagram_label})",
                        ylabel="ΔG (kcal/mol)",
                    )
                except Exception as e:
                    _echo(f"[thermo] WARNING: failed to build Gibbs diagram: {e}", err=True)
            else:
                _seg_prefix = "" if ts_only else f"seg {seg_idx}: "
                _echo(
                    f"[thermo] WARNING: {_seg_prefix}one or more R/TS/P FREQ free "
                    "energies are unavailable; ML/MM Gibbs diagram skipped (no "
                    "ML/MM energy substitution).",
                    err=True,
                )

        # DFT single-point and (optionally) DFT//MLIP/MM Gibbs
        if do_dft and endpoint_stop is None:
            _echo_detail(f"[dft] {stage_label}: DFT on R/TS/P")
            dR = _run_dft_for_state(
                p_react, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                dft_root / "R", args_yaml, func_basis=dft_func_basis_use, overrides=dft_overrides,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=x_react,
            )
            dT = _run_dft_for_state(
                pT, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                dft_root / "TS", args_yaml, func_basis=dft_func_basis_use, overrides=dft_overrides,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=xT,
            )
            dP = _run_dft_for_state(
                p_prod, q_int, spin, real_parm7_path, ml_region_pdb, detect_layer,
                dft_root / "P", args_yaml, func_basis=dft_func_basis_use, overrides=dft_overrides,
                embedcharge=embedcharge, embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method, mm_backend=mm_backend, openmm_cpu_fp64=openmm_cpu_fp64, use_cmap=use_cmap, xyz_path=x_prod,
            )
            # _dft_energy_ha returns None for a failed DFT child or a non-finite
            # energy, so a failed payload never enters a diagram.
            dft_result_settings = _common_dft_settings(
                [result.get(DFT_RESULT_SETTINGS_KEY) for result in (dR, dT, dP)]
            )
            eR_dft = _dft_energy_ha(dR)
            eT_dft = _dft_energy_ha(dT)
            eP_dft = _dft_energy_ha(dP)
            eR_dft_mlmm = _dft_total_mlmm_energy_ha(dR)
            eT_dft_mlmm = _dft_total_mlmm_energy_ha(dT)
            eP_dft_mlmm = _dft_total_mlmm_energy_ha(dP)
            dft_all_ok = all(e is not None for e in (eR_dft, eT_dft, eP_dft))
            dft_mlmm_all_ok = all(
                e is not None for e in (eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm)
            )
            if not dft_all_ok:
                _failed_states = [s for s, e in zip(["R", "TS", "P"], [eR_dft, eT_dft, eP_dft]) if e is None]
                _echo(f"[dft] WARNING: DFT failed for state(s): {', '.join(_failed_states)}. Skipping DFT diagrams.", err=True)
            if dft_all_ok:
                try:
                    if not ts_only:
                        _dft_values = {"R": eR_dft, "TS": eT_dft, "P": eP_dft}
                        _echo_state_energies(
                            "dft",
                            seg_idx,
                            "E_DFT",
                            _dft_values,
                            unit="Hartree",
                            precision=8,
                        )
                        _dft_rel = _relative_energy_values_kcal(_dft_values)
                        if _dft_rel is not None:
                            _echo_state_energies(
                                "dft",
                                seg_idx,
                                "E_DFT relative",
                                _dft_rel,
                                unit="kcal/mol",
                                precision=2,
                            )
                        _dft_mlmm_values = {
                            "R": eR_dft_mlmm,
                            "TS": eT_dft_mlmm,
                            "P": eP_dft_mlmm,
                        }
                        _echo_state_energies(
                            "dft",
                            seg_idx,
                            "E_total ML(dft)/MM",
                            _dft_mlmm_values,
                            unit="Hartree",
                            precision=8,
                        )
                        _dft_mlmm_rel = _relative_energy_values_kcal(_dft_mlmm_values)
                        if _dft_mlmm_rel is not None:
                            _echo_state_energies(
                                "dft",
                                seg_idx,
                                "E_total ML(dft)/MM relative",
                                _dft_mlmm_rel,
                                unit="kcal/mol",
                                precision=2,
                            )
                    if dft_mlmm_all_ok:
                        if not ts_only:
                            dft_seg_energies.append((eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm))
                        dft_diag = _write_public_segment_diagram(
                            seg_dir / "energy_diagram_DFT",
                            labels=["R", ts_label, "P"],
                            energies_eh=[eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm],
                            title_note=f"({dft_method_fallback} // ML/MM)",
                        )
                    else:
                        _seg_prefix = "" if ts_only else f"seg {seg_idx}: "
                        _echo(
                            f"[dft] WARNING: {_seg_prefix}ML(DFT)/MM subtractive "
                            "total energy is unavailable; DFT energy diagram "
                            "skipped (no raw ML-region DFT substitution).",
                            err=True,
                        )
                except Exception as e:
                    _echo(f"[dft] WARNING: failed to build DFT diagram: {e}", err=True)

            # DFT//MLIP/MM thermal Gibbs uses the subtractive electronic total
            # plus the ML/MM thermal correction. Raw model-region DFT, MLIP, and
            # 0.0 are never substitutes for a missing component.
            if do_thermo:
                dG_R = _thermo_correction_ha(thermo_payloads.get("R"))
                dG_T = _thermo_correction_ha(thermo_payloads.get("TS"))
                dG_P = _thermo_correction_ha(thermo_payloads.get("P"))
                if all(
                    value is not None
                    for value in (
                        eR_dft_mlmm,
                        eT_dft_mlmm,
                        eP_dft_mlmm,
                        dG_R,
                        dG_T,
                        dG_P,
                    )
                ):
                    try:
                        GR_dftMLIP = eR_dft_mlmm + dG_R
                        GT_dftMLIP = eT_dft_mlmm + dG_T
                        GP_dftMLIP = eP_dft_mlmm + dG_P
                        if not ts_only:
                            g_dft_mlip_seg_energies.append((GR_dftMLIP, GT_dftMLIP, GP_dftMLIP))
                            _g_dft_mlip_rel = _relative_energy_values_kcal(
                                {"R": GR_dftMLIP, "TS": GT_dftMLIP, "P": GP_dftMLIP}
                            )
                            if _g_dft_mlip_rel is not None:
                                _echo_state_energies(
                                    "dft//mlip",
                                    seg_idx,
                                    "G_DFT+thermo relative",
                                    _g_dft_mlip_rel,
                                    unit="kcal/mol",
                                    precision=2,
                                )
                        g_dft_mlip_diag = _write_public_segment_diagram(
                            seg_dir / "energy_diagram_G_DFT_plus_MLIP",
                            labels=["R", ts_label, "P"],
                            energies_eh=[GR_dftMLIP, GT_dftMLIP, GP_dftMLIP],
                            title_note="(Gibbs, DFT//MLIP/MM)",
                            ylabel="ΔG (kcal/mol)",
                        )
                    except Exception as e:
                        _echo(f"[dft//mlip] WARNING: failed to build DFT//MLIP/MM Gibbs diagram: {e}", err=True)
                else:
                    _seg_prefix = "" if ts_only else f"seg {seg_idx}: "
                    _echo(
                        f"[dft//mlip] WARNING: {_seg_prefix}a subtractive "
                        "DFT//MLIP/MM electronic total or FREQ thermal correction "
                        "is unusable; Gibbs diagram skipped (no raw-model DFT, "
                        "MLIP, or 0.0 substitution).",
                        err=True,
                    )

        if not ts_only:
            if irc_plot_path:
                record["irc_plot"] = str(irc_plot_path)
            if irc_trj_path:
                record["irc_traj"] = str(irc_trj_path)
            _irc_outcome_seg = irc_res.get("irc_outcome")
            if isinstance(_irc_outcome_seg, dict):
                record["irc"] = _irc_outcome_seg
            record["endpoint_assignment"] = endpoint_assignment
            record["endpoint_opt"] = {
                "reactant_converged": react_conv,
                "product_converged": prod_conv,
                "reactant": dict(react_outcome),
                "product": dict(prod_outcome),
                "connectivity_validated": connectivity.get(
                    "connectivity_validated"
                ),
                "connectivity": connectivity,
            }
            record["tsopt"] = tsopt_record
            tsopt_n_imag = tsopt_payload.get("n_imaginary_modes")
            if tsopt_n_imag is not None:
                record["ts_imag"] = _ts_imag_record(
                    tsopt_n_imag,
                    tsopt_payload.get("imaginary_frequencies_cm"),
                    tsopt_payload.get("frequency_zero_cutoff_cm"),
                )
            from mlmm.workflows._all_helpers import (
                build_energy_level_dict,
                build_thermo_symmetry_provenance,
            )
            _thermo_symmetry = build_thermo_symmetry_provenance(thermo_payloads)
            if _thermo_symmetry:
                record["thermo_symmetry"] = _thermo_symmetry
            if do_thermo:
                record["thermo_conditions"] = {
                    key: (thermo_payloads.get("TS") or {}).get(key)
                    for key in ("temperature_K", "pressure_atm")
                }
            _structs_seg = {"R": p_react, "TS": pT, "P": p_prod}
            record["mlip"] = build_energy_level_dict(
                labels=["R", "TS", "P"],
                energies_au=[e_react, eT, e_prod],
                ref_energy=e_react,
                au_to_kcal=AU2KCALPERMOL,
                diagram_path=str((seg_dir / "energy_diagram_MLIP").with_suffix(".png")) if plot_enabled() else None,
                structures=_structs_seg,
            )
            if endpoint_stop is not None:
                record["pipeline_stop"] = dict(endpoint_stop)
            if GR is not None and GT is not None and GP is not None:
                record["gibbs_mlip"] = build_energy_level_dict(
                    labels=["R", "TS", "P"],
                    energies_au=[GR, GT, GP],
                    ref_energy=GR,
                    au_to_kcal=AU2KCALPERMOL,
                    diagram_path=str((seg_dir / "energy_diagram_G_MLIP").with_suffix(".png")) if plot_enabled() else None,
                    structures=_structs_seg,
                )
            if eR_dft is not None and eT_dft is not None and eP_dft is not None:
                record["dft"] = build_energy_level_dict(
                    labels=["R", "TS", "P"],
                    energies_au=[eR_dft, eT_dft, eP_dft],
                    ref_energy=eR_dft,
                    au_to_kcal=AU2KCALPERMOL,
                    diagram_path=None,
                    structures=_structs_seg,
                )
                record["dft"]["settings"] = dft_result_settings
            if eR_dft_mlmm is not None and eT_dft_mlmm is not None and eP_dft_mlmm is not None:
                record["dft_mlmm"] = build_energy_level_dict(
                    labels=["R", "TS", "P"],
                    energies_au=[eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm],
                    ref_energy=eR_dft_mlmm,
                    au_to_kcal=AU2KCALPERMOL,
                    diagram_path=(
                        str((seg_dir / "energy_diagram_DFT").with_suffix(".png"))
                        if plot_enabled() and dft_diag is not None
                        else None
                    ),
                    structures=_structs_seg,
                )
            if GR_dftMLIP is not None and GT_dftMLIP is not None and GP_dftMLIP is not None:
                record["gibbs_dft_mlip"] = build_energy_level_dict(
                    labels=["R", "TS", "P"],
                    energies_au=[GR_dftMLIP, GT_dftMLIP, GP_dftMLIP],
                    ref_energy=GR_dftMLIP,
                    au_to_kcal=AU2KCALPERMOL,
                    diagram_path=str((seg_dir / "energy_diagram_G_DFT_plus_MLIP").with_suffix(".png")) if plot_enabled() else None,
                    structures=_structs_seg,
                )

        post.update(
            status="done",
            x_react=x_react,
            p_react=p_react,
            x_ts=xT,
            p_ts=pT,
            x_prod=x_prod,
            p_prod=p_prod,
            e_react=e_react,
            e_ts=eT,
            e_prod=e_prod,
            bond_summary=bond_summary,
            diagrams=(mlip_diag, g_mlip_diag, dft_diag, g_dft_mlip_diag),
            endpoint_imaginary_modes=endpoint_imaginary_modes,
            thermo_payloads=thermo_payloads,
            G=(GR, GT, GP),
            dft_energies=(eR_dft, eT_dft, eP_dft),
            dft_engine=(dft_result_settings or {}).get("engine"),
            dft_mlmm_energies=(eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm),
            dft_all_ok=dft_all_ok,
            G_dft_mlip=(GR_dftMLIP, GT_dftMLIP, GP_dftMLIP),
            endpoint_stop=endpoint_stop,
        )
        return post

    # Other path: single-structure + --tsopt True (and NO scan-lists) → TSOPT-only mode
    if single_tsopt_mode:
        _echo_section("====== [all] TSOPT-only single-structure mode ======")
        irc_trj_for_all: List[Tuple[Path, bool]] = []
        tsroot = out_dir / SEGMENTS_DIRNAME / "seg_01"
        ensure_dir(tsroot)

        # In TSOPT-only mode, no MEP search is performed. Use a placeholder for
        # MEP-related fields in downstream summaries.
        mep_mode_kind = "---"

        # Use the layered full-system PDB as TS initial guess
        layered_pdb = layered_inputs[0]
        # When --ref-pdb is given and input is XYZ, copy the XYZ next to the layered PDB
        # so that _run_tsopt_on_hei can use XYZ (full precision) + layered PDB (topology)
        xyz_companion: Optional[Path] = None
        if (
            ref_pdb_for_topology is not None
            and _original_input_paths[0].suffix.lower() == ".xyz"
        ):
            xyz_companion = layered_pdb.with_suffix(".xyz")
            shutil.copy2(_prepared_all_inputs[0].geom_path, xyz_companion)
            _echo(f"[all] Copied XYZ input → {xyz_companion} (full precision for tsopt)")
        freq_root = _resolve_override_dir(tsroot / "freq", freq_out_dir)
        dft_root = _resolve_override_dir(tsroot / "dft", dft_out_dir)
        # The TS-only route is the segment post-processing for one segment
        # without a MEP (seg_tag=None); this branch keeps its own summary.
        post = _post_process_segment(
            None,
            seg_idx=1,
            seg_dir=tsroot,
            seg_tag=None,
            ts_start=layered_pdb,
            ts_start_xyz=xyz_companion,
            ref_pdb=layered_pdb,
            irc_model_pdb=layered_pdb,
            struct_template=layered_pdb,
            segment_tsopt_overrides=tsopt_overrides,
            freq_root=freq_root,
            dft_root=dft_root,
        )
        g_ts = post["g_ts"]
        _tsopt_payload = post["tsopt_payload"]
        _tsopt_decision = post["tsopt_decision"]
        _tsopt_record: Dict[str, Any] = {
            **post["tsopt_record"],
            "files": _tsopt_payload.get("files") or {},
        }

        if post["status"] == "stopped_before_irc":
            struct_dir = tsroot / "structures"
            ensure_dir(struct_dir)
            try:
                _ts_xyz, _ts_vis = _save_single_geom_for_tools(
                    g_ts, layered_pdb, struct_dir, "ts"
                )
                _tsopt_record["published_structure_xyz"] = str(_ts_xyz)
                _tsopt_record["published_structure_pdb"] = str(_ts_vis)
            except Exception as exc:
                _echo(
                    f"[all] WARNING: failed to publish the convenience TS structure: {exc}",
                    err=True,
                )

            pipeline_stop = {
                "stage": "before_irc",
                "segment": 1,
                "reason": _tsopt_decision.get("reason"),
                "tsopt_result": _tsopt_record,
            }
            _stop_log: Dict[str, Any] = {
                "index": 1,
                "tag": "seg_01",
                "kind": "tsopt",
                "bond_changes": "",
                "post_dir": str(tsroot),
                "tsopt": _tsopt_record,
                "pipeline_stop": dict(pipeline_stop),
            }
            if _tsopt_payload.get("n_imaginary_modes") is not None:
                _stop_log["ts_imag"] = _ts_imag_record(
                    _tsopt_payload.get("n_imaginary_modes"),
                    _tsopt_payload.get("imaginary_frequencies_cm"),
                    _tsopt_payload.get("frequency_zero_cutoff_cm"),
                )

            summary = {
                "out_dir": str(tsroot),
                "n_images": 1,
                "n_segments": 1,
                "stopped_before_irc": True,
                "pipeline_stop": dict(pipeline_stop),
                "segments": [
                    {
                        "index": 1,
                        "tag": "seg_01",
                        "kind": "tsopt",
                        "converged": (
                            _tsopt_decision.get("optimization_status") == "converged"
                        ),
                        "bond_changes": "",
                    }
                ],
            }
            _enrich_summary(
                summary,
                pipeline_mode="tsopt-only",
                out_dir=out_dir,
                manifest=manifest,
                calculator_config=resolved_calc_template.materialize(),
                mlip_backend=mlip_backend_resolved,
                mlip_model=mlip_model_resolved,
                mlip_precision=mlip_precision_resolved,
                mlip_precision_post=mlip_precision_post_resolved,
                charge=q_int,
                spin=spin,
                freeze_atoms=effective_freeze_atoms,
                command=command_str,
                post_segments=[_stop_log],
                config=_summary_config(),
            )
            summary["stopped_before_irc"] = True
            summary["pipeline_stop"] = dict(pipeline_stop)
            _publish_root_summary(summary, mirrors=(tsroot / "summary.json",))
            citation_post_segments = [_stop_log]
            summary_payload = {
                "root_out_dir": str(out_dir),
                "path_dir": str(tsroot),
                "path_module_dir": "-",
                "pipeline_mode": "tsopt-only",
                "pipeline_mode_label": "TS-only",
                "n_images": 1,
                "n_segments": 1,
                "refine_path": bool(refine_path),
                "flatten": bool(flatten),
                "tsopt": do_tsopt,
                "thermo": do_thermo,
                "dft": do_dft,
                "mlip_backend": mlip_backend_resolved,
                "mlip_model": mlip_model_resolved,
                "mlip_model_label": _mlip_model_label_resolved,
                "mlip_task": _mlip_task_resolved,
                "mlip_precision": mlip_precision_resolved,
                "mlip_precision_post": mlip_precision_post_resolved,
                "execution_status": summary.get("execution_status"),
                "scientific_status": summary.get("scientific_status"),
                "scientific_status_reasons": summary.get(
                    "scientific_status_reasons", []
                ),
                "command": command_str,
                "charge": q_int,
                "spin": spin,
                "segments": summary.get("segments", []),
                "post_segments": [_stop_log],
                "stopped_before_irc": True,
                "pipeline_stop": dict(pipeline_stop),
                "key_files": summary.get("key_output_files", {}),
            }
            summary_payload.update(_all_method_citation_payload())
            try:
                summary_payload["layer_counts"] = dict(_layer_summary_counts)
                summary_payload["current_output_paths"] = [
                    path.relative_to(out_dir).as_posix()
                    for path in _refresh_current_public_outputs(manifest, out_dir)
                    if path.is_relative_to(out_dir)
                ]
                write_summary_log(tsroot / "summary.log", summary_payload)
                commit_exact_bytes(
                    out_dir / "summary.log",
                    (tsroot / "summary.log").read_bytes(),
                )
            except Exception as exc:
                _echo(
                    f"[write] WARNING: failed to write stopped TS summary.log: {exc}",
                    err=True,
                )
            _publish_root_summary(
                summary, mirrors=(tsroot / "summary.json",), finalize=True
            )
            _echo(
                "[all] TS artifacts were finalized, but IRC and every later "
                f"stage were skipped: {_tsopt_decision.get('reason')}",
                err=True,
            )
            _echo_section(
                "====== [all] TSOPT-only pipeline stopped before IRC ======"
            )
            _emit_final_summary(
                out_dir,
                time_start,
                manifest,
                citation_payload=_all_method_citation_payload(),
            )
            return

        irc_res = post["irc_res"]
        irc_plot_path = post["irc_plot_path"]
        irc_trj_path = post["irc_trj_path"]
        endpoint_assignment = post["endpoint_assignment"]
        _react_opt_conv = post["react_conv"]
        _prod_opt_conv = post["prod_conv"]
        _react_opt_outcome = post["react_outcome"]
        _prod_opt_outcome = post["prod_outcome"]
        if post["status"] == "endpoint_failed":
            _endpoint_failures = post["endpoint_failures"]
            _endpoint_stop = post["endpoint_stop"]
            _stop_log = {
                "index": 1, "tag": "seg_01", "kind": "tsopt",
                "post_dir": str(tsroot), "pipeline_stop": _endpoint_stop,
                "irc": irc_res.get("irc_outcome"),
                "irc_plot": str(irc_plot_path) if irc_plot_path else None,
                "irc_traj": str(irc_trj_path) if irc_trj_path else None,
                "endpoint_assignment": endpoint_assignment,
                "endpoint_opt": {
                    "reactant_converged": _react_opt_conv,
                    "product_converged": _prod_opt_conv,
                    "reactant": dict(_react_opt_outcome),
                    "product": dict(_prod_opt_outcome),
                    "failures": _endpoint_failures,
                },
                "tsopt": _tsopt_record,
            }
            summary = {
                "out_dir": str(tsroot), "n_images": None, "n_segments": 1,
                "segments": [{"index": 1, "tag": "seg_01", "kind": "tsopt"}],
                "pipeline_stop": _endpoint_stop, "energy_diagrams": [],
            }
            _enrich_summary(
                summary, pipeline_mode="tsopt-only",
                out_dir=out_dir, manifest=manifest, post_segments=[_stop_log],
                charge=q_int, spin=spin, command=command_str,
                calculator_config=resolved_calc_template.materialize(),
                mlip_backend=mlip_backend_resolved, mlip_model=mlip_model_resolved,
                mlip_precision=mlip_precision_resolved,
                mlip_precision_post=mlip_precision_post_resolved, freeze_atoms=effective_freeze_atoms,
                config=_summary_config(),
            )
            citation_post_segments = [_stop_log]
            _publish_root_summary(
                summary, mirrors=(tsroot / "summary.json",), finalize=True
            )
            _write_endpoint_failure_summary_log(
                summary, out_dir=out_dir, tsroot=tsroot, manifest=manifest,
                citation_payload=_all_method_citation_payload(),
            )
            # Republish so summary.json also lists the summary.log written above.
            _publish_root_summary(
                summary, mirrors=(tsroot / "summary.json",), finalize=True
            )
            _persist_run_manifest(manifest, out_dir)
            _echo("[all] Endpoint optimization failed; dependent stages skipped. Diagnostics retained.", err=True)
            _emit_final_summary(out_dir, time_start, manifest, citation_payload=_all_method_citation_payload())
            return

        xR, pR = post["x_react"], post["p_react"]
        xT, pT = post["x_ts"], post["p_ts"]
        xP, pP = post["x_prod"], post["p_prod"]
        e_react = post["e_react"]
        eT = post["e_ts"]
        e_prod = post["e_prod"]
        _tsopt_result = dict(_tsopt_payload)
        bond_summary = post["bond_summary"]
        mlip_diag, g_mlip_diag, dft_diag, g_dft_mlip_diag = post["diagrams"]
        thermo_payloads = post["thermo_payloads"]
        GR, GT, GP = post["G"]
        eR_dft, eT_dft, eP_dft = post["dft_energies"]
        ts_only_dft_engine = post["dft_engine"]
        eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm = post["dft_mlmm_energies"]
        _dft_all_ok = post["dft_all_ok"]
        GR_dftMLIP, GT_dftMLIP, GP_dftMLIP = post["G_dft_mlip"]
        # Set when an endpoint did not converge and freq and DFT were skipped.
        _endpoint_stop = post["endpoint_stop"]
        _ts_only_dft_status = (
            "failed"
            if do_dft and not _dft_all_ok
            else ("converged" if do_dft else None)
        )
        if _endpoint_stop is not None:
            # The DFT stage was not reached, as on the other TS-only stops.
            _ts_only_dft_status = None

        # Summary.yaml / summary.log for TSOPT-only mode
        barrier = (eT - e_react) * AU2KCALPERMOL
        delta = (e_prod - e_react) * AU2KCALPERMOL

        from mlmm.workflows._all_helpers import promote_diag_for_root
        energy_diagrams: List[Dict[str, Any]] = []
        for diag, stem in (
            (mlip_diag, "energy_diagram_MLIP"),
            (g_mlip_diag, "energy_diagram_G_MLIP"),
            (dft_diag, "energy_diagram_DFT"),
            (g_dft_mlip_diag, "energy_diagram_G_DFT_plus_MLIP"),
        ):
            promoted = promote_diag_for_root(diag, stem, out_dir)
            if promoted is not None:
                energy_diagrams.append(promoted)

        n_irc_frames: Optional[int] = None
        if irc_trj_path:
            try:
                n_irc_frames = len(
                    read_xyz_as_blocks(Path(irc_trj_path), strict=True)
                )
            except Exception as exc:
                _echo(
                    "[post] WARNING: could not count complete IRC trajectory "
                    f"frames: {exc}",
                    err=True,
                )

        summary = {
            "out_dir": str(tsroot),
            "n_images": n_irc_frames,
            "n_segments": 1,
            "endpoint_assignment": endpoint_assignment,
            "segments": [
                {
                    "index": 1,
                    "tag": "seg_01",
                    "kind": "tsopt",
                    "barrier_kcal": float(barrier),
                    "delta_kcal": float(delta),
                    "bond_changes": bond_summary,
                    "endpoint_assignment": endpoint_assignment,
                }
            ],
            "energy_diagrams": list(energy_diagrams),
        }
        _enrich_summary(
            summary,
            pipeline_mode="tsopt-only",
            out_dir=out_dir,
            manifest=manifest,
            calculator_config=resolved_calc_template.materialize(),
            mlip_backend=mlip_backend_resolved,
            mlip_model=mlip_model_resolved,
            mlip_precision=mlip_precision_resolved,
            mlip_precision_post=mlip_precision_post_resolved,
            charge=q_int,
            spin=spin,
            freeze_atoms=effective_freeze_atoms,
            command=command_str,
            config=_summary_config(),
        )
        _publish_root_summary(
            summary, warn_on_failure=True, mirrors=(tsroot / "summary.json",)
        )

        # Copy R/TS/P structures to out_dir/seg_01/.
        try:
            _state_structs = {"R": xR, "TS": xT, "P": xP}
            _input_suffix = (
                _original_input_paths[0].suffix.lower()
                if _original_input_paths
                else ".xyz"
            )
            _seg_out = _copy_structures_to_seg_dir(
                _state_structs, out_dir, 1, _input_suffix,
                manifest=manifest,
            )
            _echo(f"[all] Wrote R/TS/P for segment 01 → {_seg_out}", narrative=True)
        except Exception as e:
            _echo(f"[all] WARNING: Failed to copy R/TS/P structures: {e}", err=True)

        segment_log: Dict[str, Any] = {
            "index": 1,
            "tag": "seg_01",
            "kind": "tsopt",
            "bond_changes": bond_summary,
            "post_dir": str(tsroot),
            "endpoint_assignment": endpoint_assignment,
            "tsopt": _tsopt_record,
        }
        if irc_plot_path:
            segment_log["irc_plot"] = str(irc_plot_path)
        if irc_trj_path:
            segment_log["irc_traj"] = str(irc_trj_path)
        # thread the per-direction IRC outcome so the aggregate
        # gates on convergence, not trajectory-file existence.
        _irc_outcome_seg = irc_res.get("irc_outcome")
        if isinstance(_irc_outcome_seg, dict):
            segment_log["irc"] = _irc_outcome_seg
        # record endpoint-opt convergence so a nonconverged endpoint
        # (whose geometry is still used for the diagram) does not silently
        # promote its segment to a usable success.
        segment_log["endpoint_opt"] = {
            "reactant_converged": _react_opt_conv,
            "product_converged": _prod_opt_conv,
            "reactant": dict(_react_opt_outcome),
            "product": dict(_prod_opt_outcome),
        }
        tsopt_n_imag = _tsopt_result.get("n_imaginary_modes")
        if tsopt_n_imag is not None:
            segment_log["ts_imag"] = _ts_imag_record(
                tsopt_n_imag,
                _tsopt_result.get("imaginary_frequencies_cm"),
                _tsopt_result.get("frequency_zero_cutoff_cm"),
            )

        from mlmm.workflows._all_helpers import (
            build_energy_level_dict,
            build_thermo_symmetry_provenance,
        )
        _thermo_symmetry = build_thermo_symmetry_provenance(thermo_payloads)
        if _thermo_symmetry:
            segment_log["thermo_symmetry"] = _thermo_symmetry
        if post["endpoint_imaginary_modes"]:
            segment_log["endpoint_imaginary_modes"] = post["endpoint_imaginary_modes"]
        _structs = {"R": pR, "TS": pT, "P": pP}
        segment_log["mlip"] = build_energy_level_dict(
            labels=["R", "TS", "P"],
            energies_au=[e_react, eT, e_prod],
            ref_energy=e_react,
            au_to_kcal=AU2KCALPERMOL,
            diagram_path=str((tsroot / "energy_diagram_MLIP").with_suffix(".png")) if plot_enabled() else None,
            structures=_structs,
        )
        if _endpoint_stop is not None:
            segment_log["pipeline_stop"] = dict(_endpoint_stop)
        if GR is not None and GT is not None and GP is not None:
            segment_log["gibbs_mlip"] = build_energy_level_dict(
                labels=["R", "TS", "P"],
                energies_au=[GR, GT, GP],
                ref_energy=GR,
                au_to_kcal=AU2KCALPERMOL,
                diagram_path=str((tsroot / "energy_diagram_G_MLIP").with_suffix(".png")) if plot_enabled() else None,
                structures=_structs,
            )
        if eR_dft is not None and eT_dft is not None and eP_dft is not None:
            segment_log["dft"] = build_energy_level_dict(
                labels=["R", "TS", "P"],
                energies_au=[eR_dft, eT_dft, eP_dft],
                ref_energy=eR_dft,
                au_to_kcal=AU2KCALPERMOL,
                diagram_path=None,
                structures=_structs,
            )
        if eR_dft_mlmm is not None and eT_dft_mlmm is not None and eP_dft_mlmm is not None:
            segment_log["dft_mlmm"] = build_energy_level_dict(
                labels=["R", "TS", "P"],
                energies_au=[eR_dft_mlmm, eT_dft_mlmm, eP_dft_mlmm],
                ref_energy=eR_dft_mlmm,
                au_to_kcal=AU2KCALPERMOL,
                diagram_path=(
                    str((tsroot / "energy_diagram_DFT").with_suffix(".png"))
                    if plot_enabled() and dft_diag is not None
                    else None
                ),
                structures=_structs,
            )
        if GR_dftMLIP is not None and GT_dftMLIP is not None and GP_dftMLIP is not None:
            segment_log["gibbs_dft_mlip"] = build_energy_level_dict(
                labels=["R", "TS", "P"],
                energies_au=[GR_dftMLIP, GT_dftMLIP, GP_dftMLIP],
                ref_energy=GR_dftMLIP,
                au_to_kcal=AU2KCALPERMOL,
                diagram_path=str((tsroot / "energy_diagram_G_DFT_plus_MLIP").with_suffix(".png")) if plot_enabled() else None,
                structures=_structs,
            )

        summary_payload = {
            "root_out_dir": str(out_dir),
            "path_dir": str(tsroot),
            "path_module_dir": "-",
            "pipeline_mode": "tsopt-only",
            "pipeline_mode_label": "TS-only",
            "quadmac": quadmac_enabled,
            "n_images": n_irc_frames,
            "n_segments": 1,
            "refine_path": bool(refine_path),
            "thresh": thresh,
            "thresh_post": thresh_post,
            "flatten": bool(flatten),
            "tsopt": do_tsopt,
            "thermo": do_thermo,
            "dft": do_dft,
            "dft_status": _ts_only_dft_status,
            "opt_mode": opt_mode_norm,
            "opt_mode_post": tsopt_opt_mode_default,
            "path_opt_mode": None,
            "post_opt_mode": tsopt_opt_mode_default,
            "ts_opt_mode": tsopt_opt_mode_default,
            "endpoint_opt_mode": endpoint_opt_mode_default,
            "mep_mode": "tsopt-only",
            "dmf_correlated": dmf_correlated_effective,
            "mlip_backend": mlip_backend_resolved,
            "mlip_model": mlip_model_resolved,
            "mlip_model_label": _mlip_model_label_resolved,
            "mlip_task": _mlip_task_resolved,
            "mlip_precision": mlip_precision_resolved,
            "mlip_precision_post": mlip_precision_post_resolved,
            "execution_status": summary.get("execution_status"),
            "scientific_status": summary.get("scientific_status"),
            "scientific_status_reasons": summary.get(
                "scientific_status_reasons", []
            ),
            "command": command_str,
            "charge": q_int,
            "spin": spin,
            "mep": {"n_images": 0, "n_segments": 1},
            "segments": summary.get("segments", []),
            "energy_diagrams": list(energy_diagrams),
            "post_segments": [segment_log],
            "post_dft_engine": ts_only_dft_engine,
            "key_files": {},
        }
        # Refresh summary.json with post_segments and key_output_files
        try:
            _enrich_summary(
                summary,
                pipeline_mode="tsopt-only",
                out_dir=out_dir,
                manifest=manifest,
                calculator_config=resolved_calc_template.materialize(),
                mlip_backend=mlip_backend_resolved,
                mlip_model=mlip_model_resolved,
                mlip_precision=mlip_precision_resolved,
                mlip_precision_post=mlip_precision_post_resolved,
                charge=q_int,
                spin=spin,
                freeze_atoms=effective_freeze_atoms,
                command=command_str,
                post_segments=[segment_log],
                post_dft_engine=ts_only_dft_engine,
                config=_summary_config(
                    dft_status=summary_payload["dft_status"],
                    dft_stage_done=_endpoint_stop is None,
                ),
            )
            for key in (
                "status",
                "status_reasons",
                "execution_status",
                "scientific_status",
                "scientific_status_reasons",
            ):
                summary_payload[key] = summary.get(
                    key,
                    [] if key.endswith("_reasons") else None,
                )
            summary["post_segments"] = _json_safe([segment_log])
            # key_output_files is rebuilt from the current-run manifest inside
            # _enrich_summary (producer-declared claims only); no filesystem
            # discovery rebuild is needed here.
            _publish_root_summary(summary, mirrors=(tsroot / "summary.json",))
        except Exception as e:
            _echo(f"[write] WARNING: failed to refresh summary.json: {e}", err=True)

        try:
            summary_payload["layer_counts"] = dict(_layer_summary_counts)
            summary_payload["current_output_paths"] = [
                path.relative_to(out_dir).as_posix()
                for path in _refresh_current_public_outputs(manifest, out_dir)
                if path.is_relative_to(out_dir)
            ]
            write_summary_log(tsroot / "summary.log", summary_payload)
            commit_exact_bytes(
                out_dir / "summary.log",
                (tsroot / "summary.log").read_bytes(),
            )
        except Exception as e:
            _echo(f"[write] WARNING: failed to write summary.log: {e}", err=True)

        try:
            for stem, level in (
                ("energy_diagram_MLIP", "mlip"),
                ("energy_diagram_G_MLIP", "gibbs_mlip"),
                ("energy_diagram_DFT", "dft_mlmm"),
                ("energy_diagram_G_DFT_plus_MLIP", "gibbs_dft_mlip"),
            ):
                src = tsroot / f"{stem}.png"
                # A diagram of an earlier run can remain in this directory.
                if (segment_log.get(level) or {}).get("diagram") == str(src) and src.exists():
                    shutil.copy2(src, out_dir / f"{stem}_all.png")
        except Exception as e:
            _echo(f"[all] WARNING: failed to copy *_all diagrams: {e}", err=True)

        try:
            if irc_plot_path:
                irc_plot_src = Path(irc_plot_path)
                if irc_plot_src.exists():
                    shutil.copy2(irc_plot_src, out_dir / "irc_plot_all.png")
        except Exception as e:
            _echo(f"[all] WARNING: failed to copy irc_plot_all.png: {e}", err=True)

        _publish_root_summary(
            summary, mirrors=(tsroot / "summary.json",), finalize=True
        )

        _echo_section("====== [all] TSOPT-only pipeline finished ======")
        citation_post_segments = [segment_log]
        _emit_final_summary(
            out_dir,
            time_start,
            manifest,
            citation_payload=_all_method_citation_payload(),
        )
        return

    # Stage 1d: Optional scan (single-structure only) to build ordered pocket inputs
    pockets_for_path: List[Path]
    scan_diagnostics: Optional[dict] = None
    if is_single and has_scan and not resuming:
        _echo_section("====== [all] Stage 1d — Staged scan on layered full-system PDB (single-structure mode) ======")
        ensure_dir(scan_dir)
        layered_pdb = Path(layered_inputs[0]).resolve()
        full_input_pdb = Path(input_paths[0]).resolve()
        # Use the layered full-system PDB for scan (no pocket index remapping needed)
        full_atom_meta = load_pdb_atom_metadata(full_input_pdb)
        # Honour --scan-one-based CLI toggle (None defaults to 1-based for backward compat).
        scan_one_based_use = True if scan_one_based is None else bool(scan_one_based)
        converted_scan_stages = _parse_scan_lists_literals(
            scan_lists_raw,
            atom_meta=full_atom_meta,
            one_based=scan_one_based_use,
            forbid_int_indices=bool(getattr(_prepared_all_inputs[0], "has_altloc_removed", False)),
            altloc_source=getattr(_prepared_all_inputs[0], "display_path", ""),
        )
        scan_stage_literals: List[str] = []
        for stage in converted_scan_stages:
            scan_stage_literals.append(_format_scan_stage(stage))
        scan_preopt_use = pre_opt if scan_preopt_override is None else bool(scan_preopt_override)
        scan_endopt_use = False if scan_endopt_override is None else bool(scan_endopt_override)
        scan_opt_mode_use = opt_mode_norm
        scan_args: List[str] = [
            "-i", str(layered_pdb),
            "--target-mode",
            "--parm", str(real_parm7_path),
            "-q", str(int(q_int)),
            "-m", str(int(spin)),
            "--out-dir", str(scan_dir),
            "--preopt" if scan_preopt_use else "--no-preopt",
            "--endopt" if scan_endopt_use else "--no-endopt",
            "--opt-mode", str(scan_opt_mode_use),
            "--out-json",
        ]
        scan_args.append("--detect-layer" if detect_layer else "--no-detect-layer")
        scan_args.extend(model_pdb_args)

        if dump_override_requested:
            scan_args.append("--dump" if dump else "--no-dump")

        # Forward the scan-indexing convention selected by --scan-one-based
        scan_args.append("--one-based" if scan_one_based_use else "--zero-based")

        _append_cli_arg(scan_args, "--max-step-size", scan_max_step_size)
        _append_cli_arg(scan_args, "--bias-k", scan_bias_k)
        _append_cli_arg(scan_args, "--relax-max-cycles", scan_relax_max_cycles)
        scan_args.extend(
            _build_scan_child_argv(
                explicit_params,
                convert_files=convert_files,
                thresh=thresh,
            )
        )
        _append_cli_arg(scan_args, "--print-every", print_every_override)
        if args_yaml is not None:
            scan_args.extend(["--config", str(args_yaml)])
        # Forward all converted --scan-lists (aligned to the pocket atom order)
        if scan_stage_literals:
            scan_args.append("--scan-lists")
            scan_args.extend(scan_stage_literals)

        from mlmm.workflows._all_helpers import append_backend_forwarding_args
        append_backend_forwarding_args(
            scan_args,
            backend=backend,
            embedcharge=embedcharge,
            embedcharge_cutoff=embedcharge_cutoff,
            embedcharge_explicit=embedcharge_explicit,
            link_atom_method=link_atom_method,
            mm_backend=mm_backend,
            openmm_cpu_fp64=openmm_cpu_fp64,
            use_cmap=use_cmap,
        )

        _echo_detail(
            f"[all] dispatch scan: input={layered_pdb.name}, "
            f"stages={len(scan_stage_literals)}, preopt={'yes' if scan_preopt_use else 'no'}, "
            f"endopt={'yes' if scan_endopt_use else 'no'}, out={scan_dir}"
        )
        _echo("[all] mlmm scan " + " ".join(scan_args))

        _run_cli_main("scan", _scan_cli.cli, scan_args, on_nonzero="raise", on_exception="raise", prefix="all")

        try:
            scan_result = json.loads((scan_dir / "result.json").read_text(encoding="utf-8"))
            if not isinstance(scan_result, dict):
                raise ValueError("scan result is not an object")
        except (OSError, ValueError) as exc:
            raise click.ClickException(
                f"[all] Could not read the scan outcome from {scan_dir / 'result.json'}: {exc}"
            ) from exc
        if scan_preopt_use or any(stage.get("optimizer_status") for stage in scan_result.get("stages", [])):
            path_optimizers.add("lbfgs" if scan_opt_mode_use == "grad" else "rfo")

        # Collect stage results — prefer XYZ (full precision), keep PDB as ref for topology
        stage_results: List[Path] = []
        stage_refs: List[Path] = []
        for st in sorted(
            scan_dir.glob("stage_*"),
            key=lambda path: int(path.name.removeprefix("stage_")),
        ):
            if not st.is_dir():
                continue
            xyz = st / "result.xyz"
            pdb = st / "result.pdb"
            if xyz.exists():
                stage_results.append(xyz.resolve())
                stage_refs.append(pdb.resolve() if pdb.exists() else layered_pdb)
            elif pdb.exists():
                stage_results.append(pdb.resolve())
                stage_refs.append(pdb.resolve())
        if not stage_results:
            raise click.ClickException("[all] No stage result files found under scan/.")
        if scan_result.get("scientific_status") != "success":
            if not _scan_terminal_seeds_usable(scan_result, stage_results):
                reasons = scan_result.get("scientific_status_reasons") or []
                detail = "; ".join(str(reason) for reason in reasons) or "unknown reason"
                raise click.ClickException(
                    f"[all] Staged scan did not produce usable terminal seeds: {detail}"
                )
            _echo("[all] WARNING: Scan has incomplete intermediate steps; continuing from valid terminal seeds.", err=True)
        scan_diagnostics = {key: scan_result[key] for key in (
            "scientific_status", "scientific_status_reasons", "stages",
            "preopt_converged", "stage_outcomes",
        ) if key in scan_result}
        _echo_detail("[all] Collected scan stage files:")
        for p in stage_results:
            _echo_detail(f"  - {p}")

        # Input series to path_search: [preopt result (if available), scan stage results ...]
        # When scan ran with --preopt, its optimized reactant geometry lives in
        # scan/preopt/result.xyz (full precision) or result.pdb. Using this
        # avoids repeating endpoint preoptimization inside path_search.
        preopt_xyz = scan_dir / "preopt" / "result.xyz"
        preopt_pdb = scan_dir / "preopt" / "result.pdb"
        if preopt_xyz.exists():
            init0_geom = preopt_xyz.resolve()
            init0_ref = layered_pdb          # layered PDB has authoritative B-factor layers
        elif preopt_pdb.exists():
            init0_geom = preopt_pdb.resolve()
            init0_ref = layered_pdb
        else:
            # No preopt output — fall back to original layered PDB
            init0_geom = layered_pdb
            init0_ref = layered_pdb
        pockets_for_path = [init0_geom] + stage_results
        refs_for_path = [init0_ref] + stage_refs
        _echo_detail(f"[all] Using scan initial endpoint: {init0_geom}")
    else:
        # Multi-structure standard route: use layered full-system PDBs
        pockets_for_path = list(layered_inputs)

    # --- Global pre-alignment for coordinate continuity across segments ---
    # Scan stages keep the frame and the frozen atoms of their input.
    if not resuming and not refine_path and not has_scan and len(pockets_for_path) >= 2:
        try:
            _echo("[all] Pre-aligning all input structures to first frame...")
            _align_dir = path_dir / "pre_align"
            ensure_dir(_align_dir)
            _bfs = read_bfactors_from_pdb(pockets_for_path[0])
            _fa = sorted(
                {i for i, bf in enumerate(_bfs) if bf >= 15.0}
                | set(effective_freeze_atoms)
            )
            if _fa:
                _geoms = [geom_loader(str(p), coord_type="cart") for p in pockets_for_path]
                for _g in _geoms:
                    _g.freeze_atoms = np.array(_fa, dtype=int)
                _calc_kw = _stage_calc_kwargs(
                    resolved_calc_template,
                    input_pdb=pockets_for_path[0],
                    real_parm7=real_parm7_path,
                    model_pdb=ml_region_pdb,
                    charge=q_int,
                    spin=spin,
                    use_bfactor_layers=True,
                )
                _align_calc = _mlmm_calc(**_calc_kw)
                try:
                    alignment_results = align_and_refine_sequence_inplace(
                        _geoms,
                        shared_calc=_align_calc,
                        out_dir=_align_dir / "refine",
                        verbose=True,
                    )
                finally:
                    for _g in _geoms:
                        if getattr(_g, "calculator", None) is _align_calc:
                            _g.calculator = None
                    _close_align = getattr(_align_calc, "close", None)
                    if callable(_close_align):
                        _close_align()
                if any(
                    result.get("scan", {}).get("n_steps", 0) > 0
                    for result in alignment_results
                ):
                    path_optimizers.add("lbfgs")
                failed_pairs = alignment_failed_pair_indices(alignment_results)
                if failed_pairs:
                    raise click.ClickException(
                        "Input alignment did not converge for pair(s): "
                        + ", ".join(str(index) for index in failed_pairs)
                    )
                _new_pockets: List[Path] = []
                for _i, (_g, _orig) in enumerate(zip(_geoms, pockets_for_path)):
                    _xyz = _align_dir / f"{_i:03d}.xyz"
                    _xyz.write_text(_g.as_xyz() + "\n")
                    _pdb = _align_dir / f"{_i:03d}.pdb"
                    convert_xyz_to_pdb(_xyz, _orig, _pdb)
                    _new_pockets.append(_pdb)
                pockets_for_path = _new_pockets
                _echo("[all] Pre-alignment completed.")
        except Exception as e:
            raise click.ClickException(
                f"Path pre-alignment failed: {e}"
            ) from e

    # Stage 2: Path search on full-system layered PDBs
    mep_mode_label = mep_mode_kind.upper()
    # These outputs are produced below for a new MEP and recovered in place for
    # resume.  Define them before the mutually exclusive path branches so every
    # downstream summary/copy path has the same contract.
    final_trj = (out_dir if resuming else path_dir) / "mep_trj.xyz"
    current_path_images: Dict[str, Path] = {}
    if refine_path and not resuming:
        _echo_section(
            f"====== [all] Stage 2/{stage_total} — MEP search on full-system "
            f"layered PDBs (recursive {mep_mode_label}) ======"
        )

        # Build path_search CLI args using *repeated* options (robust for Click)
        ps_args: List[str] = []

        # Inputs: single -i followed by all layered full-system PDBs
        ps_args.append("-i")
        for p in pockets_for_path:
            ps_args.append(str(p))

        # Charge & spin
        ps_args.extend(["-q", str(q_int)])
        ps_args.extend(["-m", str(int(spin))])
        ps_args.extend(["--parm", str(real_parm7_path)])
        # Layered PDBs use automatic B-factor detection by default.
        ps_args.append("--detect-layer" if detect_layer else "--no-detect-layer")
        ps_args.extend(model_pdb_args)

        # User-tunable parent defaults stay absent so child YAML remains the
        # effective middle layer. Pipeline-owned output paths are always set.
        ps_args.extend(
            _build_path_child_argv(
                explicit_params,
                mep_mode=mep_mode_kind,
                dmf_backend=dmf_backend,
                max_nodes=max_nodes,
                gsm_param=gsm_param,
                max_cycles_gsm=max_cycles_gsm,
                max_cycles_dmf=max_cycles_dmf,
                climb=climb,
                dump=dump,
                pre_opt=pre_opt,
                convert_files=convert_files,
                thresh=thresh,
                thresh_gsm=thresh_gsm,
                thresh_dmf=thresh_dmf,
            )
        )
        # The single-structure optimizer is a CLI selector without a YAML key.
        ps_args.extend(["--opt-mode", str(opt_mode_norm)])
        _append_cli_arg(ps_args, "--print-every", print_every_override)
        # path-search only: the recursive splitter is the sole consumer, so this
        # stays out of the argv builder shared with the path-opt child.
        if "max_depth" in explicit_params and max_depth is not None:
            ps_args.extend(["--max-depth", str(int(max_depth))])
        ps_args.extend(["--out-dir", str(path_dir)])
        if not tsopt_reference_mode_enabled:
            ps_args.append("--no-write-hei-mode-cache")
        if args_yaml is not None:
            ps_args.extend(["--config", str(args_yaml)])

        # Provide --ref-pdb for topology/B-factor info (one per input)
        # MUST use layered PDBs (with B-factor layer info) so that downstream
        # PDB conversion preserves ML/MovableMM/FrozenMM layer encoding.
        ps_args.append("--ref-pdb")
        if is_single and has_scan:
            # single+scan: use refs_for_path which maps to each pocket (XYZ→PDB ref)
            for ref in refs_for_path:
                ps_args.append(str(ref))
        else:
            for lp in layered_inputs:
                ps_args.append(str(lp))

        from mlmm.workflows._all_helpers import append_backend_forwarding_args
        append_backend_forwarding_args(
            ps_args,
            backend=backend,
            embedcharge=embedcharge,
            embedcharge_cutoff=embedcharge_cutoff,
            embedcharge_explicit=embedcharge_explicit,
            link_atom_method=link_atom_method,
            mm_backend=mm_backend,
            openmm_cpu_fp64=openmm_cpu_fp64,
            use_cmap=use_cmap,
        )

        _echo_detail(
            f"[all] dispatch path-search: inputs={len(pockets_for_path)}, "
            f"mode=recursive-{mep_mode_kind}, preopt={'yes' if pre_opt else 'no'}, "
            f"detect_layer={'yes' if detect_layer else 'no'}, out={path_dir}"
        )
        _echo("[all] mlmm path-search " + " ".join(ps_args))

        _run_cli_main("path_search", _path_search.cli, ps_args, on_nonzero="raise", on_exception="raise", prefix="all")
    elif not resuming:
        # --no-refine-path: run path-opt between each adjacent pair and concatenate.
        _echo_section(
            f"====== [all] Stage 2/{stage_total} — MEP path-opt on full-system "
            f"layered PDBs (single-pass {mep_mode_label} per pair) ======"
        )

        if len(pockets_for_path) < 2:
            raise click.ClickException("[all] Need at least two structures for path-opt MEP concatenation.")

        ensure_dir(path_dir)
        combined_blocks: List[str] = []
        path_opt_segments: List[Dict[str, Any]] = []
        path_opt_preopt_convergences: List[Optional[bool]] = []
        mep_ref_pdb: Optional[Path] = None

        for pair_pos in range(len(pockets_for_path) - 1):
            # Array access remains zero-based; every public segment identifier
            # follows the documented one-based seg_01, seg_02, ... contract.
            seg_idx = pair_pos + 1
            p_left = pockets_for_path[pair_pos]
            p_right = pockets_for_path[pair_pos + 1]
            seg_tag = f"seg_{seg_idx:02d}"
            seg_out = path_dir / f"{seg_tag}_mep"
            ensure_dir(seg_out)

            po_args: List[str] = [
                "-i", str(p_left), str(p_right),
                "-q", str(q_int),
                "-m", str(int(spin)),
                "--parm", str(real_parm7_path),
            ]
            # When the single+scan route handed over XYZ pockets, forward the
            # layered-template ref PDB so path-opt can overlay the XYZ
            # coordinates onto full ML/MM topology (path-search receives these too).
            ref_pdb_for_seg: Optional[Path] = None
            if is_single and has_scan:
                ref_pdb_for_seg = refs_for_path[pair_pos]
                po_args.extend(["--ref-pdb", str(ref_pdb_for_seg)])
            elif p_left.suffix.lower() == ".pdb":
                ref_pdb_for_seg = p_left
            elif p_right.suffix.lower() == ".pdb":
                ref_pdb_for_seg = p_right
            if pair_pos == 0:
                mep_ref_pdb = ref_pdb_for_seg
            # Forward explicit automatic layer detection.
            po_args.append("--detect-layer" if detect_layer else "--no-detect-layer")
            po_args.extend(model_pdb_args)
            po_args.extend(
                _build_path_child_argv(
                    explicit_params,
                    mep_mode=mep_mode_kind,
                    dmf_backend=dmf_backend,
                    max_nodes=max_nodes,
                    gsm_param=gsm_param,
                    max_cycles_gsm=max_cycles_gsm,
                    max_cycles_dmf=max_cycles_dmf,
                    climb=climb,
                    dump=dump,
                    pre_opt=pre_opt,
                    convert_files=convert_files,
                    thresh=thresh,
                    thresh_gsm=thresh_gsm,
                    thresh_dmf=thresh_dmf,
                )
            )
            po_args.extend(["--opt-mode", str(opt_mode_norm)])
            _append_cli_arg(po_args, "--print-every", print_every_override)
            po_args.extend(["--out-dir", str(seg_out)])
            # Pipeline-owned machine contract: the aggregate reads this child's
            # real MEP convergence from result.json.
            po_args.append("--out-json")
            from mlmm.workflows._all_helpers import append_backend_forwarding_args
            append_backend_forwarding_args(
                po_args,
                backend=backend,
                embedcharge=embedcharge,
                embedcharge_cutoff=embedcharge_cutoff,
                embedcharge_explicit=embedcharge_explicit,
                link_atom_method=link_atom_method,
                mm_backend=mm_backend,
                openmm_cpu_fp64=openmm_cpu_fp64,
                use_cmap=use_cmap,
                args_yaml=args_yaml,
            )

            _echo_detail(
                f"[all] dispatch path-opt pair {seg_idx}/{len(pockets_for_path) - 1}: "
                f"mode={mep_mode_kind}, preopt={'yes' if pre_opt else 'no'}, "
                f"climb={'yes' if climb else 'no'}, out={seg_out}"
            )
            _echo("[all] mlmm path-opt " + " ".join(po_args))
            _run_cli_main("path_opt", _path_opt.cli, po_args, on_nonzero="raise", on_exception="raise", prefix="all")

            seg_converged = _read_path_opt_segment_converged(seg_out)
            try:
                methods = json.loads((seg_out / "result.json").read_text(encoding="utf-8")).get("path_optimizers", [])
                if isinstance(methods, list):
                    path_optimizers.update(method for method in methods if method in ("lbfgs", "rfo"))
            except (OSError, ValueError, AttributeError) as exc:
                logger.warning("Could not read path-opt citation provenance: %s", exc)
            if pre_opt:
                path_opt_preopt_convergences.append(
                    _read_path_opt_preopt_converged(seg_out)
                )

            # --- Post-processing per segment ---
            seg_trj = seg_out / "final_geometries_trj.xyz"
            if not seg_trj.exists():
                raise click.ClickException(
                    f"[all] path-opt segment {seg_idx} did not produce final_geometries_trj.xyz"
                )

            # Copy per-segment trajectory to path_dir
            try:
                seg_mep_trj = path_dir / f"mep_seg_{seg_idx:02d}_trj.xyz"
                shutil.copy2(seg_trj, seg_mep_trj)
                if convert_files and ref_pdb_for_seg is not None:
                    _path_search._maybe_convert_to_pdb(
                        seg_mep_trj,
                        ref_pdb_path=ref_pdb_for_seg,
                        out_path=path_dir / f"mep_seg_{seg_idx:02d}.pdb",
                    )
            except Exception as e:
                _echo(
                    f"[all] WARNING: failed to emit per-segment trajectory copies for segment {seg_idx:02d}: {e}",
                    err=True,
                )

            # Mirror HEI artifacts
            hei_src = seg_out / "hei.xyz"
            if hei_src.exists():
                try:
                    shutil.copy2(hei_src, path_dir / f"hei_seg_{seg_idx:02d}.xyz")
                    hei_pdb_src = seg_out / "hei.pdb"
                    if hei_pdb_src.exists():
                        shutil.copy2(hei_pdb_src, path_dir / f"hei_seg_{seg_idx:02d}.pdb")
                except Exception as e:
                    _echo(
                        f"[all] WARNING: failed to prepare HEI artifacts for segment {seg_idx:02d}: {e}",
                        err=True,
                    )

            # Parse trajectory blocks for concatenation and energy extraction
            raw_blocks = read_xyz_as_blocks(seg_trj, strict=True)
            blocks = ["\n".join(b) + "\n" for b in raw_blocks]
            if not blocks:
                raise click.ClickException(
                    f"[all] No frames read from path-opt segment {seg_idx} trajectory: {seg_trj}"
                )
            # Skip duplicate first frame for subsequent segments
            if pair_pos > 0:
                blocks = blocks[1:]
            combined_blocks.extend(blocks)

            # Segment energetics require one finite energy for every frame.
            energies_seg = _required_xyz_block_energies(
                raw_blocks,
                path=seg_trj,
                context=f"path-opt segment {seg_idx}",
            )

            # Parse first/last frame coordinates for bond-change detection
            first_last = None
            try:
                first_last = xyz_blocks_first_last(raw_blocks, path=seg_trj)
            except Exception as e:
                _echo(
                    f"[all] WARNING: failed to parse first/last frames for segment {seg_idx:02d}: {e}",
                    err=True,
                )

            path_opt_segments.append(
                {
                    "index": seg_idx,
                    "tag": seg_tag,
                    "energies": energies_seg,
                    "traj": seg_trj,
                    "inputs": (p_left, p_right),
                    "first_last": first_last,
                    # Preserve the child MEP numerical signal for aggregation.
                    "converged": seg_converged,
                }
            )

        # --- Concatenated MEP trajectory ---
        final_trj = path_dir / "mep_trj.xyz"
        try:
            final_trj.write_text("".join(combined_blocks), encoding="utf-8")
            _echo(f"[all] Wrote concatenated MEP trajectory: {final_trj}", narrative=True)
        except Exception as e:
            raise click.ClickException(f"[all] Failed to write concatenated MEP: {e}")

        # Energy plot for concatenated trajectory
        current_path_images = {}
        manifest.declare("path_opt.mep_plot", [path_dir / "mep_plot.png"])
        manifest.declare("path_opt.energy_diagram", [path_dir / "energy_diagram_MEP.png"])
        if plot_enabled():
            try:
                run_trj2fig(final_trj, [path_dir / "mep_plot.png"], unit="kcal", reference="init", reverse_x=False)
                close_matplotlib_figures()
                current_plot = manifest.claim_optional("path_opt.mep_plot")
                if current_plot is not None:
                    current_path_images[current_plot.name] = current_plot
                    _echo_detail(f"[plot] Saved energy plot → '{current_plot}'")
            except Exception as e:
                _echo(f"[plot] WARNING: Failed to plot concatenated MEP: {e}", err=True)

        # PDB conversion of concatenated trajectory
        try:
            if convert_files and mep_ref_pdb is not None:
                mep_pdb_dest = path_dir / "mep_trj.pdb"
                mep_pdb_path = _path_search._maybe_convert_to_pdb(
                    final_trj,
                    ref_pdb_path=mep_ref_pdb,
                    out_path=mep_pdb_dest,
                )
                if mep_pdb_path is not None:
                    shutil.copy2(mep_pdb_path, out_dir / mep_pdb_path.name)
                    _echo_detail(f"[all] Copied concatenated MEP PDB → {out_dir / mep_pdb_path.name}")
        except Exception as e:
            _echo(
                f"[all] WARNING: Failed to convert/copy concatenated MEP to PDB: {e}",
                err=True,
            )

        # --- Energy diagram ---
        energy_diagrams_po: List[Dict[str, Any]] = []
        try:
            segment_labels = _build_global_segment_labels(
                [int(info["index"]) for info in path_opt_segments]
            )
            labels: List[str] = []
            energies_chain: List[float] = []
            for position, seg_info in enumerate(path_opt_segments):
                Es = [float(x) for x in seg_info.get("energies", [])]
                start, ts_label, end = segment_labels[3 * position : 3 * position + 3]
                if 1 <= _path_opt._select_hei_index(Es) <= len(Es) - 2:
                    labels.extend((start, ts_label, end))
                    energies_chain.extend((Es[0], Es[_path_opt._select_hei_index(Es)], Es[-1]))
                else:
                    # An endpoint HEI is not a TS: the interval keeps only its ends.
                    labels.extend((start, end))
                    energies_chain.extend((Es[0], Es[-1]))
            if labels and energies_chain and len(labels) == len(energies_chain):
                title_note = (
                    f"({mep_mode_label}; all segments)"
                    if len(path_opt_segments) > 1
                    else f"({mep_mode_label})"
                )
                diag_payload = _write_segment_energy_diagram(
                    path_dir / "energy_diagram_MEP",
                    labels=labels,
                    energies_eh=energies_chain,
                    title_note=title_note,
                )
                if diag_payload:
                    energy_diagrams_po.append(diag_payload)
                    if diag_payload.get("image_written") is True:
                        current_diagram = manifest.claim_optional("path_opt.energy_diagram")
                        if current_diagram is not None:
                            current_path_images[current_diagram.name] = current_diagram
        except Exception as e:
            _echo(
                f"[diagram] WARNING: Failed to build {mep_mode_label} diagram "
                f"for path-opt branch: {e}",
                err=True,
            )

        # --- Bond change detection and summary.json ---
        segments_summary: List[Dict[str, Any]] = []
        raw_path_outcomes: List[Dict[str, Any]] = []
        bond_cfg = dict(_bond_cfg_shared)
        for seg_idx, info in enumerate(path_opt_segments, start=1):
            Es = [float(x) for x in info.get("energies", [])]
            if not Es:
                continue
            # An endpoint HEI is not a reaction step and `max(E) - E[0]` is not
            # a barrier; build no segment for it, as path-search does.
            hei = _path_opt._select_hei_index(Es)
            if not (1 <= hei <= len(Es) - 2):
                _echo(
                    f"[{info['tag']}] WARNING: HEI is at an endpoint (idx={hei}). "
                    "Returning the raw path.",
                    err=True,
                )
                raw_path_outcomes.append(
                    _path_search._raw_path_outcome(
                        f"raw_{info['tag']}", engine_converged=info.get("converged")
                    ).to_dict()
                )
                continue
            barrier = _path_opt.mep_barrier_kcal(Es)
            delta = (Es[-1] - Es[0]) * AU2KCALPERMOL
            bond_summary = ""
            try:
                first_last = info.get("first_last")
                if first_last:
                    elems, c_first, c_last = first_last
                else:
                    elems, c_first, c_last = read_xyz_first_last(Path(info["traj"]))
                gL = _geom_from_angstrom(elems, c_first, [])
                gR = _geom_from_angstrom(elems, c_last, [])
                changed, bond_summary = _path_search._has_bond_change(gL, gR, bond_cfg)
                if not changed:
                    bond_summary = "(no covalent changes detected)"
            except Exception as e:
                _echo(
                    f"[all] WARNING: Failed to detect bond changes for segment {seg_idx:02d}: {e}",
                    err=True,
                )
                bond_summary = "(bond-change analysis unavailable)"

            segments_summary.append(
                {
                    "index": seg_idx,
                    "tag": info.get("tag", f"seg_{seg_idx:02d}"),
                    "kind": "seg",
                    "converged": info.get("converged"),
                    "barrier_kcal": float(barrier),
                    "delta_kcal": float(delta),
                    "bond_changes": bond_summary,
                }
            )

        po_summary: Dict[str, Any] = {
            "out_dir": str(path_dir),
            "n_images": len(read_xyz_as_blocks(final_trj)),
            "n_segments": len(segments_summary),
            "segments": segments_summary,
            "path_optimizers": sorted(path_optimizers),
        }
        if raw_path_outcomes:
            po_summary["stage_outcomes"] = raw_path_outcomes
        if pre_opt:
            from mlmm.workflows._outcomes import combine_step_convergence

            po_summary["preopt_requested"] = True
            po_summary["preopt_converged"] = combine_step_convergence(
                path_opt_preopt_convergences
            )
        else:
            po_summary["preopt_requested"] = False
            po_summary["preopt_converged"] = None
        if energy_diagrams_po:
            po_summary["energy_diagrams"] = list(energy_diagrams_po)
        _enrich_summary(
            po_summary,
            pipeline_mode="path-search" if refine_path else "path-opt",
            out_dir=out_dir,
            manifest=manifest,
            calculator_config=resolved_calc_template.materialize(),
            mep_trajectory=final_trj,
            mlip_backend=mlip_backend_resolved,
            mlip_model=mlip_model_resolved,
            mlip_precision=mlip_precision_resolved,
            mlip_precision_post=mlip_precision_post_resolved,
            charge=q_int,
            spin=spin,
            freeze_atoms=effective_freeze_atoms,
            command=command_str,
            config=_summary_config(),
        )
        _publish_root_summary(
            po_summary, warn_on_failure=True, echo=True, mirrors=summary_mirrors
        )

    if not resuming:
        import re as _resume_re

        source_summary = path_dir / "summary.json"
        manifest.record_current("path.summary", source_summary)
        for artifact in sorted(path_dir.glob("hei_seg_*.*")):
            match = _resume_re.match(r"hei_seg_(\d+)$", artifact.stem)
            if match is None:
                continue
            index = int(match.group(1))
            if artifact.suffix.lower() == ".pdb":
                key = f"path.hei_ref.{index:02d}"
            elif artifact.suffix.lower() == ".gjf":
                key = f"path.hei_gjf.{index:02d}"
            else:
                key = f"path.hei.{index:02d}"
            if key not in manifest.expected:
                manifest.record_current(key, artifact)
        for artifact in sorted(path_dir.glob("mep_seg_*_trj.xyz")):
            match = _resume_re.match(r"mep_seg_(\d+)_trj$", artifact.stem)
            if match is not None:
                index = int(match.group(1))
                manifest.record_current(
                    f"path.mep.{index:02d}.trajectory", artifact
                )
        for index, artifact in preferred_endpoint_trajectories(path_dir):
            key = f"path.segment.{index:02d}.endpoint_trajectory"
            if key not in manifest.expected:
                manifest.record_current(key, artifact)
        _persist_run_manifest(manifest, out_dir)

    # Stage 3: Merge (performed by path_search when --ref-pdb was supplied)
    _echo_section(f"====== [all] Stage 3/{stage_total} — Core MEP outputs ======")
    _echo_detail(f"[all] Final products can be found under: {out_dir}")
    _echo_detail("  - mep_trj.xyz              (concatenated MEP trajectory)")
    _echo_detail("  - mep_trj.pdb / mep_trj.cif (coordinate companions when topology is available)")
    _echo_detail("  - summary.json             (segment barriers, ΔE, bond changes)")
    _echo_detail("  - mep_plot.png / energy_diagram_MEP.png / summary.log")
    _echo_detail(f"[all] Raw per-segment MEP-engine files stay under: {path_dir}")
    _echo_detail("  - mep_seg_XX_trj.xyz       (per-segment trajectories)")
    _echo_detail("  - hei_seg_XX.xyz/.pdb      (HEI per segment)")
    _echo_section("====== [all] Core MEP pipeline finished ======")

    summary_json_path = path_dir / "summary.json"
    summary_loaded = {}
    if summary_json_path.exists():
        try:
            summary_loaded = json.loads(summary_json_path.read_text(encoding="utf-8")) or {}
        except Exception:
            summary_loaded = {}
    summary: Dict[str, Any] = summary_loaded if isinstance(summary_loaded, dict) else {}
    if scan_diagnostics is None and resuming:
        scan_diagnostics = (previous_root_summary or {}).get("scan")
    if scan_diagnostics is not None:
        summary["scan"] = scan_diagnostics
    summary["resume_identity"] = resume_identity
    if resuming:
        summary["energy_diagrams"] = retained_energy_diagrams(
            previous_root_summary or summary,
            int(resume_segment),
        )
        summary.pop("pipeline_stop", None)
        summary.pop("stopped_segments", None)
        summary["stopped_before_irc"] = False
        summary["resumed_from_segment"] = int(resume_segment)
    else:
        summary.pop("resumed_from_segment", None)
    path_optimizers.update(summary.get("path_optimizers", []))
    summary["path_optimizers"] = sorted(path_optimizers)
    # The written MEP diagram is moved to the root as energy_diagram_MEP.png.
    for diagram in summary.get("energy_diagrams", []) or []:
        if (
            isinstance(diagram, dict)
            and diagram.get("image")
            and str(diagram.get("name", "")).lower().endswith("mep")
        ):
            diagram["image"] = str(out_dir / "energy_diagram_MEP.png")

    def _enrich_root_summary(target: Dict[str, Any]) -> None:
        _enrich_summary(
            target,
            pipeline_mode="path-search" if refine_path else "path-opt",
            out_dir=out_dir,
            manifest=manifest,
            calculator_config=resolved_calc_template.materialize(),
            mep_trajectory=final_trj,
            mlip_backend=mlip_backend_resolved,
            mlip_model=mlip_model_resolved,
            mlip_precision=mlip_precision_resolved,
            mlip_precision_post=mlip_precision_post_resolved,
            charge=q_int,
            spin=spin,
            freeze_atoms=effective_freeze_atoms,
            command=command_str,
            config=_summary_config(),
        )

    def _publish_provisional_root_summary(post_segments: Sequence[Dict[str, Any]] = ()) -> None:
        # The root keeps the fail-closed provisional verdict until
        # post-processing re-authors it; resume_identity and the segments
        # finished so far let --resume-segment continue a run that stopped.
        root_summary = deepcopy(summary)
        _enrich_root_summary(root_summary)
        root_summary["post_segments"] = _json_safe(list(post_segments))
        _publish_root_summary(root_summary)

    def _copy_path_outputs_to_root(keep_source: bool = False) -> None:
        # Thin wrapper preserving the closure-captured helper signature.
        # Body extracted to mlmm.workflows._all_helpers so it is unit-
        # testable and the cli() body shrinks one slot.
        from mlmm.workflows._all_helpers import copy_path_outputs_to_root
        copy_path_outputs_to_root(
            path_dir,
            out_dir,
            warn_fn=lambda msg: _echo(msg, err=True),
            image_names=None if refine_path else current_path_images.keys(),
            keep_source=keep_source,
        )

    post_segment_logs: List[Dict[str, Any]] = (
        retained_post_segments(previous_root_summary or {}, int(resume_segment))
        if resuming
        else []
    )
    # The MEP outputs are at the root before post-processing, as in
    # pdb2reaction, so the provisional root lists existing files; the copies
    # under path_dir stay for summary.log and the final move. On resume only
    # the outputs still under path_dir (a run that stopped) are copied.
    _copy_path_outputs_to_root(keep_source=True)
    if refine_path or resuming:
        # The raw path-search summary reads as success, and a resumed run's old
        # root keeps its final verdict; publish the provisional root, with the
        # segments a resume keeps, before post-processing starts.
        _publish_provisional_root_summary(post_segment_logs)
    segments = _read_summary(summary_json_path)
    energy_diagrams: List[Dict[str, Any]] = []
    existing_diagrams = summary.get("energy_diagrams", [])
    if isinstance(existing_diagrams, list):
        energy_diagrams.extend(existing_diagrams)

    def _write_pipeline_summary_log(post_segment_logs: Sequence[Dict[str, Any]]) -> None:
        # Payload assembly extracted to mlmm.workflows._all_helpers; the
        # I/O wrapper here keeps the original closure capture + error
        # routing semantics so callers do not change.
        from mlmm.workflows._all_helpers import build_pipeline_summary_payload
        nonlocal citation_post_segments
        citation_post_segments = list(post_segment_logs)
        try:
            summary_payload = build_pipeline_summary_payload(
                out_dir=out_dir,
                path_dir=path_dir,
                summary=summary,
                refine_path=refine_path,
                pipeline_mode_label=all_mode_display,
                thresh=thresh,
                thresh_post=thresh_post,
                flatten=flatten,
                do_tsopt=do_tsopt,
                do_thermo=do_thermo,
                do_dft=do_dft,
                opt_mode_norm=opt_mode_norm,
                opt_mode_post=opt_mode_post,
                path_opt_mode=path_optimizer_mode,
                preopt=bool(pre_opt),
                post_opt_mode=tsopt_opt_mode_default,
                ts_opt_mode=tsopt_opt_mode_default,
                endpoint_opt_mode=endpoint_opt_mode_default,
                mep_mode=mep_mode_kind,
                dmf_backend=dmf_backend_effective,
                dmf_correlated=dmf_correlated_effective,
                command_str=command_str,
                q_int=q_int,
                spin=spin,
                post_segment_logs=post_segment_logs,
                mlip_backend=mlip_backend_resolved,
                mlip_model=mlip_model_resolved,
                mlip_model_label=_mlip_model_label_resolved,
                mlip_task=_mlip_task_resolved,
                mlip_precision=mlip_precision_resolved,
                mlip_precision_post=mlip_precision_post_resolved,
            )
            summary_payload["quadmac"] = quadmac_enabled
            summary_payload["layer_counts"] = dict(_layer_summary_counts)
            # summary.log lists the root summary.json, so it must exist first.
            _publish_root_summary(summary, warn_on_failure=True, mirrors=summary_mirrors)
            _copy_path_outputs_to_root()
            summary_payload["current_output_paths"] = [
                path.relative_to(out_dir).as_posix()
                for path in _refresh_current_public_outputs(manifest, out_dir)
                if path.is_relative_to(out_dir)
            ]
            write_summary_log(path_dir / "summary.log", summary_payload)
            _copy_path_outputs_to_root()
        except (OSError, KeyError, ValueError, TypeError) as e:
            _echo(f"[write] WARNING: Failed to write summary.log: {e}", err=True)

    # Optional Stage 4: TSOPT / THERMO / DFT (per reactive segment)
    if not (do_tsopt or do_thermo or do_dft):
        if refine_path:
            # The path-search child summary records its own command and no all options.
            _enrich_root_summary(summary)
        _write_pipeline_summary_log([])
        _publish_root_summary(summary, mirrors=summary_mirrors, finalize=True)
        # Elapsed time
        _emit_final_summary(
            out_dir,
            time_start,
            manifest,
            citation_payload=_all_method_citation_payload(),
        )
        return

    _echo_section(f"====== [all] Stage 4/{stage_total} — Post-processing per reactive segment ======")

    # Use segment summary from path_search / path-opt
    if not segments:
        _echo("[post] No segments found in summary; nothing to do.", narrative=True)
        summary["pipeline_stop"] = {"stage": "post", "reason": "no_segments"}
        if refine_path:
            _enrich_root_summary(summary)
        _write_pipeline_summary_log([])
        _publish_root_summary(summary, mirrors=summary_mirrors, finalize=True)
        _emit_final_summary(
            out_dir,
            time_start,
            manifest,
            citation_payload=_all_method_citation_payload(),
        )
        return

    # Process ordinary MEP/TS candidates independently of bond diagnostics.
    all_reactive = [s for s in segments if _is_reactive_segment(s)]
    reactive = [
        s for s in all_reactive
        if not resuming
        or int(s.get("index", 0) or 0) >= int(resume_segment)
    ]
    if not all_reactive:
        _echo("[post] No TS-capable segments. Skipping TS/thermo/DFT.", narrative=True)
        summary["pipeline_stop"] = {"stage": "post", "reason": "no_reactive_segment"}
        if refine_path:
            _enrich_root_summary(summary)
        _write_pipeline_summary_log([])
        _publish_root_summary(summary, mirrors=summary_mirrors, finalize=True)
        _emit_final_summary(
            out_dir,
            time_start,
            manifest,
            citation_payload=_all_method_citation_payload(),
        )
        return

    tsopt_seg_energies: List[Tuple[float, float, float]] = []
    g_mlip_seg_energies: List[Tuple[float, float, float]] = []
    dft_seg_energies: List[Tuple[float, float, float]] = []
    g_dft_mlip_seg_energies: List[Tuple[float, float, float]] = []
    irc_trj_for_all: List[Tuple[Path, bool]] = []
    pipeline_stop: Optional[Dict[str, Any]] = None
    stopped_segments: List[Dict[str, Any]] = []

    def _restore_prior_energy(key: str, target: List[Tuple[float, float, float]]) -> None:
        for prior in post_segment_logs:
            block = prior.get(key)
            values = block.get("energies_au") if isinstance(block, dict) else None
            if not isinstance(values, list) or len(values) != 3:
                continue
            try:
                triple = tuple(float(value) for value in values)
            except (TypeError, ValueError):
                continue
            if np.isfinite(triple).all():
                target.append(triple)

    if resuming:
        _restore_prior_energy("mlip", tsopt_seg_energies)
        _restore_prior_energy("gibbs_mlip", g_mlip_seg_energies)
        _restore_prior_energy("dft_mlmm", dft_seg_energies)
        _restore_prior_energy("gibbs_dft_mlip", g_dft_mlip_seg_energies)
        # The inherited segments keep their stops before IRC.
        for prior in post_segment_logs:
            stop = prior.get("pipeline_stop")
            if not isinstance(stop, dict) or stop.get("stage") != "before_irc":
                continue
            stopped_segments.append(
                {"stage": "before_irc", "segment": stop.get("segment"), "reason": stop.get("reason")}
            )
            if pipeline_stop is None:
                pipeline_stop = dict(stop)
                summary["stopped_before_irc"] = True
                summary["pipeline_stop"] = dict(pipeline_stop)
                summary["stopped_segments"] = stopped_segments
        for prior in post_segment_logs:
            trajectory = prior.get("irc_traj")
            if not trajectory:
                continue
            path = Path(str(trajectory))
            if path.is_file():
                assignment = prior.get("endpoint_assignment")
                reverse = bool(
                    assignment.get("reversed", False)
                    if isinstance(assignment, dict)
                    else False
                )
                irc_trj_for_all.append((path, reverse))

    # For each reactive segment
    for s in reactive:
        _publish_provisional_root_summary(post_segment_logs)
        seg_idx = int(s.get("index", 0) or 0)
        seg_tag = s.get("tag", f"seg_{seg_idx:02d}")
        _echo_section(f"--- [post] seg_{seg_idx:02d} ({seg_tag}) ---")

        seg_root = path_dir  # MEP-engine scratch root (hei_seg_/mep_seg_ live here, under _work/)
        seg_dir = out_dir / SEGMENTS_DIRNAME / f"seg_{seg_idx:02d}"  # per-segment deliverables
        ensure_dir(seg_dir)
        multi_segment_post = len(all_reactive) > 1
        freq_out_dir_segment = freq_out_dir
        dft_out_dir_segment = dft_out_dir
        if multi_segment_post:
            if freq_out_dir is not None and freq_out_dir.is_absolute():
                freq_out_dir_segment = freq_out_dir / f"seg_{seg_idx:02d}"
            if dft_out_dir is not None and dft_out_dir.is_absolute():
                dft_out_dir_segment = dft_out_dir / f"seg_{seg_idx:02d}"

        # HEI pocket file prepared by path_search (only for bond-change segments)
        hei_pocket_pdb = _ensure_hei_pocket_pdb(
            seg_root, seg_idx, Path(layered_inputs[0]) if layered_inputs else None
        )
        if not hei_pocket_pdb.exists():
            _echo(f"[post] WARNING: HEI pocket PDB not found for segment {seg_idx:02d}; skipping TSOPT.", err=True)
            continue

        # 4.1 TS optimization (still needed to drive IRC & diagrams)
        segment_tsopt_overrides = dict(tsopt_overrides)
        tsopt_base = segment_tsopt_overrides.get("out_dir")
        if (
            multi_segment_post
            and tsopt_base is not None
            and Path(tsopt_base).is_absolute()
        ):
            segment_tsopt_overrides["out_dir"] = (
                Path(tsopt_base) / f"seg_{seg_idx:02d}"
            )
        reference_mode_path = seg_root / f"hei_mode_seg_{seg_idx:02d}.npz"
        if tsopt_from_mep_tan and not tsopt_reference_mode_applicable:
            reference_mode_path, _reference_mode_status = _select_hei_reference_mode(
                False,
                seg_root / f"mep_seg_{seg_idx:02d}_trj.xyz",
                hei_pocket_pdb,
                reference_mode_path,
            )
            _reference_mode_status.update({
                "enabled": False,
                "requested": True,
                "status": "not_applicable_to_dimer",
                "reason": "Dimer does not consume Hessian reference modes",
            })
        else:
            reference_mode_path, _reference_mode_status = _select_hei_reference_mode(
                tsopt_reference_mode_enabled,
                seg_root / f"mep_seg_{seg_idx:02d}_trj.xyz",
                hei_pocket_pdb,
                reference_mode_path,
            )
        if reference_mode_path is not None:
            segment_tsopt_overrides["reference_mode"] = reference_mode_path

        segment_log: Dict[str, Any] = {
            "index": seg_idx,
            "tag": seg_tag,
            "kind": s.get("kind", "seg"),
            "bond_changes": s.get("bond_changes", ""),
            "mep_barrier_kcal": s.get("barrier_kcal"),
            "mep_delta_kcal": s.get("delta_kcal"),
            "post_dir": str(seg_dir),
            "reference_mode": _reference_mode_status,
        }
        hei_xyz = hei_pocket_pdb.with_suffix(".xyz")
        post = _post_process_segment(
            segment_log,
            seg_idx=seg_idx,
            seg_dir=seg_dir,
            seg_tag=str(seg_tag),
            ts_start=hei_pocket_pdb,
            ts_start_xyz=hei_xyz if hei_xyz.exists() else None,
            ref_pdb=layered_inputs[0] if layered_inputs else None,
            irc_model_pdb=hei_pocket_pdb,
            struct_template=hei_pocket_pdb,
            segment_tsopt_overrides=segment_tsopt_overrides,
            freq_root=_resolve_override_dir(seg_dir / "freq", freq_out_dir_segment),
            dft_root=_resolve_override_dir(seg_dir / "dft", dft_out_dir_segment),
        )
        if post["status"] == "stopped_before_irc":
            _tsopt_payload = post["tsopt_payload"]
            _tsopt_decision = post["tsopt_decision"]
            _tsopt_record = post["tsopt_record"]
            struct_dir = seg_dir / "structures"
            try:
                _ts_xyz, _ts_vis = _save_single_geom_for_tools(
                    post["g_ts"], hei_pocket_pdb, struct_dir, "ts"
                )
                _tsopt_record["published_structure_xyz"] = str(_ts_xyz)
                _tsopt_record["published_structure_pdb"] = str(_ts_vis)
            except Exception as exc:
                _echo(
                    f"[all] WARNING: failed to publish the convenience TS structure: {exc}",
                    err=True,
                )
            stop = {
                "stage": "before_irc",
                "segment": seg_idx,
                "reason": _tsopt_decision.get("reason"),
                "tsopt_result": _tsopt_record,
            }
            segment_log["tsopt"] = _tsopt_record
            segment_log["pipeline_stop"] = dict(stop)
            if _tsopt_payload.get("n_imaginary_modes") is not None:
                segment_log["ts_imag"] = _ts_imag_record(
                    _tsopt_payload.get("n_imaginary_modes"),
                    _tsopt_payload.get("imaginary_frequencies_cm"),
                    _tsopt_payload.get("frequency_zero_cutoff_cm"),
                )
            post_segment_logs.append(segment_log)
            stopped_segments.append(
                {"stage": "before_irc", "segment": seg_idx, "reason": stop["reason"]}
            )
            if pipeline_stop is None:
                # ``pipeline_stop`` stays the first stop; the list holds them all.
                pipeline_stop = stop
                summary["stopped_before_irc"] = True
                summary["pipeline_stop"] = dict(pipeline_stop)
                summary["stopped_segments"] = stopped_segments
            _echo(
                "[all] TS artifacts were finalized, but IRC and every later "
                f"stage were skipped for segment {seg_idx:02d}: "
                f"{_tsopt_decision.get('reason')}",
                err=True,
            )
            _persist_run_manifest(manifest, out_dir)
            continue
        if post["status"] == "endpoint_failed":
            irc_res = post["irc_res"]
            irc_plot_path = post["irc_plot_path"]
            irc_trj_path = post["irc_trj_path"]
            # Keep the segment record (bond changes, MEP barrier, full TS
            # record) and add the stop, as for a segment that finishes.
            segment_log.update({
                "pipeline_stop": post["endpoint_stop"],
                "irc": irc_res.get("irc_outcome"),
                "irc_plot": str(irc_plot_path) if irc_plot_path else None,
                "irc_traj": str(irc_trj_path) if irc_trj_path else None,
                "endpoint_assignment": post["endpoint_assignment"],
                "endpoint_opt": {
                    "reactant_converged": post["react_conv"],
                    "product_converged": post["prod_conv"],
                    "reactant": dict(post["react_outcome"]),
                    "product": dict(post["prod_outcome"]),
                    "failures": post["endpoint_failures"],
                },
                "tsopt": post["tsopt_record"],
            })
            _tsopt_payload = post["tsopt_payload"]
            if _tsopt_payload.get("n_imaginary_modes") is not None:
                segment_log["ts_imag"] = _ts_imag_record(
                    _tsopt_payload.get("n_imaginary_modes"),
                    _tsopt_payload.get("imaginary_frequencies_cm"),
                    _tsopt_payload.get("frequency_zero_cutoff_cm"),
                )
            post_segment_logs.append(segment_log)
            _echo(f"[all] Segment {seg_idx:02d}: endpoint optimization failed; dependent stages skipped. Diagnostics retained.", err=True)
            continue

        post_segment_logs.append(segment_log)
    _publish_provisional_root_summary(post_segment_logs)

    comparable_dft = do_dft and _common_dft_settings([
        (segment.get("dft") or {}).get("settings") for segment in post_segment_logs
    ]) is not None

    _, same_thermo = _segments_share_settings(post_segment_logs)
    _all_diagram_specs = [
        (True, tsopt_seg_energies, "energy_diagram_MLIP_all",
         f"({_primary_diagram_label}, TSOPT + IRC; all segments)", None),
        (do_thermo and same_thermo, g_mlip_seg_energies, "energy_diagram_G_MLIP_all",
         f"({_primary_diagram_label} + Thermal Correction; all segments)", "ΔG (kcal/mol)"),
        (comparable_dft, dft_seg_energies, "energy_diagram_DFT_all",
         f"({dft_method_fallback} // ML/MM; all segments)", None),
        (comparable_dft and do_thermo and same_thermo, g_dft_mlip_seg_energies, "energy_diagram_G_DFT_plus_MLIP_all",
         f"({dft_method_fallback} // ML/MM + Thermal Correction; all segments)", "ΔG (kcal/mol)"),
    ]
    from mlmm.workflows._all_helpers import has_complete_segment_energy_series

    for cond, seg_energies, fname_stem, title_note, ylabel in _all_diagram_specs:
        if not cond or not has_complete_segment_energy_series(
            seg_energies, expected_segments=len(all_reactive)
        ):
            continue
        all_energies = [e for triple in seg_energies for e in triple]
        all_labels = _build_global_segment_labels(
            [int(segment["index"]) for segment in all_reactive]
        )
        if not (all_labels and len(all_labels) == len(all_energies)):
            continue
        extra_kwargs = {"ylabel": ylabel} if ylabel is not None else {}
        diag_payload = _write_segment_energy_diagram(
            out_dir / fname_stem,
            labels=all_labels,
            energies_eh=all_energies,
            title_note=title_note,
            **extra_kwargs,
        )
        if diag_payload:
            energy_diagrams.append(diag_payload)

    # A segment without an IRC would leave a gap in the one concatenated curve.
    if irc_trj_for_all and len(irc_trj_for_all) == len(all_reactive):
        _merge_irc_trajectories_to_single_plot(
            irc_trj_for_all, out_dir / "irc_plot_all.png"
        )

    # Refresh summary.json with final energy diagram metadata
    try:
        summary["energy_diagrams"] = list(energy_diagrams)
        summary["stopped_before_irc"] = pipeline_stop is not None
        if pipeline_stop is not None:
            summary["pipeline_stop"] = dict(pipeline_stop)
            summary["stopped_segments"] = list(stopped_segments)
        else:
            summary.pop("pipeline_stop", None)
            summary.pop("stopped_segments", None)
        _enrich_summary(
            summary,
            pipeline_mode="path-search" if refine_path else "path-opt",
            out_dir=out_dir,
            manifest=manifest,
            calculator_config=resolved_calc_template.materialize(),
            mep_trajectory=final_trj,
            mlip_backend=mlip_backend_resolved,
            mlip_model=mlip_model_resolved,
            mlip_precision=mlip_precision_resolved,
            mlip_precision_post=mlip_precision_post_resolved,
            charge=q_int,
            spin=spin,
            freeze_atoms=effective_freeze_atoms,
            command=command_str,
            post_segments=post_segment_logs,
            config=_summary_config(),
        )
        _publish_root_summary(summary, mirrors=summary_mirrors)
    except Exception as e:
        _echo(f"[write] WARNING: Failed to refresh summary.json with energy diagram metadata: {e}", err=True)

    _write_pipeline_summary_log(post_segment_logs)
    _publish_root_summary(summary, mirrors=summary_mirrors, finalize=True)
    _emit_final_summary(
        out_dir,
        time_start,
        manifest,
        citation_payload=_all_method_citation_payload(),
    )


_configure_all_help_visibility(cli)

def _record_all_summary_failure(callback):
    @wraps(callback)
    def run(*args, **kwargs):
        ctx = click.get_current_context()
        try:
            return callback(*args, **kwargs)
        except (Exception, KeyboardInterrupt, SystemExit) as exc:
            generation = ctx.meta.get("all_summary_generation")
            if generation is not None and not (isinstance(exc, SystemExit) and not exc.code):
                path, run_id = generation
                try:
                    summary = json.loads(path.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    summary = {}
                if not isinstance(summary, dict) or summary.get("run_id") != run_id:
                    summary = {}
                if summary.get("execution_status") != "failed":
                    summary["status"] = "error"
                if summary.get("scientific_status") not in {"partial", "failed"}:
                    summary["scientific_status"] = "failed"
                summary.setdefault("command", "all")
                summary.update(
                    execution_status="failed",
                    run_id=run_id,
                    error=str(exc),
                    error_type=type(exc).__name__,
                    error_class_chain=[cls.__name__ for cls in type(exc).__mro__ if cls is not object],
                    error_module=type(exc).__module__,
                    error_label="all",
                )
                try:
                    _commit_summary_json(path, summary)
                except OSError as write_error:
                    logger.warning("Could not write failed summary %s: %s", path, write_error)
            raise
        finally:
            ctx.meta.pop("all_summary_generation", None)

    return run


cli.callback = completion_guard(_record_all_summary_failure(cli.callback))

if __name__ == "__main__":
    cli()
