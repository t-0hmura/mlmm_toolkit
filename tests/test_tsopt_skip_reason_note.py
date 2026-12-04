"""tsopt reports why --flatten did not run and which nested YAML sections it ignores."""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from click.testing import CliRunner
from pysisyphus.Geometry import Geometry

from mlmm.core.utils import unused_nested_yaml_sections
from mlmm.workflows import tsopt

TWO_IMAGINARY = (-100.0, -50.0) + (30.0,) * 7
BUDGET_BEFORE = "max-cycles budget exhausted before flattening"
BUDGET_DURING = "max-cycles budget exhausted during flattening"
FINAL_FREQ_SKIPPED = "final Hessian skipped (--skip-final-freq)"


def _load_geometry(_path, **kwargs):
    return Geometry(("O", "H", "H"), np.array([0., 0., 0., 1.8, 0., 0., -.4, 1.7, 0.]),
                    coord_type=kwargs.get("coord_type", "cart"))


def _patch_inputs(monkeypatch, tmp_path):
    source, parm = tmp_path / "input.pdb", tmp_path / "input.parm7"
    source.write_text("Prepared-structure parsing is replaced at its boundary.\n")
    parm.write_text("No MM engine or topology parser is constructed.\n")
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(tsopt, "prepare_input_structure", lambda *_a, **_k: prepared)
    monkeypatch.setattr(tsopt, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(tsopt, "resolve_ml_layer_assignment", lambda **_k: (source, None))
    monkeypatch.setattr(tsopt, "geom_loader", _load_geometry)
    monkeypatch.setattr(tsopt, "mlmm", lambda **_k:
                        SimpleNamespace(core=SimpleNamespace(hess_active_atoms=[0, 1, 2])))
    monkeypatch.setattr(tsopt, "_calc_full_hessian_torch", lambda *_a, **_k:
                        torch.eye(9, dtype=torch.float64))
    monkeypatch.setattr(tsopt, "_torch_device", lambda *_a: torch.device("cpu"))
    return source, parm


def _run_microiter(
    monkeypatch, tmp_path, *, runs, max_cycles, extra_args, optimizer_attrs=None, budgets=None,
    frequencies=TWO_IMAGINARY, plateau_settings=None,
):
    """``runs[i] = (cycles, converged[, stalled])`` for the i-th microiteration TS run;
    ``cycles=None`` spends the whole budget given to that run. ``budgets`` collects the
    ``max_cycles`` that each run was given. ``optimizer_attrs`` are extra attributes of
    the optimizers: one dict for every run, or a list with one dict per run."""
    source, parm = _patch_inputs(monkeypatch, tmp_path)
    calls = [] if budgets is None else budgets
    phva_calls = []

    def fake_microiter(geometry, calc_cfg, rsirfo_cfg, lbfgs_cfg, opt_cfg, *args, **kwargs):
        if plateau_settings is not None:
            plateau_settings.append(rsirfo_cfg["energy_plateau"])
        cycles, converged, *stalled = runs[len(calls)]
        calls.append(opt_cfg.get("max_cycles"))
        used = int(opt_cfg["max_cycles"]) if cycles is None else cycles
        optimizer = SimpleNamespace(
            is_converged=converged, is_stalled=bool(stalled and stalled[0]), cur_cycle=used - 1,
            stop_reason="", forces=[],
            **(optimizer_attrs[len(calls) - 1] if isinstance(optimizer_attrs, list)
               else optimizer_attrs or {}),
        )
        return {"optimizer": optimizer, "converged": converged, "cycles": used,
                "safeguards": {}, "micro_cycles": 0, "outcome": None}

    def exact_frequencies(optimizer, geometry, **_kwargs):
        phva_calls.append(1)
        return np.array(frequencies), torch.eye(9, dtype=torch.float64), {}, None

    monkeypatch.setattr(tsopt, "_run_microiter_tsopt", fake_microiter)
    monkeypatch.setattr(tsopt, "_optimizer_exact_frequency_data", exact_frequencies)
    monkeypatch.setattr(tsopt, "_flatten_once_with_modes_for_geom", lambda *_a, **_k: True)
    monkeypatch.setattr(tsopt, "_write_all_imag_modes", lambda *_a, **_k: 0)
    monkeypatch.setattr(tsopt, "_calc_energy", lambda *_a, **_k: -1.0)

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "-o", str(out_dir), "--opt-mode", "rsprfo", "--microiter",
        "--active-dof-mode", "all", "--max-cycles", str(max_cycles),
        "--no-dump", "--no-convert-files", "--out-json", *extra_args,
    ])
    result_json = out_dir / "result.json"
    assert result_json.is_file(), result.output
    return json.loads(result_json.read_text(encoding="utf-8")), result, phva_calls


def test_unconverged_max_cycles_stop_records_budget_reason(monkeypatch, tmp_path):
    payload, result, phva_calls = _run_microiter(
        monkeypatch, tmp_path, runs=[(None, False)], max_cycles=3,
        extra_args=["--flatten"],
    )

    assert payload["flatten_requested"] is True, result.output
    assert payload["flatten_skip_reason"] == BUDGET_BEFORE, result.output
    assert "Reached --max-cycles budget; skipping flatten loop." in result.output
    # An unconverged max-cycles stop computes no Hessian.
    assert payload["hessian_status"] == "skipped"
    assert phva_calls == []


def test_skip_final_freq_records_skipped_hessian_reason(monkeypatch, tmp_path):
    payload, result, phva_calls = _run_microiter(
        monkeypatch, tmp_path, runs=[(1, True)], max_cycles=10,
        extra_args=["--flatten", "--skip-final-freq"],
    )

    assert payload["optimization_status"] == "converged", result.output
    assert payload["flatten_skip_reason"] == FINAL_FREQ_SKIPPED
    assert phva_calls == []


def test_unconverged_flatten_retry_records_budget_reason(monkeypatch, tmp_path):
    payload, result, phva_calls = _run_microiter(
        monkeypatch, tmp_path, runs=[(1, True), (None, False)], max_cycles=3,
        extra_args=["--flatten"],
    )

    assert payload["flatten_skip_reason"] == BUDGET_DURING, result.output
    assert len(phva_calls) == 1


@pytest.mark.parametrize(
    ("retry_sign", "lost"),
    [(None, False), (False, True)],
    ids=["sign-unknown", "sign-positive"],
)
def test_unknown_path_mode_sign_is_not_reported_as_lost(monkeypatch, tmp_path, retry_sign, lost):
    # After the flatten retry the target mode's sign is either undetermined (None)
    # or determined positive (False); only the latter means the mode was lost.
    reference = tmp_path / "reference_mode.npy"
    np.save(reference, np.ones(9))
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ("O", "H", "H"))

    payload, result, _ = _run_microiter(
        monkeypatch, tmp_path, runs=[(1, True), (1, True), (None, False)], max_cycles=10,
        extra_args=["--flatten", "--ref-mode", str(reference)],
        optimizer_attrs=[
            {"_last_exact_target_mode_is_negative": True},
            {"_last_exact_target_mode_is_negative": retry_sign},
            {"_last_exact_target_mode_is_negative": retry_sign},
        ],
    )

    assert payload["execution_status"] == "completed", result.output
    assert ("Path-correlated mode was lost" in result.output) is lost, result.output


def test_heavy_flatten_retries_receive_only_the_remaining_cycle_budget(monkeypatch, tmp_path):
    # The first run stops on an energy plateau after one cycle of a three-cycle budget;
    # the plateau does not end the command, and the flatten retry gets the two cycles left.
    budgets = []
    payload, result, phva_calls = _run_microiter(
        monkeypatch, tmp_path, runs=[(1, False, True), (None, False)], max_cycles=3,
        extra_args=["--flatten"], budgets=budgets,
        optimizer_attrs=[{"stopped_on_energy_plateau": True}, {}],
    )

    assert budgets == [3, 2], result.output
    assert payload["n_opt_cycles"] == 3
    assert len(phva_calls) == 1
    assert "stopped_on_energy_plateau" not in payload


@pytest.mark.parametrize("imaginary_count", [0, 1, 2])
def test_plateau_result_and_irc_require_exactly_one_imaginary_mode(
    monkeypatch, tmp_path, imaginary_count,
):
    from mlmm.workflows.all import _tsopt_continuation_decision, _validated_ts_kind
    from mlmm.workflows._segment_resume import retained_post_segments

    payload, result, phva_calls = _run_microiter(
        monkeypatch, tmp_path, runs=[(50, False, True)], max_cycles=50,
        extra_args=["--no-flatten", "--skip-final-freq"],
        frequencies=[-400.0] * imaginary_count + [100.0] * (9 - imaginary_count),
        optimizer_attrs={"stopped_on_energy_plateau": True},
    )
    assert result.exit_code == (0 if imaginary_count == 1 else 1), result.output
    assert payload["execution_status"] == "completed"
    assert phva_calls == [1]
    assert payload["hessian_status"] == "completed"
    assert payload["n_imaginary_modes"] == imaginary_count
    assert payload["stopped_on_energy_plateau"] is True
    assert payload["optimization_status"] == ("converged" if imaginary_count == 1 else "stalled")
    decision = _tsopt_continuation_decision(payload, skip_final_freq=True)
    assert decision["continue_irc"] is (imaginary_count == 1)
    assert decision["stopped_on_energy_plateau"] is True
    ts_record = {**decision, "energy_valid": True, "structure_valid": True}
    assert _validated_ts_kind(ts_record)[0] == ("first_order" if imaginary_count == 1 else None)
    record = {"index": 1, "tsopt": ts_record}
    summary = json.loads(json.dumps({"post_segments": [record]}))
    assert retained_post_segments(summary, 2) == [record]


@pytest.mark.parametrize("extra_args, expected", [([], True), (["--no-stop-plateau"], False)])
def test_tsopt_cli_passes_resolved_plateau_flag_to_macro_optimizer(
    monkeypatch, tmp_path, extra_args, expected,
):
    plateau_settings = []
    _run_microiter(
        monkeypatch, tmp_path, runs=[(None, False)], max_cycles=3,
        extra_args=["--no-flatten", *extra_args], plateau_settings=plateau_settings,
    )
    assert plateau_settings == [expected]


@pytest.mark.parametrize(
    ("target_negative", "reason"),
    [(None, "target mode sign never determined"), (False, "target mode is not negative")],
)
def test_flatten_veto_says_whether_the_target_mode_sign_was_determined(
    monkeypatch, tmp_path, target_negative, reason
):
    # None means no macro step ever determined the sign, False that it was
    # determined positive; the two must not be reported as the same thing.
    reference = tmp_path / "reference_mode.npy"
    np.save(reference, np.ones(9))
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ("O", "H", "H"))

    payload, result, _ = _run_microiter(
        monkeypatch, tmp_path, runs=[(1, True)], max_cycles=10,
        extra_args=["--flatten", "--ref-mode", str(reference)],
        optimizer_attrs={"_last_exact_target_mode_is_negative": target_negative},
    )

    assert payload["flatten_requested"] is True, result.output
    assert payload["flatten_skip_reason"] == reason, result.output
    assert f"[flatten] Skipping extra-mode flattening: {reason}." in result.output
    assert (
        "[tsopt] WARNING: Higher-order stationary point (n_imag=2). "
        f"Flattening stopped: {reason}."
    ) in result.output
    assert "Try --flatten" not in result.output


@pytest.mark.parametrize(
    "runs, extra_args",
    [([(None, False)], []), ([(1, True)], ["--skip-final-freq"])],
    ids=["max_cycles", "skip_final_freq"],
)
def test_no_reason_without_flatten(monkeypatch, tmp_path, runs, extra_args):
    payload, result, _ = _run_microiter(
        monkeypatch, tmp_path, runs=runs, max_cycles=3,
        extra_args=["--no-flatten", *extra_args],
    )

    assert payload["flatten_requested"] is False, result.output
    assert payload["flatten_skip_reason"] is None


# ------------------------------------------------------------ YAML NOTE

def test_unused_nested_sections_are_listed():
    yaml_cfg = {
        "opt": {"max_cycles": 5, "lbfgs": {"max_step": 0.1}, "rfo": {"trust_radius": 0.2}},
        "freq": {"thermo": {"temperature": 310.0}},
    }
    assert unused_nested_yaml_sections(yaml_cfg) == ["opt.lbfgs", "opt.rfo", "freq.thermo"]
    # tsopt reads opt.lbfgs for the microiteration MM relaxation.
    assert unused_nested_yaml_sections(yaml_cfg, read=(("opt", "lbfgs"),)) == [
        "opt.rfo", "freq.thermo",
    ]


def test_read_or_empty_nested_sections_are_not_listed():
    yaml_cfg = {"opt": {"lbfgs": {"max_step": 0.1}, "rfo": None}, "freq": {"thermo": {}}}
    assert unused_nested_yaml_sections(yaml_cfg, read=(("opt", "lbfgs"),)) == []
    assert unused_nested_yaml_sections({"geom": {"coord_type": "cart"}}) == []


def _tsopt_until_constructor(monkeypatch, tmp_path, config):
    class ConstructorReached(RuntimeError):
        pass

    class CaptureOptimizer:
        def __init__(self, geometry, **kwargs):
            raise ConstructorReached("ConstructorReached: no model evaluation requested.")

    source, parm = _patch_inputs(monkeypatch, tmp_path)
    monkeypatch.setitem(tsopt.TSOPT_CLASS_MAP, "rsprfo", CaptureOptimizer)
    path = tmp_path / "config.yaml"
    path.write_text(json.dumps(config))
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "-o", str(tmp_path / "out"), "--no-flatten", "--no-dump", "--no-convert-files",
        "--no-microiter", "--config", str(path),
    ])
    assert result.exit_code == 1 and "ConstructorReached" in result.output, result.output
    return result


def test_tsopt_notes_ignored_nested_sections_once(monkeypatch, tmp_path):
    result = _tsopt_until_constructor(monkeypatch, tmp_path, {
        "opt": {"max_cycles": 7, "lbfgs": {"max_step": 0.1}, "rfo": {"trust_radius": 0.2}},
        "freq": {"thermo": {"temperature": 310.0}},
    })

    notes = [line for line in result.output.splitlines() if "NOTE: Ignoring YAML" in line]
    assert notes == [
        "[tsopt] NOTE: Ignoring YAML sections that tsopt does not use: "
        "opt.rfo, freq.thermo."
    ]


def test_tsopt_prints_no_note_without_unused_sections(monkeypatch, tmp_path):
    result = _tsopt_until_constructor(monkeypatch, tmp_path, {
        "opt": {"max_cycles": 7, "lbfgs": {"max_step": 0.1}},
    })

    assert "NOTE: Ignoring YAML" not in result.output
