"""opt --flatten shares the command-level --max-cycles budget with its retries."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from click.testing import CliRunner

from pysisyphus.Geometry import Geometry
from mlmm.workflows import freq
from mlmm.workflows import opt as opt_workflow


class _ZeroCalculator:
    def __init__(self, **_kwargs):
        self.core = SimpleNamespace()

    def get_energy(self, atoms, coords):
        return {"energy": 0.0}

    def get_forces(self, atoms, coords):
        return {"energy": 0.0, "forces": np.zeros(np.asarray(coords).size)}


def _run_opt(tmp_path, monkeypatch, *, max_cycles, runs, imag_counts,
             flatten=lambda *_a, **_k: True):
    """Run the opt CLI with scripted (cycles, stalled) runs and imaginary-mode counts."""
    runs, imag_counts = iter(runs), iter(imag_counts)
    budgets, hessians = [], []

    class ScriptedOptimizer:
        def __init__(self, geometry, **kwargs):
            self.max_cycles = kwargs["max_cycles"]
            out_dir = Path(kwargs["out_dir"])
            self.final_fn = out_dir / "final_geometry.xyz"
            self.get_path_for_fn = lambda name: out_dir / name
            self.stop_reason = ""

        def run(self):
            budgets.append(self.max_cycles)
            cycles, stalled = next(runs)
            assert cycles <= self.max_cycles
            self.cur_cycle = cycles - 1
            self.is_stalled = stalled
            self.is_converged = not stalled and cycles < self.max_cycles

    def fake_hessian(geometry, *_args, **_kwargs):
        hessians.append(True)
        size = geometry.cart_coords.size
        return torch.zeros(size, size), 0.0

    def fake_modes(hessian, *_args, **_kwargs):
        assert _kwargs["expand_modes"] is False
        n_imag = next(imag_counts)
        freqs = np.array([-300.0] * n_imag + [300.0] * (hessian.shape[0] - n_imag))
        return freqs, torch.zeros(freqs.size, hessian.shape[0])

    def fake_layers(*, source_path, calc_cfg, **_kwargs):
        calc_cfg["model_pdb"] = str(source_path)
        return source_path, None

    source, parm = tmp_path / "input.pdb", tmp_path / "input.parm7"
    source.write_text("Input parsing is replaced at the prepared-structure boundary.\n")
    parm.write_text("No Amber parser or MM engine is constructed.\n")
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    coords = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.4])
    monkeypatch.setattr(opt_workflow, "prepare_input_structure", lambda *_a: prepared)
    monkeypatch.setattr(opt_workflow, "load_pdb_atom_metadata", lambda *_a: [])
    monkeypatch.setattr(opt_workflow, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(opt_workflow, "resolve_ml_layer_assignment", fake_layers)
    monkeypatch.setattr(opt_workflow, "geom_loader",
                        lambda _path, **kwargs: Geometry(["H", "H"], coords.copy(), **kwargs))
    monkeypatch.setattr(opt_workflow, "mlmm", _ZeroCalculator)
    monkeypatch.setattr(opt_workflow, "LBFGS", ScriptedOptimizer)
    monkeypatch.setattr(opt_workflow, "_maybe_convert_outputs_to_pdb", lambda **_k: None)
    monkeypatch.setattr(opt_workflow, "_flatten_all_imag_modes_for_geom", flatten)
    monkeypatch.setattr(freq, "_calc_full_hessian_torch", fake_hessian)
    monkeypatch.setattr(freq, "_frequencies_cm_and_modes", fake_modes)
    out_dir = tmp_path / "opt"
    result = CliRunner().invoke(opt_workflow.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "--opt-mode", "grad", "--max-cycles", str(max_cycles), "--flatten",
        "--no-convert-files", "--out-json", "--out-dir", str(out_dir),
    ])
    report = json.loads((out_dir / "result.json").read_text())
    assert result.exit_code == (0 if report["scientific_status"] == "success" else 1), result.output
    return result, report, budgets, hessians


def test_stalled_flatten_retry_continues_on_the_remaining_budget(tmp_path, monkeypatch) -> None:
    result, report, budgets, hessians = _run_opt(
        tmp_path, monkeypatch, max_cycles=10,
        runs=[(3, False), (2, True), (2, False)], imag_counts=[2, 1, 0],
    )

    assert budgets == [10, 7, 5]
    assert len(hessians) == 3
    assert report["n_opt_cycles"] == 7
    assert report["optimization_status"] == "converged"
    assert "Remaining imaginary modes" not in result.output


@pytest.mark.parametrize(
    ("runs", "imag_counts", "budgets", "message"),
    [
        ([(4, False)], [], [4], "skipping flatten loop"),
        ([(1, False), (3, False)], [2, 1], [4, 3], "stopping flatten loop"),
    ],
    ids=["main-run", "retry"],
)
def test_flatten_stops_when_the_budget_is_spent(
    tmp_path, monkeypatch, runs, imag_counts, budgets, message
) -> None:
    result, report, spent_budgets, hessians = _run_opt(
        tmp_path, monkeypatch, max_cycles=4, runs=runs, imag_counts=imag_counts,
    )

    assert spent_budgets == budgets
    assert len(hessians) == len(imag_counts)
    assert f"Reached --max-cycles budget; {message}." in result.output
    assert report["n_opt_cycles"] == 4
    assert report["optimization_status"] == "not_converged"


@pytest.mark.parametrize("line_search", [True, False], ids=["default", "off"])
def test_flatten_passes_the_line_search_setting(tmp_path, monkeypatch, line_search) -> None:
    # The default comes from defaults.py (on); off reproduces the 0.8.0 call.
    if not line_search:
        monkeypatch.setattr(opt_workflow, "OPT_FLATTEN_LINE_SEARCH", False)
    seen = []

    def flatten(*args, **kwargs):
        seen.append((args[6], kwargs["line_search"], kwargs["line_search_max_amp_ang"]))
        return True

    _run_opt(
        tmp_path, monkeypatch, max_cycles=10,
        runs=[(3, False), (2, False)], imag_counts=[1, 0], flatten=flatten,
    )

    assert seen == [(0.10, line_search, 0.5)]
