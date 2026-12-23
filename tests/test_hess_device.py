"""Exercise Hessian placement and the real optimizers on a CPU-only host."""

import json
import re
from itertools import groupby
from types import SimpleNamespace

import numpy as np
import pytest
import torch
import yaml
from click.testing import CliRunner

from _all_stub_harness import option, run_all
from mlmm.cli import cli
from mlmm.core import calc_eval
from mlmm.io import hessian_cache
from mlmm.workflows import _hessian_device, freq, opt, tsopt
from pysisyphus.Geometry import Geometry


@pytest.fixture
def quadratic_workflow(tmp_path, monkeypatch):
    # Noncollinear frozen anchors suppress the rigid projection. Atom 4 is
    # the MM micro region, so the macro and terminal active bases may differ.
    center = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
                       [0., 0., 2.], [2., 2., 2.], [3., 1., 2.]]).ravel()
    events, placement, loaded, evaluated_hessians = [], [], [], []
    source = tmp_path / "input.pdb"
    parm = tmp_path / "input.parm7"
    config = tmp_path / "cpu.yaml"
    source.touch()
    parm.touch()
    config.write_text("calc:\n  ml_device: cpu\n", encoding="utf-8")
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)

    class QuadraticCalculator:
        def __init__(self, saddle, **kwargs):
            self.freeze_atoms = list(kwargs.get("freeze_atoms", []))
            active = [i for i in (3, 4, 5) if i not in self.freeze_atoms]
            self.core = SimpleNamespace(
                ml_indices=[3, 5], hess_mm_indices=active, movable_mm_indices=[4],
                frozen_layer_indices=self.freeze_atoms, hess_active_atoms=active,
                _ml_backend=object(),
            )
            self.diagonal = np.linspace(0.12, 0.25, center.size)
            if saddle:
                self.diagonal[9] = -0.1
            self.device = kwargs.get("ml_device", "cpu")

        def _evaluate(self, kind, coords):
            events.append((kind, self.device, tuple(self.freeze_atoms)))
            displacement = np.asarray(coords).ravel() - center
            gradient = self.diagonal * displacement
            return {"energy": float(0.5 * gradient @ displacement), "forces": -gradient}

        def get_forces(self, atoms, coords):
            return self._evaluate("forces", coords)

        def get_energy(self, atoms, coords):
            return self._evaluate("energy", coords)

        def get_hessian(self, atoms, coords):
            return {**self._evaluate("hessian", coords),
                    "hessian": torch.diag(torch.as_tensor(self.diagonal))}

    def fake_layers(*, calc_cfg, **kwargs):
        calc_cfg["model_pdb"] = str(source)
        return source, None

    def load_geometry(_path, **kwargs):
        coords = center.copy()
        coords[[10, 13]] += 0.03
        loaded.append(Geometry(["H"] * 6, coords, **kwargs))
        return loaded[-1]

    resolve_legacy = freq._torch_device

    def legacy_device(requested="auto"):
        placement.append(("legacy", requested))
        return resolve_legacy(requested)

    original_place = _hessian_device.place_hessian

    def place(H, device):
        placed = original_place(H, device)
        assert placed.device == device == torch.device("cpu")
        assert placed.dtype == H.dtype == torch.float64
        placement.append(("explicit", device.type))
        return placed

    original_evaluate = freq._calc_full_hessian_torch

    def evaluate_hessian(geometry, config, device, **kwargs):
        H, energy = original_evaluate(geometry, config, device, **kwargs)
        assert H.device == device == torch.device("cpu")
        assert H.dtype == torch.float64
        evaluated_hessians.append(H.device.type)
        return H, energy

    monkeypatch.chdir(tmp_path)
    # The pinned legacy sequences resolve hessian_dimer.device "auto" on a
    # host without CUDA; hide a local GPU so the test means the same everywhere.
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    monkeypatch.setattr(hessian_cache, "_cache", {})
    monkeypatch.setattr(_hessian_device, "place_hessian", place)
    monkeypatch.setattr(freq, "_torch_device", legacy_device)
    monkeypatch.setattr(tsopt, "_torch_device", legacy_device)
    monkeypatch.setattr(freq, "_calc_full_hessian_torch", evaluate_hessian)
    monkeypatch.setattr(tsopt, "_freq_calc_full_hessian_torch", evaluate_hessian)
    for module in (opt, tsopt):
        monkeypatch.setattr(module, "prepare_input_structure", lambda *_a: prepared)
        monkeypatch.setattr(module, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
        monkeypatch.setattr(module, "resolve_ml_layer_assignment", fake_layers)
        monkeypatch.setattr(module, "geom_loader", load_geometry)
    monkeypatch.setattr(opt, "load_pdb_atom_metadata", lambda *_a: [])
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ["H"] * 6)

    def run(mode, label, *, requested=None, extra=()):
        is_ts = mode not in ("grad", "hess")

        def calculator(**kwargs):
            return QuadraticCalculator(is_ts, **kwargs)

        def calculator_mm(_core, **kwargs):
            return QuadraticCalculator(is_ts, **kwargs)

        for module in (opt, tsopt, freq, calc_eval):
            monkeypatch.setattr(module, "mlmm", calculator)
        for module in (opt, tsopt):
            monkeypatch.setattr(module, "mlmm_mm_only", calculator_mm)
        events.clear()
        placement.clear()
        loaded.clear()
        evaluated_hessians.clear()
        hessian_cache._cache.clear()
        out_dir = tmp_path / label
        args = [
            "tsopt" if is_ts else "opt", "-i", str(source), "--parm", str(parm),
            "-q", "0", "-m", "1", "--config", str(config), "--opt-mode", mode,
            "--freeze-atoms", "1,2,3", "--out-dir", str(out_dir), "--max-cycles", "30",
            "--no-convert-files", "--no-dump", "--out-json", *extra,
        ]
        if requested is not None:
            args += ["--hess-device", requested]
        # LOBPCG uses a random starting vector in the real Dimer workflow.
        with torch.random.fork_rng(devices=[]):
            torch.random.default_generator.manual_seed(0)
            result = CliRunner().invoke(cli, args, catch_exceptions=False)
        assert result.exit_code == 0, result.output
        report = json.loads((out_dir / "result.json").read_text())
        return report, loaded[0].cart_coords.copy(), list(events), list(placement), list(evaluated_hessians)

    return run


# Sequences recorded from the same analytic PES at 5f764d1a, before D881.
@pytest.mark.parametrize("mode, extra, legacy_devices, evaluation_order", [
    ("hess", ("--no-microiter", "--flatten"), ("cpu", "cpu"),
     [("hessian", 1), ("forces", 2), ("hessian", 1), ("energy", 1)]),
    ("hess", ("--microiter",), ("cpu",),
     [("forces", 3), ("hessian", 1), ("forces", 3), ("energy", 1)]),
    ("grad", ("--flatten",), ("cpu",),
     [("forces", 3), ("hessian", 1), ("energy", 1)]),
    ("rsprfo", ("--no-microiter",), ("auto", "auto"),
     [("hessian", 1), ("forces", 3), ("hessian", 1), ("energy", 1)]),
    ("rsirfo", ("--no-microiter",), ("auto", "auto"),
     [("hessian", 1), ("forces", 3), ("hessian", 1), ("energy", 1)]),
    ("trim", ("--no-microiter",), ("auto", "auto"),
     [("hessian", 1), ("forces", 2), ("hessian", 1), ("energy", 1)]),
    ("dimer", (), ("auto",),
     [("hessian", 1), ("forces", 6), ("hessian", 1), ("forces", 6), ("hessian", 1), ("energy", 1)]),
    # Re-recorded when every MM relaxation began to use all criteria of micro_thresh.
    ("rsprfo", ("--microiter", "--stop-plateau-window", "1"), ("cpu", "auto"),
     [("forces", 5), ("hessian", 1), ("forces", 4), ("hessian", 1), ("energy", 1)]),
], ids=["rfo-flatten", "rfo-macro", "lbfgs-flatten", "rsprfo", "rsirfo", "trim", "dimer", "ts-macro-plateau"])
def test_hess_device_cpu_matches_auto_on_real_optimizers(
    quadratic_workflow, mode, extra, legacy_devices, evaluation_order,
):
    run = quadratic_workflow
    expected, expected_coords, expected_evaluations, legacy, hessians = run(mode, "default", extra=extra)
    assert expected["optimization_status"] == "converged"
    assert expected["n_opt_cycles"] > 0
    assert all(device == "cpu" for _, device, _ in expected_evaluations)
    calls = (kind for kind, _, _ in expected_evaluations)
    assert [(kind, len(list(group))) for kind, group in groupby(calls)] == evaluation_order
    assert legacy == [("legacy", device) for device in legacy_devices]
    assert hessians
    if "--stop-plateau-window" in extra:
        assert expected["stopped_on_energy_plateau"] is True
        assert expected["n_imaginary_modes"] == 1

    for requested in ("auto", "CPU"):
        actual, coords, evaluations, placement, actual_hessians = run(
            mode, requested, requested=requested, extra=extra,
        )
        for key in ("energy_hartree", "optimization_status", "n_opt_cycles"):
            assert actual[key] == expected[key]
        np.testing.assert_array_equal(coords, expected_coords)
        assert evaluations == expected_evaluations
        assert actual_hessians == hessians
        if requested == "auto":
            assert placement == legacy
        elif mode == "dimer":
            assert placement == [("legacy", "cpu")]
        else:
            assert all(kind == "explicit" for kind, _ in placement)


def test_hessian_calculator_moves_only_the_evaluated_hessian(monkeypatch):
    raw = torch.empty((6, 6), dtype=torch.float64, device="meta")
    evaluated = {"hessian": raw, "energy": 0.0, "within_partial_hessian": {"active_n_dof": 6}}
    calls = []

    class Calculator:
        ml_device = "cuda:2"
        freeze_atoms = []

        def get_hessian(self, atoms, coords):
            calls.append(("hessian", self.ml_device))
            return evaluated

        def get_forces(self, atoms, coords):
            calls.append(("forces", self.ml_device))

    def transfer(H, device):
        assert H is raw
        calls.append(("placement", device.type))
        return torch.eye(6, dtype=H.dtype, device=device)

    monkeypatch.setattr(_hessian_device, "place_hessian", transfer)
    base = Calculator()
    calc = _hessian_device.HessianDeviceCalculator(base, torch.device("cpu"))
    calc.get_forces((), ())
    output = calc.get_hessian((), ())
    assert calls == [("forces", "cuda:2"), ("hessian", "cuda:2"), ("placement", "cpu")]
    assert output["hessian"].device.type == "cpu" and output["hessian"].dtype == raw.dtype
    assert evaluated["hessian"] is raw
    assert output["within_partial_hessian"] is evaluated["within_partial_hessian"]
    calc.freeze_atoms = [1]
    assert base.freeze_atoms == [1]


@pytest.mark.parametrize("device,post_mode", [
    (None, "hess"), ("auto", "hess"), ("cpu", "hess"), ("cuda", "hess"), ("cpu", "grad"),
])
def test_all_hess_device_forwarding(tmp_path, monkeypatch, device, post_mode):
    # Children are stubbed and will perform no CUDA allocations.
    monkeypatch.setattr(torch.cuda, "is_available", lambda: device == "cuda")
    extra = ["--tsopt", "--thermo", "--opt-mode-post", post_mode]
    if device is not None:
        extra += ["--hess-device", device]
    run = run_all(tmp_path, monkeypatch, extra=extra)
    assert run.result.exit_code == 0, run.result.output
    assert {name: len(run.child_args(name)) for name in ("tsopt", "irc", "freq", "opt")} == {
        "tsopt": 1, "irc": 1, "freq": 3, "opt": 2,
    }
    for child, args in run.calls:
        uses_hessian = child in {"tsopt", "irc", "freq"} or child == "opt" and post_mode == "hess"
        assert option(args, "--hess-device") == (device if uses_hessian else None)


@pytest.mark.parametrize("command", ["tsopt", "opt", "all"])
def test_hess_device_cli_help_and_validation(tmp_path, monkeypatch, command):
    runner = CliRunner()
    help_result = runner.invoke(cli, [command, "--help-advanced"])
    assert help_result.exit_code == 0
    option_text = re.search(
        r"^  --hess-device \[auto\|cuda\|cpu\].*?(?=^  \S|\Z)",
        help_result.output, flags=re.MULTILINE | re.DOTALL,
    )
    assert option_text is not None and "[default: auto]" in option_text.group()
    source = tmp_path / "input.pdb"
    parm = tmp_path / "input.parm7"
    source.touch()
    parm.touch()
    base = [command, "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
            "--dry-run", "--out-dir", str(tmp_path / "out")]
    invalid = runner.invoke(cli, [*base, "--hess-device", "gpu"])
    assert invalid.exit_code == 2
    assert "Invalid value for '--hess-device'" in invalid.output
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    unavailable = runner.invoke(cli, [*base, "--hess-device", "cuda"])
    assert unavailable.exit_code == 1
    assert "no CUDA device is available" in unavailable.output


def test_ts_hess_device_explicit_yaml_conflict(tmp_path):
    source = tmp_path / "input.pdb"
    parm = tmp_path / "input.parm7"
    config = tmp_path / "conflict.yaml"
    source.touch()
    parm.touch()
    config.write_text(yaml.safe_dump({"hessian_dimer": {"device": "cuda:1"}}))
    result = CliRunner().invoke(cli, [
        "tsopt", "-i", str(source), "--parm", str(parm), "-q", "0", "--config", str(config),
        "--hess-device", "cpu", "--dry-run", "--out-dir", str(tmp_path / "out"),
    ])
    assert result.exit_code == 2
    assert "Conflicting Hessian devices" in result.output
