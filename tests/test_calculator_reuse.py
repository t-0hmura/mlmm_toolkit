"""One calculator per configuration wherever reusing it cannot change a value.

A UMA predictor reseeds the torch generator its random edge rotations draw
from when it is built, and every prediction advances it. Reuse is kept only
where no energy sees a different generator state than before: the freq layer
probe, the tsopt layer reads before the optimization and the B-factor
annotation, and the IRC seed Hessian on CUDA. The final tsopt energy, the
check after the optimization and the flatten probes keep fresh calculators.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from click.testing import CliRunner
from pysisyphus.Geometry import Geometry

from mlmm.core import calc_eval
from mlmm.workflows import freq, irc, tsopt


class _Core:
    def __init__(self, backend="uma", shareable=True, ml=(0, 1, 2), freeze=(), frozen_layer=()):
        self.backend_name = backend
        self._shareable = shareable
        self.ml_indices = list(ml)
        self.hess_mm_indices = []
        self.movable_mm_indices = []
        self.frozen_layer_indices = list(frozen_layer)
        self.freeze_atoms = list(freeze)
        self.hess_active_atoms = [0, 1, 2]
        self.return_partial_hessian = False

    def _can_cache_ml_high(self):
        return self._shareable


def _counting_calculator(built, *, backend="uma", shareable=True, energy=None):
    class Calculator:
        out_hess_torch = True

        def __init__(self, **kwargs):
            built.append(dict(kwargs))
            self.core = _Core(backend, shareable, freeze=kwargs.get("freeze_atoms") or ())
            self.closed = False

        def get_energy(self, atoms, coords):
            value = float(np.sum(np.asarray(coords) ** 2)) if energy is None else energy(coords)
            return {"energy": value}

        def get_hessian(self, atoms, coords):
            n = np.asarray(coords).size
            return {"energy": self.get_energy(atoms, coords)["energy"],
                    "hessian": torch.eye(n, dtype=torch.float64)}

        def close(self):
            self.closed = True

    return Calculator


# --- freq: the layer probe calculator evaluates the Hessian -------------------


def test_layer_calculator_is_returned_open(monkeypatch):
    built = []
    monkeypatch.setattr(freq, "mlmm", _counting_calculator(built))

    calc, layers = freq._open_layer_calculator({"backend": "uma"})

    assert len(built) == 1 and calc.closed is False
    assert layers == {"ml": {0, 1, 2}, "hess_mm": set(), "movable_mm": set(), "frozen_mm": set()}
    assert freq._active_atom_indices_from_layers(layers, 3, "ml-only") == {0, 1, 2}
    assert freq._active_atom_indices_from_layers(layers, 3, "all") is None


def test_layer_calculator_failure_keeps_the_fallback(monkeypatch, capsys):
    def failing(**_kwargs):
        raise RuntimeError("no topology")

    monkeypatch.setattr(freq, "mlmm", failing)

    calc, layers = freq._open_layer_calculator({})

    assert calc is None
    assert layers == {"ml": set(), "hess_mm": set(), "movable_mm": set(), "frozen_mm": set()}
    assert "could not resolve ML/MM layer sets (no topology)" in capsys.readouterr().err


def _water(_path, **kwargs):
    return Geometry(("O", "H", "H"), np.array([0., 0., 0., 1.8, 0., 0., -.4, 1.7, 0.]),
                    coord_type=kwargs.get("coord_type", "cart"))


def _patch_freq_inputs(monkeypatch, tmp_path, built):
    source, parm = tmp_path / "input.pdb", tmp_path / "input.parm7"
    source.write_text("Prepared-structure parsing is replaced at its boundary.\n")
    parm.write_text("No MM engine or topology parser is constructed.\n")
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(freq, "prepare_input_structure", lambda *_a, **_k: prepared)
    monkeypatch.setattr(freq, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(freq, "resolve_ml_layer_assignment", lambda **_k: (source, None))
    monkeypatch.setattr(freq, "geom_loader", _water)
    for module in (freq, calc_eval):
        monkeypatch.setattr(module, "mlmm", _counting_calculator(built))
    return source, parm


def test_freq_builds_one_calculator(monkeypatch, tmp_path):
    built = []
    source, parm = _patch_freq_inputs(monkeypatch, tmp_path, built)

    result = CliRunner().invoke(freq.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "-o", str(tmp_path / "out"), "--no-convert-files", "--no-dump",
        "--active-dof-mode", "all",
    ])

    assert result.exit_code == 0, (result.output, result.exception)
    # The layer probe and the Hessian used to build one calculator each.
    assert len(built) == 1
    assert built[0]["out_hess_torch"] is True


# --- tsopt: one layer read before the optimization, fresh ones after ---------


def test_tsopt_layer_reads_and_final_energy(monkeypatch, tmp_path):
    layer_probes = []
    source, parm = tmp_path / "input.pdb", tmp_path / "input.parm7"
    source.write_text("Prepared-structure parsing is replaced at its boundary.\n")
    parm.write_text("No MM engine or topology parser is constructed.\n")
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(tsopt, "prepare_input_structure", lambda *_a, **_k: prepared)
    monkeypatch.setattr(tsopt, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(tsopt, "resolve_ml_layer_assignment", lambda **_k: (source, None))
    monkeypatch.setattr(tsopt, "geom_loader", _water)
    monkeypatch.setattr(freq, "mlmm", _counting_calculator(layer_probes))
    energy_cfgs = []

    def fake_microiter(geometry, calc_cfg, *_args, **_kwargs):
        optimizer = SimpleNamespace(is_converged=True, is_stalled=False, cur_cycle=2,
                                    stop_reason="", forces=[])
        return {"optimizer": optimizer, "converged": True, "cycles": 3,
                "safeguards": {}, "micro_cycles": 0, "outcome": None}

    def exact_frequencies(optimizer, geometry, **_kwargs):
        return (np.array((-100.0,) + (30.0,) * 8), torch.eye(9, dtype=torch.float64), {}, None)

    def final_energy(_geom, cfg, **_kwargs):
        energy_cfgs.append(cfg)
        return -1.0

    monkeypatch.setattr(tsopt, "_run_microiter_tsopt", fake_microiter)
    monkeypatch.setattr(tsopt, "_optimizer_exact_frequency_data", exact_frequencies)
    monkeypatch.setattr(tsopt, "_write_all_imag_modes", lambda *_a, **_k: 0)
    monkeypatch.setattr(tsopt, "_calc_energy", final_energy)

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "-o", str(out_dir), "--opt-mode", "rsprfo", "--microiter",
        "--active-dof-mode", "all", "--no-dump", "--no-convert-files", "--out-json",
    ])

    assert result.exit_code == 0, (result.output, result.exception)
    # The read before the optimization also serves read_hess and the B factors;
    # the check after it builds its own calculator, as the reseed requires.
    assert len(layer_probes) == 2
    assert "_ml_high_hessian_cache" in layer_probes[0]
    assert "_ml_high_hessian_cache" not in layer_probes[1]
    # The final energy builds a fresh calculator with its own ML evaluator.
    assert len(energy_cfgs) == 1
    assert "_ml_high_hessian_cache" not in energy_cfgs[0]
    assert json.loads((out_dir / "result.json").read_text())["energy_hartree"] == -1.0


# --- flatten: one fresh calculator per probe energy ---------------------------


def _flatten_calculator(monkeypatch, built, backend):
    calculator = _counting_calculator(
        built, backend=backend,
        energy=lambda coords: float(np.asarray(coords).reshape(-1)[4]) ** 2 * -1.0,
    )
    monkeypatch.setattr(calc_eval, "mlmm", calculator)
    monkeypatch.setattr(tsopt, "mlmm", calculator)


def _flatten_modes():
    geom = Geometry(["C", "H"], np.array([0.0, 0.0, 0.0, 2.0, 0.0, 0.0]))
    modes = torch.zeros((2, 6), dtype=torch.float64)
    modes[0, 0] = 1.0
    modes[1, 4] = 1.0
    return geom, np.array([12.011, 1.008]), np.array([-100.0, -40.0]), modes


def _run_flatten(monkeypatch, backend, *, line_search=False):
    built = []
    _flatten_calculator(monkeypatch, built, backend)
    geom, masses, freqs, modes = _flatten_modes()
    did = tsopt._flatten_once_with_modes_for_geom(
        geom, masses, {"backend": backend, "out_hess_torch": True},
        freqs, modes, 5.0, 0.10, 0.0, 1, 0,
        reference_mode=modes[0].numpy(), line_search=line_search,
        line_search_max_amp_ang=0.3,
    )
    assert did is True
    return built, geom.cart_coords.copy()


@pytest.mark.parametrize("line_search", [False, True])
def test_flatten_builds_one_calculator_per_probe(monkeypatch, line_search):
    mlip, mlip_coords = _run_flatten(monkeypatch, "uma", line_search=line_search)
    dft, dft_coords = _run_flatten(monkeypatch, "dft", line_search=line_search)

    # Reference, plus and minus energies (and the line-search trial).
    assert len(mlip) == len(dft) == (4 if line_search else 3)
    np.testing.assert_array_equal(mlip_coords, dft_coords)


def test_dimer_flatten_builds_one_calculator_per_probe(monkeypatch):
    built = []
    _flatten_calculator(monkeypatch, built, "uma")
    geom, masses, freqs, modes = _flatten_modes()
    runner = SimpleNamespace(
        neg_freq_thresh_cm=5.0, flatten_sep_cutoff=0.0, root=0, flatten_k=1,
        flatten_amp_ang=0.10, geom=geom, masses_amu=masses,
        calc_kwargs={"backend": "uma", "out_hess_torch": True},
    )

    assert tsopt.HessianDimer._flatten_once_with_modes(runner, freqs, modes) is True
    assert len(built) == 3


# --- irc: the seed Hessian uses the IRC calculator when it is identical on CUDA


def _irc_calculator(freeze, frozen_layer=(), backend="uma", out_hess_torch=True,
                    device="cuda:0", shareable=True):
    core = _Core(backend, shareable, freeze=freeze, frozen_layer=frozen_layer)
    core.ml_device = torch.device(device)
    return SimpleNamespace(out_hess_torch=out_hess_torch, core=core)


def test_irc_seed_reuses_an_identical_calculator():
    calc = _irc_calculator([1, 4], frozen_layer=[4])
    assert irc._seed_hessian_calculator(calc, {"freeze_atoms": [1]}) is calc
    calc = _irc_calculator([3, 1])
    assert irc._seed_hessian_calculator(calc, {"freeze_atoms": [3, 1]}) is calc


@pytest.mark.parametrize(
    "calc, cfg",
    [
        (_irc_calculator([1]), {"freeze_atoms": [2]}),
        (_irc_calculator([1, 3]), {"freeze_atoms": [3, 1]}),
        (_irc_calculator([1], out_hess_torch=False), {"freeze_atoms": [1]}),
        (_irc_calculator([1], backend="dft"), {"freeze_atoms": [1]}),
        (_irc_calculator([1], shareable=False), {"freeze_atoms": [1]}),
        # UMA's first prediction on the CPU advances the rotation generator.
        (_irc_calculator([1], device="cpu"), {"freeze_atoms": [1]}),
    ],
    ids=["freeze-differs", "order-differs", "numpy-hessian", "dft", "not-shareable", "cpu"],
)
def test_irc_seed_builds_its_own_calculator_otherwise(calc, cfg):
    assert irc._seed_hessian_calculator(calc, cfg) is None
