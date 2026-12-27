from types import SimpleNamespace

import numpy as np
import pytest
import torch

from mlmm.workflows import tsopt


@pytest.mark.parametrize("dimer", [False, True])
def test_flatten_reuses_a_calculator_without_changing_probes(monkeypatch, capsys, dimer):
    geom = SimpleNamespace(cart_coords=np.zeros(6), atoms=["H", "H"])
    frequencies = np.array([-150., -50.])
    modes = torch.eye(6, dtype=torch.float64)[[0, 3]]
    masses = np.ones(2)
    builds = []
    probes = []

    class Quadratic:
        def __init__(self, **kwargs):
            builds.append(self)

        def close(self):
            pass

    def evaluate(geom, cfg, calc=None):
        if calc is None:
            calc = Quadratic(**cfg)
        x = geom.cart_coords.copy()
        energy = float(-np.dot(x, x) + x[3] / 3)
        probes.append((x.tobytes(), energy.hex()))
        return energy

    monkeypatch.setattr(tsopt, "_calc_energy", evaluate)
    monkeypatch.setattr(tsopt, "create_calculator", Quadratic, raising=False)
    monkeypatch.setattr(tsopt, "mlmm", Quadratic, raising=False)

    def run(backend):
        cfg = {"backend": backend}
        geom.cart_coords = np.zeros(6)
        if dimer:
            runner = object.__new__(tsopt.HessianDimer)
            runner.geom = geom
            runner.masses_amu = masses
            runner.root = 0
            runner.neg_freq_thresh_cm = 5.
            runner.flatten_amp_ang = 0.1
            runner.flatten_sep_cutoff = 0.
            runner.flatten_k = 1
            runner.rigid_projection_info = {"active_atoms": [0, 1]}
            runner.calc_kwargs = runner.uma_kwargs = cfg
            changed = runner._flatten_once_with_modes(frequencies, modes)
        else:
            changed = tsopt._flatten_once_with_modes_for_geom(
                geom, masses, cfg, frequencies, modes, 5., 0.1, 0., 1, 0,
                active_atoms=[0, 1],
            )
        assert changed
        assert geom.cart_coords[3] < 0.
        return geom.cart_coords.tobytes(), capsys.readouterr().out, probes.copy()

    with monkeypatch.context() as legacy:
        legacy.setattr(tsopt, "_reuse_ts_calculator", lambda _cfg: False, raising=False)
        baseline = run("orb")
    assert len(builds) == 3
    builds.clear()
    probes.clear()
    assert run("orb") == baseline
    assert len(builds) == 1
