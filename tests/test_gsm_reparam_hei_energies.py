"""GSM reparametrization locates the HEI without new energy evaluations."""

from types import SimpleNamespace

import numpy as np

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.cos.GrowingString import GrowingString
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.StringOptimizer import StringOptimizer


class CountingSurface:
    """Two minima at x=+-1 and a saddle at x=0 for a single atom."""

    def __init__(self, calls):
        self.calls = calls

    @staticmethod
    def _energy_and_gradient(coords):
        x, y, z = coords
        energy = (x**2 - 1.0) ** 2 + 2.0 * (y - 0.3 * x**2) ** 2 + z**2
        dy = 4.0 * (y - 0.3 * x**2)
        gradient = np.array(
            [4.0 * x * (x**2 - 1.0) - 0.6 * x * dy, dy, 2.0 * z]
        )
        return energy, gradient

    def get_energy(self, atoms, coords):
        self.calls.append("energy")
        energy, _ = self._energy_and_gradient(np.asarray(coords, float))
        return {"energy": energy}

    def get_forces(self, atoms, coords):
        self.calls.append("forces")
        energy, gradient = self._energy_and_gradient(np.asarray(coords, float))
        return {"energy": energy, "forces": -gradient}


def run_climbing_gsm(calls, out_dir, max_cycles=40):
    def calc_getter():
        return CountingSurface(calls)

    left = Geometry(["H"], [-1.0, 0.0, 0.0])
    right = Geometry(["H"], [1.0, 0.0, 0.0])
    for image in (left, right):
        image.set_calculator(calc_getter())
    string = GrowingString(
        images=[left, right],
        calc_getter=calc_getter,
        max_nodes=7,
        climb=True,
        climb_fixed=False,
        climb_rms=10.0,
        climb_lanczos=False,
        reparam_every=1,
        reparam_every_full=1,
    )
    opt = StringOptimizer(
        string,
        max_cycles=max_cycles,
        max_step=0.05,
        dump=False,
        align=False,
        out_dir=str(out_dir),
    )
    seen = []
    original = string.get_climbing_indices

    def record(energies=None):
        indices = original() if energies is None else original(energies=energies)
        latest = energies is not None and energies is string.all_energies[-1]
        seen.append((energies is not None, latest, tuple(indices)))
        return indices

    string.get_climbing_indices = record
    opt.run()
    return string, seen


def test_climbing_reparametrization_reuses_the_last_force_energies(tmp_path):
    calls = []
    string, seen = run_climbing_gsm(calls, tmp_path)

    assert string.fully_grown and string.started_climbing
    reparam_calls = [entry for entry in seen if entry[0]]
    assert reparam_calls, "the climbing reparametrization was never reached"
    assert all(latest for _, latest, _ in reparam_calls)
    assert any(indices for _, _, indices in reparam_calls)
    # Every energy evaluation came with forces: none was spent on the HEI alone.
    assert "energy" not in calls


def test_reparam_falls_back_to_image_energies_without_matching_history():
    calls = []
    images = [Geometry(["H"], [float(x), 0.0, 0.0]) for x in (-1.0, 0.0, 1.0)]
    for image in images:
        image.set_calculator(CountingSurface(calls))
    string = SimpleNamespace(
        all_energies=[[0.0, 1.0]],
        images=images,
        climb="one",
        started_climbing=True,
        fixed_climb_indices=None,
        moving_indices=[1],
        log=lambda *_: None,
    )
    string.get_hei_index = ChainOfStates.get_hei_index.__get__(string)
    string.get_climbing_indices = ChainOfStates.get_climbing_indices.__get__(string)

    assert GrowingString._reparam_climbing_indices(string) == (1,)
    assert calls == ["energy"] * 3


def test_fixed_climbing_indices_do_not_evaluate_energies():
    calls = []
    images = [Geometry(["H"], [float(x), 0.0, 0.0]) for x in (-1.0, 0.0, 1.0)]
    for image in images:
        image.set_calculator(CountingSurface(calls))
    chain = ChainOfStates(images, climb=True)
    chain.started_climbing = True
    chain.fixed_climb_indices = (1,)

    assert chain.get_climbing_indices() == (1,)
    assert calls == []
