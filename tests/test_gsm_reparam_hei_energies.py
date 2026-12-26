"""GSM reparametrization holds the image that is highest after the optimizer step."""

import numpy as np

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.cos.GrowingString import GrowingString
from pysisyphus.Geometry import Geometry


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


def test_reparametrization_holds_the_image_that_is_highest_after_the_step():
    calls = []
    x = np.linspace(-1.0, 1.0, 6)
    images = [Geometry(["H"], [value, 0.3 * value**2, 0.0]) for value in x]
    for image in images:
        image.set_calculator(CountingSurface(calls))
    string = GrowingString(
        images=[images[0], images[-1]],
        calc_getter=lambda: CountingSurface(calls),
        max_nodes=4,
        climb=True,
        climb_fixed=False,
        climb_lanczos=False,
    )
    string.images = images
    string.left_string, string.right_string = [0, 1, 2], [3, 4, 5]
    assert string.fully_grown
    string.started_climbing = True

    before = np.array([image.energy for image in images])
    before[2] += 1.0e-3  # image 2 was the highest one of the last force evaluation
    string.all_energies = [before]
    assert int(np.argmax(before)) == 2
    # The step carries image 3 over the saddle and image 2 away from it.
    for index, value in ((2, -0.45), (3, 0.05)):
        images[index].coords = np.array([value, 0.3 * value**2, 0.0])
    held = images[3].coords.copy()
    moved = images[2].coords.copy()

    string.reparam_cart(np.linspace(0.0, 1.0, 6))

    np.testing.assert_array_equal(string.images[3].coords, held)
    assert np.linalg.norm(string.images[2].coords - moved) > 1.0e-3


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
