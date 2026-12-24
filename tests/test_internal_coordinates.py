"""Internal coordinates after a rebuild, along a path, and with frozen atoms."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer

WATER = np.array([0.0, 0.0, 0.0, 1.8, 0.0, 0.0, -0.5, 1.7, 0.0])


class Potential:
    """Energy from a function of the coordinates; derivatives by central differences."""

    def __init__(self, energy):
        self.energy = energy

    def _gradient(self, x):
        h = 1e-5
        return np.array([(self.energy(x + h * u) - self.energy(x - h * u)) / (2 * h) for u in np.eye(x.size)])

    def get_forces(self, _atoms, coords, **_kwargs):
        x = np.asarray(coords, dtype=float).ravel()
        return {"energy": self.energy(x), "forces": -self._gradient(x)}

    get_energy = get_forces

    def get_hessian(self, _atoms, coords, **_kwargs):
        x = np.asarray(coords, dtype=float).ravel()
        h = 1e-3
        hessian = np.array([(self._gradient(x + h * u) - self._gradient(x - h * u)) / (2 * h) for u in np.eye(x.size)])
        return {**self.get_forces(None, x), "hessian": 0.5 * (hessian + hessian.T)}


def _angle_cos(X, i, j, k):
    u, v = X[i] - X[j], X[k] - X[j]
    return u @ v / np.linalg.norm(u) / np.linalg.norm(v)


@pytest.mark.parametrize("optimizer_class, options", [
    (RFOptimizer, dict(hessian_init="calc", trust_radius=0.1, trust_max=0.1, trust_min=1e-4, line_search=True)),
    (LBFGS, dict(max_step=0.3, line_search=True))])
def test_optimization_continues_after_a_bend_becomes_linear(tmp_path, optimizer_class, options):
    bonds = [(0, 1, 2.0), (1, 2, 2.2), (2, 3, 2.0), (3, 4, 2.6), (3, 5, 2.6)]

    def energy(x):
        X = x.reshape(-1, 3)
        return (sum(0.2 * (np.linalg.norm(X[i] - X[j]) - length) ** 2 for i, j, length in bonds)
                + 0.05 * (1 + _angle_cos(X, 0, 1, 2)) + 0.05 * (_angle_cos(X, 1, 2, 3) + 0.45) ** 2
                + 0.05 * ((_angle_cos(X, 2, 3, 4) + 0.4) ** 2 + (_angle_cos(X, 2, 3, 5) + 0.4) ** 2
                          + (_angle_cos(X, 4, 3, 5) + 0.3) ** 2))

    bend, tilt = math.radians(140), math.radians(63)
    X = np.zeros((6, 3))
    X[1], X[2] = [2, 0, 0], [4.2, 0, 0]
    X[0] = X[1] + 2 * np.array([math.cos(bend), math.sin(bend), 0])
    X[3] = X[2] + 2 * np.array([math.cos(tilt), 0, math.sin(tilt)])
    X[4], X[5] = X[3] + [1.6, 1.6, 1.2], X[3] + [1.6, -1.6, 1.2]
    geometry = Geometry(["H", "C", "C", "C", "H", "H"], X.ravel(), coord_type="redund")
    geometry.set_calculator(Potential(energy))
    n_start = geometry.coords.size
    optimizer = optimizer_class(geometry, thresh="gau", max_cycles=150, out_dir=tmp_path, **options)
    optimizer.run()
    assert optimizer.is_converged
    assert geometry.coords.size != n_start  # the coordinates were rebuilt


def test_uphill_tangent_is_in_the_basis_of_the_image():
    step = np.array([0.0, 0.0, 0.0, 0.05, 0.0, 0.0, 0.0, 0.0, 0.0])
    images = [Geometry(["O", "H", "H"], WATER + k * step, coord_type="dlc") for k in range(3)]
    for image, energy in zip(images, (0.0, 0.1, 0.2)):
        image.set_results({"energy": energy, "forces": np.zeros(9)})
    images[2].internal.U = -images[2].internal.U  # the bases of the images are independent
    tangent = ChainOfStates(images).get_tangent(1)
    reference = images[1] - images[0]
    assert tangent @ reference / np.linalg.norm(reference) > 0.99


def _spring_energy(springs):
    def energy(x):
        X = x.reshape(-1, 3)
        return sum(k * (np.linalg.norm(X[i] - X[j]) - r0) ** 2 for i, j, r0, k in springs)
    return energy


# Movable atoms first; the last three atoms (Ar) are frozen on a triangle.
_ANCHORS = [[0.0, 0.0, -6.0], [5.0, 0.0, -6.0], [0.0, 5.0, -6.0]]
_FRAGMENTS = {
    "water": (["O", "H", "H"], WATER.reshape(-1, 3).tolist()),
    "two atoms": (["O", "H"], [[0.0, 0.0, 0.0], [1.8, 0.0, 0.0]]),
    "linear": (["O", "C", "O"], [[-2.2, 0.0, 0.0], [0.0, 0.0, 0.0], [2.2, 0.0, 0.0]]),
    "planar": (["B", "H", "H", "H"], [[0, 0, 0], [2.25, 0, 0], [-1.125, 1.95, 0], [-1.125, -1.95, 0]]),
    "atom and pair": (["Na", "O", "H"], [[0.0, 0.0, 6.0], [0.0, 0.0, 0.0], [1.8, 0.0, 0.0]]),
}


@pytest.mark.parametrize("coord_type", ["dlc", "redund", "tric"])
@pytest.mark.parametrize("fragment", list(_FRAGMENTS))
@pytest.mark.parametrize("n_frozen", [1, 3])
def test_coordinates_with_frozen_atoms_span_every_movable_direction(coord_type, fragment, n_frozen):
    atoms, coords = _FRAGMENTS[fragment]
    frozen = list(range(len(atoms), len(atoms) + n_frozen))
    geometry = Geometry(atoms + ["Ar"] * n_frozen, np.ravel(coords + _ANCHORS[:n_frozen]).astype(float),
                        coord_type=coord_type, freeze_atoms=frozen)
    B = np.asarray(geometry.internal.B)
    n_movable = 3 * len(atoms)
    assert np.linalg.matrix_rank(B[:, :n_movable], tol=1e-6) == n_movable
    if coord_type == "dlc":
        assert geometry.coords.size == n_movable
    # The derivatives are those of the coordinate values (undefined rotations are not).
    step = 1e-5 * np.random.default_rng(0).normal(size=n_movable)
    moved = geometry.cart_coords.copy()
    moved[:n_movable] += step
    before = geometry.internal.prim_coords.copy()
    after = np.array([p.val for p in geometry.internal.eval(moved.reshape(-1, 3))])
    change = np.mod(after - before + np.pi, 2 * np.pi) - np.pi
    assert np.allclose(change, geometry.internal.B_prim[:, :n_movable] @ step, atol=1e-7)


def test_coordinates_without_frozen_atoms_are_unchanged():
    for coord_type in ("dlc", "redund"):
        geometry = Geometry(["O", "H", "H"], WATER, coord_type=coord_type)
        assert geometry.coords.size == 3 and not geometry.internal.hybrid


@pytest.mark.parametrize("coord_type", ["cart", "dlc", "redund", "tric"])
@pytest.mark.parametrize("fragment", ["water", "two atoms", "linear", "planar"])
@pytest.mark.parametrize("optimizer_class", [LBFGS, RFOptimizer])
def test_optimization_with_frozen_atoms_ends_without_forces(tmp_path, coord_type, fragment, optimizer_class):
    """A fragment held by springs to three frozen atoms, started away from its minimum."""
    atoms, coords = _FRAGMENTS[fragment]
    n = len(atoms)
    X = np.array(coords + _ANCHORS, dtype=float)
    pairs = [(i, j, np.linalg.norm(X[i] - X[j]), 0.2) for i in range(n) for j in range(i + 1, n)]
    pairs += [(i, j, np.linalg.norm(X[i] - X[j]), 0.05) for i in range(n) for j in range(n, n + 3)]
    start = X.copy()
    start[:n] += [0.3, -0.2, 0.25]
    geometry = Geometry(atoms + ["Ar"] * 3, start.ravel(), coord_type=coord_type, freeze_atoms=[n, n + 1, n + 2])
    geometry.set_calculator(Potential(_spring_energy(pairs)))
    options = dict(hessian_init="calc") if optimizer_class is RFOptimizer else {}
    optimizer = optimizer_class(geometry, thresh="gau", max_cycles=300, out_dir=tmp_path, **options)
    optimizer.run()
    assert optimizer.is_converged
    assert np.abs(geometry.cart_forces[:3 * n]).max() < 4.5e-4  # the threshold of "gau"
    assert np.allclose(geometry.cart_coords[3 * n:], np.ravel(_ANCHORS))


def test_convergence_test_reads_the_cartesian_forces_with_frozen_atoms(tmp_path):
    atoms, coords = _FRAGMENTS["water"]
    X = np.ravel(coords + _ANCHORS[:1]).astype(float)
    for freeze, expected in (([3], True), ([], False)):
        geometry = Geometry(atoms + ["Ar"], X, coord_type="redund", freeze_atoms=freeze)
        geometry.set_calculator(Potential(_spring_energy([(0, 3, 5.0, 0.1)])))
        optimizer = LBFGS(geometry, out_dir=tmp_path)
        optimizer.forces.append(geometry.forces)
        forces = optimizer._movable_cartesian_forces()
        assert (forces is not None) is expected
        if expected:
            assert np.allclose(forces, geometry.cart_forces.reshape(-1, 3)[:3])
