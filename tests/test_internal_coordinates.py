"""Internal coordinates after a rebuild, along a path, and with frozen atoms."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.cos.GrowingString import GrowingString
from pysisyphus.Geometry import Geometry
from pysisyphus.intcoords.exceptions import RebuiltInternalsException
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer
from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer
from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer
from pysisyphus.tsoptimizers.TRIM import TRIM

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


def _movable_pair(**kwargs):
    """O and H next to the three frozen atoms."""
    atoms, coords = _FRAGMENTS["two atoms"]
    X = np.ravel(coords + _ANCHORS).astype(float)
    return Geometry(atoms + ["Ar"] * 3, X, freeze_atoms=[2, 3, 4], **kwargs)


def test_releasing_the_frozen_atoms_restores_the_coordinates():
    atoms, coords = _FRAGMENTS["planar"]
    geometry = Geometry(atoms, np.ravel(coords).astype(float), coord_type="dlc", freeze_atoms=[0, 1])
    assert geometry.coords.size == 6
    geometry.freeze_atoms = []
    assert not geometry.internal.hybrid
    fresh = Geometry(atoms, np.ravel(coords).astype(float), coord_type="dlc")
    assert np.allclose(geometry.coords, fresh.coords)


def test_dlc_hessian_and_step_after_a_rotation():
    """The active set is kept while a fragment turns by 45 degrees."""
    geometry = _movable_pair(coord_type="dlc")
    turned = geometry.coords3d.copy()
    turned[1] = 1.8 * np.array([math.cos(math.pi / 4), math.sin(math.pi / 4), 0.0])
    U = geometry.internal.U.copy()
    geometry.coords3d = turned
    internal = geometry.internal
    assert np.array_equal(internal.U, U)
    rng = np.random.default_rng(1)
    movable = slice(0, 6)
    hessian = np.zeros((15, 15))
    hessian[movable, movable] = (lambda a: a + a.T)(rng.normal(size=(6, 6)))
    gradient = np.zeros(15)
    gradient[movable] = rng.normal(size=6)
    internal_gradient = internal.transform_forces(gradient)
    transformed = internal.transform_hessian(hessian, internal_gradient)
    K = internal.get_K_matrix(internal.U @ internal_gradient)
    jacobian = internal.B
    assert np.allclose((jacobian.T @ transformed @ jacobian + K)[movable, movable], hessian[movable, movable])
    step = 1e-6 * rng.normal(size=6)
    moved = geometry.get_temporary_coords(geometry.coords + step) - geometry.cart_coords
    assert np.allclose(moved, np.linalg.pinv(jacobian) @ step, atol=1e-10)


def test_coordinates_are_rebuilt_before_they_lose_a_direction():
    geometry = _movable_pair(coord_type="dlc")
    for degrees in range(5, 181, 5):
        angle = math.radians(degrees)
        target = geometry.coords3d.copy()
        target[1] = 1.8 * np.array([math.cos(angle), math.sin(angle), 0.0])
        step = geometry.internal.B @ (target.ravel() - geometry.cart_coords)
        try:
            geometry.coords = geometry.coords + step
        except RebuiltInternalsException:
            pass
        else:
            geometry.coords3d = target
        assert np.linalg.svd(geometry.internal.B[:, :6], compute_uv=False)[-1] > 0.05


@pytest.mark.parametrize("coord_type", ["cart", "dlc", "redund", "tric"])
@pytest.mark.parametrize("optimizer_class", [RSPRFOptimizer, RSIRFOptimizer, TRIM])
def test_ts_search_does_not_follow_the_rotation_that_two_frozen_atoms_leave(tmp_path, coord_type, optimizer_class):
    """Double well along the O-C axis; the rotation of H about that axis starts with the lower curvature."""
    def energy(x):
        A, C, H = x.reshape(3, 3)
        axis = (C - A) / np.linalg.norm(C - A)
        z = (H - A) @ axis
        radius = np.linalg.norm(H - A - z * axis)
        return 0.1 * (radius - 1.92) ** 2 - 0.002 * z**2 + 0.025 * z**4

    start = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 2.7, 1.8, 0.0, 0.02])
    geometry = Geometry(["O", "C", "H"], start, coord_type=coord_type, freeze_atoms=[0, 1])
    geometry.set_calculator(Potential(energy))
    optimizer = optimizer_class(geometry, hessian_init="calc", thresh="gau", trust_radius=0.1, trust_max=0.1,
                                max_cycles=35, dump=False, out_dir=tmp_path)
    optimizer.run()
    x, y, z = geometry.coords3d[2]
    assert optimizer.is_converged
    assert np.hypot(x, y) == pytest.approx(1.92, abs=5e-3) and abs(z) < 0.02


def test_path_convergence_reads_the_cartesian_forces_with_frozen_atoms(tmp_path):
    images = []
    for shift in (-0.4, 0.0, 0.4):
        image = _movable_pair(coord_type="dlc")
        coords = image.coords3d.copy()
        coords[:2, 1] += shift
        image = Geometry(image.atoms, coords.ravel(), coord_type="dlc", freeze_atoms=[2, 3, 4])
        image.set_calculator(Potential(_spring_energy([(0, 1, 1.7, 0.2), (0, 2, 5.0, 0.1)])))
        images.append(image)
    path = ChainOfStates(images)
    optimizer = LBFGS(path, out_dir=tmp_path)
    _ = path.forces
    perpendicular = path.get_perpendicular_forces(1)
    expected = (images[1].internal.B.T @ perpendicular).reshape(-1, 3)[:2]
    forces = optimizer._movable_cartesian_forces()
    assert forces.shape == (len(path.moving_indices), 2, 3)
    assert any(np.allclose(block, expected) for block in forces)


def test_final_forces_after_the_last_cycle_are_the_tested_ones(tmp_path):
    geometry = _movable_pair(coord_type="dlc")
    geometry.set_calculator(Potential(_spring_energy([(0, 1, 1.9, 0.2), (0, 2, 5.5, 0.1), (1, 3, 6.0, 0.1)])))
    optimizer = LBFGS(geometry, thresh="gau", max_cycles=1, out_dir=tmp_path)
    optimizer.run()
    forces = geometry.cart_forces[:6]
    assert optimizer.final_max_force == pytest.approx(max(np.abs(forces).max(), np.abs(geometry.forces).max()))
    assert optimizer.final_rms_force >= np.sqrt(np.mean(forces**2)) - 1e-12


def test_reaction_mode_uses_the_macro_coordinates_after_microiteration(tmp_path):
    """Microiteration restores fewer frozen atoms, and so other coordinates, after the last macro step."""
    reference = np.zeros(15)
    reference[0] = 1.0
    atoms, coords = _FRAGMENTS["two atoms"]
    X = np.ravel(coords + _ANCHORS).astype(float)
    geometry = Geometry(atoms + ["Ar"] * 3, X, coord_type="dlc", freeze_atoms=[1, 2, 3, 4])
    optimizer = RSPRFOptimizer(geometry, reference_mode=reference, out_dir=tmp_path)
    jacobian = np.array(geometry.internal.B)
    before = optimizer._reference_mode_for_eigenspace(np.eye(3))
    geometry.freeze_atoms = [2, 3, 4]
    with pytest.raises(ValueError, match="cannot be mapped"):
        optimizer._reference_mode_for_eigenspace(np.eye(3))
    optimizer.macro_jacobian = jacobian
    assert np.allclose(optimizer._reference_mode_for_eigenspace(np.eye(3)), before)


def test_images_of_a_path_share_coordinates_that_describe_a_bond_change(tmp_path):
    """H moves from one O to the other; each end structure has only its own O-H bond."""
    atoms = ["O", "C", "O", "H", "H"]
    heavy = [[-2.1, 0.0, 0.0], [0.0, 1.3, 0.0], [2.1, 0.0, 0.0]]
    ends = [Geometry(atoms, np.ravel(heavy + [[x, -0.8, 0.3], [0.0, 3.4, 0.2]]).astype(float), coord_type="dlc")
            for x in (-0.6, 0.6)]
    sets = [set(end.internal.typed_prims) for end in ends]
    assert sets[0] != sets[1]
    for end in ends:
        end.set_calculator(Potential(_spring_energy([(0, 1, 2.5, 0.1)])))
    string = GrowingString(ends, lambda: Potential(_spring_energy([(0, 1, 2.5, 0.1)])), max_nodes=3)
    assert len({tuple(image.internal.typed_prims) for image in string.images}) == 1
    assert set(string.images[0].internal.typed_prims) >= sets[0] | sets[1]
    for image in string.images:
        assert np.linalg.matrix_rank(image.internal.B, tol=1e-3) == 3 * len(atoms) - 6


@pytest.mark.parametrize("module", ["opt", "tsopt"])
def test_relaxed_mm_coordinates_are_kept_when_the_coordinates_are_rebuilt(module):
    """The MM relaxation before the first macro step can turn a group by 120 degrees."""
    from importlib import import_module

    geometry = _movable_pair(coord_type="dlc")
    turned = geometry.coords3d.copy()
    turned[1] = [-0.9, 0.9 * math.sqrt(3), 0.0]
    with pytest.raises(RebuiltInternalsException):
        _movable_pair(coord_type="dlc").coords3d = turned
    import_module(f"mlmm.workflows.{module}")._set_cartesian_flatten_coords(geometry, turned)
    assert np.allclose(geometry.coords3d, turned)
    assert np.linalg.svd(geometry.internal.B[:, :6], compute_uv=False)[-1] > 0.9
