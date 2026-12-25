"""TS optimizers neither follow nor step along rigid motions left free."""
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from pysisyphus.calculators.Calculator import Calculator
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.RFOptimizer import RFOptimizer
from pysisyphus.tr_projection import full_cartesian_tr_basis
from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer
from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer
from pysisyphus.tsoptimizers.TRIM import TRIM


TS_OPTIMIZERS = [RSPRFOptimizer, RSIRFOptimizer, TRIM]
COORDS = np.random.default_rng(0).normal(size=(6, 3)) * 1.5


class CompressedSprings(Calculator):
    """Springs between all pairs, rest lengths 1.05x the starting distances.

    The energy is rotation invariant, but its gradient is not zero, so a
    straight-line Cartesian rotation has negative curvature -g.L^2x/|Lx|^2.
    """

    def __init__(self, out_dir, k=0.2):
        super().__init__(out_dir=out_dir, check_mem=False)
        n = len(COORDS)
        self.pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.rest = [1.05 * np.linalg.norm(COORDS[i] - COORDS[j]) for i, j in self.pairs]
        self.k = k

    def _evaluate(self, coords):
        X = np.asarray(coords, dtype=float).reshape(-1, 3)
        energy, gradient = 0.0, np.zeros_like(X)
        hessian = np.zeros((X.size, X.size))
        for (i, j), rest in zip(self.pairs, self.rest):
            d = X[i] - X[j]
            dist = np.linalg.norm(d)
            u = d / dist
            slope = self.k * (dist - rest)
            energy += 0.5 * self.k * (dist - rest) ** 2
            gradient[i] += slope * u
            gradient[j] -= slope * u
            block = self.k * np.outer(u, u) + slope / dist * (np.eye(3) - np.outer(u, u))
            si, sj = slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
            hessian[si, si] += block
            hessian[sj, sj] += block
            hessian[si, sj] -= block
            hessian[sj, si] -= block
        return {"energy": energy, "forces": -gradient.reshape(-1)}, hessian

    def get_energy(self, atoms, coords, **kwargs):
        return {"energy": self._evaluate(coords)[0]["energy"]}

    def get_forces(self, atoms, coords, **kwargs):
        return self._evaluate(coords)[0]

    def get_hessian(self, atoms, coords, **kwargs):
        result, hessian = self._evaluate(coords)
        return {**result, "hessian": hessian}


def make_optimizer(cls, frozen, tmp_path, coord_type="cart"):
    geometry = Geometry(["C"] * len(COORDS), COORDS.reshape(-1).copy(),
                        coord_type=coord_type, freeze_atoms=frozen)
    geometry.set_calculator(CompressedSprings(tmp_path))
    optimizer = cls(geometry, hessian_init="calc", dump=False, out_dir=tmp_path)
    optimizer.prepare_opt()
    return optimizer


def rigid_rows(frozen):
    active = [i for i in range(len(COORDS)) if i not in frozen]
    basis, _ = full_cartesian_tr_basis(
        torch.as_tensor(COORDS), torch.ones(len(COORDS), dtype=torch.float64), active,
    )
    return basis.numpy()[[3 * atom + axis for atom in active for axis in range(3)]]


def assert_raw_eigensystem(optimizer, eigvals, eigvecs, hessian):
    values = np.linalg.eigvalsh(np.asarray(hessian))
    keep = np.abs(values) >= optimizer.small_eigval_thresh
    eigvals, eigvecs = np.asarray(eigvals), np.asarray(eigvecs)
    # LAPACK builds differ in the last digits and in the vectors of near-degenerate values.
    np.testing.assert_allclose(eigvals, values[keep], atol=1e-10)
    np.testing.assert_allclose(np.asarray(hessian) @ eigvecs, eigvecs * eigvals, atol=1e-10)
    np.testing.assert_allclose(eigvecs.T @ eigvecs, np.eye(eigvals.size), atol=1e-10)


@pytest.mark.parametrize("backend", ["numpy", "torch"])
@pytest.mark.parametrize("frozen,rank", [([], 6), ([0], 3), ([0, 1], 1)])
@pytest.mark.parametrize("cls", TS_OPTIMIZERS)
def test_ts_eigensystem_excludes_free_rigid_motions(cls, frozen, rank, backend, tmp_path):
    optimizer = make_optimizer(cls, frozen, tmp_path)
    basis = rigid_rows(frozen)
    # The first TS root was chosen in prepare_opt from the same eigensystem.
    np.testing.assert_allclose(basis.T @ np.asarray(optimizer.ts_modes).T, 0.0, atol=1e-10)

    if backend == "torch":
        optimizer.H = torch.as_tensor(np.asarray(optimizer.H))
    model = optimizer.H.clone() if backend == "torch" else optimizer.H.copy()
    _, hessian, eigvals, eigvecs = optimizer._hessian_system(
        np.asarray(optimizer.geometry.gradient)
    )
    assert isinstance(eigvecs, torch.Tensor) == (backend == "torch")
    eigvecs = np.asarray(eigvecs)
    assert eigvecs.shape[1] == basis.shape[0] - rank
    np.testing.assert_allclose(basis.T @ eigvecs, 0.0, atol=1e-10)

    # The quasi-Newton model and the returned Hessian stay unprojected.
    if backend == "torch":
        assert torch.equal(optimizer.H, model)
    else:
        np.testing.assert_array_equal(optimizer.H, model)
    assert hessian is optimizer.cur_H
    assert np.abs(basis.T @ np.asarray(hessian) @ basis).max() > 1e-3


@pytest.mark.parametrize("cls", TS_OPTIMIZERS)
def test_three_frozen_atoms_keep_the_raw_eigensystem(cls, tmp_path):
    optimizer = make_optimizer(cls, [0, 1, 2], tmp_path)
    _, hessian, eigvals, eigvecs = optimizer._hessian_system(
        np.asarray(optimizer.geometry.gradient)
    )
    assert hessian.shape == (9, 9)
    assert_raw_eigensystem(optimizer, eigvals, eigvecs, hessian)


def test_internal_coordinates_keep_the_raw_eigensystem(tmp_path):
    optimizer = make_optimizer(RSPRFOptimizer, [], tmp_path, coord_type="redund")
    _, hessian, eigvals, eigvecs = optimizer._hessian_system(
        np.asarray(optimizer.geometry.gradient)
    )
    assert_raw_eigensystem(optimizer, eigvals, eigvecs, hessian)


def test_minimizer_keeps_the_raw_eigensystem(tmp_path):
    optimizer = make_optimizer(RFOptimizer, [], tmp_path)
    _, hessian, eigvals, eigvecs = optimizer._hessian_system(
        np.asarray(optimizer.geometry.gradient)
    )
    assert_raw_eigensystem(optimizer, eigvals, eigvecs, hessian)
    assert np.abs(rigid_rows([]).T @ np.asarray(eigvecs)).max() > 0.5


def test_projection_follows_a_noncanonical_active_order(tmp_path):
    frozen = [0]
    canonical = np.array([3 * atom + axis for atom in range(1, 6) for axis in range(3)])
    order = np.random.default_rng(1).permutation(canonical.size)
    full = CompressedSprings(tmp_path)._evaluate(COORDS.reshape(-1))[1]

    def projected(dofs):
        optimizer = object.__new__(RSPRFOptimizer)
        optimizer.geometry = SimpleNamespace(
            internal=None, coord_type="cart", atoms=["C"] * 6, atomic_numbers=[6] * 6,
            cart_coords=COORDS.reshape(-1).copy(), freeze_atoms=frozen,
            tr_projection="constrained",
        )
        optimizer._using_active_dofs = True
        optimizer._active_dof_indices = dofs
        return optimizer._rigid_projected_hessian(full[np.ix_(dofs, dofs)])

    reference = projected(canonical)
    np.testing.assert_allclose(
        projected(canonical[order]), reference[np.ix_(order, order)], atol=1e-14,
    )
    basis = rigid_rows(frozen)
    np.testing.assert_allclose(reference @ basis, 0.0, atol=1e-14)
