"""Unfrozen hydrogen-bonded fragments must relax in all physical directions."""

import numpy as np
import pytest

from pysisyphus.Geometry import Geometry
from pysisyphus.constants import ANG2BOHR
from pysisyphus.optimizers.LBFGS import LBFGS


@pytest.mark.parametrize("coord_type", ["redund", "dlc"])
def test_hydrogen_bond_does_not_remove_interfragment_modes(tmp_path, coord_type):
    atoms = ("C", "O", "H", "H", "H", "H", "O", "H", "H")
    positions = ANG2BOHR * np.array([
        [-0.05, 0.66, 0.], [-0.05, -0.76, 0.], [-1.09, 0.98, 0.],
        [0.44, 1.07, 0.89], [0.44, 1.07, -0.89], [0.86, -1.06, 0.],
        [2.7, -1.6, 0.1], [3.1, -1.2, 0.85], [3.2, -1.3, -0.65],
    ])
    first, second = np.tril_indices(len(atoms), k=-1)
    distances = np.linalg.norm(positions[first] - positions[second], axis=1)
    noise = np.where((first >= 6) & (second < 6), 0.10, 0.02)
    reference = distances * (1 + noise * np.random.default_rng(3).normal(size=len(first)))
    spring = 0.3 * np.exp(-reference / 3.)

    class PairPotential:
        def get_forces(self, atoms, coords):
            xyz = coords.reshape(-1, 3)
            vectors = xyz[first] - xyz[second]
            lengths = np.linalg.norm(vectors, axis=1)
            residual = lengths - reference
            pair_force = (spring * residual / lengths)[:, None] * vectors
            forces = np.zeros_like(xyz)
            np.add.at(forces, first, -pair_force)
            np.add.at(forces, second, pair_force)
            return {"energy": 0.5 * np.sum(spring * residual**2), "forces": forces.ravel()}

        def get_energy(self, atoms, coords):
            return {"energy": self.get_forces(atoms, coords)["energy"]}

    geom = Geometry(atoms, positions.ravel(), coord_type=coord_type)
    geom.set_calculator(PairPotential())
    rank = np.linalg.matrix_rank(geom.internal.B_prim, tol=geom.internal.svd_inv_thresh)
    opt = LBFGS(geom, thresh="gau", max_cycles=400, out_dir=tmp_path, print_every=1000)
    opt.run()

    assert opt.is_converged
    assert np.max(np.abs(geom.cart_forces)) < opt.max_force_thresh
    assert rank >= 3 * len(atoms) - 6
