"""Active atom/DOF indices equal the per-atom membership test they replace.

``Geometry.active_atom_indices`` used to test ``i not in freeze_atoms`` atom by
atom (O(N * F)) and ran again every time an optimizer switched the freeze mask.
The O(N) form must give the same sorted int arrays for any mask.
"""

from __future__ import annotations

import numpy as np
import pytest

from pysisyphus.Geometry import Geometry


def _old_atoms(n, freeze):
    return np.array([i for i in range(n) if i not in freeze], dtype=int)


def _old_dofs(atoms):
    act = []
    for a in atoms:
        act.extend([3 * a, 3 * a + 1, 3 * a + 2])
    return np.asarray(act, dtype=int)


def _geom(n):
    rng = np.random.default_rng(n)
    return Geometry(["H"] * n, rng.normal(scale=3.0, size=3 * n), coord_type="cart")


@pytest.mark.parametrize("n", [1, 7, 50])
@pytest.mark.parametrize("kind", ["empty", "full", "random", "unsorted_dups"])
def test_active_indices_match_membership_test(n, kind):
    rng = np.random.default_rng(10 * n + len(kind))
    if kind == "empty":
        freeze = []
    elif kind == "full":
        freeze = list(range(n))
    elif kind == "random":
        freeze = sorted(rng.choice(n, size=n // 2, replace=False).tolist())
    else:
        freeze = rng.integers(0, n, size=n).tolist()
    geom = _geom(n)
    geom.freeze_atoms = freeze
    frz = geom.freeze_atoms
    old_atoms = _old_atoms(n, frz)
    atoms = geom.active_atom_indices
    dofs = geom.active_dof_indices
    assert atoms.dtype == old_atoms.dtype and atoms.shape == old_atoms.shape
    assert np.array_equal(atoms, old_atoms)
    old_dofs = _old_dofs(old_atoms)
    assert dofs.dtype == old_dofs.dtype and dofs.shape == old_dofs.shape
    assert np.array_equal(dofs, old_dofs)
    assert geom.moving_atoms == [a for i, a in enumerate(geom.atoms) if i not in frz]


def test_switching_masks_gives_each_mask_its_indices():
    n = 40
    geom = _geom(n)
    a = list(range(0, n, 3))
    b = list(range(1, n, 2))
    for freeze in (a, b, a, [], b):
        geom.freeze_atoms = freeze
        assert np.array_equal(geom.active_atom_indices, _old_atoms(n, geom.freeze_atoms))
        assert np.array_equal(geom.active_dof_indices, _old_dofs(_old_atoms(n, geom.freeze_atoms)))
