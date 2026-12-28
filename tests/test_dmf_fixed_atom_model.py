"""The DMF model energy and forces do not depend on frozen atoms that left their reference."""

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from mlmm.workflows.path_opt import _model_with_fixed_atoms


class _Springs(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        bond = atoms.positions[1:] - atoms.positions[:-1]
        forces = np.zeros((len(atoms), 3))
        forces[:-1] += bond
        forces[1:] -= bond
        self.results = {"energy": 0.5 * float(np.sum(bond**2)), "forces": forces}


def test_energy_and_forces_agree_when_a_frozen_atom_is_displaced():
    atoms = Atoms("CNO", positions=[[0.0, 0.0, 0.0], [1.0, 0.2, 0.0], [2.0, 0.0, 0.3]])
    model = _model_with_fixed_atoms(_Springs(), [0], atoms.positions[:1].copy())
    energy, forces = model.get_property("energy", atoms), model.get_property("forces", atoms)
    np.testing.assert_array_equal(forces[0], 0.0)

    moved = atoms.copy()
    moved.positions[0] += [0.05, -0.02, 0.01]
    assert model.get_property("energy", moved) == energy
    np.testing.assert_array_equal(model.get_property("forces", moved), forces)
    np.testing.assert_allclose(moved.positions[0], [0.05, -0.02, 0.01])

    step = 1e-5
    for atom in range(3):
        for axis in range(3):
            values = []
            for sign in (1, -1):
                shifted = atoms.copy()
                shifted.positions[atom, axis] += sign * step
                values.append(model.get_property("energy", shifted))
            assert abs((values[1] - values[0]) / (2 * step) - forces[atom, axis]) < 1e-8
