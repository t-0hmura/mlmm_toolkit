"""Linear molecules keep 3N-5 modes, a linear rotor and their symmetry number
when a general orientation is rounded to PDB (3) or XYZ (6) decimals."""

import numpy as np
import pytest
import torch

from pysisyphus.constants import BOHR2ANG
from pysisyphus.normal_modes import _frequencies_cm_and_modes, _safe_masses_amu
from thermoanalysis.QCData import QCData, detect_point_group_and_symmetry_number
from thermoanalysis.config import WORKFLOW_THERMO_POLICY
from thermoanalysis.thermo import thermochemistry

# Atomic numbers, positions on the axis (A), bonds (i, j, r0 A, k), bends (i, j, k, kb).
MOLECULES = {
    "CO2": ([8, 6, 8], [-1.1621, 0.0, 1.1621],
            [(0, 1, 1.1621, 1.03), (1, 2, 1.1621, 1.03)], [(0, 1, 2, 0.0605)]),
    "HCN": ([1, 6, 7], [-1.0650, 0.0, 1.1530],
            [(0, 1, 1.0650, 0.40), (1, 2, 1.1530, 1.20)], [(0, 1, 2, 0.030)]),
    "C2H2": ([1, 6, 6, 1], [-1.6632, -0.6016, 0.6016, 1.6632],
             [(0, 1, 1.0616, 0.40), (1, 2, 1.2032, 1.10), (2, 3, 1.0616, 0.40)],
             [(0, 1, 2, 0.025), (1, 2, 3, 0.025)]),
}


def _energy(bonds, bends):
    def energy(x):
        coords = x.reshape(-1, 3)
        total = x.new_zeros(())
        for i, j, r0, k in bonds:
            total = total + 0.5 * k * ((coords[i] - coords[j]).norm() - r0 / BOHR2ANG) ** 2
        for i, j, l, kb in bends:
            a, b = coords[i] - coords[j], coords[l] - coords[j]
            total = total + kb * (1 + (a @ b) / (a.norm() * b.norm()))
        return total
    return energy


def _thermo(numbers, coords_ang, energy):
    coords_bohr = np.asarray(coords_ang, dtype=float) / BOHR2ANG
    hessian = torch.autograd.functional.hessian(
        energy, torch.tensor(coords_bohr.ravel(), dtype=torch.float64)
    )
    info = {}
    frequencies, _ = _frequencies_cm_and_modes(
        hessian, numbers, coords_bohr, torch.device("cpu"),
        projection_info=info, expand_modes=False,
    )
    point_group, sigma, _ = detect_point_group_and_symmetry_number(numbers, coords_ang)
    qc = QCData(
        dict(coords3d=np.asarray(coords_ang, dtype=float),
             wavenumbers=np.asarray(frequencies, dtype=float), scf_energy=0.0,
             masses=_safe_masses_amu(numbers), mult=1),
        point_group=point_group,
    )
    qc.symmetry_number = sigma
    result = thermochemistry(
        qc, 298.15, pressure=101325.0, **WORKFLOW_THERMO_POLICY.thermochemistry_kwargs()
    )
    shape = (info["effective_rank"], len(frequencies), point_group, sigma, qc.is_linear)
    return shape, float(result.dG)


@pytest.mark.parametrize("name", sorted(MOLECULES))
@pytest.mark.parametrize("decimals, tolerance_hartree", [(3, 8.0e-5), (6, 1.6e-6)])
def test_rounded_linear_molecule_matches_exact_linear_thermochemistry(
    name, decimals, tolerance_hartree
):
    numbers, axial, bonds, bends = MOLECULES[name]
    energy = _energy(bonds, bends)
    on_axis = np.zeros((len(numbers), 3))
    on_axis[:, 2] = axial
    exact_shape, exact_g = _thermo(numbers, on_axis, energy)
    assert exact_shape[:2] == (5, 3 * len(numbers) - 5) and exact_shape[4]

    rng = np.random.default_rng(20261223)
    for _ in range(5):
        rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        coords = np.round(on_axis @ rotation.T + rng.uniform(-30.0, 30.0, size=3), decimals)
        shape, g = _thermo(numbers, coords, energy)
        assert shape == exact_shape
        # 0.05 kcal/mol at 3 decimals is the rounding of the Hessian point itself.
        assert abs(g - exact_g) < tolerance_hartree


@pytest.mark.parametrize("decimals", [3, 6])
def test_bent_and_nonlinear_molecules_stay_nonlinear(decimals):
    rng = np.random.default_rng(7)
    numbers, _, bonds, bends = MOLECULES["CO2"]
    half = np.deg2rad(179.0 / 2)
    bent = np.array([[-1.1621 * np.sin(half), 0.0, 1.1621 * np.cos(half)],
                     [0.0, 0.0, 0.0],
                     [1.1621 * np.sin(half), 0.0, 1.1621 * np.cos(half)]])
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    coords = np.round(bent @ rotation.T + 10.0, decimals)
    (rank, n_modes, _, _, linear), _ = _thermo(numbers, coords, _energy(bonds, bends))
    assert (rank, n_modes, linear) == (6, 3, False)
