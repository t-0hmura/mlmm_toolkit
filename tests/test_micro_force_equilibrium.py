"""MM convergence uses both configured force thresholds on intermediate steps."""

import numpy as np
import pytest

from mlmm.workflows._microiteration import micro_convergence_kwargs
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.LBFGS import LBFGS


@pytest.mark.parametrize(
    "forces, threshold, expected",
    [
        ([2.9e-4, 0.0, 0.0], None, True),
        ([3.0e-4, 0.0, 0.0], None, True),
        ([3.1e-4, 0.0, 0.0], None, False),
        ([2.1e-4, 2.1e-4, 2.1e-4], None, False),
        ([2.9e-4, 0.0, 0.0], 1.0e-4, False),
        ([5.0e-4, 4.0e-4, 0.0], 1.0e-3, True),
    ],
)
def test_intermediate_micro_checks_both_configured_forces(tmp_path, forces, threshold, expected):
    geom = Geometry(["H"], np.zeros(3), coord_type="cart")
    opt = LBFGS(
        geom, thresh="baker", rms_force=threshold, out_dir=tmp_path,
        **micro_convergence_kwargs(full_criteria=False),
    )
    opt.forces = [np.array(forces)]
    opt.energies = [0.0, 1.0e-5]
    step = np.full(3, 1.0e-2)

    converged, _ = opt.check_convergence(step)

    assert bool(converged) is expected
    assert opt.is_stalled is False


@pytest.mark.parametrize(
    "step, energy_change, expected",
    [
        (1.0e-2, 1.0e-7, False),
        (1.0e-4, 1.0e-5, False),
        (1.0e-4, 1.0e-7, True),
    ],
)
def test_final_micro_checks_step_and_baker_energy(tmp_path, step, energy_change, expected):
    geom = Geometry(["H"], np.zeros(3), coord_type="cart")
    opt = LBFGS(
        geom, thresh="baker", out_dir=tmp_path,
        **micro_convergence_kwargs(full_criteria=True),
    )
    opt.forces = [np.zeros(3)]
    opt.energies = [0.0, energy_change]

    converged, _ = opt.check_convergence(np.full(3, step))

    assert bool(converged) is expected
    assert opt.is_stalled is False


def test_ordinary_force_only_baker_still_checks_energy(tmp_path):
    geom = Geometry(["H"], np.zeros(3), coord_type="cart")
    opt = LBFGS(geom, thresh="baker", force_only=True, out_dir=tmp_path)
    opt.forces = [np.zeros(3)]
    opt.energies = [0.0, 1.0e-5]

    converged, _ = opt.check_convergence(np.full(3, 1.0e-2))

    assert not converged
