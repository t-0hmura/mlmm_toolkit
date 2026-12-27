from types import SimpleNamespace

import numpy as np
import torch

from mlmm.workflows import tsopt
from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer


def test_exact_mode_follows_cartesian_root_without_reference():
    # PHVA puts the hydrogen vibration first by frequency; the optimizer
    # follows the heavier atom's vibration, which has lower Cartesian curvature.
    optimizer = object.__new__(RSPRFOptimizer)
    optimizer.reference_mode = None
    optimizer.ts_modes = np.eye(3)[[0]]
    optimizer.roots = [0]
    frequencies = np.array([-735.0, -215.0, 50.0])
    modes_cart = np.eye(3)[[1, 0, 2]]

    mode = optimizer._match_exact_physical_mode(
        frequencies, modes_cart, frequencies < 0, 3, lambda modes, i: modes[i],
    )

    np.testing.assert_array_equal(mode, modes_cart[1])
    assert optimizer._last_exact_target_mode_index == 1


def test_dimer_flattens_the_mode_it_did_not_follow(monkeypatch):
    runner = object.__new__(tsopt.HessianDimer)
    runner.geom = SimpleNamespace(cart_coords=np.zeros(6))
    runner.root = 0
    runner._last_dimer_direction = np.eye(6)[3]
    runner.neg_freq_thresh_cm = 5.0
    runner.rigid_projection_info = {"active_atoms": [0, 1]}
    runner.flatten_sep_cutoff = 0.0
    runner.flatten_k = 1
    runner.flatten_amp_ang = 0.1
    runner.masses_amu = np.array([1.0, 35.0])
    runner.uma_kwargs = runner.calc_kwargs = {}
    runner.flatten_line_search = False
    monkeypatch.setattr(tsopt, "_calc_energy", lambda *args, **kwargs: 0.0)

    assert runner._flatten_once_with_modes(
        np.array([-735.0, -215.0]), torch.eye(6, dtype=torch.float64)[[0, 3]],
    )
    assert runner.geom.cart_coords[0] != 0.0
    assert runner.geom.cart_coords[3] == 0.0


def test_dimer_flatten_restart_and_report_keep_the_followed_root():
    runner = object.__new__(tsopt.HessianDimer)
    runner._last_dimer_direction = np.eye(6)[3]
    runner.masses_amu = np.array([1.0, 35.0])
    runner.rigid_projection_info = {"active_atoms": [0, 1]}
    modes = torch.eye(6, dtype=torch.float64)[[0, 3]]
    tsopt._dimer_reaction_mode(runner, np.array([-735., -215.]), modes, [0, 1])
    assert runner.reaction_mode_index == 1
    assert runner.reaction_mode_frequency == -215.

    hessian = torch.diag(torch.tensor([-0.1, 1., 1., -0.3, 1., 1.], dtype=torch.float64))
    # Three noncollinear frozen anchors eliminate the rigid-body null space.
    coords = np.array([[0., 0., 0.], [0., 2., 0.], [0., 0., 2.], [2., 0., 0.], [3., 0., 0.]])
    direction = np.r_[np.zeros(9), runner._last_dimer_direction]
    orientation = tsopt._mode_direction_by_root_from_Hact(
        hessian, coords, [1, 1, 1, 1, 17],
        torch.as_tensor(np.r_[np.ones(3), runner.masses_amu] * tsopt.AMU2AU), [3, 4],
        torch.device("cpu"), reference_mode=direction,
    )
    if isinstance(orientation, tuple):
        orientation = orientation[0]
    assert abs(orientation.reshape(-1) @ direction) > 0.999
