from types import SimpleNamespace

import numpy as np

from pysisyphus.optimizers.RFOptimizer import RFOptimizer


def test_reset_drops_only_the_secant_pair_across_dlc_bases():
    exact = np.diag([2., 3.])
    geometry = SimpleNamespace(
        coord_type="dlc", internal=object(), energy=0.0,
        gradient=np.array([1., 0.]), hessian=exact.copy(), is_analytical_2d=False,
    )
    opt = object.__new__(RFOptimizer)
    opt.geometry = geometry
    opt.hessian_init = "calc"
    opt.hessian_recalc_reset = True
    opt.hessian_recalc_adapt = False
    opt.hessian_recalc = None
    opt.trust_update = False
    opt.reject_uphill = False
    opt.energies = [1.0]
    opt.forces = [np.zeros(2)]
    opt.coords = [np.zeros(2), np.ones(2)]
    opt.log = lambda message: None
    opt._hessian_system = lambda gradient: (gradient, opt.H, None, None)

    applied = []
    def apply_secant():
        applied.append(opt.cur_cycle)
        opt.H = opt.H + np.eye(2)
    opt.update_hessian = apply_secant

    opt.cur_cycle = 1
    opt.reset()
    opt.housekeeping()
    np.testing.assert_array_equal(opt.H, exact)
    assert applied == []

    opt.cur_cycle = 2
    opt.coords.append(np.full(2, 2.))
    opt.housekeeping()
    assert applied == [2]
