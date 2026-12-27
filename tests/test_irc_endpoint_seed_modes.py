from types import SimpleNamespace

import numpy as np

from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.RFOptimizer import RFOptimizer
from test_rfo_uphill_rejection import _QuadraticCalculator

from mlmm.io import hessian_cache


def test_analytical_seed_avoids_hessian_evaluation_and_reaches_same_minimum(tmp_path):
    def identity(geometry, mode, **overrides):
        fields = dict(
            atoms=[1], cart_coords=geometry.cart_coords, run_id="seed",
            backend="uma", model="model", precision="fp64", charge=0, spin=1,
            potential={"hessian_calc_mode": mode, "solvent": "none"},
            source="irc_endpoint_quasi_newton",
        )
        return hessian_cache.build_identity(**(fields | overrides))

    class CountingCalculator(_QuadraticCalculator):
        hessian_calls = 0

        def get_hessian(self, *args, **kwargs):
            self.hessian_calls += 1
            return super().get_hessian(*args, **kwargs)

    def minimize(use_seed):
        g = Geometry(["H"], np.array([0.1, 0.0, 0.0]), coord_type="cart")
        calc = CountingCalculator(tmp_path)
        g.set_calculator(calc)
        if use_seed:
            seed = hessian_cache.load_matching("irc_endpoint", identity(g, "FiniteDifference"))
            if seed is not None:
                g.cart_hessian = seed["hessian"]
        opt = RFOptimizer(
            g, out_dir=tmp_path, hessian_init="calc", line_search=False,
            max_cycles=20, thresh="gau_tight",
        )
        opt.run()
        assert opt.is_converged
        return g.cart_coords.copy(), g.energy, calc.hessian_calls

    try:
        source = SimpleNamespace(cart_coords=np.array([0.1, 0., 0.]))
        hessian_cache.store("irc_endpoint", np.eye(3) * 2.0,
                            identity=identity(source, "Analytical"))
        before = minimize(False)
        after = minimize(True)
        np.testing.assert_allclose(after[0], before[0], atol=1e-12)
        assert after[1] == before[1]
        assert (before[2], after[2]) == (1, 0)
        for change in (
            {"cart_coords": [0.11, 0., 0.]},
            {"model": "different"},
            {"precision": "fp32"},
            {"charge": 1},
            {"spin": 2},
            {"potential": {"solvent": "water", "hessian_calc_mode": "FiniteDifference"}},
        ):
            assert hessian_cache.load_matching(
                "irc_endpoint", identity(source, "FiniteDifference", **change)
            ) is None
    finally:
        hessian_cache.clear()
