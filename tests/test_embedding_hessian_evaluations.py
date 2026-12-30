from collections import Counter

import numpy as np
import pytest
import torch

from test_mace_polar_embedding import ARGS, embedding
from test_custom_calc_file import EMBEDDING_CALC, _ion_pair_core


def test_polar_few_charge_rows_use_only_coordinate_backwards(embedding, monkeypatch):
    polar = embedding()
    reference = polar.hessian(*ARGS, rows=[], mode="full")
    grad = torch.autograd.grad
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return grad(*args, **kwargs)

    monkeypatch.setattr(torch.autograd, "grad", counted)
    actual = polar.hessian(*ARGS, rows=[], mode="analytical")
    np.testing.assert_allclose(actual, reference, atol=2e-7)
    assert len(calls) == 1 + 3 * len(ARGS[0])


def test_xtb_full_reuses_reference_vacuum_for_charge_displacements(monkeypatch):
    from mlmm.backends import xtb_embedcharge_correction as xtb

    states = Counter()
    reference_q = np.array([[1., 2., 3.]])
    reference_m = np.array([[4., 5., 6.]])

    def state(*, with_embedding, coords_q_ang, mm_coords_ang, charges_out=None, **kwargs):
        states[with_embedding] += 1
        x, y = coords_q_ang, mm_coords_ang
        if not with_embedding:
            return np.sum(x * x) + 7., -2. * x, None
        if charges_out is not None:
            charges_out.append([0.])
        return np.sum(x * x) + np.sum(x * y) + 7., -2. * x - y, -x

    monkeypatch.setattr(xtb, "_run_xtb_state", state)
    energy, forces, hess = xtb.delta_embedcharge_minus_noembed(
        ["H"], reference_q, reference_m, [0.2], 0, 2, True, True,
        hessian_step=0.5, move_charges=True, ncores=1,
    )
    assert energy == np.sum(reference_q * reference_m)
    np.testing.assert_array_equal(forces, -np.vstack((reference_m, reference_q)))
    expected = np.kron([[0., 1.], [1., 0.]], np.eye(3))
    np.testing.assert_array_equal(hess, expected)
    assert states == {True: 13, False: 7}


@pytest.mark.parametrize("mode", ["analytical", "finite_difference", "none"])
def test_embed_hessian_respects_mm_mode(tmp_path, monkeypatch, mode):
    from mlmm.backends import mlmm_calc as calc

    core, coords = _ion_pair_core(tmp_path, EMBEDDING_CALC.format(width=None),
                                 embedcharge=True, mm_hessian_mode=mode)
    try:
        reference = core.compute(coords, return_forces=True)
        calls = Counter()
        real_forces = core.calc_real_low.get_forces
        analytical = calc.build_analytical_hessian
        numerical = core.calc_real_low.finite_difference_hessian

        def real(*args, **kwargs):
            calls["real_forces"] += 1
            return real_forces(*args, **kwargs)

        def exact(*args, **kwargs):
            calls["mm_hessians"] += 1
            return analytical(*args, **kwargs)

        def fd(*args, **kwargs):
            calls["numerical_hessians"] += 1
            return numerical(*args, **kwargs)

        monkeypatch.setattr(core.calc_real_low, "get_forces", real)
        monkeypatch.setattr(calc, "build_analytical_hessian", exact)
        monkeypatch.setattr(core.calc_real_low, "finite_difference_hessian", fd)
        result = core.compute(coords, return_hessian=True)
        assert result["energy"] == reference["energy"]
        np.testing.assert_array_equal(result["forces"], reference["forces"])
        assert calls["real_forces"] == (13 if mode == "finite_difference" else 1)
        assert calls["mm_hessians"] == (2 if mode == "analytical" else 0)
        assert calls["numerical_hessians"] == (1 if mode == "finite_difference" else 0)

        if mode == "none":
            # The high-level spring and its point-charge interaction both remain.
            displacement = coords[0] - coords[1]
            distance = np.linalg.norm(displacement)
            direction = displacement / distance
            coulomb = -14.3996454784 / distance**3 * (3.0 * np.outer(direction, direction) - np.eye(3))
            expected = np.diag([1., 1., 1., 0., 0., 0.]) + np.kron([[1., -1.], [-1., 1.]], coulomb)
            np.testing.assert_allclose(result["hessian"].reshape(6, 6),
                                       expected, atol=4e-7)
        else:
            actual = np.asarray(result["hessian"]).reshape(6, 6)
            fd = np.empty_like(actual)
            for i in range(coords.size):
                moved = coords.copy()
                moved.flat[i] += 1e-4
                plus = core.compute(moved, return_forces=True)["forces"].ravel()
                moved.flat[i] -= 2e-4
                minus = core.compute(moved, return_forces=True)["forces"].ravel()
                fd[:, i] = (minus - plus) / 2e-4
            np.testing.assert_allclose(actual, fd, rtol=0., atol=8e-7)
    finally:
        core.cleanup()


def test_embedded_dft_hessian_matches_force_differences(tmp_path, monkeypatch):
    pytest.importorskip("pyscf")
    from test_dft_embedding_charges import _ion_pair

    from mlmm.backends.mlmm_calc import MLMMCore
    from mlmm.core.dft_settings import resolve_dft_settings

    pdb, parm, model, coords = _ion_pair(tmp_path, 10.0)
    settings = resolve_dft_settings({
        "model_charge": 1, "model_mult": 1, "embedcharge": True,
        "dft": {"func_basis": "hf/sto-3g", "engine": "cpu", "lowmem": False,
                "density_fit": False, "scf_stepwise_grid": False, "conv_tol": 1e-11},
    })
    core = MLMMCore(input_pdb=str(pdb), real_parm7=str(parm), model_pdb=str(model),
                    model_charge=1, backend="dft", dft_settings=settings.to_dict(),
                    use_bfactor_layers=False, embedcharge=True, embedcharge_cutoff=20.,
                    ml_device="cpu", mm_device="cpu", mm_threads=1, H_double=True)
    try:
        ref = np.empty((6, 6))
        for i in range(coords.size):
            plus, minus = coords.copy(), coords.copy()
            plus.flat[i] += 1e-3
            minus.flat[i] -= 1e-3
            fp = core.compute(plus, return_forces=True)["forces"].ravel()
            fm = core.compute(minus, return_forces=True)["forces"].ravel()
            ref[:, i] = (fm - fp) / 2e-3
        calls = []
        real = core.calc_real_low.get_forces

        def counted(*args, **kwargs):
            calls.append(1)
            return real(*args, **kwargs)

        monkeypatch.setattr(core.calc_real_low, "get_forces", counted)
        result = core.compute(coords, return_hessian=True)
        np.testing.assert_allclose(result["hessian"].reshape(6, 6), (ref + ref.T) / 2., atol=2e-7)
        assert len(calls) == 1
    finally:
        core.cleanup()
