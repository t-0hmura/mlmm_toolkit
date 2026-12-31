from __future__ import annotations

import numpy as np
import pytest

from mlmm.backends import xtb_embedcharge_correction as xtb


def test_dormant_xtb_parsers_and_unit_sign_accept_d_exponents(tmp_path) -> None:
    engrad = tmp_path / "sample.engrad"
    engrad.write_text(
        "# The current total energy in Eh\n"
        "-1.250000000000D+00\n"
        "# The current gradient in Eh/bohr\n"
        "1.0D-02\n-2.0D-02\n3.0D-02\n",
        encoding="utf-8",
    )
    energy, gradient = xtb._parse_engrad(engrad, 1)
    assert energy == pytest.approx(-1.25)
    np.testing.assert_allclose(gradient, [[0.01, -0.02, 0.03]])

    pcgrad = tmp_path / "pcgrad"
    pcgrad.write_text("4.0D-02 -5.0D-02 6.0D-02\n", encoding="utf-8")
    np.testing.assert_allclose(
        xtb._parse_pcgrad(pcgrad, 1), [[0.04, -0.05, 0.06]],
    )

    energy_ev, forces = xtb._convert_units(
        energy_ha=energy,
        gradient_ha_bohr=gradient,
    )
    assert energy_ev == pytest.approx(energy * xtb.EV_PER_HARTREE)
    np.testing.assert_allclose(
        forces, -gradient * xtb.FORCE_EV_ANG_PER_HA_BOHR,
    )


def test_external_charges_are_written_as_point_charges(tmp_path) -> None:
    path = tmp_path / "pcharge"
    xtb._write_pcharge(path, [[1.0, 0.0, -2.0]], [-0.5])
    count, row = path.read_text(encoding="utf-8").splitlines()
    charge, x, y, z, hardness = map(float, row.split())
    assert int(count) == 1
    assert charge == -0.5
    np.testing.assert_allclose([x, y, z], np.array([1.0, 0.0, -2.0]) * xtb.BOHR_PER_ANG)
    assert hardness == 999.0


def test_dormant_xtb_parsers_reject_truncated_records(tmp_path) -> None:
    engrad = tmp_path / "truncated.engrad"
    engrad.write_text(
        "# The current total energy in Eh\n-1.0\n"
        "# The current gradient in Eh/bohr\n0.1\n0.2\n",
        encoding="utf-8",
    )
    with pytest.raises(xtb.XTBEmbedError, match="expected 3, got 2"):
        xtb._parse_engrad(engrad, 1)

    pcgrad = tmp_path / "pcgrad"
    pcgrad.write_text("0.1 0.2 0.3\n", encoding="utf-8")
    with pytest.raises(xtb.XTBEmbedError, match="expected 2, got 1"):
        xtb._parse_pcgrad(pcgrad, 2)


def test_embedding_numerical_hessian_uses_negative_force_derivative() -> None:
    stiffness = np.diag([2.0, 3.0, 4.0])

    def forces(q_coords, _mm_coords):
        return (-stiffness @ np.asarray(q_coords).reshape(3)).reshape(1, 3)

    force0, hessian = xtb._numerical_hessian_from_forces(
        forces,
        np.array([[0.2, -0.3, 0.4]]),
        np.empty((0, 3)),
        step_ang=1.0e-4,
    )
    np.testing.assert_allclose(force0, [[-0.4, 0.9, -1.6]])
    np.testing.assert_allclose(hessian, stiffness, atol=1.0e-10)


@pytest.mark.parametrize("budget,per_child", [(1, 1), (2, 1), (5, 2)])
def test_xtb_embedding_pair_stays_within_thread_budget(monkeypatch, budget, per_child):
    import threading

    from mlmm.backends import xtb_embedcharge_correction as xtb

    calls = []
    caller = threading.get_ident()
    barrier = threading.Barrier(2, timeout=5) if budget > 1 else None

    def state(*, ncores, with_embedding, **kwargs):
        calls.append((with_embedding, ncores, threading.get_ident()))
        if barrier is not None:
            barrier.wait()
        return float(with_embedding), None, None

    monkeypatch.setattr(xtb, "_run_xtb_state", state)
    assert xtb.delta_embedcharge_minus_noembed(
        ["H"], [[0, 0, 0]], [[1, 0, 0]], [0.1], 0, 2, False, False, ncores=budget,
    ) == (1.0, None, None)
    assert sorted((embedded, threads) for embedded, threads, _ in calls) == [
        (False, per_child), (True, per_child),
    ]
    if budget == 1:
        assert all(thread == caller for _, _, thread in calls)
    else:
        assert len({thread for _, _, thread in calls}) == 2


@pytest.mark.parametrize("budget", [1, 2, 5])
def test_xtb_embedding_hessian_preserves_pair_parallelism(monkeypatch, budget):
    import threading

    calls = []
    caller = threading.get_ident()
    barrier = threading.Barrier(2, timeout=3) if budget > 1 else None

    def state(*, coords_q_ang, mm_charges, ncores, with_embedding, mode,
              charges_out=None, **kwargs):
        assert mode == "grad"
        calls.append((tuple(coords_q_ang.ravel()), with_embedding, ncores, threading.get_ident()))
        if barrier is not None:
            barrier.wait()
        if charges_out is not None:
            charges_out.append(np.zeros(len(coords_q_ang)))
        return float(with_embedding), np.zeros_like(coords_q_ang), np.zeros((len(mm_charges), 3))

    monkeypatch.setattr(xtb, "_run_xtb_state", state)
    energy, forces, hessian = xtb.delta_embedcharge_minus_noembed(
        ["H"], [[0, 0, 0]], [[1, 0, 0]], [0.1], 0, 2, True, True, ncores=budget,
    )

    assert energy == 1.0
    np.testing.assert_array_equal(forces, np.zeros((2, 3)))
    np.testing.assert_array_equal(hessian, np.zeros((6, 6)))
    # One pair at the reference geometry and six pairs for the QM displacements.
    assert len(calls) == 14
    assert len({coords for coords, *_ in calls}) == 7
    expected_worker_cores = 1 if budget == 1 else max(1, budget // 2)
    for first, second in zip(calls[::2], calls[1::2]):
        assert first[0] == second[0]
        assert {first[1], second[1]} == {False, True}
        assert first[2] == second[2] == expected_worker_cores
        if budget == 1:
            assert first[3] == second[3] == caller
        else:
            assert first[3] != second[3]
