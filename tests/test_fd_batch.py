"""Exercise the CUDA batch scheduler with CPU tensors and fake memory accounting."""

from contextlib import nullcontext

from types import SimpleNamespace

import numpy as np
import pytest
import torch


@pytest.mark.parametrize(
    ("free", "capacity", "successful_sizes"),
    [(1000, 20, [8, 4]), (2000, 4, [2] * 6), (1000, 1, []), (100, 20, [])],
)
def test_batched_fd_columns_order_precision_and_oom(monkeypatch, free, capacity, successful_sizes):
    from mlmm.backends import _fd_batch

    monkeypatch.setattr(_fd_batch, "is_deterministic_active", lambda: False)

    # Two active atoms with a frozen one between them. The asymmetric force
    # Jacobian detects accidental transposition in the column assignment.
    xyz = np.arange(9, dtype=np.float64).reshape(3, 3) / 10
    jacobian = np.arange(81, dtype=np.float64).reshape(9, 9) / 90
    active = [0, 1, 2, 6, 7, 8]
    step = 1e-3
    calls = []
    released = []

    def predict(geometries):
        calls.append(len(geometries))
        if len(geometries) > capacity:
            raise torch.cuda.OutOfMemoryError("CUDA out of memory")
        return torch.stack([
            torch.from_numpy(-(jacobian @ (pos - xyz).reshape(-1)))
            for pos in geometries
        ])

    monkeypatch.setattr(torch.cuda, "device", lambda _: nullcontext())
    monkeypatch.setattr(torch.cuda, "reset_peak_memory_stats", lambda _: None)
    monkeypatch.setattr(torch.cuda, "memory_allocated", lambda _: 300)
    monkeypatch.setattr(torch.cuda, "max_memory_allocated", lambda _: 400)
    monkeypatch.setattr(torch.cuda, "mem_get_info", lambda _: (free, free + 300))
    monkeypatch.setattr(torch.cuda, "empty_cache", lambda: released.append(True))

    expected_order = []
    for k in active:
        for sign in (1, -1):
            pos = xyz.copy()
            pos.flat[k] += sign * step
            expected_order.append(pos)
    received = []

    def record(geometries):
        forces = predict(geometries)
        if len(geometries) > 1:
            received.extend(geometries)
        return forces

    hessian = torch.zeros((9, 9), dtype=torch.float64)
    end = 0
    for start, end, columns in _fd_batch.batched_fd_columns(
        xyz, active, step, torch.device("cuda"), torch.float64, record
    ):
        hessian[:, active[start:end]] = columns.T

    batch_calls = [n for n in calls if 1 < n <= capacity]
    assert batch_calls == successful_sizes
    assert calls[0] == 1
    assert len(received) == 2 * end
    np.testing.assert_array_equal(received, expected_order[: 2 * end])
    if capacity < min(12, int(0.8 * free) // 100):
        assert len(released) > 1
    # The caller resumes with the first pair that was not evaluated in a batch.
    for i in range(end, len(active)):
        plus, minus = (predict([pos])[0] for pos in expected_order[2 * i : 2 * i + 2])
        hessian[:, active[i]] = -(plus - minus) / (2 * step)
    np.testing.assert_allclose(hessian[:, active], jacobian[:, active], atol=1e-12, rtol=0)
    assert not hessian[:, 3:6].count_nonzero()
    np.testing.assert_array_equal(xyz, np.arange(9).reshape(3, 3) / 10)


def test_fd_batch_uses_cuda_in_both_modes(monkeypatch):
    from mlmm.backends import _fd_batch

    for deterministic in (False, True):
        monkeypatch.setattr(_fd_batch, "is_deterministic_active", lambda: deterministic)
        assert not _fd_batch.batching_allowed(torch.device("cpu"))
        assert _fd_batch.batching_allowed(torch.device("cuda"))


@pytest.mark.parametrize(
    ("capacity", "expected_calls", "reductions"),
    [
        (8, [1, 8, 4], []),
        (3, [1, 8, 4] + [2] * 6, [(8, 4), (4, 2)]),
        (1, [1, 8, 4, 2], [(8, 4), (4, 2), (2, 1)]),
    ],
)
def test_deterministic_fd_batch_uses_fixed_budget_and_warns_on_oom(
    monkeypatch, capsys, capacity, expected_calls, reductions,
):
    from mlmm.backends import _fd_batch

    device = torch.device("cuda:1")
    coords = np.arange(6, dtype=np.float64).reshape(2, 3)
    calls = []
    free_queries = []
    reserved = 400
    free = 0

    def predict(geometries):
        nonlocal reserved
        calls.append(len(geometries))
        reserved = 700  # The probe must not change the starting reservation used for sizing.
        if len(geometries) > capacity:
            raise torch.cuda.OutOfMemoryError("CUDA out of memory")
        return torch.from_numpy(-np.stack(geometries))

    def mem_get_info(dev):
        free_queries.append(dev)
        return free, 1500

    monkeypatch.setattr(_fd_batch, "is_deterministic_active", lambda: True)
    monkeypatch.setattr(torch.cuda, "device", lambda _: nullcontext())
    monkeypatch.setattr(torch.cuda, "empty_cache", lambda: None)
    monkeypatch.setattr(torch.cuda, "get_device_properties", lambda _: SimpleNamespace(total_memory=1500))
    monkeypatch.setattr(torch.cuda, "memory_reserved", lambda _: reserved)
    monkeypatch.setattr(torch.cuda, "memory_allocated", lambda _: 300)
    monkeypatch.setattr(torch.cuda, "max_memory_allocated", lambda _: 400)
    monkeypatch.setattr(torch.cuda, "reset_peak_memory_stats", lambda _: None)
    monkeypatch.setattr(torch.cuda, "mem_get_info", mem_get_info)

    # 0.8 * 1500 - 400 leaves room for 8 structures at a peak of 100 bytes each.
    for free in (100, 1100):
        reserved = 400
        calls.clear()
        chunks = list(_fd_batch.batched_fd_columns(
            coords, list(range(6)), 1e-3, device, torch.float64, predict,
        ))
        assert calls == expected_calls
        if capacity > 1:
            columns = torch.cat([column for _, _, column in chunks])
            torch.testing.assert_close(columns, torch.eye(6, dtype=torch.float64), atol=1e-12, rtol=0)
        else:
            assert chunks == []
        warnings = capsys.readouterr().err.splitlines()
        assert len(warnings) == len(reductions)
        for warning, (old, new) in zip(warnings, reductions):
            assert "WARNING" in warning and "--deterministic" in warning
            assert f"from {old} to {new} structures" in warning
            assert "column batches may differ" in warning
    assert not free_queries


def test_orb_batch_uses_ase_graph_settings_and_conservative_forces():
    from ase import Atoms

    from mlmm.backends._orb_force_batch import orb_force_batch

    events = []
    expected_settings = dict(
        max_num_neighbors=15, edge_method="knn", half_supercell=False, device="cpu"
    )

    def graph(atoms, **settings):
        assert settings == expected_settings
        events.append((atoms.info["charge"], atoms.info["spin"]))
        return torch.from_numpy(atoms.positions.copy())

    def predict(batch):
        events.append("predict")
        return {"forces": torch.zeros_like(batch), "grad_forces": -batch}

    adapter = SimpleNamespace(from_ase_atoms=graph, batch=torch.cat)
    calc = SimpleNamespace(adapter=adapter, **expected_settings)
    model = SimpleNamespace(predict=predict, grad_forces_name="grad_forces")
    force_batch = orb_force_batch(calc, model)

    atoms_list = [
        Atoms("H2", positions=[[0, 0, 0], [0, 0, z]], info={"charge": 1, "spin": 2})
        for z in (0.8, 0.9, 1.0)
    ]
    forces = force_batch(atoms_list)
    torch.testing.assert_close(forces, -torch.from_numpy(np.vstack([a.positions for a in atoms_list])))
    assert events == [(1, 2)] * 3 + ["predict"]
    assert orb_force_batch(SimpleNamespace(), model) is None


@pytest.mark.parametrize("compiled", [False, True])
def test_uma_fd_writes_batched_then_serial_columns(monkeypatch, compiled):
    from ase import Atoms

    from mlmm.backends import mlmm_calc

    xyz = np.arange(9, dtype=np.float64).reshape(3, 3) / 10
    jacobian = np.arange(81, dtype=np.float64).reshape(9, 9) / 90
    active = [0, 1, 2, 6, 7, 8]
    calls = []

    def forces(atoms):
        calls.append(1)
        return torch.from_numpy(-(jacobian @ (atoms.positions - xyz).reshape(-1)))

    backend = mlmm_calc._UMABackend.__new__(mlmm_calc._UMABackend)
    backend.predictor = SimpleNamespace(inference_settings=SimpleNamespace(compile=compiled))
    backend.precision = "fp64"
    backend._has_torch_model = True
    backend.parallel_predict = False
    backend.forces_tensor = forces
    atoms = Atoms("H3", positions=xyz)
    serial = backend.hessian_fd(atoms, [1], dtype=torch.float64)
    assert calls == [1] * 12
    calls.clear()

    def batch(positions, dofs, step, device, dtype, predictor, *, deterministic_budget, fixed_batch):
        assert deterministic_budget is None
        assert fixed_batch is compiled
        assert dofs == active
        assert callable(predictor)
        # Simulate two completed columns before the allocator forces serial fallback.
        yield 0, 2, torch.from_numpy(jacobian[:, active[:2]].T)

    monkeypatch.setattr(mlmm_calc, "batching_allowed", lambda device: True)
    monkeypatch.setattr(mlmm_calc, "batched_fd_columns", batch)
    mixed = backend.hessian_fd(atoms, [1], dtype=torch.float64)
    assert calls == [1] * 8
    torch.testing.assert_close(mixed, serial, atol=1e-12, rtol=0)
    np.testing.assert_array_equal(atoms.positions, xyz)


@pytest.mark.parametrize(
    ("n_active", "free", "capacity", "expected_calls"),
    [
        # Three pairs fit; the batch holds two, and the seventh pair is padded.
        (7, 900, 20, [1, 4, 4, 4, 4]),
        # One batch takes every pair: no rounding and no padding.
        (6, 2000, 20, [1, 12]),
        # An OOM halves four pairs to two, and the padded tail keeps that size.
        (7, 1100, 6, [1, 8, 4, 4, 4, 4]),
    ],
)
def test_fixed_batch_keeps_one_batch_size(monkeypatch, n_active, free, capacity, expected_calls):
    from mlmm.backends import _fd_batch

    monkeypatch.setattr(_fd_batch, "is_deterministic_active", lambda: False)
    xyz = np.arange(9, dtype=np.float64).reshape(3, 3) / 10
    jacobian = np.arange(81, dtype=np.float64).reshape(9, 9) / 90
    active = list(range(n_active))
    step = 1e-3
    calls = []
    batches = []

    def predict(geometries):
        calls.append(len(geometries))
        if len(geometries) > capacity:
            raise torch.cuda.OutOfMemoryError("CUDA out of memory")
        batches.append([pos.copy() for pos in geometries])
        return torch.stack([
            torch.from_numpy(-(jacobian @ (pos - xyz).reshape(-1)))
            for pos in geometries
        ])

    monkeypatch.setattr(torch.cuda, "device", lambda _: nullcontext())
    monkeypatch.setattr(torch.cuda, "reset_peak_memory_stats", lambda _: None)
    monkeypatch.setattr(torch.cuda, "memory_allocated", lambda _: 300)
    monkeypatch.setattr(torch.cuda, "max_memory_allocated", lambda _: 400)
    monkeypatch.setattr(torch.cuda, "mem_get_info", lambda _: (free, free + 300))
    monkeypatch.setattr(torch.cuda, "empty_cache", lambda: None)

    hessian = torch.zeros((9, 9), dtype=torch.float64)
    end = 0
    for start, end, columns in _fd_batch.batched_fd_columns(
        xyz, active, step, torch.device("cuda"), torch.float64, predict, fixed_batch=True,
    ):
        assert columns.shape == (end - start, 9)
        hessian[:, active[start:end]] = columns.T

    assert calls == expected_calls
    assert end == n_active
    np.testing.assert_allclose(hessian[:, active], jacobian[:, active], atol=1e-12, rtol=0)
    # The padding repeats the last real (+, -) pair of the final batch.
    tail = batches[-1]
    real = n_active - sum(len(b) // 2 for b in batches[1:-1])
    for pair in range(real, len(tail) // 2):
        np.testing.assert_array_equal(tail[2 * pair], tail[2 * real - 2])
        np.testing.assert_array_equal(tail[2 * pair + 1], tail[2 * real - 1])
    np.testing.assert_array_equal(xyz, np.arange(9).reshape(3, 3) / 10)


@pytest.mark.parametrize("compiled", [False, True])
def test_compiled_uma_predicts_in_one_grad_mode(compiled):
    from ase import Atoms

    from mlmm.backends import mlmm_calc

    modes = []

    class Predictor:
        inference_settings = SimpleNamespace(compile=compiled, nitro=False)

        def predict(self, batch):
            modes.append((torch.is_grad_enabled(), batch.pos.requires_grad))
            return {"energy": torch.zeros(1), "forces": torch.zeros_like(batch.pos)}

    backend = mlmm_calc._UMABackend.__new__(mlmm_calc._UMABackend)
    backend.predictor = Predictor()
    backend.parallel_predict = False
    backend._has_torch_model = True
    backend.precision = "fp32"
    backend._atomic_data = lambda atoms: SimpleNamespace(pos=torch.from_numpy(atoms.positions.copy()))
    backend._data_list_collater = lambda data, otf_graph: SimpleNamespace(
        pos=torch.cat([item.pos for item in data])
    )
    atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])

    backend.eval(atoms, need_grad=True)
    backend.energy(atoms)
    backend._fd_force_batch(atoms)([atoms.positions] * 2)

    assert backend._fd_batch_fixed_size() is compiled
    # Uncompiled calls keep the requested grad mode; compiled calls share one.
    expected_eval = (False, False) if compiled else (True, True)
    assert modes == [expected_eval, (False, False), (False, False)]


def test_uma_nitro_is_not_a_compiled_route():
    from mlmm.backends import mlmm_calc

    backend = mlmm_calc._UMABackend.__new__(mlmm_calc._UMABackend)
    backend.predictor = SimpleNamespace(inference_settings=SimpleNamespace(compile=True, nitro=True))
    assert not backend._compiled
