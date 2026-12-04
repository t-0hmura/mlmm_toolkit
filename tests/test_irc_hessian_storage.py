"""Compare EulerPC against its dense-snapshot corrector on a small CPU PES."""

from collections import Counter, deque
from importlib import import_module

import numpy as np
import pytest
import torch

from pysisyphus.Geometry import Geometry
from pysisyphus.irc.DWI import DWI
from pysisyphus.irc.EulerPC import EulerPC


eulerpc_module = import_module("pysisyphus.irc.EulerPC")

# Float64 subtracts the Bofill contribution after applying the updated matrix.
# Allow the accumulated roundoff over the predictor/corrector evaluations.
ROUNDING = {"rtol": 1e-12, "atol": 1e-12}


class _Potential:
    analytical_2d = True

    def __init__(self, as_numpy=False):
        self.as_numpy = as_numpy
        self.calls = Counter()

    @staticmethod
    def _values(coords):
        x, y, z = coords
        bend = y - 0.2 * x**2
        energy = -0.5 * x**2 + 0.25 * x**4 + 0.5 * bend**2 + z**2
        gradient = np.array([-x + x**3 - 0.4 * x * bend, bend, 2 * z])
        return {"energy": energy, "forces": -gradient}

    def get_energy(self, atoms, coords):
        self.calls["energy"] += 1
        return {"energy": self._values(coords)["energy"]}

    def get_forces(self, atoms, coords):
        self.calls["forces"] += 1
        return self._values(coords)

    def get_hessian(self, atoms, coords):
        self.calls["hessian"] += 1
        x, y, _ = coords
        xx = -1 + 3 * x**2 - 0.4 * (y - 0.2 * x**2) + (0.4 * x)**2
        matrix = np.array([[xx, -0.4 * x, 0], [-0.4 * x, 1, 0], [0, 0, 2]])
        return {
            **self._values(coords),
            "hessian": matrix if self.as_numpy else torch.from_numpy(matrix),
        }


class _DenseDWI(DWI):
    """The previous corrector kept an independent matrix for each point."""

    def update(self, coords, energy, gradient, hessian, *, track_hessian=False):
        super().update(coords, energy, gradient, hessian, copy_hessian=True)

    def freeze_hessian(self, hessian):
        pass

    def track_rank2_update(self, hessian, U, C):
        pass


class _MeasureEulerPC(EulerPC):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.interpolations = []

    def corrector_step(self, init_mw_coords, step_length, dwi):
        first, second = dwi.coords
        probe = 0.43 * first + 0.57 * second
        energy, gradient = dwi.interpolate(probe, gradient=True)
        self.interpolations.append((dwi.interpolate(probe), energy, *gradient))
        return super().corrector_step(init_mw_coords, step_length, dwi)


class _RetainSeed(_MeasureEulerPC):
    def _stash_initial_hessian(self):
        pass


def _build_irc(path, cls=_MeasureEulerPC, *, numpy_hessian=False, **kwargs):
    potential = _Potential(numpy_hessian)
    geometry = Geometry(("H",), np.zeros(3), coord_type="cart")
    geometry.set_calculator(potential)
    irc = cls(
        geometry, out_dir=path, displ="length", max_cycles=3,
        never_stop=True, max_pred_steps=40, **kwargs,
    )
    return irc, potential.calls


def test_irc_ts_seed_round_trip_and_two_paths_bit_identical(tmp_path, monkeypatch):
    monkeypatch.setattr(eulerpc_module, "DWI", _DenseDWI)
    baseline, baseline_calls = _build_irc(tmp_path / "baseline", _RetainSeed)
    baseline.run()
    irc, calls = _build_irc(tmp_path / "roundtrip")

    original_cpu = torch.Tensor.cpu
    transfers = []

    def copy_seed_to_host(tensor, *args, **kwargs):
        seed = getattr(irc, "init_hessian", None)
        if seed is not None and tensor.data_ptr() == seed.data_ptr():
            # Exercise the seed-copy boundary without CUDA hardware. CPU-to-CPU
            # .cpu() normally aliases the original storage.
            copied = tensor.clone()
            assert copied.data_ptr() != tensor.data_ptr()
            assert torch.equal(tensor, copied)
            transfers.append(copied)
            return copied
        return original_cpu(tensor, *args, **kwargs)

    monkeypatch.setattr(torch.Tensor, "cpu", copy_seed_to_host)
    irc.run()
    assert len(transfers) == 1
    assert torch.equal(transfers[0], torch.diag(torch.tensor([-1., 1., 2.], dtype=torch.float64)))
    assert irc.init_hessian is None
    for direction in ("forward", "backward"):
        for quantity in ("coords", "energies", "gradients"):
            key = f"{direction}_{quantity}"
            np.testing.assert_array_equal(getattr(irc, key), getattr(baseline, key))
    assert calls == baseline_calls


@pytest.mark.parametrize("mode", ["bofill", "bfgs", "recalc", "cpu_offload", "numpy"])
def test_dwi_interpolations_irc_paths_and_evaluation_counts(tmp_path, monkeypatch, mode):
    monkeypatch.setenv("PYSIS_BOFILL_CPU_OFFLOAD", "1" if mode == "cpu_offload" else "0")
    settings = {
        "hessian_update": "bfgs" if mode == "bfgs" else "bofill",
        "hessian_recalc": 1 if mode == "recalc" else None,
        "numpy_hessian": mode == "numpy",
    }
    with monkeypatch.context() as dense:
        dense.setattr(eulerpc_module, "DWI", _DenseDWI)
        baseline, baseline_calls = _build_irc(tmp_path / "dense", _RetainSeed, **settings)
        baseline.run()

    irc, calls = _build_irc(tmp_path / "tracked", **settings)
    irc.run()
    assert len(irc.interpolations) == len(baseline.interpolations) == 6
    np.testing.assert_allclose(irc.interpolations, baseline.interpolations, **ROUNDING)
    for key in ("all_coords", "all_energies", "all_gradients"):
        np.testing.assert_allclose(getattr(irc, key), getattr(baseline, key), **ROUNDING)
    assert calls == baseline_calls
    assert calls["hessian"] == (5 if mode == "recalc" else 1)
    assert calls["forces"] > 0


def _hessian_storages(value, shape, device):
    if isinstance(value, torch.Tensor):
        if value.shape == shape and value.device == device:
            yield value.untyped_storage()._cdata
    elif isinstance(value, dict):
        for item in value.values():
            yield from _hessian_storages(item, shape, device)
    elif isinstance(value, (tuple, list, deque)):
        for item in value:
            yield from _hessian_storages(item, shape, device)
    elif isinstance(value, (EulerPC, Geometry, DWI)) or type(value).__module__ == DWI.__module__:
        yield from _hessian_storages(vars(value), shape, device)


def test_irc_forward_retains_one_dense_hessian_on_working_device(tmp_path, monkeypatch):
    # Meta tensors model a separate accelerator address space on a CPU-only
    # runner. Supply the starting displacement and use the real predictor;
    # numerical equivalence of the real corrector is tested above.
    irc, _ = _build_irc(tmp_path)
    work_device = torch.device("meta")
    irc.geometry.cart_hessian = torch.eye(3, dtype=torch.float64, device=work_device)
    displacement = np.array([0.1, 0., 0.])
    irc.initial_displacement = lambda: (displacement, -displacement)
    original_cpu = torch.Tensor.cpu

    def transfer(tensor, *args, **kwargs):
        if tensor.device.type == "meta":
            return torch.zeros_like(tensor, device="cpu")
        return original_cpu(tensor, *args, **kwargs)

    monkeypatch.setattr(torch.Tensor, "cpu", transfer)
    monkeypatch.setattr(eulerpc_module, "bofill_rank2_factors", lambda H, dx, dg: (
        H.new_empty((3, 2)), H.new_empty((2, 2)),
    ))
    monkeypatch.setenv("PYSIS_BOFILL_CPU_OFFLOAD", "0")
    forward_updates = []

    def check_storage(coords, step_length, dwi):
        if irc.direction == "forward":
            assert irc.backward and irc.init_hessian.device.type == "cpu"
            assert len(dwi.hessians[1].updates) == 0
            assert set(_hessian_storages(irc, (3, 3), work_device)) == {
                irc.mw_hessian.untyped_storage()._cdata,
            }
            forward_updates.append(len(dwi.hessians[0].updates))
        else:
            assert irc.init_hessian is None
            assert irc.forward_mw_hessian.device.type == "cpu"
        return irc._to_active_vec(irc.mw_coords).copy()

    irc.corr_func = check_storage
    irc.run()
    assert forward_updates == [2, 1, 1]
