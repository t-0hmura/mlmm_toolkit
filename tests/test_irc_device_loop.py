"""The device-resident EulerPC loops against the host loops they replace."""

from importlib import import_module
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from pysisyphus.Geometry import Geometry
from pysisyphus.irc import _device_loop, _irc_profile
from pysisyphus.irc.DWI import DWI
from pysisyphus.irc.EulerPC import EulerPC


eulerpc_module = import_module("pysisyphus.irc.EulerPC")

# Only the order of the floating-point reductions differs between the loops.
ROUNDING = {"rtol": 1e-11, "atol": 1e-12}
DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])
# mlmm keeps tracked DWI snapshots that share one base Hessian; p2r copies.
TRACKED = [True, False] if hasattr(DWI, "track_rank2_update") else [False]


def _matrix(kind, n, seed):
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    eigvals = rng.uniform(0.05, 2.0, n)
    if kind == "indefinite":
        eigvals[0] = -0.4
    return (Q * eigvals) @ Q.T


def _bare_irc(n_atoms=24, n_frozen=4, seed=0, partial=False):
    """An EulerPC with only the state that the predictor and corrector read."""
    rng = np.random.default_rng(seed)
    irc = EulerPC.__new__(EulerPC)
    n_full = 3 * n_atoms
    masses = rng.choice([1.008, 12.011, 14.007, 15.999, 30.974], n_atoms)
    irc._m_sqrt = np.sqrt(np.repeat(masses, 3))
    act_atoms = np.arange(n_frozen, n_atoms)
    irc._act_dofs = (3 * act_atoms[:, None] + np.arange(3)).ravel()
    irc.geometry = SimpleNamespace(mw_coords=rng.standard_normal(n_full) * 5.0)
    grad = rng.standard_normal(n_full) * 0.02
    if not partial:
        grad[: 3 * n_frozen] = 0.0
    irc.messages = []
    irc.log = irc.messages.append
    irc.max_pred_steps = 500
    irc.step_length = 0.1
    irc.mw_transition_vector = rng.standard_normal(n_full)
    return irc, grad


def _predict(irc, grad, hessian, budget=500):
    """The predictor setup of ``EulerPC.step``, then ``_euler_predictor``.

    The Euler step is sized for 500 microsteps; ``budget`` caps the loop.
    """
    irc.max_pred_steps = 500
    irc.mw_hessian = hessian
    irc.messages.clear()
    init = irc.mw_coords.copy()
    grad_act = grad[irc._act_dofs]
    get_length = irc.get_integration_length_func(init)
    conv_fact = irc.get_conv_fact(grad_act)
    euler_step_length = irc.step_length / (irc.max_pred_steps / conv_fact)
    irc.max_pred_steps = budget

    def taylor_gradient(step_full):
        step_act = step_full[irc._act_dofs]
        step_t = torch.tensor(step_act, dtype=hessian.dtype, device=hessian.device)
        full = step_full.copy()
        full[irc._act_dofs] = grad_act + (hessian @ step_t).cpu().numpy()
        return full

    coords, exhausted, i = irc._euler_predictor(
        init, grad, grad_act, euler_step_length, get_length, taylor_gradient
    )
    return coords, exhausted, i, list(irc.messages)


def _both(monkeypatch, run):
    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "0")
    host = run()
    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "1")
    device = run()
    return host, device


def test_device_selection(monkeypatch):
    H = torch.eye(3, dtype=torch.float64)
    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "auto")
    assert _device_loop.device_for(H) is None
    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "1")
    assert _device_loop.device_for(H) == torch.device("cpu")
    assert _device_loop.device_for(H.float()) is None
    assert _device_loop.device_for(H.numpy()) is None
    assert _device_loop.device_for(H, H.to("meta")) is None
    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "0")
    assert _device_loop.device_for(H) is None
    if torch.cuda.is_available():
        monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "auto")
        # Small Hessians stay on the host loops unless forced.
        assert _device_loop.device_for(H.cuda()) is None
        monkeypatch.setattr(_device_loop, "AUTO_MIN_DOFS", 3)
        assert _device_loop.device_for(H.cuda()).type == "cuda"
        assert _device_loop.device_for(H.cuda(), H) is None
        monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "1")
        monkeypatch.setattr(_device_loop, "AUTO_MIN_DOFS", 3000)
        assert _device_loop.device_for(H.cuda()).type == "cuda"


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("kind", ["spd", "indefinite"])
@pytest.mark.parametrize("partial", [False, True])
@pytest.mark.parametrize("budget", [500, 40])
def test_predictor_matches_host_loop(monkeypatch, device, kind, partial, budget):
    irc, grad = _bare_irc(partial=partial)
    H = torch.tensor(_matrix(kind, len(irc._act_dofs), 1), device=device)
    host, dev = _both(monkeypatch, lambda: _predict(irc, grad, H, budget))
    np.testing.assert_allclose(dev[0], host[0], **ROUNDING)
    assert dev[1:] == host[1:]
    # Converged after more than 100 microsteps, or ran out of the short budget.
    assert host[1] == (budget == 40)
    assert host[2] > 100 or (budget == 40 and host[2] == 39)


@pytest.mark.parametrize("device", DEVICES)
def test_predictor_hands_zero_and_nan_gradients_to_the_host(monkeypatch, device):
    irc, grad = _bare_irc()
    H = torch.tensor(_matrix("indefinite", len(irc._act_dofs), 2), device=device)
    zero = np.zeros_like(grad)
    host, dev = _both(monkeypatch, lambda: _predict(irc, zero, H))
    np.testing.assert_allclose(dev[0], host[0], **ROUNDING)
    assert dev[1:] == host[1:]
    assert host[3].index("Gradient norm is zero/NaN; using transition vector direction.") == 3

    H_nan = H.clone()
    H_nan[3, 3] = float("nan")
    host, dev = _both(monkeypatch, lambda: _predict(irc, grad, H_nan))
    np.testing.assert_allclose(dev[0], host[0], **ROUNDING)
    assert dev[1:] == host[1:]
    assert sum(m.startswith("Gradient norm is zero/NaN") for m in host[3]) > 1


def _dwi(kind, n_act, device, *, tracked, seed=3, start=None):
    rng = np.random.default_rng(seed)
    base = torch.tensor(_matrix(kind, n_act, seed), device=device)
    c1 = rng.standard_normal(n_act) if start is None else start
    c2 = c1 + 0.08 * rng.standard_normal(n_act)
    g1 = 0.05 * rng.standard_normal(n_act)
    g2 = g1 + (base @ torch.tensor(c2 - c1, device=device)).cpu().numpy()
    dwi = DWI()
    if tracked:
        dwi.update(c1, -1.0, g1, base, track_hessian=True)
        U = torch.tensor(0.05 * rng.standard_normal((n_act, 2)), device=device)
        C = torch.tensor([[1.0, 0.3], [0.3, -0.5]], dtype=torch.float64, device=device)
        base.addmm_(U, C @ U.t())
        dwi.track_rank2_update(base, U, C)
        dwi.update(c2, -1.001, g2, base, track_hessian=True)
        assert dwi.hessians[0].base is dwi.hessians[1].base
    else:
        dwi.update(c1, -1.0, g1, base, copy_hessian=True)
        dwi.update(c2, -1.001, g2, base + 0.01, copy_hessian=True)
    return dwi


def _correct(irc, dwi, init, step_length):
    irc.messages.clear()
    coords = irc.corrector_step(init.copy(), step_length, dwi)
    return coords, list(irc.messages)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("kind", ["spd", "indefinite"])
@pytest.mark.parametrize("tracked", TRACKED)
def test_corrector_matches_host_loop(monkeypatch, device, kind, tracked):
    irc, _ = _bare_irc()
    n_act = len(irc._act_dofs)
    dwi = _dwi(kind, n_act, device, tracked=tracked)
    init = dwi.coords[0] - 0.05 * dwi.gradients[0]
    host, dev = _both(monkeypatch, lambda: _correct(irc, dwi, init, 0.1))
    np.testing.assert_allclose(dev[0], host[0], **ROUNDING)
    assert dev[1] == host[1]
    assert any("mBS integration converged" in m for m in host[1])


@pytest.mark.parametrize("device", DEVICES)
def test_corrector_oscillation_matches_host_loop(monkeypatch, device):
    irc, _ = _bare_irc()
    n_act = len(irc._act_dofs)
    dwi = _dwi("spd", n_act, device, tracked=TRACKED[0])
    # The DWI minimum lies well inside a 3 bohr path, so the path reverses.
    init = dwi.coords[0].copy()
    host, dev = _both(monkeypatch, lambda: _correct(irc, dwi, init, 3.0))
    np.testing.assert_allclose(dev[0], host[0], **ROUNDING)
    assert dev[1] == host[1]
    assert any("oscillated" in m for m in host[1])


@pytest.mark.skipif(not TRACKED[0], reason="no tracked DWI snapshots")
def test_shared_base_reads_the_dense_matrix_once_per_microstep(monkeypatch):
    irc, _ = _bare_irc()
    dwi = _dwi("spd", len(irc._act_dofs), "cpu", tracked=True)
    init = dwi.coords[0] - 0.05 * dwi.gradients[0]
    monkeypatch.setattr(_irc_profile, "ENABLED", True)
    counts = {}
    for mode in ("0", "1"):
        monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", mode)
        monkeypatch.setattr(_irc_profile, "STATS", _irc_profile._zero())
        _correct(irc, dwi, init, 0.1)
        counts[mode] = dict(_irc_profile.STATS["corr"])
    host, dev = counts["0"], counts["1"]
    assert dev["microsteps"] == host["microsteps"] > 100
    assert host["passes"] == 2 * host["microsteps"]
    # One batched pass per executed microstep, a few speculative ones at most.
    assert host["microsteps"] <= dev["passes"] <= host["microsteps"] + 4 * dev["chunks"]
    assert dev["chunks"] < host["microsteps"] / 10


def test_device_loops_do_not_copy_back_per_microstep(monkeypatch):
    irc, grad = _bare_irc()
    H = torch.tensor(_matrix("indefinite", len(irc._act_dofs), 1))
    original_cpu = torch.Tensor.cpu
    copies = []

    def counting_cpu(tensor, *args, **kwargs):
        copies.append(tensor.shape)
        return original_cpu(tensor, *args, **kwargs)

    monkeypatch.setenv("PYSIS_IRC_DEVICE_LOOP", "1")
    monkeypatch.setattr(torch.Tensor, "cpu", counting_cpu)
    _, _, i, _ = _predict(irc, grad, H)
    assert i > 100 and len(copies) <= 8


class _Potential:
    """The small analytic surface of test_irc_hessian_storage."""

    analytical_2d = True

    @staticmethod
    def _values(coords):
        x, y, z = coords
        bend = y - 0.2 * x**2
        energy = -0.5 * x**2 + 0.25 * x**4 + 0.5 * bend**2 + z**2
        gradient = np.array([-x + x**3 - 0.4 * x * bend, bend, 2 * z])
        return {"energy": energy, "forces": -gradient}

    def get_energy(self, atoms, coords):
        return {"energy": self._values(coords)["energy"]}

    def get_forces(self, atoms, coords):
        return self._values(coords)

    def get_hessian(self, atoms, coords):
        x, y, _ = coords
        xx = -1 + 3 * x**2 - 0.4 * (y - 0.2 * x**2) + (0.4 * x)**2
        matrix = np.array([[xx, -0.4 * x, 0], [-0.4 * x, 1, 0], [0, 0, 2]])
        return {**self._values(coords), "hessian": torch.from_numpy(matrix)}


@pytest.mark.parametrize("mode", ["bofill", "bfgs", "recalc"])
def test_irc_paths_match_host_loops(tmp_path, monkeypatch, mode):
    monkeypatch.setenv("PYSIS_BOFILL_CPU_OFFLOAD", "0")

    def run():
        geometry = Geometry(("H",), np.zeros(3), coord_type="cart")
        geometry.set_calculator(_Potential())
        irc = EulerPC(
            geometry, out_dir=tmp_path / str(len(list(tmp_path.iterdir()))),
            displ="length", max_cycles=3, never_stop=True, max_pred_steps=40,
            hessian_update="bfgs" if mode == "bfgs" else "bofill",
            hessian_recalc=1 if mode == "recalc" else None,
        )
        irc.run()
        return irc

    host, dev = _both(monkeypatch, run)
    for key in ("all_coords", "all_energies", "all_gradients"):
        np.testing.assert_allclose(getattr(dev, key), getattr(host, key), **ROUNDING)
    assert len(host.all_coords) == len(dev.all_coords) > 4
