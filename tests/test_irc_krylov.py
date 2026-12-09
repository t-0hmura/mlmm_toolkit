"""The Krylov EulerPC predictor and corrector (the default) against the exact loops."""

from types import SimpleNamespace

import numpy as np
import pytest
import torch

from pysisyphus.Geometry import Geometry
from pysisyphus.irc import _irc_profile, _krylov
from pysisyphus.irc.DWI import DWI
from pysisyphus.irc.EulerPC import EulerPC

# The default tolerance stops the basis once a larger one changes the step by
# at most 1e-8 of its largest coordinate change; the remaining error is lower.
KRYLOV = {"rtol": 0, "atol": 1e-8}
DEVICES = [
    "cpu",
    pytest.param(
        "cuda",
        marks=pytest.mark.skipif(not torch.cuda.is_available(), reason="needs CUDA"),
    ),
]
# mlmm keeps tracked DWI snapshots that share one base Hessian; p2r copies.
TRACKED = [True, False] if hasattr(DWI, "track_rank2_update") else [False]


def _matrix(kind, n, seed):
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    eigvals = rng.uniform(0.05, 2.0, n)
    if kind == "indefinite":
        eigvals[0] = -0.4
    return (Q * eigvals) @ Q.T


def _bare_irc(n_atoms=110, n_frozen=10, seed=0, partial=False):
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


def _relative(a, b, init):
    return np.max(np.abs(a - b)) / np.max(np.abs(b - init))


def _predict(irc, grad, hessian, krylov, budget=500):
    """The predictor setup of ``EulerPC.step``, then the Krylov or exact loop.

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

    if krylov:
        result = _krylov.predictor(irc, init, grad, euler_step_length)
    else:
        result = irc._euler_predictor(init, grad, euler_step_length, get_length, taylor_gradient)
    return result, list(irc.messages)


def test_switch_defaults_on(monkeypatch):
    """D975: Krylov is the default; PYSIS_IRC_KRYLOV=0 runs the exact loops."""
    monkeypatch.delenv("PYSIS_IRC_KRYLOV", raising=False)
    monkeypatch.delenv("PYSIS_IRC_KRYLOV_TOL", raising=False)
    assert _krylov.enabled()
    assert _krylov.tolerance() == 1e-8
    for value in ("0", "off", "false", "no", " OFF "):
        monkeypatch.setenv("PYSIS_IRC_KRYLOV", value)
        assert not _krylov.enabled()
    for value in ("1", "on", "true", "yes"):
        monkeypatch.setenv("PYSIS_IRC_KRYLOV", value)
        assert _krylov.enabled()


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("kind", ["spd", "indefinite"])
@pytest.mark.parametrize("partial", [False, True])
def test_predictor_matches_exact_loop(monkeypatch, device, kind, partial):
    monkeypatch.setattr(_irc_profile, "ENABLED", True)
    monkeypatch.setattr(_irc_profile, "STATS", _irc_profile._zero())
    irc, grad = _bare_irc(partial=partial)
    init = irc.mw_coords.copy()
    H = torch.tensor(_matrix(kind, len(irc._act_dofs), 1), device=device)
    (exact, exact_log), (krylov, krylov_log) = (
        _predict(irc, grad, H, False), _predict(irc, grad, H, True)
    )
    assert _relative(krylov[0], exact[0], init) < 1e-9
    assert krylov[1:] == exact[1:]
    assert exact[2] > 100 and not exact[1]
    # The same log lines, then the basis size.
    assert krylov_log[:-1] == exact_log
    assert krylov_log[-1].startswith("Krylov predictor:")
    stats = _irc_profile.STATS["pred"]
    assert stats["microsteps"] == 2 * (exact[2] + 1)
    assert stats["passes"] < exact[2] / 3
    assert (stats["krylov"], stats["fallbacks"]) == (1, 0)


def test_predictor_budget_and_fallbacks(monkeypatch):
    irc, grad = _bare_irc()
    init = irc.mw_coords.copy()
    H = torch.tensor(_matrix("indefinite", len(irc._act_dofs), 1))
    exact, _ = _predict(irc, grad, H, False, budget=40)
    krylov, _ = _predict(irc, grad, H, True, budget=40)
    assert exact[1:] == krylov[1:] == (True, 39)
    assert _relative(krylov[0], exact[0], init) < 1e-9
    # A zero gradient needs the transition vector: exact loop.
    assert _predict(irc, np.zeros_like(grad), H, True)[0] is None
    # A non-converging basis falls back.
    monkeypatch.setattr(_krylov, "tolerance", lambda: -1.0)
    result, log = _predict(irc, grad, H, True)
    assert result is None and "using the exact loop" in log[-1]


def test_small_basis_spans_the_active_space():
    irc, grad = _bare_irc(n_atoms=10, n_frozen=2)
    init = irc.mw_coords.copy()
    H = torch.tensor(_matrix("indefinite", len(irc._act_dofs), 4))
    exact, _ = _predict(irc, grad, H, False)
    krylov, log = _predict(irc, grad, H, True)
    assert _relative(krylov[0], exact[0], init) < 1e-12
    assert krylov[1:] == exact[1:]


def _dwi(kind, n_act, device, *, tracked, seed=3):
    rng = np.random.default_rng(seed)
    base = torch.tensor(_matrix(kind, n_act, seed), device=device)
    c1 = rng.standard_normal(n_act)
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


def _correct(monkeypatch, irc, dwi, init, step_length, krylov):
    monkeypatch.setenv("PYSIS_IRC_KRYLOV", "1" if krylov else "0")
    irc.messages.clear()
    coords = irc.corrector_step(init.copy(), step_length, dwi)
    return coords, list(irc.messages)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("kind", ["spd", "indefinite"])
@pytest.mark.parametrize("tracked", TRACKED)
@pytest.mark.parametrize("start", ["c1", "displaced"])
def test_corrector_matches_exact_loop(monkeypatch, device, kind, tracked, start):
    irc, _ = _bare_irc()
    dwi = _dwi(kind, len(irc._act_dofs), device, tracked=tracked)
    # The IRC starts the corrector at the first DWI point.
    init = dwi.coords[0].copy()
    if start == "displaced":
        init -= 0.05 * dwi.gradients[0]
    exact, exact_log = _correct(monkeypatch, irc, dwi, init, 0.1, False)
    krylov, krylov_log = _correct(monkeypatch, irc, dwi, init, 0.1, True)
    assert _relative(krylov, exact, init) < 1e-8
    assert krylov_log[:-1] == exact_log
    assert krylov_log[-1].startswith("Krylov corrector:")
    assert any("mBS integration converged" in m for m in exact_log)


@pytest.mark.parametrize("device", DEVICES)
def test_corrector_oscillation_matches_exact_loop(monkeypatch, capsys, device):
    irc, _ = _bare_irc()
    dwi = _dwi("spd", len(irc._act_dofs), device, tracked=TRACKED[0])
    # The DWI minimum lies well inside a 3 bohr path, so the path reverses.
    init = dwi.coords[0].copy()
    exact, exact_log = _correct(monkeypatch, irc, dwi, init, 3.0, False)
    irc._oscillation_warning_shown = False
    capsys.readouterr()
    krylov, krylov_log = _correct(monkeypatch, irc, dwi, init, 3.0, True)
    assert _relative(krylov, exact, init) < 1e-8
    assert krylov_log[:-1] == exact_log
    assert any("oscillated" in m for m in exact_log)
    assert "WARNING: Corrector-Euler integration oscillated" in capsys.readouterr().out


def test_corrector_without_dense_snapshots_uses_the_exact_loop(monkeypatch):
    class ConstantDWI:
        def interpolate(self, coords, gradient=False):
            return 0.0, np.array([-1.0])

    irc = EulerPC.__new__(EulerPC)
    irc._m_sqrt = np.array([4.0])
    irc._act_dofs = np.array([0])
    irc.log = lambda *_: None
    monkeypatch.setenv("PYSIS_IRC_KRYLOV", "1")
    assert _krylov.corrector(irc, np.zeros(1), 0.1, ConstantDWI()) is None
    corrected = irc.corrector_step(np.zeros(1), 0.1, ConstantDWI())
    assert np.linalg.norm(corrected / 4.0) == pytest.approx(0.1, abs=1e-4)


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
def test_irc_paths_match_exact_loops(tmp_path, monkeypatch, mode):
    monkeypatch.setenv("PYSIS_BOFILL_CPU_OFFLOAD", "0")

    def run(krylov):
        monkeypatch.setenv("PYSIS_IRC_KRYLOV", "1" if krylov else "0")
        geometry = Geometry(("H",), np.zeros(3), coord_type="cart")
        geometry.set_calculator(_Potential())
        irc = EulerPC(
            geometry, out_dir=tmp_path / f"{mode}_{krylov}",
            displ="length", max_cycles=3, never_stop=True, max_pred_steps=40,
            hessian_update="bfgs" if mode == "bfgs" else "bofill",
            hessian_recalc=1 if mode == "recalc" else None,
        )
        irc.run()
        return irc

    exact, krylov = run(False), run(True)
    for key in ("all_coords", "all_energies", "all_gradients"):
        np.testing.assert_allclose(getattr(krylov, key), getattr(exact, key), **KRYLOV)
    assert len(exact.all_coords) == len(krylov.all_coords) > 4


@pytest.mark.parametrize("value", [None, "0"])
def test_default_irc_takes_the_krylov_path(tmp_path, monkeypatch, value):
    """Unset, every IRC step uses Krylov; ``PYSIS_IRC_KRYLOV=0`` never calls it."""
    monkeypatch.setenv("PYSIS_BOFILL_CPU_OFFLOAD", "0")
    monkeypatch.delenv("PYSIS_IRC_KRYLOV_TOL", raising=False)
    if value is None:
        monkeypatch.delenv("PYSIS_IRC_KRYLOV", raising=False)
    else:
        monkeypatch.setenv("PYSIS_IRC_KRYLOV", value)
    results = {"predictor": [], "corrector": []}

    def spy(name):
        original = getattr(_krylov, name)

        def wrapped(*args, **kwargs):
            result = original(*args, **kwargs)
            results[name].append(result is not None)
            return result

        monkeypatch.setattr(_krylov, name, wrapped)

    spy("predictor")
    spy("corrector")
    geometry = Geometry(("H",), np.zeros(3), coord_type="cart")
    geometry.set_calculator(_Potential())
    irc = EulerPC(
        geometry, out_dir=tmp_path, displ="length", max_cycles=3,
        never_stop=True, max_pred_steps=40,
    )
    irc.run()
    if value is None:
        assert results["predictor"] and all(results["predictor"])
        assert results["corrector"] and all(results["corrector"])
    else:
        assert results == {"predictor": [], "corrector": []}
