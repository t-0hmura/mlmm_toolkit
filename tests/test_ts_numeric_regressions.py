import numpy as np
import pytest
import torch

from pysisyphus.calculators.Dimer import Dimer
from pysisyphus.constants import AMU2AU
from pysisyphus.normal_modes import _frequencies_cm_and_modes, _mw_mode_to_cart
from pysisyphus.optimizers.HessianOptimizer import HessianOptimizer
from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer
from thermoanalysis.QCData import QCData
from thermoanalysis.constants import KBAU
from thermoanalysis.thermo import thermochemistry, vibrational_energy


class Quadratic:
    def __init__(self, reference, hessian):
        self.reference = reference
        self.hessian = hessian

    def get_forces(self, _atoms, coords):
        gradient = self.hessian @ (coords - self.reference)
        return {"energy": float(0.5 * (coords - self.reference) @ gradient),
                "forces": -gradient}

    get_energy = get_forces


@pytest.mark.parametrize("write_orientations", [False, True])
def test_dimer_writes_evaluation_orientations_only_when_enabled(tmp_path, write_orientations):
    direction = np.array([-1., 0., 0., 1., 0., 0.]) / np.sqrt(2.)
    seed = tmp_path / "seed.dat"
    np.savetxt(seed, direction.reshape(-1, 3))
    dimer = Dimer(Quadratic(direction, -np.outer(direction, direction)),
                  N_raw=str(seed), seed=0, out_dir=tmp_path,
                  write_orientations=write_orientations)
    dimer.get_forces(["H", "H"], direction)
    assert len(list(tmp_path.glob("*.N"))) == int(write_orientations)
    assert len(list(tmp_path.glob("*.N_trj.xyz"))) == int(write_orientations)
    np.testing.assert_allclose(np.loadtxt(seed).ravel(), direction)


def test_dimer_rotation_bias_with_file_orientation(tmp_path):
    direction = np.array([-1., 0., 0., 1., 0., 0.]) / np.sqrt(2.)
    seed = tmp_path / "seed.dat"
    np.savetxt(seed, (3 * direction).reshape(-1, 3))
    dimer = Dimer(Quadratic(direction, np.outer(direction, direction)),
                  N_raw=str(seed), seed=0, out_dir=tmp_path,
                  bias_rotation=True, write_orientations=False)
    result = dimer.get_forces(["H", "H"], direction)
    np.testing.assert_allclose(result["forces"], 0, atol=1e-15)
    np.testing.assert_allclose(dimer.N_init, direction)
    assert dimer.bias_rotation_a > 0


@pytest.mark.parametrize("partial", [False, True])
def test_compact_phva_preserves_spectrum_and_selected_modes(partial):
    coords = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
                       [0., 0., 2.], [2., 2., 2.]])
    atomic_numbers = [6, 6, 8, 6, 1]
    freeze = [0, 1, 3]
    active = torch.as_tensor(np.repeat(~np.isin(np.arange(5), freeze), 3))
    masses = torch.tensor([12., 12., 16., 12., 1.]) * AMU2AU
    hessian = torch.diag(torch.linspace(-0.3, 0.8, 6 if partial else 15,
                                       dtype=torch.float64))
    args = atomic_numbers, coords, torch.device("cpu")
    full_info, compact_info = {}, {}
    full_freq, full_modes = _frequencies_cm_and_modes(
        hessian.clone(), *args, freeze_idx=freeze, projection_info=full_info,
    )
    compact_freq, compact_modes = _frequencies_cm_and_modes(
        hessian.clone(), *args, freeze_idx=freeze, projection_info=compact_info,
        expand_modes=False,
    )
    np.testing.assert_array_equal(compact_freq, full_freq)
    assert compact_info == full_info
    assert compact_modes.shape == (len(full_freq), 6)
    torch.testing.assert_close(compact_modes, full_modes[:, active])
    cart = _mw_mode_to_cart(compact_modes[-1], masses, active_dof_mask=active)
    np.testing.assert_allclose(cart, _mw_mode_to_cart(full_modes[-1], masses))
    assert not cart[~active.numpy()].any()


@pytest.mark.parametrize("backend", [np, torch], ids=["numpy", "torch"])
def test_rsirfo_reuses_eigenpairs_for_the_image_step(monkeypatch, backend):
    eigenvalues = np.array([-5., -2., 0., 1., 4.])
    basis, _ = np.linalg.qr(np.random.default_rng(2).normal(size=(5, 5)))
    hessian = (basis * eigenvalues) @ basis.T
    gradient = np.linspace(.01, .05, 5)
    roots = [0, 3]
    projection = np.eye(5) - 2 * basis[:, roots] @ basis[:, roots].T
    image_hessian = projection @ hessian
    image_gradient = projection @ gradient
    keep = eigenvalues != 0

    def array(x):
        return torch.as_tensor(x) if backend is torch else x

    optimizer = RSIRFOptimizer.__new__(RSIRFOptimizer)
    optimizer.housekeeping = lambda: (
        0., array(gradient), array(hessian), array(eigenvalues[keep]),
        array(basis[:, keep]), False,
    )
    optimizer.update_ts_mode = lambda *_: None
    optimizer.roots = [0, 2]
    optimizer.log = lambda _message: None
    optimizer._physical_ts_mode = None
    optimizer.small_eigval_thresh = 1e-8
    optimizer.cur_H = array(hessian)
    optimizer.predicted_energy_changes = []
    optimizer.validate_terminal_step_basis = lambda grad, step: (grad, step)
    optimizer.apply_saddle_recovery_step = lambda step: step
    optimizer.full_from_active = lambda step: step

    def solve(values, vectors, grad, *, name):
        assert name == "RS-I-RFO"
        values, vectors, grad = map(np.asarray, (values, vectors, grad))
        assert np.all(np.diff(values) >= 0)
        np.testing.assert_allclose((vectors * values) @ vectors.T, image_hessian, atol=1e-13)
        np.testing.assert_allclose(grad, image_gradient, atol=1e-15)
        return array(-vectors @ ((vectors.T @ grad) / values))

    optimizer.get_rs_step = solve

    def unexpected_eigh(*_args, **_kwargs):
        pytest.fail("The image step diagonalized a second Hessian")

    with monkeypatch.context() as patch:
        patch.setattr(backend.linalg, "eigh", unexpected_eigh)
        step = optimizer.optimize()
    np.testing.assert_allclose(step, -np.linalg.pinv(image_hessian) @ image_gradient)


@pytest.mark.parametrize("backend", [np, torch], ids=["numpy", "torch"])
def test_small_eigenvalues_are_counted_in_one_operation(monkeypatch, backend):
    optimizer = RSIRFOptimizer.__new__(RSIRFOptimizer)
    optimizer.small_eigval_thresh = 0.125
    messages = []
    optimizer.log = messages.append
    counter = backend.count_nonzero
    calls = []

    def count(mask):
        calls.append(mask)
        return counter(mask)

    monkeypatch.setattr(backend, "count_nonzero", count)
    values, vectors, mask = HessianOptimizer.filter_small_eigvals(
        optimizer, backend.asarray([-1., -.125, -.01, 0., .125, 1.]),
        backend.eye(6), mask=True,
    )
    assert len(calls) == 1
    np.testing.assert_array_equal(mask, [False, False, True, True, False, False])
    np.testing.assert_array_equal(values, [-1., -.125, .125, 1.])
    assert vectors.shape == (6, 4)
    assert messages[0].startswith("Found 2 small eigenvalues")


def test_qrrho_at_tiny_positive_frequency():
    temperature = 298.15
    qc = QCData({"coords3d": [[0., 0., 0.], [1., 0., 0.]],
                 "masses": [1., 1.], "wavenumbers": [1e-16],
                 "scf_energy": -1., "mult": 1})
    with np.errstate(divide="ignore", invalid="raise"):
        result = thermochemistry(qc, temperature)
    with np.errstate(divide="raise", invalid="raise"):
        energy_limit = vibrational_energy(temperature, np.array([1e-16]))
    assert np.isfinite(result.G)
    assert energy_limit == pytest.approx(KBAU * temperature, rel=1e-14)
