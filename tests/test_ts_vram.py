"""Bitwise and storage-lifetime regressions for the TS Hessian paths."""

import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from ase.data import atomic_masses
from click.testing import CliRunner
from torch.multiprocessing.reductions import StorageWeakRef

from mlmm.core import calc_eval
from mlmm.io import hessian_cache
from mlmm.workflows import freq, tsopt
from pysisyphus.Geometry import Geometry
from pysisyphus.constants import AMU2AU, BOHR2ANG
from pysisyphus.optimizers.HessianOptimizer import HessianOptimizer
from pysisyphus.optimizers.hessian_updates import ts_bfgs_update


DEVICES = [
    "cpu",
    pytest.param("cuda", marks=pytest.mark.skipif(
        not torch.cuda.is_available(), reason="requires CUDA",
    )),
]


def _legacy_ts_bfgs(hessian, step, delta_gradient):
    step = step.reshape(-1, 1)
    delta_gradient = delta_gradient.reshape(-1, 1)
    j = delta_gradient - hessian @ step
    if not bool(step.any()) or not bool(j.any()):
        return torch.zeros_like(hessian)
    jdx = j.T @ step
    w, v = torch.linalg.eigh(hessian)
    hdx = torch.abs(w) * v @ (v.T @ step)
    dxdg, dxhdx = step.T @ delta_gradient, step.T @ hdx
    scale = torch.maximum(torch.abs(dxdg), torch.abs(dxhdx))
    y_weight, h_weight = dxdg / scale, dxhdx / scale
    u = ((delta_gradient * y_weight + hdx * h_weight) / scale) / (
        y_weight**2 + h_weight**2
    )
    jut = j @ u.T
    return jut + jut.T - jdx * u @ u.T


def _legacy_bofill(hessian, step, new_gradient, old_gradient, eps=1e-12):
    d, g1, g0 = (
        torch.as_tensor(x, dtype=hessian.dtype, device=hessian.device).reshape(-1)
        for x in (step, new_gradient, old_gradient)
    )
    xi = (g1 - g0) - hessian @ d
    d_dot_xi, d_norm2, xi_norm2 = torch.dot(d, xi), torch.dot(d, d), torch.dot(xi, xi)
    sign = torch.sign(d_dot_xi)
    denom_ms = d_dot_xi if torch.abs(d_dot_xi) > eps else (
        sign if sign != 0 else torch.tensor(1.0, device=d.device)
    ) * eps
    denom_psb_d4 = d_norm2 * d_norm2 if d_norm2 > eps else eps
    denom_psb_d2 = d_norm2 if d_norm2 > eps else eps
    denom_phi = d_norm2 * xi_norm2 if d_norm2 > eps and xi_norm2 > eps else 1.0
    phi = torch.clamp(1.0 - (d_dot_xi * d_dot_xi) / denom_phi, 0.0, 1.0)
    alpha = (1.0 - phi) / denom_ms
    beta = -phi * (d_dot_xi / denom_psb_d4)
    gamma = phi / denom_psb_d2
    i, j = torch.triu_indices(*hessian.shape, device=d.device)
    diag = i == j
    idx = i[diag]
    diag_inc = (alpha * xi[idx] * xi[idx]
                + beta * d[idx] * d[idx]
                + 2.0 * gamma * d[idx] * xi[idx])
    hessian[idx, idx] = hessian[idx, idx] + diag_inc
    i, j = i[~diag], j[~diag]
    inc = (alpha * xi[i] * xi[j]
           + beta * d[i] * d[j]
           + gamma * (d[i] * xi[j] + xi[i] * d[j]))
    hessian[i, j] = hessian[i, j] + inc
    hessian[j, i] = hessian[j, i] + inc
    return hessian


@pytest.fixture(scope="module", autouse=True)
def _limit_threads():
    previous = torch.get_num_threads()
    torch.set_num_threads(1)
    yield
    torch.set_num_threads(previous)


def _symmetric_inputs(n, dtype, device):
    rng = torch.Generator().manual_seed(700 + n)
    matrix = torch.randn((n, n), generator=rng, dtype=dtype)
    vectors = torch.randn((3, n), generator=rng, dtype=dtype)
    return (matrix + matrix.T).to(device), vectors.to(device)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
@pytest.mark.parametrize("n", [3, 17, 513])
def test_ts_bfgs_update_and_caller_match_legacy(device, dtype, n):
    hessian, (step, delta_gradient, _) = _symmetric_inputs(n, dtype, device)
    reference = _legacy_ts_bfgs(hessian, step, delta_gradient)
    correction, key = ts_bfgs_update(hessian, step, delta_gradient)
    assert key == "TS-BFGS"
    assert torch.equal(correction, reference)

    # Exercise the real addition boundary and preserve the rollback matrix.
    accepted = hessian.clone()
    step_np = step.cpu().numpy()
    optimizer = SimpleNamespace(
        H=hessian, log=lambda _message: None,
        steps=[step_np],
        forces=[np.zeros_like(step_np), -delta_gradient.cpu().numpy()],
        hessian_recalc_in=None, hessian_recalc_adapt=None, adapt_norm=0.0,
        hessian_update="ts_bfgs", hessian_update_window=1,
        hessian_update_func=ts_bfgs_update, using_active_dofs=False,
    )
    HessianOptimizer.update_hessian(optimizer)
    assert torch.equal(optimizer.H, accepted + reference)
    assert torch.equal(hessian, accepted)
    assert optimizer.H.untyped_storage().data_ptr() != hessian.untyped_storage().data_ptr()


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
@pytest.mark.parametrize("n", [1, 7, 512, 513, 1025])
def test_flatten_bofill_blocks_match_legacy(device, dtype, n, monkeypatch):
    hessian, (step, new_gradient, old_gradient) = _symmetric_inputs(n, dtype, device)
    expected = _legacy_bofill(hessian.clone(), step, new_gradient, old_gradient)
    triu_indices = torch.triu_indices
    block_lengths = []

    def record_indices(rows, cols, **kwargs):
        indices = triu_indices(rows, cols, **kwargs)
        block_lengths.append(indices.shape[1])
        return indices

    monkeypatch.setattr(torch, "triu_indices", record_indices)
    result = tsopt._bofill_update_active(hessian, step, new_gradient, old_gradient)
    assert result is hessian
    assert torch.equal(result, expected)
    assert sum(block_lengths) == n * (n - 1) // 2
    assert max(block_lengths, default=0) <= (1 << 18)
    if n >= 513:
        assert len(block_lengths) > 1


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("n", [3, 15, 513])
@pytest.mark.parametrize("filter_mode", [False, True])
def test_ts_eigenvector_filter_preserves_values_and_layout(device, n, filter_mode):
    hessian, (gradient, _, _) = _symmetric_inputs(n, torch.float64, device)
    w, v = torch.linalg.eigh(hessian)
    if filter_mode:
        w[n // 2] = 0
    opts = SimpleNamespace(small_eigval_thresh=1e-12, log=lambda _message: None)
    small = torch.abs(w) < opts.small_eigval_thresh
    old_v = v[:, ~small]
    old_w = w[~small]
    storage = v.untyped_storage().data_ptr()
    new_w, new_v, mask = HessianOptimizer.filter_small_eigvals(
        opts, w, v, mask=True, own_eigvecs=True,
    )
    assert torch.equal(mask, small)
    assert torch.equal(new_w, old_w)
    assert torch.equal(new_v, old_v)
    assert new_v.stride() == old_v.stride()
    assert torch.equal(new_v.T @ gradient, old_v.T @ gradient)
    if not filter_mode:
        assert new_v.untyped_storage().data_ptr() == storage


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("n", [5, 17, 33])
def test_ts_augmented_rfo_releases_the_parent_eigenvectors(device, n):
    moment, _ = _symmetric_inputs(n, torch.float64, device)
    next_moment = moment * 0.3 + torch.diag(moment.diagonal().roll(1))
    opts = SimpleNamespace(rfo_dict={"min": (0, "min")}, log=lambda _message: None)
    alpha = 1.3

    def reference(hessian, previous=None):
        eigvals, eigvecs = torch.linalg.eigh(hessian)
        eigvecs[:-1] /= np.sqrt(alpha)
        eigvecs /= torch.linalg.vector_norm(eigvecs, dim=0)
        index = int(torch.argmin(eigvals)) if previous is None else int(
            torch.argmax(torch.abs(previous.matmul(eigvecs)))
        )
        mode = eigvecs[:, index]
        return mode[:-1] / mode[-1], eigvals[index], mode[-1], mode

    old = reference(moment)
    new = HessianOptimizer.solve_rfo(opts, moment, alpha=alpha)
    for actual, expected in zip(new, old, strict=True):
        assert torch.equal(actual, expected)
    assert new[-1].untyped_storage().nbytes() == n * new[-1].element_size()
    for actual, expected in zip(
        HessianOptimizer.solve_rfo(opts, next_moment, prev_eigvec=new[-1], alpha=alpha),
        reference(next_moment, previous=old[-1]), strict=True,
    ):
        assert torch.equal(actual, expected)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("active", [[3, 4, 5], list(range(6))])
def test_flatten_owned_hessian_and_compact_modes_match_full_analysis(device, active):
    hessian, _ = _symmetric_inputs(3 * len(active), torch.float64, device)
    coords = np.array([
        [0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
        [0., 0., 2.], [2., 2., 2.], [1., 3., 2.],
    ])
    atoms = [1, 6, 8, 16, 7, 1]
    masses = torch.as_tensor(atomic_masses[atoms] * AMU2AU, device=device)
    dev = torch.device(device)
    old_freqs, old_modes = tsopt._modes_from_Hact_embedded(
        hessian, atoms, coords, active, dev, expand_modes=False,
    )
    new_freqs, new_modes = tsopt._modes_from_Hact_embedded(
        hessian.clone(), atoms, coords, active, dev,
        expand_modes=False, overwrite_hessian=True, imaginary_only=True,
    )
    assert torch.equal(torch.from_numpy(new_freqs), torch.from_numpy(old_freqs))
    n_imag = np.count_nonzero(old_freqs < -5.0)
    assert 0 < n_imag < len(old_modes)
    assert torch.equal(new_modes, old_modes[:n_imag])
    assert new_modes.untyped_storage().nbytes() == new_modes.numel() * new_modes.element_size()
    old_direction = tsopt._mode_direction_by_root_from_Hact(
        hessian, coords, atoms, masses, active, dev, root=1,
    )
    new_direction = tsopt._mode_direction_by_root_from_Hact(
        hessian.clone(), coords, atoms, masses, active, dev, root=1, overwrite_hessian=True,
    )
    assert torch.equal(torch.from_numpy(new_direction), torch.from_numpy(old_direction))


def _run_fake_ts(tmp_path, monkeypatch, device, mode, *, plateau, flatten, bofill):
    """Run the actual TS CLI and retain numeric outputs and evaluation traces."""
    center = np.array([
        [0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [0., 0., 2.], [2., 2., 2.],
    ]).ravel()
    active = [3, 4]
    first, extra = 9, 12
    all_storages = set()
    evaluations = []
    live_at_evaluation = []
    snapshots = []

    def track(tensor):
        # Its weak storage handle sees aliases even if the original tensor
        # object was destroyed. Keep each storage only once.
        storage = tensor.untyped_storage()
        if storage.nbytes() in {6 * 6 * 8, 15 * 15 * 8}:
            all_storages.add(StorageWeakRef(storage))

    def live_storages():
        return sum(not ref.expired() for ref in all_storages)

    def evaluate(kind, coords):
        x = np.asarray(coords).reshape(-1)
        evaluations.append((kind, x.copy()))
        live_at_evaluation.append(live_storages())
        dx = x - center
        diagonal = np.linspace(0.1, 0.3, x.size)
        diagonal[first] = -0.3
        if flatten and abs(dx[extra]) <= 0.1:
            diagonal[extra] = -0.2
        elif flatten:
            dx[extra] -= np.copysign(0.2, dx[extra])
        return {
            "energy": float(0.5 * np.dot(diagonal, dx**2)),
            "forces": -(diagonal * dx),
        }, diagonal

    class AnalyticCalculator:
        core = SimpleNamespace(
            ml_indices=active, hess_mm_indices=[], movable_mm_indices=[],
            frozen_layer_indices=[0, 1, 2], hess_active_atoms=active,
        )

        def __init__(self, **kwargs):
            pass

        def get_energy(self, atoms, coords):
            return {"energy": evaluate("energy", coords)[0]["energy"]}

        def get_forces(self, atoms, coords):
            return evaluate("force", coords)[0]

        def get_hessian(self, atoms, coords):
            result, diagonal = evaluate("hessian", coords)
            hessian = torch.diag(torch.as_tensor(diagonal, device=device))
            track(hessian)
            return {**result, "hessian": hessian}

    def load_geometry(_path, **kwargs):
        initial = center.copy()
        if mode != "grad":
            initial[10] += 1.0e-5
        return Geometry(["H"] * 5, initial, **kwargs)

    def observe_modes(geom, frequencies, modes, *_args, **_kwargs):
        snapshots.append((geom.cart_coords.copy(), frequencies.copy(), modes.cpu().clone()))
        return 1

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(hessian_cache, "_cache", {})
    for module in (tsopt, freq, calc_eval):
        monkeypatch.setattr(module, "mlmm", AnalyticCalculator)
    monkeypatch.setattr(tsopt, "geom_loader", load_geometry)
    monkeypatch.setattr(tsopt, "_write_all_imag_modes", observe_modes)
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ["H"] * 5)

    source, parm, config = (tmp_path / name for name in ("input.pdb", "input.parm7", "test.yaml"))
    source.touch()
    parm.touch()
    config.write_text(
        f"calc:\n  ml_device: {device}\n"
        f"hessian_dimer:\n  device: {device}\n"
        f"  flatten_loop_bofill: {str(bofill).lower()}\n"
        f"  flatten_amp_ang: {0.2 * BOHR2ANG}\n"
        "  flatten_max_iter: 1\n  thresh_loose: baker\n"
    )
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.setattr(tsopt, "prepare_input_structure", lambda *_a: prepared)
    monkeypatch.setattr(tsopt, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(tsopt, "resolve_ml_layer_assignment", lambda **_k: (source, None))

    def observe_eigh(*args, **kwargs):
        eigenvalues, eigenvectors = eigh(*args, **kwargs)
        track(eigenvectors)
        return eigenvalues, eigenvectors

    eigh = torch.linalg.eigh
    monkeypatch.setattr(torch.linalg, "eigh", observe_eigh)

    def observe_direction(hessian, *args, **kwargs):
        track(hessian)
        return direction(hessian, *args, **kwargs)

    direction = tsopt._mode_direction_by_root_from_Hact
    monkeypatch.setattr(tsopt, "_mode_direction_by_root_from_Hact", observe_direction)
    output = tmp_path / "result"
    torch.manual_seed(196)
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "--config", str(config), "--out-dir", str(output), "--opt-mode", mode,
        "--no-microiter", "--active-dof-mode", "all", "--freeze-atoms", "1,2,3",
        "--flatten" if flatten else "--no-flatten",
        "--max-cycles", "15", "--no-convert-files", "--no-dump", "--out-json",
        *(["--stop-plateau-window", "1"] if plateau else ["--no-stop-plateau"]),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    report = json.loads((output / "result.json").read_text())
    assert report["hessian_status"] == "completed", result.output
    assert report["n_imaginary_modes"] == 1, result.output
    assert report.get("stopped_on_energy_plateau", False) is plateau, result.output
    assert len(snapshots) == 1
    coords, frequencies, modes = snapshots[0]
    cache_entry = hessian_cache.load("ts")
    return {
        "coords": torch.from_numpy(coords),
        "energy": torch.tensor(report["energy_hartree"], dtype=torch.float64),
        "hessian": torch.as_tensor(cache_entry["hessian"]),
        "frequencies": torch.from_numpy(frequencies),
        "modes": modes,
        "evaluations": [kind for kind, _ in evaluations],
        "geometries": torch.as_tensor(np.array([x for _, x in evaluations])),
        "live_storages": live_at_evaluation,
    }


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("mode, plateau, flatten, bofill", [
    ("rsprfo", False, False, False),
    ("rsirfo", False, False, False),
    ("trim", False, False, False),
    ("rsprfo", True, True, False),
    ("rsirfo", True, True, False),
    ("grad", False, True, False),
    ("grad", False, True, True),
])
def test_real_ts_loop_matches_legacy(tmp_path, monkeypatch, device, mode, plateau, flatten, bofill):
    # The reference uses the original column gather, dense Bofill, and the
    # previous workflow lifetimes. Keep the same optimizer and calculator loops.
    def legacy_filter(self, w, v, mask=False, **_):
        return filter_modes(self, w, v, mask=mask)

    def legacy_modes(*args, **kwargs):
        kwargs.pop("overwrite_hessian", None)
        kwargs.pop("imaginary_only", None)
        return get_modes(*args, **kwargs)

    def legacy_direction(*args, **kwargs):
        if kwargs.pop("overwrite_hessian", False):
            retained.append(args[0])
        return get_direction(*args, **kwargs)

    def legacy_dimer_loop(self, threshold):
        try:
            return dimer_loop(self, threshold)
        finally:
            retained.clear()

    filter_modes = HessianOptimizer.filter_small_eigvals
    get_modes = tsopt._modes_from_Hact_embedded
    get_direction = tsopt._mode_direction_by_root_from_Hact
    dimer_loop = tsopt.HessianDimer._dimer_loop
    retained = []
    options = dict(plateau=plateau, flatten=flatten, bofill=bofill)
    before_dir, after_dir = tmp_path / "before", tmp_path / "after"
    before_dir.mkdir()
    after_dir.mkdir()
    with monkeypatch.context() as patch:
        patch.setattr(HessianOptimizer, "filter_small_eigvals", legacy_filter)
        patch.setattr(tsopt, "_bofill_update_active", _legacy_bofill)
        patch.setattr(tsopt, "_modes_from_Hact_embedded", legacy_modes)
        patch.setattr(tsopt, "_mode_direction_by_root_from_Hact", legacy_direction)
        patch.setattr(tsopt.HessianDimer, "_dimer_loop", legacy_dimer_loop)
        patch.setattr(
            tsopt, "_release_terminal_optimizer_hessians",
            lambda optimizer: optimizer.cur_H.shape[0] if optimizer.cur_H is not None else None,
        )
        before = _run_fake_ts(before_dir, patch, device, mode, **options)
    retained.clear()
    with monkeypatch.context() as patch:
        after = _run_fake_ts(after_dir, patch, device, mode, **options)
    for output in ("coords", "energy", "hessian", "frequencies", "modes", "geometries"):
        assert torch.equal(after[output], before[output]), output
    assert after["evaluations"] == before["evaluations"]
    if plateau or (mode == "grad" and not bofill):
        assert any(
            new < old
            for kind, new, old in zip(
                after["evaluations"], after["live_storages"], before["live_storages"],
                strict=True,
            )
            if kind == "force"
        )
