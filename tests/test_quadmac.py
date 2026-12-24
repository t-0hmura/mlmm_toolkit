from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from click.testing import CliRunner

from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.RFOptimizer import RFOptimizer

from mlmm.backends import mlmm_calc
from mlmm.cli import cli
from mlmm.workflows import tsopt
from mlmm.workflows._quadmac import quadmac_optimizer_class


def _model_surface(n_atoms=40, n_ml=8, seed=1):
    """Quadratic ONIOM-like surface with one negative high-level mode."""
    rng = np.random.default_rng(seed)
    n = 3 * n_atoms
    ml_atoms = np.sort(rng.choice(n_atoms, n_ml, replace=False))
    ml = (3 * ml_atoms[:, None] + np.arange(3)).ravel()
    random = rng.normal(size=(n, n))
    basis, _ = np.linalg.qr(random)
    mm = basis @ np.diag(np.geomspace(1e-3, 1.5, n)) @ basis.T
    high = np.zeros((n, n))
    block = rng.normal(size=(ml.size, ml.size)) * 0.02
    block = block + block.T
    block[0, 0] -= 0.8
    high[np.ix_(ml, ml)] = block
    slope = rng.normal(size=n) * 1e-3

    class Surface:
        def get_mm_oniom_hessian(self, coords):
            return torch.from_numpy(mm.copy())

        def get_mm_oniom_gradient(self, coords):
            return mm @ coords

        def get_energy(self, atoms, coords):
            return {"energy": float(slope @ coords + 0.5 * coords @ (mm + high) @ coords)}

        def get_forces(self, atoms, coords):
            forces = -(slope + (mm + high) @ coords)
            return {**self.get_energy(atoms, coords), "forces": forces}

        def get_hessian(self, atoms, coords):
            return {**self.get_forces(atoms, coords), "hessian": torch.from_numpy(mm + high)}

    coords = rng.normal(size=n) * 0.05
    geometry = Geometry(["H"] * n_atoms, coords, coord_type="cart")
    geometry.set_calculator(Surface())
    return geometry, ml, high[np.ix_(ml, ml)], mm


def _macro_step(optimizer, geometry):
    optimizer.coords.append(geometry.coords.copy())
    optimizer.cart_coords.append(geometry.cart_coords.copy())
    step = np.asarray(optimizer.optimize())
    optimizer.steps.append(step)
    return step


def _quadmac_optimizer(geometry, ml, tmp_path):
    optimizer = quadmac_optimizer_class(tsopt.TSOPT_CLASS_MAP["rsprfo"], ml)(
        geometry, hessian_init="calc", hessian_update="bofill", trust_radius=0.1,
        verify_saddle=False, out_dir=str(tmp_path), dump=False,
    )
    # The toy Cartesian potential is not invariant under rigid motions.
    optimizer._rigid_projected_hessian = lambda H: H
    optimizer.prepare_opt()
    return optimizer


def test_quadmac_davidson_step_matches_full_diagonalization(tmp_path):
    geometry, ml, _, _ = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    for cycle in range(4):
        optimizer.cur_cycle = cycle
        step = _macro_step(optimizer, geometry)
        assert optimizer.quadmac_stats["cycles"] == cycle + 1
        prediction = optimizer.predicted_energy_changes.pop()
        # The same cycle with every eigenpair of the same Hessian.
        optimizer._reduced_system = lambda gradient: None
        optimizer._rechecking_relaxed_geometry = True
        reference = np.asarray(optimizer.optimize())
        optimizer._rechecking_relaxed_geometry = False
        del optimizer._reduced_system
        optimizer.predicted_energy_changes[-1] = prediction
        assert np.linalg.norm(step - reference) < 2e-3 * np.linalg.norm(reference)
        geometry.coords = geometry.coords + step
    assert optimizer._modes.shape[1] < geometry.coords.size


def test_quadmac_removes_free_rigid_motions(tmp_path):
    # Without frozen atoms the six rigid motions must not enter the step.
    geometry, ml, _, _ = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    del optimizer._rigid_projected_hessian
    gradient = -np.asarray(geometry.cart_forces)
    optimizer._hessian_system(gradient)  # splits the fresh Hessian
    full = optimizer.quadmac_stats["full"]
    _, H, eigvals, _ = optimizer._hessian_system(gradient)
    assert H is optimizer.H
    assert optimizer.quadmac_stats["full"] == full + 1
    assert optimizer.quadmac_stats["cycles"] == 0  # no Davidson solve
    assert eigvals.shape[0] == geometry.coords.size - 6


def test_quadmac_final_check_sees_a_mode_that_the_subspace_misses(tmp_path):
    # An environment mode that turns negative without coupling to the gradient.
    geometry, ml, high, mm = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    optimizer._hessian_system(-np.asarray(geometry.cart_forces))
    gradient = np.zeros(geometry.coords.size)
    gradient[ml[0]] = 1e-4
    full = optimizer.quadmac_stats["full"]
    optimizer._hessian_system(gradient)
    assert optimizer.quadmac_stats["full"] == full
    optimizer._rechecking_relaxed_geometry = True
    _, H, eigvals, _ = optimizer._hessian_system(gradient)
    assert optimizer.quadmac_stats["full"] == full + 1
    assert eigvals.shape[0] == H.shape[0]


def test_quadmac_splits_a_seed_at_the_geometry_it_was_computed_at(tmp_path):
    # MM curvature that changes with the MM positions, as after the MM relaxation.
    geometry, ml, high, mm = _model_surface()
    surface = geometry.calculator
    surface.get_mm_oniom_hessian = lambda coords: torch.from_numpy(mm * (1.0 + float(coords[-1])))
    seed = geometry.cart_coords.copy()
    seed[-1] += 0.5
    total = torch.from_numpy(mm * (1.0 + float(seed[-1])))
    total[np.ix_(ml, ml)] += torch.from_numpy(high)
    optimizer = quadmac_optimizer_class(tsopt.TSOPT_CLASS_MAP["rsprfo"], ml, seed_coords=seed)(
        geometry, hessian_init="calc", trust_radius=0.1, verify_saddle=False,
        out_dir=str(tmp_path), dump=False,
    )
    split = optimizer._split_high(total)
    np.testing.assert_allclose(split.quadmac_high, high, atol=1e-12)
    here = surface.get_mm_oniom_hessian(geometry.cart_coords)
    here[np.ix_(ml, ml)] += torch.from_numpy(high)
    np.testing.assert_allclose(split, here, atol=1e-12)


def test_quadmac_minimization_leaves_no_negative_mode_of_the_environment(tmp_path):
    # The environment starts next to a saddle: the forces already meet the
    # force criterion, so a relaxation without curvature would stop here.
    n_atoms, ml_atoms = 20, np.array([0, 5, 6])
    n = 3 * n_atoms
    ml = (3 * ml_atoms[:, None] + np.arange(3)).ravel()
    rng = np.random.default_rng(3)
    random = rng.normal(size=(n, n))
    random[ml, 0] = 0.0  # the negative direction moves MM atoms only
    basis, _ = np.linalg.qr(random)
    values = np.geomspace(2e-2, 1.0, n)
    soft, stiff = basis[:, 0], basis[:, 1:] * values[1:] @ basis[:, 1:].T
    depth, width = 2e-3, 0.3  # double well along the soft direction, minima at +-width

    class Surface:
        def _mm(self, x):
            s = soft @ x
            energy = 0.5 * x @ stiff @ x + 0.25 * depth * (s ** 2 / width ** 2 - 2) * s ** 2
            gradient = stiff @ x + depth * (s ** 3 / width ** 2 - s) * soft
            return energy, gradient, stiff + depth * (3 * s ** 2 / width ** 2 - 1) * np.outer(soft, soft)

        def get_mm_oniom_hessian(self, coords):
            return torch.from_numpy(self._mm(coords)[2])

        def get_mm_oniom_gradient(self, coords):
            return self._mm(coords)[1]

        def get_forces(self, atoms, coords):
            energy, gradient, _ = self._mm(coords)
            high = np.zeros(n)
            high[ml] = 0.3 * coords[ml]
            return {"energy": float(energy + 0.5 * coords @ high), "forces": -(gradient + high)}

        def get_energy(self, atoms, coords):
            return self.get_forces(atoms, coords)

        def get_hessian(self, atoms, coords):
            total = self._mm(coords)[2]
            total[ml, ml] += 0.3
            return {**self.get_forces(atoms, coords), "hessian": torch.from_numpy(total)}

    geometry = Geometry(["H"] * n_atoms, 1e-3 * soft, coord_type="cart")
    geometry.set_calculator(Surface())
    assert np.abs(geometry.forces).max() < 3e-4
    start = np.linalg.eigvalsh(geometry.calculator.get_hessian(None, geometry.coords)["hessian"].numpy())
    assert start[0] < 0
    optimizer = quadmac_optimizer_class(RFOptimizer, ml)(
        geometry, hessian_init="calc", hessian_update="ts_bfgs", trust_radius=0.1, trust_max=0.1,
        gdiis=False, line_search=False, thresh="baker", out_dir=str(tmp_path), dump=False,
    )
    optimizer.prepare_opt()
    for cycle in range(60):
        optimizer.cur_cycle = cycle
        step = _macro_step(optimizer, geometry)
        if optimizer.check_convergence()[0]:
            break
        geometry.coords = geometry.coords + step
    else:
        raise AssertionError("not converged")
    final = np.linalg.eigvalsh(geometry.calculator.get_hessian(None, geometry.coords)["hessian"].numpy())
    assert final[0] > 0
    assert optimizer.quadmac_stats["full"] == 1


def test_quadmac_updates_only_the_high_level_block(tmp_path):
    # The surface is quadratic, so the exact high-level block obeys every secant
    # pair of the high-level gradient and must survive MM motion between cycles.
    geometry, ml, high, mm = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    np.testing.assert_allclose(optimizer.H.quadmac_high.numpy(), high, atol=1e-12)
    rng = np.random.default_rng(2)
    environment = np.setdiff1d(np.arange(geometry.coords.size), ml)
    for cycle in range(3):
        optimizer.cur_cycle = cycle
        step = _macro_step(optimizer, geometry)
        moved = geometry.coords + step
        moved[environment] += rng.normal(size=environment.size) * 0.05  # MM relaxation
        geometry.coords = moved
        np.testing.assert_allclose(optimizer.H.quadmac_high.numpy(), high, atol=1e-9)
        total = mm.copy()
        total[np.ix_(ml, ml)] += high
        np.testing.assert_allclose(optimizer.H.numpy(), total, atol=1e-9)


def test_quadmac_keeps_the_hessian_recalculation_interval(tmp_path):
    geometry, ml, high, _ = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    optimizer.hessian_recalc = optimizer.hessian_recalc_in = 2
    full = [optimizer.quadmac_stats["full"]]
    for cycle in range(5):
        optimizer.cur_cycle = cycle
        geometry.coords = geometry.coords + _macro_step(optimizer, geometry)
        full.append(optimizer.quadmac_stats["full"])
    # Cycle 0 has no update; cycles 2 and 4 recalculate and split the Hessian.
    assert np.diff(full).tolist() == [0, 0, 1, 0, 1]
    np.testing.assert_allclose(optimizer.H.quadmac_high.numpy(), high, atol=1e-9)


def test_quadmac_trust_norm_allows_the_same_rms_in_both_regions(tmp_path):
    geometry, ml, _, _ = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    step = np.zeros(geometry.coords.size)
    step[ml] = 0.01
    norm = optimizer._trust_step_norm(step)
    assert norm == pytest.approx(np.linalg.norm(step[ml]))
    step[:] = 0.01
    assert optimizer._trust_step_norm(step) == pytest.approx(norm)
    step[ml] = 0.0
    assert optimizer._trust_step_norm(step) == pytest.approx(norm)


def test_quadmac_keeps_a_requested_atomic_trust_norm(tmp_path):
    geometry, ml, _, _ = _model_surface()
    optimizer = _quadmac_optimizer(geometry, ml, tmp_path)
    optimizer._max_atom_requested = True  # rsirfo.trust_norm: max_atom
    step = np.zeros(geometry.coords.size)
    mm_atom = next(a for a in range(step.size // 3) if 3 * a not in set(np.asarray(ml).tolist()))
    step[3 * mm_atom] = 0.2
    assert optimizer._trust_step_norm(step, full=True) == pytest.approx(0.2)


@pytest.fixture(params=["free_ml", "frozen_ml_atom", "frozen_ml_region"])
def oniom_calculator(request, monkeypatch, tmp_path):
    """A real ML/MM calculator on the smoke topology with a harmonic ML backend."""
    class Harmonic(mlmm_calc._MLBackend):
        supports_analytical_hessian = False
        device = torch.device("cpu")

        def eval(self, atoms, need_grad):
            shift = atoms.positions - atoms.positions.mean(axis=0)
            return 0.5 * float((shift ** 2).sum()), -shift, None

        def hessian_analytical(self, opaque, n_atoms, *, dtype):
            raise AssertionError("not used")

    monkeypatch.setattr(mlmm_calc, "_create_ml_backend", lambda *a, **kw: Harmonic())
    smoke = Path(__file__).parent / "smoke"
    lines = (smoke / "p_complex_layered.pdb").read_text().splitlines()
    atoms = [line for line in lines if line.startswith(("ATOM", "HETATM"))]
    model = tmp_path / "model.pdb"
    model.write_text("\n".join(l for l in atoms if float(l[60:66]) < 1) + "\nEND\n")
    frozen = [i for i, line in enumerate(atoms) if float(line[60:66]) > 15]
    region = [i for i, line in enumerate(atoms) if float(line[60:66]) < 1]
    held = {"free_ml": [], "frozen_ml_atom": region[:1], "frozen_ml_region": region}[request.param]
    frozen = sorted([*frozen, *held])
    calculator = mlmm_calc.mlmm(
        input_pdb=str(smoke / "p_complex_layered.pdb"), real_parm7=str(smoke / "p_complex.parm7"),
        model_pdb=str(model), use_bfactor_layers=True, model_charge=-1, model_mult=1,
        ml_device="cpu", freeze_atoms=frozen, return_partial_hessian=True,
    )
    coords = np.array([[float(line[k:k + 8]) for k in (30, 38, 46)] for line in atoms])
    yield calculator, coords.ravel() / mlmm_calc.BOHR2ANG
    calculator.close()


def test_mm_oniom_hessian_is_the_derivative_of_the_mm_oniom_gradient(oniom_calculator):
    calculator, coords = oniom_calculator
    hessian = calculator.get_mm_oniom_hessian(coords).numpy()
    np.testing.assert_allclose(hessian, hessian.T, atol=1e-10)
    active = calculator.core.hess_active_atoms
    dofs = np.array([3 * atom + axis for atom in active for axis in range(3)])
    rows = calculator.core.full_to_hess_active
    model = {3 * rows[i] for i in calculator.core.selection_indices if i in rows}
    ends = {min(model), max(model) + 1} if model else set()  # empty with a frozen ML region
    for column in sorted({*ends, 0, dofs.size // 2, dofs.size - 1}):
        plus, minus = coords.copy(), coords.copy()
        plus[dofs[column]] += 1e-3
        minus[dofs[column]] -= 1e-3
        numerical = (
            calculator.get_mm_oniom_gradient(plus) - calculator.get_mm_oniom_gradient(minus)
        ) / 2e-3
        np.testing.assert_allclose(hessian[:, column], numerical[dofs], atol=2e-5)


def test_quadmac_read_hess_falls_back_on_basis_mismatch(tmp_path):
    geom = SimpleNamespace(atomic_numbers=[6, 1, 1], freeze_atoms=[2])
    file = tmp_path / "initial.npy"
    np.save(file, np.eye(3))
    assert tsopt._load_initial_hessian_file(
        file, geom, {}, fallback_on_basis_mismatch=True,
    ) == {"hessian": None}


@pytest.fixture
def tsopt_args(tmp_path):
    smoke = Path(__file__).parent / "smoke"
    return [
        "tsopt", "-i", str(smoke / "p_complex_layered.pdb"),
        "--parm", str(smoke / "p_complex.parm7"), "-q", "-1", "-m", "1",
        "--out-dir", str(tmp_path / "ts"),
    ]


@pytest.mark.parametrize(
    "yaml_quadmac, flag, enabled",
    [
        (True, "--no-quadmac", False),
        (False, "--quadmac", True),
        (True, None, True),
        (False, None, False),
        (None, None, False),
    ],
)
def test_quadmac_cli_yaml_precedence(tmp_path, tsopt_args, yaml_quadmac, flag, enabled):
    args = [*tsopt_args, "--no-microiter", "--dry-run"]
    if yaml_quadmac is not None:
        config = tmp_path / "tsopt.yml"
        config.write_text(f"microiter:\n  quadmac: {str(yaml_quadmac).lower()}\n")
        args += ["--config", str(config)]
    if flag:
        args.append(flag)

    result = CliRunner().invoke(cli, args)
    assert result.exit_code == (2 if enabled else 0), result.output
    assert ("QuadMac requires --microiter" in result.output) is enabled


@pytest.mark.parametrize(
    "args, message",
    [
        (["--no-microiter"], "QuadMac requires --microiter"),
        (["--opt-mode", "dimer"], "QuadMac requires the RS-P-RFO optimizer"),
        (["--opt-mode", "trim"], "QuadMac requires the RS-P-RFO optimizer"),
        (["--coord-type", "dlc"], "QuadMac requires Cartesian coordinates"),
        (["--embedcharge"], "embedding disables microiteration"),
        (["--mm-backend", "openmm"], "QuadMac requires the hessian_ff MM backend"),
    ],
)
def test_quadmac_rejects_incompatible_options_before_calculation(
    tmp_path, tsopt_args, args, message,
):
    result = CliRunner().invoke(cli, [*tsopt_args, "--quadmac", *args])
    assert result.exit_code == 2, result.output
    assert message in result.output
    assert not (tmp_path / "ts").exists()


@pytest.fixture
def opt_args(tsopt_args, tmp_path):
    return ["opt", *tsopt_args[1:-1], str(tmp_path / "opt"), "--opt-mode", "hess"]


@pytest.mark.parametrize(
    "yaml_quadmac, flag, enabled",
    [(True, None, True), (True, "--no-quadmac", False), (None, "--quadmac", True), (None, None, False)],
)
def test_quadmac_opt_cli_yaml_precedence(tmp_path, opt_args, yaml_quadmac, flag, enabled):
    args = [*opt_args, "--no-microiter", "--dry-run"]
    if yaml_quadmac is not None:
        config = tmp_path / "opt.yml"
        config.write_text(f"microiter:\n  quadmac: {str(yaml_quadmac).lower()}\n")
        args += ["--config", str(config)]
    if flag:
        args.append(flag)
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == (2 if enabled else 0), result.output
    assert ("QuadMac requires --microiter" in result.output) is enabled


@pytest.mark.parametrize(
    "args, message",
    [
        (["--opt-mode", "grad"], "QuadMac requires --opt-mode hess"),
        (["--mm-only"], "no --mm-only"),
        (["--embedcharge"], "embedding disables microiteration"),
        (["--mm-backend", "openmm"], "QuadMac requires the hessian_ff MM backend"),
        (["--dist-freeze", "[(1,2,1.5)]"], "QuadMac cannot be used with --dist-freeze"),
    ],
)
def test_quadmac_opt_rejects_incompatible_options_before_calculation(tmp_path, opt_args, args, message):
    result = CliRunner().invoke(cli, [*opt_args, "--quadmac", *args])
    assert result.exit_code == 2, result.output
    assert message in result.output
    assert not (tmp_path / "opt" / "final_geometry.xyz").exists()


def _all_args(tmp_path, *extra):
    smoke = Path(__file__).parent / "smoke"
    return [
        "all", "-i", str(smoke / "r_complex_layered.pdb"), "-i", str(smoke / "p_complex_layered.pdb"),
        "--parm", str(smoke / "p_complex.parm7"), "-q", "-1", "-m", "1",
        "--out-dir", str(tmp_path / "all"), "--dry-run", *extra,
    ]


@pytest.mark.parametrize(
    "args, message",
    [
        (["--quadmac"], "--quadmac requires --tsopt"),
        (["--quadmac", "--tsopt", "--opt-mode-post", "grad"], "QuadMac requires --opt-mode-post hess"),
        (["--quadmac", "--tsopt", "--embedcharge"], "embedding disables microiteration"),
        (["--quadmac", "--tsopt", "--coord-type", "dlc"], "QuadMac requires Cartesian coordinates"),
    ],
)
def test_quadmac_all_rejects_incompatible_options_before_the_path_search(tmp_path, args, message):
    result = CliRunner().invoke(cli, _all_args(tmp_path, *args))
    assert result.exit_code == 2, result.output
    assert message in result.output


@pytest.mark.parametrize("quadmac", [True, False, None])
def test_quadmac_all_reaches_the_ts_and_endpoint_optimizations(monkeypatch, tmp_path, quadmac):
    from mlmm.workflows import all as workflow
    from mlmm.workflows._all_helpers import build_tsopt_overrides

    overrides = build_tsopt_overrides(
        tsopt_max_cycles=None, dump=False, dump_override_requested=False, tsopt_out_dir=None,
        hessian_calc_mode=None, opt_mode_post_norm=None, opt_mode_post_set=False, opt_mode_set=False,
        tsopt_opt_mode_default="hess", convert_files=True, convert_files_explicit=False,
        thresh_post_forward=None, flatten_explicit=True, flatten=True, skip_final_freq=False,
        skip_final_freq_explicit=False, quadmac=quadmac,
    )
    assert overrides.get("quadmac") is quadmac
    assert overrides["flatten"] is True

    class Stop(Exception):
        pass

    seen = []

    def run(name, _cli, args, **_kwargs):
        seen.append((name, args))
        raise Stop

    monkeypatch.setattr(workflow, "_run_cli_main", run)
    smoke = Path(__file__).parent / "smoke"
    with pytest.raises(Stop):
        workflow._run_opt_for_state(
            smoke / "r_complex_layered.pdb", -1, 1, smoke / "p_complex.parm7",
            smoke / "r_complex_layered.pdb", True, tmp_path / "R", None, "hess",
            resolved_calc_template=None, quadmac=quadmac,
        )
    (name, args), = seen
    assert name == "opt"
    assert [a for a in args if a in ("--quadmac", "--no-quadmac")] == (
        [] if quadmac is None else ["--quadmac" if quadmac else "--no-quadmac"]
    )


def test_quadmac_is_cited_only_when_used():
    from mlmm.io.summary import method_references

    payload = {
        "pipeline_mode": "tsopt-only", "ts_opt_mode": "hess", "endpoint_opt_mode": "hess",
        "post_segments": [{"tsopt": {"optimization_status": "converged"}, "endpoint_opt": {}}],
    }
    doi = "10.1080/00268970500417846"
    assert doi not in [r["doi"] for r in method_references(payload)]
    assert [r["doi"] for r in method_references({**payload, "quadmac": True})].count(doi) == 1


def test_a_rejected_child_option_is_reported(capsys):
    import click
    from mlmm.workflows import all as workflow

    @click.command()
    def child():
        raise click.UsageError("this option is not available here")

    with pytest.raises(SystemExit) as stop:
        workflow._run_cli_main("tsopt", child, [], prefix="tsopt")
    assert stop.value.code == 2
    captured = capsys.readouterr()
    assert "this option is not available here" in captured.out + captured.err
