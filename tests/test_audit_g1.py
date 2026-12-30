"""CPU regressions for the bundled optimizer, internal coordinates, and IRC."""

import h5py
import numpy as np
import pytest
import torch

from pysisyphus.Geometry import Geometry
from pysisyphus.irc.EulerPC import EulerPC
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer
from pysisyphus.optimizers.exceptions import OptimizationError
from pysisyphus.tr_projection import active_tr_basis, full_cartesian_tr_basis
from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer


class Quadratic:
    def get_forces(self, atoms, coords):
        return {"energy": float(coords @ coords), "forces": -2 * coords}

    get_energy = get_forces

    def get_hessian(self, atoms, coords):
        return {**self.get_forces(atoms, coords), "hessian": 2 * np.eye(coords.size)}


@pytest.mark.parametrize("invalid", ["energy", "forces"])
def test_lbfgs_rejects_nonfinite_evaluation(tmp_path, invalid):
    class NonfiniteCalculator(Quadratic):
        calls = 0

        def get_forces(self, atoms, coords):
            self.calls += 1
            if self.calls == 1:
                return super().get_forces(atoms, coords)
            return {
                "energy": np.nan if invalid == "energy" else 0.0,
                "forces": np.full_like(coords, np.nan if invalid == "forces" else 0.0),
            }

        get_energy = get_forces

    geometry = Geometry(["H"], np.array([0.1, 0.0, 0.0]))
    calculator = NonfiniteCalculator()
    geometry.set_calculator(calculator)
    optimizer = LBFGS(geometry, max_cycles=10, out_dir=tmp_path)

    with pytest.raises(OptimizationError, match="Non-finite"):
        optimizer.run()
    assert not optimizer.is_converged
    assert calculator.calls == 2


def test_linear_dlc_retains_four_vibrational_coordinates():
    geometry = Geometry(
        ["O", "C", "O"], np.array([-2.2, 0, 0, 0, 0, 0, 2.2, 0, 0.0]),
        coord_type="dlc",
    )

    assert np.linalg.matrix_rank(geometry.internal.B_prim) == 4
    assert np.linalg.matrix_rank(geometry.internal.B) == 4


@pytest.mark.parametrize("coord_type", ["redund", "dlc"])
def test_all_three_fragments_are_connected(coord_type):
    coords = np.array([
        [0.0, 0.0, 0.0], [0.0, 0.0, 1.4],
        [9.0, 0.0, 0.0], [9.0, 1.4, 0.0],
        [13.0, 2.0, 0.0], [14.4, 2.0, 0.0],
    ])
    geometry = Geometry(["H"] * 6, coords.ravel(), coord_type=coord_type)

    assert len(geometry.internal.fragments) == 3
    rank = np.linalg.matrix_rank(geometry.internal.B, tol=geometry.internal.svd_inv_thresh)
    assert rank >= 12
    if coord_type == "dlc":
        assert rank == geometry.coords.size == 12


def test_tric_ts_step_projects_rigid_motion(tmp_path):
    geometry = Geometry(
        ["O", "H", "H"], np.array([0, 0, 0, 1.8, 0, 0, -0.5, 1.7, 0.0]),
        coord_type="tric",
    )
    optimizer = RSPRFOptimizer(geometry, out_dir=tmp_path)
    cart_rigid, _ = full_cartesian_tr_basis(
        torch.as_tensor(geometry.coords3d), torch.as_tensor(geometry.masses), [0, 1, 2]
    )
    rigid = geometry.internal.B @ cart_rigid.numpy()
    u, _, _ = np.linalg.svd(rigid, full_matrices=True)
    physical = u[:, 6:]
    hessian = physical @ np.diag([-0.3, 0.4, 0.5]) @ physical.T
    hessian -= 1e-6 * np.outer(u[:, 0], u[:, 0])
    original = hessian.copy()

    projected = optimizer._rigid_projected_hessian(hessian)

    np.testing.assert_allclose(projected @ rigid, 0, atol=1e-12)
    np.testing.assert_allclose(projected @ physical, hessian @ physical, atol=1e-12)
    np.testing.assert_array_equal(hessian, original)


def test_flatten_retry_preserves_initial_dump(tmp_path, monkeypatch):
    from pathlib import Path
    from types import SimpleNamespace
    from click.testing import CliRunner
    from mlmm.workflows import freq, opt as opt_workflow

    imag_counts = iter([1, 0])
    frame_tags = iter(["initial_step", "retry_step"])

    class DumpingOptimizer:
        def __init__(self, geometry, **kwargs):
            self.geometry = geometry
            self.out_dir = Path(kwargs["out_dir"])
            self.final_fn = self.out_dir / "final_geometry.xyz"
            self.get_path_for_fn = lambda name: self.out_dir / name
            self.stop_reason = ""
            self.is_stalled = False
            self.is_converged = True
            self.cur_cycle = 0

        def run(self):
            tag = next(frame_tags)
            frame = f"2\n{tag}\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"
            (self.out_dir / "optimization_trj.xyz").write_text(frame, encoding="utf-8")
            self.final_fn.write_text(frame, encoding="utf-8")

    class ZeroCalc:
        def __init__(self, **_kwargs):
            self.core = SimpleNamespace()

        def get_energy(self, atoms, coords):
            return {"energy": 0.0}

        def get_forces(self, atoms, coords):
            return {"energy": 0.0, "forces": np.zeros(np.asarray(coords).size)}

    def fake_layers(*, source_path, calc_cfg, **_kwargs):
        calc_cfg["model_pdb"] = str(source_path)
        return source_path, None

    source, parm = tmp_path / "input.pdb", tmp_path / "input.parm7"
    source.write_text("placeholder\n", encoding="utf-8")
    parm.write_text("placeholder\n", encoding="utf-8")
    prepared = SimpleNamespace(
        original_path=source, source_path=source, geom_path=source, cleanup=lambda: None,
    )
    coords = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.4])
    monkeypatch.setattr(opt_workflow, "prepare_input_structure", lambda *_a: prepared)
    monkeypatch.setattr(opt_workflow, "load_pdb_atom_metadata", lambda *_a: [])
    monkeypatch.setattr(opt_workflow, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(opt_workflow, "resolve_ml_layer_assignment", fake_layers)
    monkeypatch.setattr(
        opt_workflow, "geom_loader",
        lambda _path, **kwargs: Geometry(["H", "H"], coords.copy(), **kwargs),
    )
    monkeypatch.setattr(opt_workflow, "mlmm", ZeroCalc)
    monkeypatch.setattr(opt_workflow, "LBFGS", DumpingOptimizer)
    monkeypatch.setattr(opt_workflow, "_maybe_convert_outputs_to_pdb", lambda **_k: None)
    monkeypatch.setattr(opt_workflow, "_flatten_all_imag_modes_for_geom", lambda *_a, **_k: True)
    monkeypatch.setattr(
        freq, "_calc_full_hessian_torch",
        lambda geometry, *_a, **_k: (torch.zeros(geometry.cart_coords.size, geometry.cart_coords.size), 0.0),
    )
    monkeypatch.setattr(
        freq, "_frequencies_cm_and_modes",
        lambda hessian, *_a, **_k: (
            np.array([-300.0] * next(imag_counts) + [300.0] * max(0, hessian.shape[0] - 1))[:hessian.shape[0]],
            torch.zeros(hessian.shape[0], hessian.shape[0]),
        ),
    )
    out_dir = tmp_path / "opt"
    result = CliRunner().invoke(opt_workflow.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "--opt-mode", "grad", "--flatten", "--dump", "--no-convert-files",
        "--out-dir", str(out_dir),
    ])
    assert result.exit_code == 0, result.output
    trj_text = (out_dir / "optimization_trj.xyz").read_text(encoding="utf-8")
    all_trj_text = (out_dir / "optimization_all_trj.xyz").read_text(encoding="utf-8")
    assert "initial_step" in trj_text and "retry_step" in trj_text
    assert trj_text.index("initial_step") < trj_text.index("retry_step")
    assert "initial_step" in all_trj_text and "retry_step" in all_trj_text
    assert all_trj_text.index("initial_step") < all_trj_text.index("retry_step")


def test_exact_hessian_recalculation_discards_old_secants(tmp_path):
    geometry = Geometry(["H"], np.zeros(3))
    geometry.set_calculator(Quadratic())
    optimizer = RFOptimizer(
        geometry, hessian_init="unit", hessian_recalc=2, hessian_update_window=2,
        out_dir=tmp_path,
    )
    optimizer.prepare_opt()
    optimizer._sy_buffer_S.append(np.array([1.0, 0.0, 0.0]))
    optimizer._sy_buffer_Y.append(np.array([8.0, 0.0, 0.0]))
    optimizer.forces = [np.zeros(3)]
    optimizer.cur_cycle = 2

    optimizer.update_hessian()

    np.testing.assert_array_equal(optimizer.H, 2 * np.eye(3))
    assert not optimizer._sy_buffer_S
    assert not optimizer._sy_buffer_Y


def test_hdlc_model_hessian_is_in_optimizer_basis(tmp_path):
    geometry = Geometry(
        ["O", "H", "H"], np.array([0, 0, 0, 1.8, 0, 0, -0.5, 1.7, 0.0]),
        coord_type="hdlc",
    )
    optimizer = RFOptimizer(geometry, hessian_init="fischer", out_dir=tmp_path)

    optimizer.prepare_opt()

    assert optimizer.H.shape == (geometry.coords.size, geometry.coords.size)


def test_lbfgs_skips_secant_across_same_size_internal_rebuild(tmp_path):
    geometry = Geometry(
        ["O", "H", "H"], np.array([0, 0, 0, 1.8, 0, 0, -0.5, 1.7, 0.0]),
        coord_type="dlc",
    )
    geometry.set_calculator(Quadratic())
    optimizer = LBFGS(geometry, line_search=False, out_dir=tmp_path)
    initial_size = geometry.coords.size
    optimizer.forces = [geometry.forces.copy()]
    optimizer.steps = [np.full(initial_size, 0.1)]
    optimizer.coord_diffs = [np.full(initial_size, 0.2)]
    optimizer.grad_diffs = [np.full(initial_size, 0.3)]
    optimizer.cur_cycle = 1
    old_internal = geometry.internal
    geometry.reset_coords()
    assert geometry.internal is not old_internal
    assert geometry.coords.size == initial_size
    optimizer.reset()

    optimizer.optimize()

    assert not optimizer.coord_diffs
    assert not optimizer.grad_diffs


class DoubleWell:
    analytical_2d = True

    def get_forces(self, atoms, coords):
        x, y, z = coords
        return {
            "energy": -0.5 * x**2 + 0.25 * x**4 + y**2 + z**2,
            "forces": np.array([x - x**3, -2 * y, -2 * z]),
        }

    get_energy = get_forces

    def get_hessian(self, atoms, coords):
        return {
            **self.get_forces(atoms, coords),
            "hessian": torch.diag(torch.tensor([3 * coords[0]**2 - 1, 2, 2], dtype=torch.float64)),
        }


def double_well_irc(tmp_path, **kwargs):
    geometry = Geometry(["H"], np.zeros(3))
    geometry.set_calculator(DoubleWell())
    return EulerPC(geometry, displ="length", max_cycles=2, out_dir=tmp_path, **kwargs)


def test_irc_periodic_dumps_keep_both_directions_and_combined_data(tmp_path):
    irc = double_well_irc(tmp_path, dump_every=1)
    irc.run()
    with h5py.File(tmp_path / "irc_data.h5") as checkpoint:
        assert checkpoint["forward/coords"][-1, 0] * checkpoint["backward/coords"][-1, 0] < 0
    irc.dump_data(full=True)

    with h5py.File(tmp_path / "irc_data.h5") as saved:
        assert saved["forward/coords"][-1, 0] * saved["backward/coords"][-1, 0] < 0
        np.testing.assert_array_equal(saved["coords"][:], irc.all_coords)
        assert saved["ts_index"][()] == irc.ts_index


@pytest.mark.parametrize("frozen_count, rank", [(1, 2), (2, 0)])
def test_near_linear_frozen_atoms_keep_bending_modes(frozen_count, rank):
    coords = torch.tensor([[0.0, 0, 0], [2.0, 0, 0], [-2.0, 0.002, 0]], dtype=torch.float64)
    masses = torch.tensor([12.0, 14, 1], dtype=torch.float64)
    active = list(range(frozen_count, 3))

    _, info = active_tr_basis(coords, masses, active)

    assert info.full_rigid_rank == 5
    assert info.effective_rank == rank


def test_rejected_macro_trial_restores_temporarily_frozen_mm_atom(tmp_path):
    geometry = Geometry(["H", "H"], np.array([0.1, 0, 0, 2.0, 0, 0]))
    geometry.set_calculator(Quadratic())
    optimizer = LBFGS(geometry, reject_uphill=True, out_dir=tmp_path)
    accepted = geometry.cart_coords.copy()
    accepted_energy = geometry.energy
    accepted_forces = geometry.forces.copy()
    # A microiteration has moved the MM atom, then the macro layer freezes it.
    geometry.cart_coords = np.array([1.0, 0, 0, 3.0, 0, 0])
    geometry.freeze_atoms = [1]
    optimizer.coords = [accepted.copy(), geometry.coords.copy()]
    optimizer.cart_coords = [accepted.copy(), geometry.cart_coords.copy()]
    optimizer.energies = [accepted_energy]
    optimizer.forces = [accepted_forces]
    optimizer.steps = [geometry.coords - accepted]
    optimizer.cur_cycle = 1

    optimizer.optimize()

    assert optimizer.rejected_uphill_steps == 1
    np.testing.assert_array_equal(geometry.cart_coords, accepted)
    np.testing.assert_array_equal(geometry.freeze_atoms, [1])
    assert geometry.energy == pytest.approx(accepted_energy)
