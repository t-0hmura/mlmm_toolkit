import json
from types import SimpleNamespace

import numpy as np
import pytest
from click.testing import CliRunner

from mlmm.backends.mlmm_calc import MLMMCore
from mlmm.cli import cli
from mlmm.workflows import freq
from test_hessian_method_contract import four_point_water_system


@pytest.mark.parametrize(
    ("mode", "last_bfactor", "virtual_sites", "active_atoms", "n_modes"),
    [
        ("partial", 10., (4,), 4, 6),
        ("all", 20., (), 5, 9),
        ("all", 20., (4,), 4, 6),
    ],
)
def test_freq_uses_the_requested_physical_basis(
    monkeypatch, tmp_path, mode, last_bfactor, virtual_sites, active_atoms, n_modes,
):
    coords = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [0., 0., 2.], [2., 2., 2.]])
    source = tmp_path / "layers.pdb"
    source.write_text("".join(
        f"HETATM{i + 1:5d}  C{i + 1:<2d} MOL A   1    {x:8.3f}{y:8.3f}{z:8.3f}"
        f"  1.00{b:6.2f}           C  \n"
        for i, ((x, y, z), b) in enumerate(zip(coords, [0., 0., 10., 10., last_bfactor]))
    ) + "END\n")
    calls = []

    def calculator(**config):
        core = SimpleNamespace(
            selection_indices=[0, 1], hess_cutoff=config["hess_cutoff"],
            movable_cutoff=config["movable_cutoff"],
            use_bfactor_layers=config["use_bfactor_layers"],
            _original_input_pdb=str(source),
            _explicit_hess_mm_atoms=config.get("hess_mm_atoms"),
            _explicit_movable_mm_atoms=config.get("movable_mm_atoms"),
            _explicit_frozen_mm_atoms=config.get("frozen_mm_atoms"),
            _virtual_site_indices=virtual_sites,
        )
        MLMMCore._compute_layer_indices(core, coords)
        covered = sorted(set(core.hess_indices) - set(config["freeze_atoms"]) - set(virtual_sites))
        core.hess_active_atoms = covered
        dofs = [3 * atom + axis for atom in covered for axis in range(3)]

        def hessian(_atoms, _positions):
            calls.append(len(covered))
            return {
                "energy": -1., "hessian": np.eye(len(dofs)) * 0.001,
                "within_partial_hessian": {"active_atoms": covered, "active_dofs": dofs},
            }

        return SimpleNamespace(core=core, get_hessian=hessian)

    monkeypatch.setattr(freq, "mlmm", calculator)
    output = tmp_path / "freq"
    result = CliRunner().invoke(cli, [
        "freq", "-i", str(source), "--parm", str(source), "-q", "0", "-m", "1",
        "--model-indices", "1,2", "--active-dof-mode", mode, "--hess-device", "cpu",
        "--max-write", "0", "--no-convert-files", "--out-json", "-o", str(output),
    ])
    assert result.exit_code == 0, result.output + repr(result.exception)
    payload = json.loads((output / "result.json").read_text())
    assert calls == [active_atoms]
    assert payload["rigid_projection"]["analysis_atom_count"] == active_atoms
    assert payload["n_modes"] == n_modes


def test_freq_round_trips_a_real_openmm_four_point_water_hessian(
    four_point_water_system, monkeypatch, tmp_path,
):
    import torch

    from mlmm.backends import mlmm_calc

    class ZeroHighLevel:
        def energy(self, atoms):
            return 0.0

        def eval(self, atoms, need_grad=True):
            return 0.0, np.zeros_like(atoms.positions), None

        def hessian_fd(self, atoms, freeze_model, *, dtype, device, **kwargs):
            return torch.zeros((len(atoms), 3, len(atoms), 3), dtype=dtype, device=device)

    monkeypatch.setattr(mlmm_calc, "_create_ml_backend", lambda *a, **kw: ZeroHighLevel())
    _, settings = four_point_water_system
    config = tmp_path / "config.yaml"
    config.write_text("calc:\n  mm_backend: openmm\n  mm_device: cpu\n  ml_device: cpu\n"
                      "  mm_threads: 1\n")
    args = [
        "freq", "-i", settings["input_pdb"], "--parm", settings["real_parm7"],
        "--model-pdb", settings["model_pdb"], "-q", "1", "-m", "1", "--no-detect-layer",
        "--hess-device", "cpu", "--max-write", "1", "--n-frames", "4", "--out-json",
        "--config", str(config),
    ]
    hess_file = tmp_path / "water.npy"

    def invoke(out, hess_flag):
        result = CliRunner().invoke(cli, [*args, hess_flag, str(hess_file), "-o", str(out)])
        assert result.exit_code == 0, result.output + repr(result.exception)
        return json.loads((out / "result.json").read_text())

    fresh = invoke(tmp_path / "fresh", "--dump-hess")
    from_file = invoke(tmp_path / "from_file", "--read-hess")
    assert np.load(hess_file).shape == (12, 12)
    assert fresh["rigid_projection"]["analysis_atom_count"] == 4
    assert fresh["rigid_projection"]["effective_rank"] == 6
    assert fresh["frequencies_cm"] == from_file["frequencies_cm"]
    assert fresh["thermochemistry"] == from_file["thermochemistry"]
    traj, pdb = fresh["files"]["mode_files"]
    assert "EPW" in (tmp_path / "fresh" / pdb).read_text()
    from ase.io import read

    frames = read(tmp_path / "fresh" / traj, index=":")
    assert len(frames) == 4
    assert frames[0].get_chemical_symbols()[-1] == "X"
    for frame in frames:
        np.testing.assert_array_equal(frame.positions[-1], frames[0].positions[-1])
