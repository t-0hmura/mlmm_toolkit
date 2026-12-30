"""CPU regressions for scan, path-search, frequency and optimizer workflows."""

import json
from itertools import product
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from pysisyphus.constants import ANG2BOHR
from pysisyphus.Geometry import Geometry
from pysisyphus.helpers import geom_loader

from mlmm.cli import cli
from mlmm.workflows import align_freeze, path_search, scan, scan2d, scan3d


class ConstantCalculator:
    freeze_atoms = []
    analytical_2d = False

    def get_energy(self, atoms, coords, **kwargs):
        return {"energy": -1.0}

    def get_forces(self, atoms, coords, **kwargs):
        return {"energy": -1.0, "forces": np.zeros(np.asarray(coords).size)}


def write_pdb(path, coords, symbols=None):
    symbols = symbols or ["C"] * len(coords)
    path.write_text("".join(
        f"HETATM{i:5d}  {symbol}{i:<2d} MOL A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {symbol:>2s}  \n"
        for i, ((x, y, z), symbol) in enumerate(zip(coords, symbols), 1)
    ) + "END\n")
    return path


def run_scan(tmp_path, monkeypatch, source, optimizer, *parameters, workflow=scan):
    monkeypatch.setattr(workflow, "mlmm", lambda **kwargs: ConstantCalculator())
    monkeypatch.setattr(workflow, "LBFGS" if workflow is scan else "_make_lbfgs", optimizer)
    output = tmp_path / "scan"
    result = CliRunner().invoke(cli, [
        workflow.__name__.split(".")[-1], "-i", str(source), "-q", "0", "-m", "1",
        "--parm", str(source), "--model-indices", f"1-{len(geom_loader(source).atoms)}",
        "--no-detect-layer", "--no-convert-files", "--out-json", "-o", str(output), *parameters,
    ])
    assert (output / "result.json").is_file(), result.output + repr(result.exception)
    return result, json.loads((output / "result.json").read_text())


def test_bidirectional_scan_restores_cartesian_geometry(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "peroxide.pdb", [
        (-0.93, 0.10, 0.0), (-0.38, 0.0, 0.0),
        (1.07, 0.0, 0.0), (1.40, 0.78, 0.45),
    ], ["H", "O", "O", "H"])
    starts = []

    def optimizer(geom, *args, **kwargs):
        starts.append(geom.cart_coords.copy())
        # Move away from the initial structure during the first leg.
        def run():
            coords = geom.coords3d.copy()
            coords[3] += [0.02, -0.08, 0.04]
            geom.cart_coords = coords.ravel()
        return SimpleNamespace(run=run, is_converged=True)

    config = tmp_path / "scan.yaml"
    config.write_text("geom:\n  coord_type: dlc\n")
    result, _ = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(2,3,1.35,1.55)]", "--max-step-size", "0.2",
        "--config", str(config), "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert len(starts) == 2
    np.testing.assert_allclose(starts[1], starts[0], atol=1e-10)


def test_alignment_does_not_move_past_nearby_anchor(tmp_path, monkeypatch):
    ref = Geometry(["C"] * 3, np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]) * ANG2BOHR,
                   freeze_atoms=[0, 1])
    displaced = ref.coords3d.copy()
    displaced[:2, 0] += np.array([0.03, 0.35]) * ANG2BOHR
    mobile = Geometry(ref.atoms, displaced, freeze_atoms=[0, 1])
    samples = []
    monkeypatch.setattr(align_freeze, "_attach_calc_if_needed", lambda *a, **k: None)
    monkeypatch.setattr(align_freeze, "_alignment_lbfgs", lambda geom, *_: SimpleNamespace(
        run=lambda: samples.append(geom.coords3d.copy()), is_converged=True,
    ))
    result = align_freeze.scan_freeze_atoms_toward_target_inplace(
        ref, mobile, step_A=0.1, out_dir=tmp_path, verbose=False,
    )
    assert result["converged"]
    assert len(samples) >= 3
    np.testing.assert_allclose(np.asarray(samples)[:, 0, :], np.zeros((len(samples), 3)), atol=1e-12)


def test_bridge_keeps_shared_minima_in_segment_ranges(tmp_path, monkeypatch):
    def frame(x, tag=None):
        return SimpleNamespace(coords3d=np.array([[x, 0., 0.]]), mep_seg_tag=tag)

    left = [frame(0., "seg_001"), frame(1., "seg_001"), frame(2., "seg_001")]
    right = [frame(4., "seg_002"), frame(5., "seg_002"), frame(6., "seg_002")]
    bridge = SimpleNamespace(images=[left[-1], frame(3.), right[0]],
                             energies=[0., 1., 0.], hei_idx=1, is_converged=True)
    monkeypatch.setattr(path_search, "_maybe_bridge_segments", lambda *a, **k: bridge)
    reports = [path_search.SegmentReport(tag, 1., 0., "changed")
               for tag in ("seg_001", "seg_002")]
    images, energies = path_search._stitch_paths(
        [(left, [0., 1., 0.]), (right, [0., 1., 0.])],
        stitch_rmsd_thresh=1e-6, bridge_rmsd_thresh=1e-6,
        shared_calc=None, gs_cfg={}, stopt_cfg={}, out_dir=tmp_path,
        tag="pair", ref_pdb_path=None, segments_out=reports,
    )
    assert [im.coords3d[0, 0] for im in images] == list(range(7))
    assert len(images) == len(energies)
    indices = {report.tag: index for index, report in enumerate(reports, 1)}
    for image in images:
        image.mep_seg_index = indices[image.mep_seg_tag]
    ranges = path_search._frame_ranges_by_segment(images, indices)
    assert ranges[1]["frame_ranges"] == [[0, 3]]
    assert ranges[2]["frame_ranges"] == [[2, 5]]
    assert ranges[3]["frame_ranges"] == [[4, 7]]


def capture_volume(tmp_path, monkeypatch, axes, out_name):
    from plotly.graph_objects import Figure

    rows = [
        dict(i=i, j=j, k=k, d1_A=axes[0][i], d2_A=axes[1][j], d3_A=axes[2][k],
             energy_hartree=(i + j**2 + 2 * k) / 1000)
        for i, j, k in product(*(range(len(axis)) for axis in axes))
    ]
    csv = tmp_path / f"{out_name}.csv"
    pd.DataFrame(rows).to_csv(csv, index=False)
    figures = []
    monkeypatch.setattr(scan3d, "_VOLUME_GRID_N", 5)
    monkeypatch.setattr(Figure, "write_html", lambda self, *a, **k: figures.append(self))
    result = CliRunner().invoke(cli, [
        "scan3d", "--csv", str(csv), "-o", str(tmp_path / out_name), "--zmin", "0", "--zmax", "9",
    ])
    assert result.exit_code == 0, result.output + repr(result.exception)
    figure, = figures
    return figure


def test_scan3d_rbf_is_invariant_to_axis_units(tmp_path, monkeypatch):
    axes = ([1., 1.2, 1.4], [1., 2., 3.], [2., 2.5])
    figure = capture_volume(tmp_path, monkeypatch, axes, "reference")
    mixed = capture_volume(tmp_path, monkeypatch, (axes[0], [30., 60., 90.], axes[2]), "mixed")
    np.testing.assert_allclose(mixed.data[0].value, figure.data[0].value, atol=1e-9)


def test_scan3d_colorbar_colors_at_surface_energy(tmp_path, monkeypatch):
    figure = capture_volume(tmp_path, monkeypatch, ([1., 2.], [30., 60.], [3., 4.]), "colors")
    *surfaces, carrier = figure.data
    expected = {float(surface.isomin): surface.colorscale[0][1] for surface in surfaces}
    low, high = carrier.marker.color
    for energy, color in expected.items():
        position = (energy - low) / (high - low)
        assert any(np.isclose(stop, position) and entry == color
                   for stop, entry in carrier.marker.colorscale)


def test_scan2d_rbf_fit_and_evaluation_use_scaled_axes(tmp_path, monkeypatch):
    from plotly.graph_objects import Figure
    from mlmm.domain.scan_coordinates import coordinate_kind

    source = write_pdb(tmp_path / "grid.pdb", [
        (0., 0., 0.), (1., 0., 0.), (0., 3., 0.), (1., 3., 0.), (1., 4., 0.),
    ])
    seen = []
    original_rbf = scan2d.Rbf

    def record(first, second, energies, **kwargs):
        fitted = original_rbf(first, second, energies, **kwargs)
        def evaluate(x, y):
            seen.append((np.ptp(first), np.ptp(second), np.ptp(x), np.ptp(y)))
            return fitted(x, y)
        return evaluate

    def optimizer(geom, *args, **kwargs):
        def run():
            coords = geom.coords3d.copy()
            for restraint in getattr(geom.calculator, "_restraints", []):
                if coordinate_kind(restraint) == "distance":
                    i, j, value = restraint
                    coords[j] = coords[i] + [value * ANG2BOHR, 0., 0.]
                else:
                    i, j, k, value = restraint
                    radians = np.deg2rad(value)
                    coords[k] = coords[j] + np.array([-np.cos(radians), np.sin(radians), 0.]) * ANG2BOHR
            geom.cart_coords = coords.ravel()
        return SimpleNamespace(run=run, is_converged=True)

    monkeypatch.setattr(scan2d, "Rbf", record)
    monkeypatch.setattr(scan2d, "unbiased_energy_hartree", lambda geom, calc: float(geom.cart_coords @ geom.cart_coords) / 1000)
    monkeypatch.setattr(scan2d, "write_figure", lambda *a, **k: None)
    monkeypatch.setattr(Figure, "write_html", lambda *a, **k: None)
    config = tmp_path / "scan.yaml"
    config.write_text("geom:\n  coord_type: dlc\n")
    result, _ = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(1,2,1.0,1.2),(3,4,5,90,100)]",
        "--max-step-size", "0.2", "--max-angle-step-size", "10", "--no-preopt",
        workflow=scan2d,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert seen
    np.testing.assert_allclose(seen, [(1., 1., 1., 1.)], atol=1e-9)


def test_kink_limit_segment_does_not_extend_kink_run():
    reports = [
        path_search.SegmentReport("seg_001_kink", None, 0., "", kind="kink"),
        path_search.SegmentReport("seg_002_kinklimit", 1., 0., "", kind="seg"),
        path_search.SegmentReport("seg_003_kink", None, 0., "", kind="kink"),
    ]
    assert path_search._trailing_kink_count(reports) == 1


def test_scan_stage_convergence_includes_earlier_failed_steps(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "chain.pdb", [(0., 0., 0.), (1., 0., 0.)])
    outcomes = iter([False, True])

    def optimizer(*args, **kwargs):
        return SimpleNamespace(run=lambda: None, is_converged=next(outcomes))

    result, payload = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(1,2,1.3)]", "--max-step-size", "0.16", "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 1, result.output + repr(result.exception)
    assert payload["stage_outcomes"][0]["converged"] is False
    assert payload["stages"][0]["converged"] is False


def test_scan2d_failed_preopt_reference_uses_input_geometry(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "grid.pdb", [(0., 0., 0.), (1., 0., 0.),
                                               (0., 3., 0.), (1., 3., 0.)])
    def optimizer(geom, *args, prefix, **kwargs):
        def run():
            coords = geom.coords3d.copy()
            if prefix == "preopt":
                coords[1, 0] += 0.3 * ANG2BOHR
            else:
                for i, j, target in geom.calculator._restraints:
                    coords[j] = coords[i] + [target * ANG2BOHR, 0., 0.]
            geom.cart_coords = coords.ravel()
        return SimpleNamespace(run=run, is_converged=prefix != "preopt")

    run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(1,2,1.0,1.0),(3,4,1.0,1.0)]", "--preopt", workflow=scan2d,
    )
    table = pd.read_csv(tmp_path / "scan" / "surface.csv")
    reference = table.loc[table["i"] == -1].iloc[0]
    assert reference["d1_A"] == pytest.approx(1., abs=1e-6)


def test_opt_never_keeps_mm_relaxation_convergence_threshold(tmp_path, monkeypatch):
    from mlmm.core.defaults import OPT_BASE_KW
    from mlmm.workflows import opt
    from test_microiteration_cycle_carry import (
        _FakeCalc, _FakeGeom, _FakeMacroOptimizer, _install_common_fakes, _micro_active_partition,
    )

    seen = []

    class Micro:
        cur_cycle = 0
        is_stalled = False
        stop_reason = None

        def __init__(self, geom, *, thresh, **kwargs):
            seen.append(thresh)
            self.is_converged = thresh != "never"

        def run(self):
            pass

    _install_common_fakes(monkeypatch, opt, Micro)
    monkeypatch.setattr(opt, "RFOptimizer", _FakeMacroOptimizer)
    result = opt._run_microiter_opt(
        _FakeGeom(n_atoms=2), _FakeCalc(), calc_cfg={}, rfo_cfg={}, lbfgs_cfg={},
        opt_cfg={"max_cycles": 1, "thresh": "never"}, microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path, partition=_micro_active_partition(), dump=False,
    )
    assert seen and set(seen) == {OPT_BASE_KW["thresh"]}
    assert result["outcome"].macro.executed


def frequency_args(tmp_path):
    source = write_pdb(tmp_path / "hydrogen.pdb", [(0., 0., 0.), (0.8, 0., 0.)], ["H", "H"])
    return [
        "freq", "-i", str(source), "--parm", str(source), "-q", "0", "-m", "1",
        "--model-indices", "1-2", "--no-detect-layer", "--hess-device", "cpu",
        "--active-dof-mode", "all", "--out-json", "-o", str(tmp_path / "freq"),
    ]


def test_frequency_reports_original_calculator_error(tmp_path, monkeypatch):
    from mlmm.workflows import freq

    def fail(**kwargs):
        raise ValueError("calculator setup sentinel")

    monkeypatch.setattr(freq, "mlmm", fail)
    result = CliRunner().invoke(cli, frequency_args(tmp_path))
    assert result.exit_code != 0, result.output
    assert "calculator setup sentinel" in result.output
    assert "configured Hessian target" not in result.output


@pytest.mark.parametrize("amplitude", ["nan", "inf"])
def test_frequency_rejects_nonfinite_amplitude(tmp_path, amplitude):
    result = CliRunner().invoke(cli, [
        *frequency_args(tmp_path), "--amplitude-ang", amplitude, "--dry-run",
    ])
    assert result.exit_code == 2, result.output + repr(result.exception)
    assert "amplitude_ang" in result.output
    assert "finite" in result.output


def test_frequency_prunes_and_lists_mode_cif_files(tmp_path, monkeypatch):
    import torch
    from mlmm.workflows import freq

    args = frequency_args(tmp_path)
    output = tmp_path / "freq"
    output.mkdir()
    stale = output / "mode_0002_+100.00cm-1.cif"
    stale.write_text("stale\n")
    monkeypatch.setattr(freq, "mlmm", lambda **kwargs: SimpleNamespace(
        ml_indices=[0, 1], hess_mm_indices=[], movable_mm_indices=[], frozen_layer_indices=[],
    ))
    monkeypatch.setattr(freq, "_calc_full_hessian_torch",
                        lambda *a, **k: (torch.eye(6, dtype=torch.float64), -1.))
    def write_mode(geom, mode, out_trj, out_pdb, **kwargs):
        out_trj.write_text(geom.as_xyz())
        out_pdb.write_text("END\n")
        out_pdb.with_suffix(".cif").write_text("data_mode\n")
    monkeypatch.setattr(freq, "_write_mode_trj_and_pdb", write_mode)
    result = CliRunner().invoke(cli, [*args, "--max-write", "1"])
    assert result.exit_code == 0, result.output + repr(result.exception)
    payload = json.loads((output / "result.json").read_text())
    assert not stale.exists()
    cifs = {file.name for file in output.glob("mode_*.cif")}
    assert len(cifs) == 1
    assert cifs <= set(payload["files"]["mode_files"])


def test_tsopt_flatten_oom_restores_committed_xyz(tmp_path, monkeypatch):
    import torch
    from mlmm.workflows import tsopt
    from test_ts_workflow_regressions import setup_cli

    output, args, _, _ = setup_cli(tmp_path, monkeypatch, minimum=False, stationary=True)
    committed = []
    branch = []

    class Optimizer:
        cur_cycle = 0
        is_converged = True
        is_stalled = False

        def __init__(self, geom, **kwargs):
            self.geom = geom

        def run(self):
            (branch if committed else committed).append(self.geom.cart_coords.copy())
            (output / "final_geometry.xyz").write_text(self.geom.as_xyz())

    def displace(geom, *args, **kwargs):
        coords = geom.cart_coords.copy()
        coords[-1] += 0.4
        geom.cart_coords = coords
        return True

    def terminal_hessian(geom, config, device, **kwargs):
        if branch:
            raise torch.OutOfMemoryError("simulated terminal Hessian OOM")
        return torch.eye(6, dtype=torch.float64, device=device), -1.

    monkeypatch.setitem(tsopt.TSOPT_CLASS_MAP, "rsprfo", Optimizer)
    monkeypatch.setattr(tsopt, "_calc_full_hessian_torch",
                        lambda *a, **k: torch.eye(6, dtype=torch.float64))
    monkeypatch.setattr(tsopt, "_freq_calc_full_hessian_torch", terminal_hessian)
    monkeypatch.setattr(tsopt, "_modes_from_Hact_embedded",
                        lambda *a, **k: (np.array([-300., -100.]), torch.eye(2, 6)))
    monkeypatch.setattr(tsopt, "_flatten_once_with_modes_for_geom", displace)
    result = CliRunner().invoke(cli, ["tsopt", *args, "--opt-mode", "hess", "--flatten"])
    assert "CUDA OOM during final frequency analysis" in result.output, result.output + repr(result.exception)
    assert len(committed) == len(branch) == 1
    assert not np.allclose(committed[0], branch[0])
    final = geom_loader(output / "final_geometry.xyz").cart_coords
    np.testing.assert_allclose(final, committed[0], atol=1e-7)
