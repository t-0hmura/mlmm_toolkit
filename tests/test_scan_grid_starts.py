"""CPU regressions for scan ordering, starting structures, and ranges."""

import math
from types import SimpleNamespace

import numpy as np
import pytest
from click.testing import CliRunner

from mlmm.cli import cli
from mlmm.domain.scan_coordinates import coordinate_value
from mlmm.workflows import scan, scan2d, scan3d
from pysisyphus.constants import ANG2BOHR


class ConstantCalculator:
    freeze_atoms = []
    analytical_2d = False

    def get_energy(self, atoms, coords, **kwargs):
        return {"energy": -1.0}


def _endpoint(angle, *, dihedral=False):
    theta = math.radians(angle)
    if dihedral:
        return np.array([-math.cos(theta), 0.0, math.sin(theta)])
    return np.array([-math.cos(theta), math.sin(theta), 0.0])


def _run(tmp_path, monkeypatch, workflow, spec, *options, angle=100.0, offset=False, outer_d2_shift=0.0):
    coords = np.array([
        [0., 0., 0.], [2.1, 0., 0.], [6., 0., 0.], [7., 0., 0.],
        [7., 1., 0.], [0., 0., 0.], [0., 5., 0.], [1., 5., 0.],
    ])
    coords[5] = coords[4] + _endpoint(angle, dihedral=True)
    source = tmp_path / "input.pdb"
    source.write_text("".join(
        f"HETATM{i:5d}  C{i}  LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}"
        "  1.00  0.00           C\n"
        for i, (x, y, z) in enumerate(coords, 1)
    ) + "END\n")

    calls = []

    def make_optimizer(geom, *args, **kwargs):
        def run():
            restraints = geom.calculator._restraints
            calls.append((
                tuple(entry[-1] for entry in restraints),
                tuple(coordinate_value(geom.coords3d, entry) for entry in restraints),
            ))
            new_coords = geom.coords3d.copy() / ANG2BOHR
            for *atoms, target in restraints:
                if len(atoms) == 2:
                    adjustment = 0.0
                    if offset and atoms == [0, 1]:
                        adjustment = -0.01 if len(restraints) == 1 else 0.01
                    new_coords[atoms[1]] = new_coords[atoms[0]] + [target + adjustment, 0., 0.]
                elif len(atoms) == 3:
                    adjustment = 0.5 if offset else 0.0
                    new_coords[atoms[-1]] = new_coords[atoms[1]] + _endpoint(target + adjustment)
                else:
                    new_coords[atoms[-1]] = new_coords[atoms[-2]] + _endpoint(target, dihedral=True)
            if workflow is scan2d and len(restraints) == 1:
                new_coords[7, 0] += outer_d2_shift
            geom.coords3d = new_coords * ANG2BOHR

        return SimpleNamespace(run=run, is_converged=True)

    monkeypatch.setattr(workflow, "mlmm", lambda **kwargs: ConstantCalculator())
    if workflow is scan:
        monkeypatch.setattr(scan, "LBFGS", make_optimizer)
        monkeypatch.setattr(scan, "_has_bond_change", lambda *args: (False, ""))
    else:
        monkeypatch.setattr(workflow, "_make_lbfgs", make_optimizer)
    out = tmp_path / "out"
    result = CliRunner().invoke(cli, [
        workflow.__name__.split(".")[-1], "-i", str(source), "-q", "0", "-m", "1",
        "--one-based", "--no-preopt", "--no-plot", "--no-convert-files",
        "--scan-lists", repr(spec), "--out-dir", str(out), *options,
        "--parm", str(source), "--model-indices", "1-8", "--no-detect-layer",
    ])
    return result, calls, out


@pytest.mark.parametrize("outer", [True, False])
def test_scan2d_seeds_from_nearest_earlier_row(tmp_path, monkeypatch, outer):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan2d, [(1, 2, 1., 3.), (7, 8, 1., 1.)],
        "--max-step-size", "0.5", offset=True, outer_d2_shift=1.0,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    target = (3.,) if outer else (3., 1.)
    sources = dict(calls)
    assert sources[target][0] == pytest.approx(2.49 if outer else 2.51, abs=2e-6)


def test_scan2d_later_row_starts_from_its_nearest_outer_relaxation(tmp_path, monkeypatch):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan2d, [(1, 2, 2., 2.5), (7, 8, 1., 1.)],
        "--max-step-size", "0.5", offset=True,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert dict(calls)[(2.5, 1.)] == pytest.approx((2.49, 1.), abs=2e-6)


def test_scan2d_measures_distance_in_grid_steps(tmp_path, monkeypatch):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan2d, [(1, 2, 2., 3.), (3, 4, 5, 100., 114.)],
        "--max-step-size", "0.5", "--max-angle-step-size", "10", offset=True,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert dict(calls)[(2.5, 107.)] == pytest.approx((2.51, 100.5), abs=2e-6)


@pytest.mark.parametrize("check_seed", [False, True])
def test_scan3d_uses_periodic_distances(tmp_path, monkeypatch, check_seed):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan3d, [(1, 2, 2., 2.), (7, 8, 1., 1.), (3, 4, 5, 6, 150., 500.)],
        "--max-dihedral-step-size", "30", angle=-178.,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    points = [(targets[2], start[2]) for targets, start in calls if len(targets) == 3]
    if check_seed:
        assert dict(points)[500.] == pytest.approx(150., abs=2e-6)
    else:
        assert points[0][0] == pytest.approx(150. + 350. / 12.)


@pytest.mark.parametrize(("start", "low", "high"), [(60., -180., 180.), (-60., 0., 360.), (90., -150., 150.)])
def test_scan_dihedral_range_follows_both_legs(tmp_path, monkeypatch, start, low, high):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan, [(3, 4, 5, 6, low, high)],
        "--max-dihedral-step-size", "40", "--no-endopt", angle=start,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    targets = [entry[0][0] for entry in calls]
    center = start if start >= low else start + 360.
    turn = targets.index(pytest.approx(low))
    assert np.all(np.diff([center, *targets[:turn + 1]]) < 0.0)
    assert np.all(np.diff([center, *targets[turn + 1:]]) > 0.0)
    assert targets[-1] == pytest.approx(high)


def test_single_dihedral_target_keeps_shortest_path(tmp_path, monkeypatch):
    result, calls, _ = _run(
        tmp_path, monkeypatch, scan, [(3, 4, 5, 6, -170.)],
        "--target-mode", "--max-dihedral-step-size", "10", "--no-endopt", angle=170.,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    targets = [entry[0][0] for entry in calls]
    assert 2 <= len(targets) <= 3
    assert 170. < targets[0] < 185.
    assert targets[-1] == pytest.approx(190.)

@pytest.mark.parametrize("high", [2.1, 2.3])
def test_bidirectional_trajectory_has_one_center_frame(tmp_path, monkeypatch, high):
    result, calls, out = _run(
        tmp_path, monkeypatch, scan, [(1, 2, 1.9, high)],
        "--max-step-size", "0.25", "--no-endopt",
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    lines = (out / "scan_trj.xyz").read_text().splitlines()
    frames = [float(lines[index].split()[1]) for index in range(3, len(lines), 10)]
    assert frames == pytest.approx([1.9, 2.1] if high == 2.1 else [1.9, 2.1, 2.3])
    assert len(frames) == len(calls) + 1
    assert lines[(frames.index(pytest.approx(2.1))) * 10 + 1] == "-1.000000000000"
