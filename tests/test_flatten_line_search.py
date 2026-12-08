"""Flatten line search: helper, defaults, the opt/tsopt flatten helpers and YAML."""

import json
from types import SimpleNamespace

import numpy as np
import pytest
import torch
from click.testing import CliRunner

from pysisyphus.constants import BOHR2ANG
from pysisyphus.Geometry import Geometry
from mlmm.core import calc_eval, flatten_line_search
from mlmm.core.defaults import HESSIAN_DIMER_KW
from mlmm.io import hessian_cache
from mlmm.workflows import freq, opt, tsopt


# --- extend_along_mode -------------------------------------------------------


def test_extend_along_mode_stops_at_the_lowest_trial():
    # E(s) = -a s^2 + b s^4 along the mode (s in Å); minimum at s = sqrt(a / 2b).
    a, b = 1.0e-3, 4.0e-3
    u = np.zeros(6)
    u[0] = 1.0

    def energy_at(coords):
        s = coords[0] * BOHR2ANG
        return -a * s**2 + b * s**4

    e0 = energy_at(0.10 / BOHR2ANG * u)
    amp, e_best, trials = flatten_line_search.extend_along_mode(
        np.zeros(6), u, 0.10, e0, energy_at, max_amp_ang=0.5,
    )
    # sqrt(a / 2b) = 0.354 Å: 0.3 Å is the lowest grid point; 0.4 Å is higher.
    assert amp == pytest.approx(0.30)
    assert e_best == pytest.approx(energy_at(0.30 / BOHR2ANG * u))
    assert [round(t[0], 2) for t in trials] == [0.2, 0.3, 0.4]


def test_extend_along_mode_keeps_fixed_amplitude_when_energy_rises():
    u = np.zeros(3)
    u[1] = 1.0

    def energy_at(coords):
        s = coords[1] * BOHR2ANG
        return -1.0e-4 * s**2 + 1.0 * s**4

    e0 = energy_at(0.10 / BOHR2ANG * u)
    amp, e_best, trials = flatten_line_search.extend_along_mode(
        np.zeros(3), u, 0.10, e0, energy_at, max_amp_ang=0.5,
    )
    assert amp == pytest.approx(0.10)
    assert e_best == pytest.approx(e0)
    assert len(trials) == 1


def test_extend_along_mode_respects_maximum():
    u = np.array([1.0, 0.0, 0.0])

    def energy_at(coords):
        return -coords[0] ** 2

    amp, _e, trials = flatten_line_search.extend_along_mode(
        np.zeros(3), u, 0.10, energy_at(0.10 / BOHR2ANG * u), energy_at, max_amp_ang=0.3,
    )
    assert amp == pytest.approx(0.30)
    assert len(trials) == 2


# --- defaults ----------------------------------------------------------------


def test_line_search_is_on_by_default():
    assert HESSIAN_DIMER_KW["flatten_line_search"] is True
    assert HESSIAN_DIMER_KW["flatten_line_search_max_amp_ang"] == 0.5
    assert HESSIAN_DIMER_KW["flatten_amp_ang"] == 0.10
    assert flatten_line_search.LINE_SEARCH_STEP_ANG == 0.10
    assert flatten_line_search.LINE_SEARCH_MIN_GAIN_HA == 1.0e-6
    assert opt.OPT_FLATTEN_LINE_SEARCH is True
    assert opt.OPT_FLATTEN_LINE_SEARCH_MAX_AMP_ANG == 0.5
    assert tsopt.hessian_dimer_KW["flatten_line_search"] is True
    assert tsopt.hessian_dimer_KW["flatten_line_search_max_amp_ang"] == 0.5


# --- flatten helpers ---------------------------------------------------------

# Along the flattened mode E(s) = -a s^2 + b s^4 + c s (s in Å): the minimum
# side is s < 0 and the grid minimum is s = -0.3 Å (E(-0.4) is higher).
_A, _B, _C = 1.0e-3, 5.0e-3, 1.0e-6


def _mode_energy(s_ang: float) -> float:
    return -_A * s_ang**2 + _B * s_ang**4 + _C * s_ang


class _RecordingCalculator:
    """Energy along one Cartesian coordinate; records every evaluation."""

    def __init__(self, coord_index, log, built=None, **kwargs):
        self.coord_index = coord_index
        self.log = log
        if built is not None:
            built.append(dict(kwargs))

    def get_energy(self, atoms, coords):
        s = float(np.asarray(coords).reshape(-1)[self.coord_index]) * BOHR2ANG
        self.log.append(round(s, 6))
        return {"energy": _mode_energy(s)}


def _run_opt_flatten(**kwargs):
    geom = Geometry(["H", "H"], np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.4]))
    log = []
    modes = torch.zeros((1, 6), dtype=torch.float64)
    modes[0, 0] = 1.0
    did = opt._flatten_all_imag_modes_for_geom(
        geom, np.ones(2), {}, np.array([-100.0]), modes, 5.0, 0.10,
        calculator=_RecordingCalculator(0, log), **kwargs,
    )
    assert did is True
    return geom, log


def test_opt_flatten_line_search_extends_the_chosen_side():
    geom, log = _run_opt_flatten(line_search=True, line_search_max_amp_ang=0.5)
    assert log == [0.0, 0.1, -0.1, -0.2, -0.3, -0.4]
    assert geom.cart_coords[0] * BOHR2ANG == pytest.approx(-0.3)
    np.testing.assert_allclose(geom.cart_coords[1:], [0.0, 0.0, 0.0, 0.0, 1.4])


def test_opt_flatten_without_line_search_keeps_the_fixed_amplitude():
    # Off (and the helper default): the 0.8.0 flatten, three energies.
    for kwargs in ({"line_search": False}, {}):
        geom, log = _run_opt_flatten(**kwargs)
        assert log == [0.0, 0.1, -0.1]
        assert geom.cart_coords[0] * BOHR2ANG == pytest.approx(-0.1)


def _run_ts_flatten(monkeypatch, **kwargs):
    # Mode 0 is the TS mode (atom 0 x); mode 1 (atom 1 y) is flattened.
    log, built = [], []

    def make(**calc_kwargs):
        return _RecordingCalculator(4, log, built, **calc_kwargs)

    monkeypatch.setattr(calc_eval, "mlmm", make)
    monkeypatch.setattr(tsopt, "mlmm", make)
    geom = Geometry(["C", "H"], np.array([0.0, 0.0, 0.0, 2.0, 0.0, 0.0]))
    modes = torch.zeros((2, 6), dtype=torch.float64)
    modes[0, 0] = 1.0
    modes[1, 4] = 1.0
    did = tsopt._flatten_once_with_modes_for_geom(
        geom, np.array([12.011, 1.008]), {"out_hess_torch": True},
        np.array([-100.0, -40.0]), modes, 5.0, 0.10, 0.0, 1, 0,
        reference_mode=modes[0].numpy(), **kwargs,
    )
    assert did is True
    return geom, log, built


def test_ts_flatten_line_search_extends_with_one_extra_calculator(monkeypatch):
    geom, log, built = _run_ts_flatten(
        monkeypatch, line_search=True, line_search_max_amp_ang=0.5,
    )
    assert log == [0.0, 0.1, -0.1, -0.2, -0.3, -0.4]
    # Reference and +/- probes build their own calculators; the line search one.
    assert len(built) == 4
    assert all(kw["out_hess_torch"] is False for kw in built)
    assert geom.cart_coords[4] * BOHR2ANG == pytest.approx(-0.3)
    np.testing.assert_allclose(geom.cart_coords[[0, 1, 2, 3, 5]], [0.0, 0.0, 0.0, 2.0, 0.0])


def test_ts_flatten_without_line_search_keeps_the_fixed_amplitude(monkeypatch):
    for kwargs in ({"line_search": False}, {}):
        geom, log, built = _run_ts_flatten(monkeypatch, **kwargs)
        assert log == [0.0, 0.1, -0.1]
        assert len(built) == 3
        assert geom.cart_coords[4] * BOHR2ANG == pytest.approx(-0.1)


# --- tsopt CLI: defaults and YAML reach the flatten helper -------------------


@pytest.mark.parametrize(
    ("yaml_lines", "expected"),
    [
        ("", (True, 0.5)),
        ("  flatten_line_search: false\n", (False, 0.5)),
        ("  flatten_line_search_max_amp_ang: 0.3\n", (True, 0.3)),
    ],
    ids=["default", "yaml-off", "yaml-max"],
)
def test_tsopt_passes_the_line_search_setting(tmp_path, monkeypatch, yaml_lines, expected):
    center = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
                       [0., 0., 2.], [2., 2., 2.], [3., 1., 2.]]).ravel()
    reference = np.eye(center.size)[9]
    seen = []

    class QuadraticCalculator:
        def __init__(self, **kwargs):
            frozen = kwargs.get("freeze_atoms", [])
            self.active = [atom for atom in (3, 4, 5) if atom not in frozen]
            self.core = SimpleNamespace(
                ml_indices=[3, 5], hess_mm_indices=self.active,
                movable_mm_indices=[4], frozen_layer_indices=frozen,
                hess_active_atoms=self.active,
            )

        def evaluate(self, coords):
            coords = np.asarray(coords).reshape(-1)
            shift = coords[15] - center[15] > 0.1
            displacement = coords - center
            if shift:
                displacement[15] -= 0.2
            diagonal = np.full(coords.size, 0.1)
            diagonal[9] = -0.1
            if not shift:
                diagonal[15] = -0.2
            return {"energy": float(0.5 * np.dot(diagonal, displacement**2)),
                    "forces": -diagonal * displacement}, diagonal

        def get_forces(self, atoms, coords):
            return self.evaluate(coords)[0]

        get_energy = get_forces

        def get_hessian(self, atoms, coords):
            result, diagonal = self.evaluate(coords)
            result["hessian"] = torch.diag(torch.as_tensor(diagonal))
            return result

    def flatten(geom, *_args, **kwargs):
        seen.append((kwargs["line_search"], kwargs["line_search_max_amp_ang"]))
        coords = geom.cart_coords.copy()
        coords[15] += 0.2
        geom.cart_coords = coords
        return True

    def load_geometry(_path, **kwargs):
        coords = center.copy()
        coords[10] += 1.0e-5
        return Geometry(["H"] * 6, coords, **kwargs)

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(hessian_cache, "_cache", {})
    for module in (tsopt, freq, calc_eval):
        monkeypatch.setattr(module, "mlmm", QuadraticCalculator)
    monkeypatch.setattr(tsopt, "mlmm_mm_only", lambda _core, **kw: QuadraticCalculator(**kw))
    monkeypatch.setattr(tsopt, "_flatten_once_with_modes_for_geom", flatten)
    monkeypatch.setattr(tsopt, "_write_all_imag_modes", lambda *_a, **_k: 1)
    monkeypatch.setattr(tsopt, "geom_loader", load_geometry)
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ["H"] * 6)
    source, parm, ref, config = (tmp_path / name for name in (
        "input.pdb", "input.parm7", "reference.npy", "cpu.yaml",
    ))
    source.touch()
    parm.touch()
    np.save(ref, reference)
    config.write_text(
        "calc:\n  ml_device: cpu\nhessian_dimer:\n  device: cpu\n" + yaml_lines
    )
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.setattr(tsopt, "prepare_input_structure", lambda *_a: prepared)
    monkeypatch.setattr(tsopt, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(tsopt, "resolve_ml_layer_assignment", lambda **_k: (source, None))

    output = tmp_path / "ts"
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "--config", str(config), "--out-dir", str(output), "--opt-mode", "rsprfo",
        "--no-microiter", "--active-dof-mode", "all", "--freeze-atoms", "1,2,3",
        "--ref-mode", str(ref), "--flatten", "--max-cycles", "5",
        "--no-convert-files", "--no-dump", "--out-json", "--stop-plateau-window", "1",
    ])
    assert result.exit_code == 0, result.output
    assert json.loads((output / "result.json").read_text())["n_imaginary_modes"] == 1
    assert seen == [expected]


@pytest.mark.parametrize("line_search", [True, False], ids=["default", "yaml-off"])
def test_tsopt_flatten_runs_the_line_search_end_to_end(tmp_path, monkeypatch, line_search):
    # Extra mode: a double well a (y^2 - W^2)^2 with minima at y = +/-0.30 Å, so
    # the line search extends the 0.10 Å probe to 0.30 Å; the TS mode is atom 3 x.
    center = np.array([
        [0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [0., 0., 2.], [2., 2., 2.],
    ]).ravel()
    first, extra = 9, 12
    well = 0.30 / BOHR2ANG
    a = 0.2 / (4.0 * well**2)

    def evaluate(coords):
        dx = np.asarray(coords).reshape(-1) - center
        diagonal = np.linspace(0.1, 0.3, dx.size)
        diagonal[first] = -0.3
        y = dx[extra]
        energy = 0.5 * np.dot(diagonal, dx**2) - 0.5 * diagonal[extra] * y**2
        energy += a * (y**2 - well**2) ** 2
        gradient = diagonal * dx
        gradient[extra] = 4.0 * a * y * (y**2 - well**2)
        diagonal = diagonal.copy()
        diagonal[extra] = 4.0 * a * (3.0 * y**2 - well**2)
        return {"energy": float(energy), "forces": -gradient}, diagonal

    class AnalyticCalculator:
        core = SimpleNamespace(
            ml_indices=[3, 4], hess_mm_indices=[], movable_mm_indices=[],
            frozen_layer_indices=[0, 1, 2], hess_active_atoms=[3, 4],
        )

        def __init__(self, **kwargs):
            pass

        def get_energy(self, atoms, coords):
            return {"energy": evaluate(coords)[0]["energy"]}

        def get_forces(self, atoms, coords):
            return evaluate(coords)[0]

        def get_hessian(self, atoms, coords):
            result, diagonal = evaluate(coords)
            return {**result, "hessian": torch.diag(torch.as_tensor(diagonal))}

    def load_geometry(_path, **kwargs):
        initial = center.copy()
        initial[10] += 1.0e-5
        return Geometry(["H"] * 5, initial, **kwargs)

    final = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(hessian_cache, "_cache", {})
    for module in (tsopt, freq, calc_eval):
        monkeypatch.setattr(module, "mlmm", AnalyticCalculator)
    monkeypatch.setattr(tsopt, "geom_loader", load_geometry)
    monkeypatch.setattr(
        tsopt, "_write_all_imag_modes",
        lambda geom, *_a, **_k: final.append(geom.cart_coords.copy()) or 1,
    )
    monkeypatch.setattr(tsopt, "read_structure_atoms", lambda _path: ["H"] * 5)
    source, parm, config = (tmp_path / n for n in ("input.pdb", "input.parm7", "ts.yaml"))
    source.touch()
    parm.touch()
    config.write_text(
        "calc:\n  ml_device: cpu\nhessian_dimer:\n  device: cpu\n  thresh_loose: baker\n"
        + ("" if line_search else "  flatten_line_search: false\n")
    )
    prepared = SimpleNamespace(original_path=source, source_path=source,
                               geom_path=source, cleanup=lambda: None)
    monkeypatch.setattr(tsopt, "prepare_input_structure", lambda *_a: prepared)
    monkeypatch.setattr(tsopt, "resolve_charge_spin_or_raise", lambda *_a, **_k: (0, 1))
    monkeypatch.setattr(tsopt, "resolve_ml_layer_assignment", lambda **_k: (source, None))
    output = tmp_path / "ts"
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
        "--config", str(config), "--out-dir", str(output), "--opt-mode", "rsprfo",
        "--no-microiter", "--active-dof-mode", "all", "--freeze-atoms", "1,2,3",
        "--flatten", "--max-cycles", "30", "--no-convert-files", "--no-dump", "--out-json",
        "--stop-plateau-window", "1",
    ])
    assert result.exit_code == 0, result.output
    report = json.loads((output / "result.json").read_text())
    assert report["n_imaginary_modes"] == 1
    assert "[Imaginary modes] n=2" in result.output
    assert "[Flatten] mode=" in result.output
    if line_search:
        assert "[Flatten] line search mode=" in result.output
        assert "amp=0.30 Å" in result.output
    else:
        assert "line search" not in result.output
    assert abs(final[-1][extra] - center[extra]) == pytest.approx(well, abs=1.0e-3)
