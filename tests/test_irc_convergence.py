"""IRC branches end at the minimum: tests on a three-atom model surface.

The surface is a LEPS potential for A + BC -> AB + C with a bend term. Its
saddle point lies on the x axis; one side falls by about 31 kcal/mol to AB + C
and the other by about 0.6 kcal/mol along a flat valley to A + BC.
"""

from types import SimpleNamespace

import numpy as np
import pytest
import torch

from pysisyphus.Geometry import Geometry
from pysisyphus.irc import _krylov
from pysisyphus.irc.EulerPC import CorrectorError, EulerPC
from pysisyphus.irc.IRC import IRC

KCAL = 627.5
SADDLE = np.array([0.0, 0.0, 0.0, 5.3993431093814745, 0.0, 0.0, 7.814687444929947, 0.0, 0.0])


def _energy(x):
    """Energy in hartree of nine Cartesian coordinates in bohr."""
    a, b, c = x[:3], x[3:6], x[6:9]
    ab, bc, ac = (torch.linalg.norm(v) for v in (b - a, c - b, c - a))
    coulomb, exchange = [], []
    # Morse depth (eV), exponent and bond length of AB, BC and AC.
    for r, depth, beta, r0 in (
        (ab, 6.12, 1.17, 1.733), (bc, 4.75, 1.03, 1.401), (ac, 6.12, 1.17, 1.733),
    ):
        decay = torch.exp(-beta * (r / 1.7 - r0))
        singlet = depth / 27.2114 * (decay**2 - 2.0 * decay)
        triplet = 0.5 * depth / 27.2114 * (decay**2 + 2.0 * decay) * (1 - 0.17) / (1 + 0.17)
        coulomb.append(0.5 * (singlet + triplet))
        exchange.append(0.5 * (singlet - triplet))
    j1, j2, j3 = exchange
    leps = sum(coulomb) - torch.sqrt(0.5 * ((j1 - j2) ** 2 + (j2 - j3) ** 2 + (j1 - j3) ** 2))
    return leps + 0.02 * (1.0 - torch.dot(b - a, c - b) / (ab * bc))


class _Reaction:
    """The model reaction plus uncoupled atoms, each at its own minimum."""

    def __init__(self, rest):
        self.rest = rest

    def get_forces(self, atoms, coords):
        x = torch.tensor(coords[:9], dtype=torch.float64, requires_grad=True)
        energy = _energy(x)
        gradient, = torch.autograd.grad(energy, x)
        shift = coords[9:] - self.rest
        return {
            "energy": energy.item() + 0.05 * shift @ shift,
            "forces": -np.concatenate((gradient.numpy(), 0.1 * shift)),
        }

    get_energy = get_forces

    def get_hessian(self, atoms, coords):
        block = torch.autograd.functional.hessian(
            _energy, torch.tensor(coords[:9], dtype=torch.float64)
        )
        hessian = 0.1 * torch.eye(len(coords), dtype=torch.float64)
        hessian[:9, :9] = 0.5 * (block + block.T)
        return {**self.get_forces(atoms, coords), "hessian": hessian}


def _run(tmp_path, atoms, n_rest=0, **kwargs):
    rest = 60.0 + 25.0 * np.random.default_rng(0).normal(size=3 * n_rest)
    geometry = Geometry(
        tuple(atoms) + ("C",) * n_rest, np.concatenate((SADDLE, rest)), coord_type="cart"
    )
    geometry.set_calculator(_Reaction(rest))
    irc = EulerPC(geometry, out_dir=tmp_path, **kwargs)
    irc.run()
    return irc


def _branch(irc, direction):
    """Frames, energy relative to the TS and last gradient of one branch."""
    end = 0 if direction == "forward" else -1
    energies = getattr(irc, f"{direction}_energies")
    return SimpleNamespace(
        frames=len(energies),
        drop=KCAL * (energies[end] - irc.ts_energy),
        gradient=np.asarray(getattr(irc, f"{direction}_gradients")[end]),
        converged=getattr(irc, f"{direction}_is_converged"),
        stop_reason=getattr(irc, f"{direction}_integration_stop_reason"),
        energy_converged=getattr(irc, f"{direction}_energy_converged"),
    )


def _downhill(irc):
    """The branch that falls to AB + C; the sign of the mode is arbitrary."""
    return min((_branch(irc, d) for d in ("forward", "backward")), key=lambda b: b.drop)


def _valley(irc):
    """The branch along the flat valley to A + BC."""
    return max((_branch(irc, d) for d in ("forward", "backward")), key=lambda b: b.drop)


# ---- gradient criterion ----


def _gradient_probe(gradient, active):
    irc = IRC.__new__(IRC)
    irc.never_stop = False
    irc.past_inflection = True
    irc.rms_grad_thresh = 1.0e-3
    irc._act_dofs = np.asarray(active)
    irc.geometry = SimpleNamespace(gradient=np.asarray(gradient, dtype=float))
    return irc


def test_atoms_at_rest_do_not_hide_a_large_gradient_component() -> None:
    gradient = np.zeros(3000)
    gradient[0] = 0.038
    irc = _gradient_probe(gradient, np.arange(3000))
    assert irc.active_rms_gradient() < irc.rms_grad_thresh
    assert not irc._gradient_converged(irc.active_rms_gradient())

    irc.geometry.gradient[0] = 2.9e-3
    assert irc._gradient_converged(irc.active_rms_gradient())
    # Forces on atoms outside the integration do not count.
    irc = _gradient_probe([1e-4] * 9 + [0.5] * 3, np.arange(9))
    assert irc._gradient_converged(irc.active_rms_gradient())


def test_largest_component_never_decides_for_three_atoms() -> None:
    """Of nine components, none exceeds three times their RMS."""
    irc = _gradient_probe([3.0e-3 - 1e-12] + [0.0] * 8, np.arange(9))
    assert irc.active_rms_gradient() == pytest.approx(irc.rms_grad_thresh)
    assert irc._gradient_converged(irc.active_rms_gradient())


def test_both_gradient_thresholds_are_reported(capsys) -> None:
    irc = _gradient_probe(np.zeros(9), np.arange(9))
    irc.hard_rms_grad_thresh = None
    irc.energy_thresh = 1.0e-6
    irc.report_conv_thresholds()
    output = capsys.readouterr().out
    assert "rms(|gradient|) <= 0.001000" in output
    assert "max(|gradient|) <= 0.003000" in output


@pytest.mark.parametrize("n_rest", [30, 300])
def test_atoms_at_rest_do_not_shorten_the_path(tmp_path, n_rest) -> None:
    branch = _downhill(_run(tmp_path, "OHO", n_rest))
    assert branch.converged
    assert np.abs(branch.gradient).max() <= 3.0e-3
    # The three atoms alone end at -30.93 kcal/mol.
    assert branch.drop == pytest.approx(-30.4, abs=0.1)


@pytest.mark.parametrize("atoms, frames, drop", [("OHO", 27, -30.927), ("CHN", 27, -30.904)])
def test_three_atom_path_keeps_its_end(tmp_path, atoms, frames, drop) -> None:
    branch = _downhill(_run(tmp_path, atoms))
    assert branch.converged
    assert branch.frames == frames
    assert branch.drop == pytest.approx(drop, abs=0.01)


# ---- predictor length ----


def _conv_fact(mw_gradient, masses):
    irc = IRC.__new__(IRC)
    irc.log = lambda *_: None
    irc._m_sqrt = np.sqrt(np.repeat(np.asarray(masses, dtype=float), 3))
    irc._act_dofs = np.arange(len(irc._m_sqrt))
    return irc.get_conv_fact(np.asarray(mw_gradient, dtype=float))


def test_predictor_microsteps_cover_twice_the_step_for_equal_masses() -> None:
    mw_gradient = [0.3, -0.1, 0.2, 0.0, 0.4, -0.5]
    assert _conv_fact(mw_gradient, [16.0, 16.0]) == pytest.approx(2 * 4.0)


def test_predictor_microsteps_keep_their_size_when_they_already_suffice() -> None:
    # Mostly hydrogen motion: the former factor |g|/|g_mw| is the larger one.
    mw_gradient, masses = [1.0, 0, 0, 1.0, 0, 0], [1.0, 100.0]
    former = np.linalg.norm([1.0, 10.0]) / np.linalg.norm([1.0, 1.0])
    assert _conv_fact(mw_gradient, masses) == pytest.approx(former)
    # The lower bound of two.
    assert _conv_fact([1.0, 0, 0, 0, 0, 0], masses) == pytest.approx(2.0)


@pytest.mark.parametrize(
    "atoms, drop",
    [
        ("CCC", -30.69),  # equal masses
        ("HCO", -31.07),  # the predicted path bends within a step
    ],
)
def test_predictor_does_not_end_a_falling_branch(tmp_path, atoms, drop) -> None:
    irc = _run(tmp_path, atoms)
    branch = _downhill(irc)
    assert branch.converged
    assert branch.stop_reason == ""
    assert branch.drop == pytest.approx(drop, abs=0.05)


def test_predictor_follows_a_flat_valley_for_equal_masses(tmp_path) -> None:
    branch = _valley(_run(tmp_path, "CCC"))
    assert branch.drop < -0.55
    assert np.abs(branch.gradient).max() <= 3.0e-3


class _DoubleWell:
    """One atom with a saddle point at x = 0 and minima of -0.25 at x = -1 and 1."""

    analytical_2d = True

    def get_forces(self, atoms, coords):
        x, y, z = coords
        bend = y - 0.2 * x**2
        energy = -0.5 * x**2 + 0.25 * x**4 + 0.5 * bend**2 + z**2
        return {"energy": energy, "forces": np.array([x - x**3 + 0.4 * x * bend, -bend, -2 * z])}

    get_energy = get_forces

    def get_hessian(self, atoms, coords):
        x, y, _ = coords
        xx = -1 + 3 * x**2 - 0.4 * (y - 0.2 * x**2) + (0.4 * x) ** 2
        hessian = torch.tensor([[xx, -0.4 * x, 0], [-0.4 * x, 1, 0], [0, 0, 2]], dtype=torch.float64)
        return {**self.get_forces(atoms, coords), "hessian": hessian}


@pytest.mark.parametrize("rms_grad_thresh", [1.0e-3, 0.0])
def test_short_predictor_ends_the_branch_at_the_minimum(tmp_path, rms_grad_thresh) -> None:
    """A quadratic model that ends within the step is no stop on the slope."""
    geometry = Geometry(("O",), np.zeros(3), coord_type="cart")
    geometry.set_calculator(_DoubleWell())
    irc = EulerPC(
        geometry, out_dir=tmp_path, displ="length", never_stop=True, rms_grad_thresh=rms_grad_thresh
    )
    irc.run()
    for direction in ("forward", "backward"):
        branch = _branch(irc, direction)
        assert branch.drop / KCAL == pytest.approx(-0.25, abs=1e-6)
        assert branch.stop_reason.startswith("Predictor integration exhausted")
        assert branch.frames < 20
        assert not branch.converged


# ---- corrector refinement ----


def _bare_corrector(n_dof, log=None):
    irc = EulerPC.__new__(EulerPC)
    irc._m_sqrt = np.ones(n_dof)
    irc._act_dofs = np.arange(n_dof)
    irc.log = (lambda *_: None) if log is None else log
    return irc


def test_corrector_refines_a_zigzag_across_a_stiff_direction(capsys) -> None:
    """A gentle slope along x with a stiff valley wall in y, as at an X-H stretch."""

    class StiffValley:
        @staticmethod
        def interpolate(coords, gradient=True):
            return 0.0, np.array([-3.0e-4, 0.6 * coords[1]])

    start = np.array([0.0, 2.0e-3])
    corrected = _bare_corrector(2).corrector_step(start, 0.1, StiffValley())
    assert np.linalg.norm(corrected - start) == pytest.approx(0.1, abs=1e-3)
    assert abs(corrected[1]) < 1.0e-3
    assert "oscillated" not in capsys.readouterr().out


def test_corrector_keeps_the_reversal_point_when_finer_levels_fail(capsys) -> None:
    """After a reversal, a finer level that runs out of microsteps does not raise."""

    class ReversesThenCircles:
        calls = 0

        def interpolate(self, coords, gradient=True):
            self.calls += 1
            if self.calls <= 2:
                return 0.0, np.array([-1.0 if self.calls == 1 else 1.0, 0.0])
            angle = 0.5 * np.pi * self.calls
            return 0.0, np.array([np.cos(angle), np.sin(angle)])

    corrected = _bare_corrector(2).corrector_step(np.zeros(2), 0.1, ReversesThenCircles())
    np.testing.assert_allclose(corrected, [0.1 / 19, 0.0])
    assert "oscillated at level 0" in capsys.readouterr().out


def test_corrector_keeps_the_reversal_point_when_a_finer_level_meets_a_zero_gradient(capsys) -> None:
    """A finer level can land on the minimum that the coarser one stepped over."""

    class ReversesThenFlat:
        calls = 0

        def interpolate(self, coords, gradient=True):
            self.calls += 1
            return 0.0, np.array([{1: -1.0, 2: 1.0}.get(self.calls, 0.0), 0.0])

    corrected = _bare_corrector(2).corrector_step(np.zeros(2), 0.1, ReversesThenFlat())
    np.testing.assert_allclose(corrected, [0.1 / 19, 0.0])
    assert "oscillated at level 0" in capsys.readouterr().out


def test_corrector_reports_a_zero_gradient_without_a_reversal() -> None:
    class Flat:
        @staticmethod
        def interpolate(coords, gradient=True):
            return 0.0, np.zeros(2)

    with pytest.raises(CorrectorError, match="zero or non-finite gradient at level 0"):
        _bare_corrector(2).corrector_step(np.zeros(2), 0.1, Flat())


@pytest.mark.parametrize("short", [True, False])
def test_failed_corrector_ends_the_branch_only_after_a_short_predictor(tmp_path, monkeypatch, short) -> None:
    def predictor(self, coords, gradient, *_):
        step = -gradient / np.linalg.norm(gradient) * self.step_length
        return coords + (0.5 if short else 10.0) * step, True, self.max_pred_steps - 1

    def corrector(*_, **__):
        raise CorrectorError("no path")

    monkeypatch.setattr(_krylov, "enabled", lambda: False)
    monkeypatch.setattr(EulerPC, "_euler_predictor", predictor)
    monkeypatch.setattr(EulerPC, "_mbs", corrector)
    if not short:
        with pytest.raises(CorrectorError, match="no path"):
            _run(tmp_path, "HCO", loose_cycles=0)
        return
    branch = _downhill(_run(tmp_path, "HCO", loose_cycles=0))
    assert branch.stop_reason.startswith("Predictor integration exhausted")
    assert not branch.converged


def test_corrector_follows_a_flat_valley_past_a_stiff_stretch(tmp_path) -> None:
    branch = _valley(_run(tmp_path, "OHO"))
    assert not branch.energy_converged
    assert branch.frames > 15
    assert branch.drop < -0.5
