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
from pysisyphus.irc.EulerPC import EulerPC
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
