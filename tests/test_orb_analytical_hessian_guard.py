"""Regression coverage for Orb's saved-tensor mutation during double backward."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

torch = pytest.importorskip("torch")

from mlmm.backends.mlmm_calc import (  # noqa: E402
    _OrbBackend,
    _autograd_hessian_with_mutation_guard,
)


def _mutating_energy(coords):
    intermediate = coords.clone()
    energy = (intermediate**2).sum()
    # Mutate a value that PowBackward saved.  This reproduces the same autograd
    # version-counter failure class seen in Orb message passing.
    intermediate.sin_()
    return energy


def test_orb_hessian_wraps_forward_and_backward_in_mutation_guard() -> None:
    coords = torch.tensor([1.0, 2.0], requires_grad=True)

    with pytest.raises(RuntimeError, match="modified by an inplace operation"):
        torch.autograd.functional.hessian(
            _mutating_energy,
            coords,
            vectorize=False,
            create_graph=False,
        )

    hessian = _autograd_hessian_with_mutation_guard(_mutating_energy, coords)
    torch.testing.assert_close(hessian, 2.0 * torch.eye(2))


@pytest.mark.parametrize("output_key", ["free_energy", None], ids=["mapping", "tensor"])
@pytest.mark.parametrize("energy_kind", ["detached", "linear", "quadratic"])
def test_orb_analytical_hessian_requires_energy_graph(energy_kind, output_key):
    class OrbModel(torch.nn.Module):
        def predict(self, graph):
            positions = graph.node_features["positions"]
            if energy_kind == "linear":
                energy = positions.sum()
            else:
                energy = positions.square().sum()
            if energy_kind == "detached":
                energy = energy.detach()
            return energy if output_key is None else {output_key: energy}

    def from_ase_atoms(*, atoms, device):
        positions = torch.tensor(atoms.positions, dtype=torch.float64, device=device)
        return SimpleNamespace(node_features={"positions": positions})

    model = OrbModel().eval()
    adapter = SimpleNamespace(from_ase_atoms=from_ase_atoms)
    from ase import Atoms

    backend = object.__new__(_OrbBackend)
    backend._device = torch.device("cpu")
    backend._model_charge = 0
    backend._model_mult = 1
    backend._model_obj = model
    backend._adapter = adapter
    atoms = Atoms("H", positions=[[0.2, 0.3, 0.4]])

    def compute_hessian():
        return backend.hessian_analytical(atoms, len(atoms), dtype=torch.float64)

    if energy_kind == "detached":
        with pytest.raises(RuntimeError, match="no autograd graph.*--hessian-calc-mode FiniteDifference"):
            compute_hessian()
    else:
        expected = torch.zeros((3, 3), dtype=torch.float64)
        if energy_kind == "quadratic":
            expected += 2.0 * torch.eye(3, dtype=torch.float64)
        torch.testing.assert_close(compute_hessian().reshape(3, 3), expected)

    assert not model.training
