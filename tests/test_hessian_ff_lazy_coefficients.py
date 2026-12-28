from pathlib import Path

import torch

from hessian_ff.forcefield import ForceFieldTorch
from hessian_ff.loaders import load_system
from hessian_ff.terms.nonbonded import NonbondedTerm


def test_native_fast_force_never_builds_pair_coefficients(monkeypatch):
    source = Path(__file__).parents[1] / "hessian_ff" / "tests/data/small/complex.parm7"
    system = load_system(source)
    # Use the complete coordinate vector of the bundled structure.
    from ase.io import read

    positions = torch.as_tensor(read(source.parent / "complex.pdb").positions,
                                dtype=system.charge.dtype)
    reference = ForceFieldTorch(system).nonbonded.energy_force(positions)
    calls = []
    build = NonbondedTerm._build_pair_params

    def counted(self, *args, **kwargs):
        calls.append(1)
        return build(self, *args, **kwargs)

    monkeypatch.setattr(NonbondedTerm, "_build_pair_params", counted)
    term = ForceFieldTorch(system).nonbonded
    actual = term.energy_force(positions)
    assert actual[0] == reference[0]
    assert torch.equal(actual[1], reference[1])
    assert not calls
    differentiable = positions.clone().requires_grad_()
    values = term(differentiable)
    assert torch.isfinite(values.coulomb)
    assert len(calls) == 2
    term(differentiable)
    assert len(calls) == 2
    restored = ForceFieldTorch(system).nonbonded
    restored.load_state_dict(term.state_dict())
    assert torch.equal(restored.energy_force(positions)[1], reference[1])
    assert len(calls) == 2


def test_coefficients_first_built_in_inference_mode_serve_autograd():
    source = Path(__file__).parents[1] / "hessian_ff" / "tests/data/small/complex.parm7"
    system = load_system(source)
    from ase.io import read

    positions = torch.as_tensor(read(source.parent / "complex.pdb").positions,
                                dtype=system.charge.dtype)
    term = ForceFieldTorch(system, nonbonded_cpu_fast=False).nonbonded
    with torch.inference_mode():
        expected = float(term(positions).coulomb)
    differentiable = positions.clone().requires_grad_()
    energy = term(differentiable).coulomb
    energy.backward()
    assert abs(float(energy) - expected) < 1e-9 * abs(expected)
    assert torch.isfinite(differentiable.grad).all()
