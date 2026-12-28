import re
import sys
import time
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest
import torch
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from mlmm.backends import mlmm_calc


@pytest.mark.parametrize(("task", "spin"), [("omol", 3), ("omat", 0)])
def test_uma_task_spin(task, spin):
    backend = mlmm_calc._UMABackend.__new__(mlmm_calc._UMABackend)
    backend.uma_task_name = task
    backend.model_charge, backend.model_mult, backend.precision = 0, 3, "fp32"
    backend._uma_max_neigh, backend._uma_radius = None, 6.0
    backend._AtomicData = SimpleNamespace(
        from_ase=lambda atoms, **kwargs: SimpleNamespace(spin=atoms.info["spin"])
    )
    assert backend._atomic_data(Atoms("He")).spin == spin


@pytest.mark.parametrize("name", ["small", "MEDIUM", "large"])
def test_mace_size_without_family_is_refused(monkeypatch, name):
    calculators = ModuleType("mace.calculators")
    calculators.MACECalculator = object
    for kind in ("mp", "off", "omol", "anicc"):
        setattr(calculators, f"mace_{kind}", lambda model=None, kind=kind, **kwargs: (kind, model))
    monkeypatch.setitem(sys.modules, "mace", ModuleType("mace"))
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)
    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)
    with pytest.raises(ValueError, match=f"off:{name.lower()}.*mp:{name.lower()}"):
        mlmm_calc._MACEBackend(mace_model=name, ml_device=torch.device("cpu"))
    for family in ("mp", "off"):
        backend = mlmm_calc._MACEBackend(mace_model=f"{family}:{name.lower()}", ml_device=torch.device("cpu"))
        assert backend._ase_calc == (family, name.lower())


class ForceWithEnergy(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self):
        super().__init__()
        self.calls = 0

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.calls += 1
        self.results["energy"] = 7.0
        if "forces" in properties:
            self.results["forces"] = np.full((len(atoms), 3), 2.0)


@pytest.mark.parametrize("embedded", [False, True])
def test_custom_force_request_reuses_energy(embedded):
    backend = mlmm_calc._CustomBackend.__new__(mlmm_calc._CustomBackend)
    ase_calc = backend._ase_calc = ForceWithEnergy()
    backend._device = torch.device("cpu")
    backend._model_charge, backend._model_mult = 0, 1
    if embedded:
        backend = mlmm_calc._EmbeddedCustomBackend(backend)
        backend._potential = SimpleNamespace(get_forces=lambda calc: np.zeros((0, 3)))
    energy, forces, _ = backend.eval(Atoms("He"))
    assert energy == 7.0
    np.testing.assert_array_equal(forces, [[2.0, 2.0, 2.0]])
    assert ase_calc.calls == 1


@pytest.mark.parametrize("hessian", [False, True])
def test_sp_single_reference_evaluation(monkeypatch, tmp_path, hessian):
    from click.testing import CliRunner
    from mlmm.workflows import sp
    from test_sp_ml_region_contract import _write_pdb

    calls = []
    forces = np.arange(1., 7.)

    class CalculatorStub:
        def get_energy(self, atoms, coords):
            calls.append("energy")
            return {"energy": 4.0}

        def get_forces(self, atoms, coords):
            calls.append("forces")
            return {"energy": 4.0, "forces": forces.copy()}

        def get_hessian(self, atoms, coords):
            calls.append("hessian")
            time.sleep(0.2)
            return {"energy": 4.0, "forces": forces.copy(), "hessian": np.eye(6)}

    monkeypatch.setattr(sp, "mlmm", lambda **kwargs: CalculatorStub())
    source = _write_pdb(tmp_path / "source.pdb", [0., 10.])
    parm = tmp_path / "real.parm7"
    parm.write_text("placeholder\n")
    out = tmp_path / "out"
    args = ["-i", str(source), "--parm", str(parm), "-q", "0", "-m", "1",
            "--out-dir", str(out)]
    result = CliRunner().invoke(sp.cli, [*args, "--hess"] if hessian else args)
    assert result.exit_code == 0, result.output
    assert "4.0000000000" in result.output
    np.testing.assert_array_equal(np.load(out / "forces.npy"), forces.reshape(-1, 3))
    if hessian:
        np.testing.assert_array_equal(np.load(out / "hessian.npy"), np.eye(6))
        assert float(re.search(r"Hessian \(.*\((\d+\.\d+) s\)", result.output)[1]) >= 0.2
    assert calls == (["hessian"] if hessian else ["forces"])


def test_uma_analytical_hessian_skips_frozen_rows(monkeypatch):
    from test_fairchem_device_ownership import _ScopePredictor, _scope_backend, _scope_model

    model, inner, head = _scope_model()
    backend = _scope_backend(_ScopePredictor(model, inner, head))
    backend._has_torch_model = True
    opaque = SimpleNamespace(pos=torch.tensor([[.2, .3, .4], [.5, .6, .7]], dtype=torch.float64,
                                              requires_grad=True))
    core = mlmm_calc.MLMMCore.__new__(mlmm_calc.MLMMCore)
    core._ml_backend = backend
    core.backend_name, core._ml_hessian_mode, core.H_dtype = "uma", "analytical", torch.float64
    backend.eval = lambda atoms, need_grad: (2., np.zeros((2, 3)), opaque)
    grad = torch.autograd.grad
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return grad(*args, **kwargs)

    monkeypatch.setattr(torch.autograd, "grad", counted)
    atoms = Atoms("H2")
    whole = core._eval_ml_high(atoms, [], need_forces=True, return_hessian=True).H.reshape(6, 6)
    baseline = len(calls)
    calls.clear()
    part = core._eval_ml_high(atoms, [1], need_forces=True, return_hessian=True).H.reshape(6, 6)
    torch.testing.assert_close(part[:3, :3], whole[:3, :3], rtol=0., atol=0.)
    assert len(calls) == baseline - 3


@pytest.mark.parametrize("periodic", [False, True])
def test_fp32_uma_hessian_uses_one_origin_for_the_stencil(periodic):
    from test_fairchem_device_ownership import _scope_backend

    seen = []

    def forces(atoms, **kwargs):
        coords = atoms.positions
        seen.append(coords.copy())
        model_coords = coords.astype(np.float32)
        relative = model_coords[1] - model_coords[0]
        return float(relative @ relative), np.stack((2 * relative, -2 * relative)), None

    backend = _scope_backend(None)
    backend.precision = "fp32"
    backend.eval = forces
    backend.parallel_predict = True
    expected = np.kron([[2., -2.], [-2., 2.]], np.eye(3))
    translated = np.array([[0., 0., 0.], [.25, .5, .75]]) + 117.
    atoms = Atoms("H2", positions=translated, pbc=periodic, cell=[10., 10., 10.])
    hessian = backend.hessian_fd(atoms, [], dtype=torch.float64).reshape(6, 6).numpy()
    np.testing.assert_array_equal(atoms.positions, translated)
    if periodic:
        assert np.min(seen) > 100.
    else:
        np.testing.assert_allclose(hessian, expected, atol=8e-5, rtol=0.)
        assert np.max(np.abs(seen)) < 1.
