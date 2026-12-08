"""Exact vacuum ML Hessian reuse through microiteration and signed flattening."""

import json
from collections import Counter
from contextlib import contextmanager

import numpy as np
import parmed as pmd
import pytest
import torch
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from click.testing import CliRunner
from numpy.polynomial import Polynomial

from mlmm.backends import mlmm_calc
from mlmm.io import hessian_cache
from mlmm.workflows import tsopt


def test_microiteration_reuses_high_hessian_through_signed_flatten(tmp_path, monkeypatch):
    coords = np.array([[0., 0., 0.], [0., 2., 0.], [0., 0., 2.],
                       [2., 0., 0.], [3.5, 0., 0.], [2., 2., 0.]])
    structure = pmd.Structure()
    carbon = pmd.AtomType("C", 1, 12.011, 6)
    carbon.set_lj_params(0.1, 1.8)
    for index in range(6):
        atom = pmd.Atom(name=f"C{index}", type="C", mass=12.011, atomic_number=6)
        atom.atom_type = carbon
        structure.add_atom(atom, "MOL", index + 1)
    bond_type = pmd.BondType(100, 1.5)
    structure.bond_types.append(bond_type)
    structure.bonds.append(pmd.Bond(structure.atoms[3], structure.atoms[4], type=bond_type))
    structure.coordinates = coords
    pdb, parm, model = (tmp_path / name for name in ("input.pdb", "input.parm7", "model.pdb"))
    structure.save(str(pdb))
    pmd.amber.AmberParm.from_structure(structure).save(str(parm))
    structure[:4].save(str(model))

    phase = ""
    calls = []
    evaluations = []
    frequencies = []

    class CountingBackend(mlmm_calc._MLBackend):
        supports_analytical_hessian = False
        device = torch.device("cpu")

        def eval(self, atoms, need_grad):
            displacement = atoms.positions[3, 0] - coords[3, 0]
            force = np.zeros_like(atoms.positions)
            force[3, 0] = 8 * displacement
            return -4 * displacement**2, force, None

        def hessian_fd(self, atoms, freeze_model, *, eps_ang, dtype, device):
            calls.append((phase, atoms.positions.tobytes()))
            return super().hessian_fd(
                atoms, freeze_model, eps_ang=eps_ang, dtype=dtype, device=device
            )

        def hessian_analytical(self, opaque, n_atoms, *, dtype):
            raise AssertionError("expected finite differences")

    primary = np.zeros(18)
    primary[9] = 1.
    mixing = np.eye(18)
    # The extra negative mode mixes an ML and an MM coordinate. A 0.1 Å kick
    # takes either sign to a stationary point. The lower-energy side retains
    # two negative modes and the mirrored side retains one.
    mixing[10, [10, 15]] = 1 / np.sqrt(2)
    mixing[15, [10, 15]] = [1 / np.sqrt(2), -1 / np.sqrt(2)]
    s = Polynomial([0., 1.])
    slope = -s + s**3 - 2 * s**2 * (s**2 - 1) - 6 * s**2 * (s**2 - 1)**2
    potential, curvature = slope.integ(), slope.deriv()

    class ToyMM(Calculator):
        implemented_properties = ["energy", "forces"]
        device = "cpu"

        def __init__(self, **kwargs):
            super().__init__()

        def _pes(self, atoms):
            if len(atoms) == 4:
                return 0., np.zeros((4, 3)), np.zeros((12, 12))
            transformed = mixing @ (atoms.positions - coords).ravel()
            diagonal = np.full(18, 10.)
            diagonal[[9, 10]] = 0.
            gradient = diagonal * transformed
            amplitude = 0.1
            displaced = transformed[10] / amplitude
            energy = 0.5 * np.dot(gradient, transformed) + amplitude**2 * potential(displaced)
            gradient[10] = amplitude * slope(displaced)
            diagonal[10] = curvature(displaced)
            return energy, -(mixing.T @ gradient).reshape(6, 3), mixing.T @ np.diag(diagonal) @ mixing

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            energy, forces, _ = self._pes(atoms)
            self.results = {"energy": energy, "forces": forces}

        def analytical_hessian(self, atoms, *, dtype, return_partial_hessian, **kwargs):
            _, _, hessian = self._pes(atoms)
            if not return_partial_hessian:
                return hessian.astype(dtype), None
            frozen = {int(i) for c in atoms.constraints for i in c.get_indices()}
            active = np.array([i for i in range(len(atoms)) if i not in frozen])
            dofs = (active[:, None] * 3 + np.arange(3)).ravel()
            return hessian[np.ix_(dofs, dofs)].astype(dtype), active

    monkeypatch.setattr(mlmm_calc, "_create_ml_backend", lambda *a, **kw: CountingBackend())
    monkeypatch.setattr(mlmm_calc, "hessianffCalculator", ToyMM)
    monkeypatch.chdir(tmp_path)
    original_refresh = tsopt.TSOPT_CLASS_MAP["rsprfo"]._refresh_exact_saddle_model
    original_freq = tsopt._freq_calc_full_hessian_torch
    original_eval = mlmm_calc.MLMMCore._eval_ml_high
    original_modes = tsopt._modes_from_Hact_embedded

    @contextmanager
    def record_phase(name):
        nonlocal phase
        previous, phase = phase, name
        try:
            yield
        finally:
            phase = previous

    def record_refresh(self, *args, **kw):
        with record_phase("verify"):
            return original_refresh(self, *args, **kw)

    def record_freq(*args, **kw):
        with record_phase("seed" if args[1].get("hess_mm_atoms") == [4] else "analysis"):
            return original_freq(*args, **kw)

    def record_eval(core, atoms, frozen, **kw):
        result = original_eval(core, atoms, frozen, **kw)
        if kw["return_hessian"]:
            key = core._ml_high_hessian_key(atoms, frozen)
            evaluations.append((phase, key, result.H.numpy().tobytes()))
        return result

    def record_modes(*args, **kw):
        result = original_modes(*args, **kw)
        frequencies.append(result[0].tobytes())
        return result

    monkeypatch.setattr(tsopt.TSOPT_CLASS_MAP["rsprfo"], "_refresh_exact_saddle_model", record_refresh)
    monkeypatch.setattr(tsopt, "_freq_calc_full_hessian_torch", record_freq)
    monkeypatch.setattr(mlmm_calc.MLMMCore, "_eval_ml_high", record_eval)
    monkeypatch.setattr(tsopt, "_modes_from_Hact_embedded", record_modes)
    ref = tmp_path / "reference.npy"
    np.save(ref, primary)
    config = tmp_path / "cpu.yaml"
    # The toy surface is built for the fixed 0.1 Å kick and falls without bound
    # beyond it, so this cache test keeps the fixed-amplitude flatten.
    config.write_text(
        "calc:\n  ml_device: cpu\n  use_bfactor_layers: false\n"
        "hessian_dimer:\n  flatten_line_search: false\n"
    )
    def run_ts(label):
        calls.clear()
        evaluations.clear()
        frequencies.clear()
        monkeypatch.setattr(hessian_cache, "_cache", {})
        output = tmp_path / label
        result = CliRunner().invoke(tsopt.cli, [
            "-i", str(pdb), "--parm", str(parm), "--model-pdb", str(model), "-q", "1", "-m", "1",
            "--config", str(config), "--out-dir", str(output), "--opt-mode", "rsprfo",
            "--microiter", "--active-dof-mode", "all", "--flatten", "--ref-mode", str(ref),
            "--no-convert-files", "--no-dump", "--out-json", "--freeze-atoms", "1,2,3",
        ], catch_exceptions=False)
        assert result.exit_code == 0, result.output
        report = json.loads((output / "result.json").read_text())
        assert report["hessian_status"] == "completed"
        assert report["n_imaginary_modes"] == 1
        assert "[Imaginary modes:primary] n=2" in result.output
        assert "[Imaginary modes:alternate] n=1" in result.output
        assert "Signed-branch probe selected alternate" in result.output
        assert len(frequencies) == 3
        assert [phase for phase, _, _ in evaluations] == ["seed", "verify", "analysis"] * 3
        for seed, verify, analysis in zip(evaluations[::3], evaluations[1::3], evaluations[2::3]):
            # Deliberately omit only the backend object identity here.
            assert seed[1][1:] == verify[1][1:] == analysis[1][1:]
            assert seed[2] == verify[2] == analysis[2]
        return result.output, frequencies.copy(), [
            (phase, key[1:], hessian) for phase, key, hessian in evaluations
        ]

    with monkeypatch.context() as patch:
        patch.setattr(mlmm_calc.MLMMCore, "_can_cache_ml_high", lambda core: False)
        baseline_log, baseline_freq, baseline_evaluations = run_ts("uncached")
        assert set(Counter(positions for _, positions in calls).values()) == {3}
        assert len(calls) == 9
        assert "Reused cached high-level ML Hessian" not in baseline_log

    cache_log, cache_freq, cache_evaluations = run_ts("cached")
    assert cache_evaluations == baseline_evaluations
    assert cache_freq == baseline_freq
    assert [phase for phase, _ in calls] == ["seed", "seed", "seed"]
    assert len({positions for _, positions in calls}) == 3
    assert cache_log.count("[hessian] Reused cached high-level ML Hessian.") == 6


class _CountingBackend(mlmm_calc._MLBackend):
    supports_analytical_hessian = True
    device = torch.device("cpu")
    precision = "fp32"
    uma_task_name = "omol"
    model_charge = 0
    model_mult = 1

    def __init__(self):
        self.calls = []
        self.eval_calls = 0

    def eval(self, atoms, need_grad):
        self.eval_calls += 1
        return 0., np.zeros_like(atoms.positions), None

    def hessian_analytical(self, opaque, n_atoms, *, dtype):
        self.calls.append("analytical")
        return torch.ones((n_atoms, 3, n_atoms, 3), dtype=dtype)

    def hessian_fd(self, atoms, freeze_model, *, eps_ang, dtype, device):
        self.calls.append("fd")
        return torch.ones((len(atoms), 3, len(atoms), 3), dtype=dtype, device=device)


@pytest.fixture
def vacuum_hessian():
    core = mlmm_calc.MLMMCore.__new__(mlmm_calc.MLMMCore)
    core._ml_backend = _CountingBackend()
    core._ml_backend_settings = (("uma_model", "test-model"),)
    core._ml_high_hessian_cache = mlmm_calc._MLHighHessianCache()
    core.backend_name = "uma"
    core.model_charge = 0
    core.model_mult = 1
    core._ml_hessian_mode = "fd"
    core.H_dtype = torch.float64
    core.ml_device = torch.device("cpu")
    core.embedcharge = False
    core._embed_correction = None
    return core, Atoms("CH", positions=[[0., 0., 0.], [1., 0., 0.]])


def _evaluate(core, atoms, frozen=()):
    return core._eval_ml_high(atoms, frozen, need_forces=True, return_hessian=True).H


@pytest.mark.parametrize("target, field, value", [
    ("core", "_ml_backend_settings", (("uma_model", "different-model"),)),
    ("core", "backend_name", "orb"),
    ("core", "_ml_hessian_mode", "analytical"),
    ("core", "H_dtype", torch.float32),
    ("core", "ml_device", torch.device("cpu", 1)),
    ("core", "model_charge", 1),
    ("core", "model_mult", 2),
    ("backend", "precision", "fp64"),
    ("backend", "_orb_precision", "float32"),
    ("backend", "uma_task_name", "omat"),
    ("backend", "model_charge", -1),
    ("backend", "model_mult", 3),
    ("backend", "_model_charge", 1),
    ("backend", "_model_mult", 2),
    ("backend", "device", torch.device("cpu", 1)),
    ("module", "_ML_HESSIAN_FD_STEP_ANG", 0.002),
    ("atoms", "numbers", [7, 1]),
    ("atoms", "positions", [[0., 0., 0.], [np.nextafter(1., 2.), 0., 0.]]),
    ("atoms", "cell", [5., 5., 5.]),
    ("atoms", "pbc", [True, False, False]),
    ("frozen", "", (0,)),
    ("replacement", "", None),
])
def test_exact_key_change_recomputes_high_hessian(vacuum_hessian, monkeypatch, target, field, value):
    core, atoms = vacuum_hessian
    _evaluate(core, atoms)
    _evaluate(core, atoms)
    assert core._ml_backend.calls == ["fd"]
    assert core._ml_backend.eval_calls == 2

    frozen = ()
    if target == "replacement":
        core._ml_backend = _CountingBackend()
    elif target == "frozen":
        frozen = value
    else:
        owner = {"core": core, "backend": core._ml_backend, "module": mlmm_calc, "atoms": atoms}[target]
        monkeypatch.setattr(owner, field, value, raising=False)
    call_count = len(core._ml_backend.calls)
    _evaluate(core, atoms, frozen)
    _evaluate(core, atoms, frozen)
    assert len(core._ml_backend.calls) == call_count + 1
    assert core._ml_backend.calls[-1] == core._ml_hessian_mode


@pytest.mark.parametrize("embedding", ["embedcharge", "correction", "point-charges"])
def test_embedding_bypasses_high_hessian_cache(vacuum_hessian, embedding):
    core, atoms = vacuum_hessian
    if embedding == "point-charges":
        class PointChargeBackend(_CountingBackend):
            def set_embedding(self, coords, charges, indices):
                self.point_charges = charges

        core._ml_backend = PointChargeBackend()
        core._ml_backend.set_embedding([[2., 0., 0.]], [1.], [2])
    _evaluate(core, atoms)
    if embedding == "embedcharge":
        core.embedcharge = True
    elif embedding == "correction":
        core._embed_correction = object()
    _evaluate(core, atoms)
    _evaluate(core, atoms)
    assert core._ml_backend.calls == ["fd", "fd", "fd"]
    assert len(core._ml_high_hessian_cache.hessians) == (0 if embedding == "point-charges" else 1)


def test_high_hessian_cache_has_two_entries(vacuum_hessian):
    core, atoms = vacuum_hessian
    for position in (1., 2., 1., 3., 1., 2.):
        atoms.positions[1, 0] = position
        _evaluate(core, atoms)
    assert core._ml_backend.calls == ["fd"] * 4
    assert len(core._ml_high_hessian_cache.hessians) == 2


def test_returned_high_hessian_cannot_mutate_cache(vacuum_hessian):
    core, atoms = vacuum_hessian
    fresh = _evaluate(core, atoms)
    expected = fresh.clone()
    fresh.zero_()
    hit = _evaluate(core, atoms)
    assert torch.equal(hit, expected)
    hit.fill_(2.)
    assert torch.equal(_evaluate(core, atoms), expected)
    assert core._ml_backend.calls == ["fd"]
