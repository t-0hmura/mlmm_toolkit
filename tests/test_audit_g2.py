"""CPU regressions for ML/MM, the force-field Hessian, and DFT."""

import math
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest
import torch
from click import BadParameter
from click.testing import CliRunner

from mlmm.core.dft_settings import resolve_dft_settings


@pytest.fixture
def ions(tmp_path):
    pmd = pytest.importorskip("parmed")
    from parmed.amber import AmberParm

    structure = pmd.Structure()
    for ordinal, (name, z, mass, charge) in enumerate(
        [("LI", 3, 6.94, 1.0), ("CL", 17, 35.45, -1.0), ("NA", 11, 22.99, 1.0)], 1
    ):
        atom_type = pmd.AtomType(name, None, mass, z)
        atom_type.set_lj_params(0.05, 1.5)
        atom = pmd.Atom(name=name, type=name, charge=charge, mass=mass, atomic_number=z)
        atom.atom_type = atom_type
        structure.add_atom(atom, name, ordinal)
    structure.coordinates = np.array([[0, 0, 0], [4, 0, 0], [0, 5, 0]], dtype=float)
    pdb, parm7, model = (tmp_path / name for name in ("ions.pdb", "ions.parm7", "model.pdb"))
    structure.save(str(pdb))
    AmberParm.from_structure(structure).save(str(parm7))
    structure[":LI"].save(str(model))
    return dict(input_pdb=str(pdb), real_parm7=str(parm7), model_pdb=str(model))


@pytest.fixture
def core_factory(tmp_path, ions):
    pytest.importorskip("openmm")
    from mlmm.backends.mlmm_calc import MLMMCore

    custom = tmp_path / "calculator.py"
    custom.write_text(
        "import numpy as np\n"
        "from ase.calculators.calculator import Calculator, all_changes\n"
        "class Potential:\n"
        "    def set_positions(self, positions):\n"
        "        self.positions = positions\n"
        "    def get_forces(self, calculator):\n"
        "        return np.zeros_like(self.positions)\n"
        "class Harmonic(Calculator):\n"
        "    implemented_properties = ['energy', 'forces']\n"
        "    displacements = []\n"
        "    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):\n"
        "        super().calculate(atoms, properties, system_changes)\n"
        "        x = atoms.positions\n"
        "        self.displacements.append(x.copy())\n"
        "        self.results = {'energy': np.sum(x*x)/2, 'forces': -x}\n"
        "    def embed(self, charges):\n"
        "        return Potential()\n"
        "def get_calculator(**kwargs):\n"
        "    return Harmonic()\n"
    )
    vacuum = tmp_path / "vacuum.py"
    vacuum.write_text(custom.read_text().replace("def embed(", "def unused_embed("))
    cores = []

    def make(*, native_embedding=True, **overrides):
        args = dict(
            **ions, backend="custom", calc_file=str(custom if native_embedding else vacuum), model_charge=1,
            ml_device="cpu", mm_device="cpu", mm_backend="openmm", mm_threads=1,
            mm_hessian_mode="none", use_bfactor_layers=False,
            print_timing=False, print_vram=False,
        )
        core = MLMMCore(**{**args, **overrides})
        cores.append(core)
        return core

    yield make
    for core in cores:
        core.cleanup()


def test_read_only_parm7_is_writable_in_private_workspace(ions, core_factory):
    parm7 = Path(ions["real_parm7"])
    parm7.chmod(0o444)
    original = parm7.read_bytes()
    core = core_factory()
    assert Path(core.real_parm7).stat().st_mode & 0o200
    assert parm7.stat().st_mode & 0o777 == 0o444
    assert parm7.read_bytes() == original


def test_no_mm_hessian_does_not_subtract_mm_coulomb_curvature(core_factory):
    vacuum = core_factory()
    embedded = core_factory(embedcharge=True)
    positions = vacuum._atoms_real_tpl.positions
    h_vacuum = vacuum.compute(positions, return_hessian=True)["hessian"].numpy()
    h_embedded = embedded.compute(positions, return_hessian=True)["hessian"].numpy()
    np.testing.assert_allclose(h_embedded, h_vacuum, atol=1e-10)


def test_dft_core_forwards_embedding(core_factory):
    pytest.importorskip("pyscf")
    core = core_factory(
        backend="dft", embedcharge=True,
        dft_settings={"func_basis": "hf/sto-3g", "engine": "cpu"},
    )
    assert core._ml_backend.settings.embedcharge
    result = core.compute(core._atoms_real_tpl.positions, return_forces=True)
    assert np.isfinite(result["forces"]).all()


def test_frozen_mm_atoms_only_leaves_other_mm_atoms_in_hessian(core_factory):
    core = core_factory(frozen_mm_atoms=[1])
    result = core.compute(core._atoms_real_tpl.positions, return_hessian=True)
    assert result["hessian"].shape == (2, 3, 2, 3)
    assert core.hess_active_atoms == [0, 2]


def test_xtb_embedding_energy_is_in_components(core_factory, monkeypatch):
    core = core_factory(embedcharge=True, native_embedding=False)
    monkeypatch.setattr(core._embed_correction, "compute_correction", lambda **kwargs: (0.25, None, None))
    result = core.compute(core._atoms_real_tpl.positions)
    parts = result["energy_components"]
    assert parts["real_low"] + parts["model_high"] - parts["model_low"] == pytest.approx(result["energy"])


def test_custom_embedding_hessian_uses_configured_step(core_factory):
    core = core_factory(embedcharge=True, embedcharge_step=0.025)
    positions = core._atoms_real_tpl.positions
    core.compute(positions, return_hessian=True)
    custom = core._ml_backend._ase_calc
    assert max(np.abs(x - positions[:1]).max() for x in custom.displacements) == pytest.approx(0.025)


@pytest.mark.parametrize("step", [0.0, -0.01])
def test_xtb_embedding_hessian_rejects_nonpositive_step(step):
    from mlmm.backends.xtb_embedcharge_correction import _numerical_hessian_from_forces

    coords = np.zeros((1, 3))
    with pytest.raises(ValueError, match="positive"):
        _numerical_hessian_from_forces(
            lambda q, m: -np.vstack([q, m]), coords, coords + 2, step_ang=step,
        )


@pytest.mark.parametrize(("angle", "equilibrium"), [(180, 180), (179.999, 180), (120, 105)])
def test_angle_hessian_matches_energy_finite_differences(angle, equilibrium):
    from hessian_ff.analytical_hessian import _add_angle_hessian_closed_form

    radians = math.radians(angle)
    theta0 = math.radians(equilibrium)
    x = np.array([1.2, 0, 0, 0, 0, 0, 1.4 * math.cos(radians), 1.4 * math.sin(radians), 0])
    if angle == 180:
        x[7] = 0.0
    k = 80.0
    system = SimpleNamespace(
        angle_i=torch.tensor([0]), angle_j=torch.tensor([1]), angle_k=torch.tensor([2]),
        angle_k0=torch.tensor([k], dtype=torch.float64),
        angle_t0=torch.tensor([theta0], dtype=torch.float64),
    )
    actual = torch.zeros((9, 9), dtype=torch.float64)
    _add_angle_hessian_closed_form(
        actual, system, torch.from_numpy(x.reshape(3, 3)), torch.arange(3), 0, 1,
    )

    def energy(flat):
        a, b, c = flat.reshape(3, 3)
        u, v = a - b, c - b
        theta = math.atan2(np.linalg.norm(np.cross(u, v)), np.dot(u, v))
        return k * (theta - theta0) ** 2

    steps = np.eye(9) * 1e-4
    expected = np.array([
        [(energy(x + a + b) - energy(x + a - b) - energy(x - a + b) + energy(x - a - b))
         / (4e-8) for b in steps]
        for a in steps
    ])
    np.testing.assert_allclose(actual.numpy(), expected, atol=2e-5, rtol=1e-6)


def test_direct_api_rejects_negative_freeze_atoms(core_factory):
    with pytest.raises(ValueError, match="freeze_atoms"):
        core_factory(freeze_atoms=[-1])


def test_direct_api_rejects_negative_freeze_atoms_after_mutation(core_factory):
    core = core_factory()
    core.freeze_atoms.append(-1)
    with pytest.raises(ValueError, match="freeze_atoms"):
        core.compute(core._atoms_real_tpl.positions, return_forces=True)


def test_explicit_func_basis_overrides_yaml_split_fields():
    config = {"dft": {"functional": "pbe", "basis": "def2-svp"}}
    settings = resolve_dft_settings(config, cli_values={"func_basis": "hf/sto-3g"})
    assert settings.func_basis == "hf/sto-3g"


def test_conflicting_explicit_basis_still_fails():
    with pytest.raises(BadParameter, match="conflicts.*basis"):
        resolve_dft_settings({}, cli_values={"func_basis": "hf/sto-3g", "basis": "def2-svp"})


def _run_dft(tmp_path, ions, config, method, charge=1, spin=1):
    pytest.importorskip("openmm")
    pytest.importorskip("pyscf")
    from mlmm.cli import cli

    yaml = tmp_path / "config.yaml"
    yaml.write_text(config)
    return CliRunner().invoke(cli, [
        "dft", "-i", ions["input_pdb"], "--parm", ions["real_parm7"],
        "--model-pdb", ions["model_pdb"], "-q", str(charge), "-m", str(spin),
        "--engine", "cpu", "--func-basis", method, "--config", str(yaml),
        "--out-dir", str(tmp_path / "result"),
    ])


def test_standalone_func_basis_overrides_yaml_split_fields(tmp_path, ions):
    result = _run_dft(tmp_path, ions, "dft:\n  functional: pbe\n  basis: def2-svp\n", "hf/sto-3g")
    assert result.exit_code == 0, result.output


def test_standalone_dft_accepts_shared_calculator_config(tmp_path, ions):
    result = _run_dft(tmp_path, ions, "calc:\n  dft:\n    grid_level: 1\n", "hf/sto-3g")
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize(("method", "charge", "spin"), [("rhf", 1, 1), ("uhf", 0, 2)])
def test_standalone_dft_hf_aliases(tmp_path, ions, method, charge, spin):
    result = _run_dft(tmp_path, ions, "{}", f"{method}/sto-3g", charge, spin)
    assert result.exit_code == 0, result.output


def test_open_shell_vv10_disables_analytical_hessian():
    pytest.importorskip("pyscf")
    from mlmm.backends.pyscf_dft import create_dft_backend

    def supports(functional, spin):
        calc = create_dft_backend({
            "func_basis": f"{functional}/sto-3g", "engine": "cpu", "multiplicity": spin,
        })
        return calc.supports_analytical_hessian

    assert supports("wb97m-v", 1)
    assert supports("pbe", 2)
    assert not supports("wb97m-v", 2)


def test_open_shell_vv10_rejects_analytical_hessian_before_scf(core_factory, monkeypatch):
    pytest.importorskip("pyscf")
    core = core_factory(
        backend="dft", model_charge=0, model_mult=2, hessian_calc_mode="Analytical",
        dft_settings={"func_basis": "wb97m-v/sto-3g", "engine": "cpu"},
    )

    def unexpected_scf(*args, **kwargs):
        pytest.fail("The SCF ran before the analytical Hessian capability check.")

    monkeypatch.setattr(core._ml_backend, "eval", unexpected_scf)
    with pytest.raises(RuntimeError, match="FiniteDifference"):
        core.compute(core._atoms_real_tpl.positions, return_hessian=True)


def test_pyscf_attribute_accepts_yaml_exponent():
    scf = pytest.importorskip("pyscf.scf")
    gto = pytest.importorskip("pyscf.gto")
    import yaml

    from mlmm.backends.pyscf_dft import _apply_attributes

    mf = scf.RHF(gto.M(atom="He 0 0 0", basis="sto-3g", verbose=0))
    values = yaml.safe_load("conv_tol: 1e-8\ninit_guess: '1e-8'\n")
    _apply_attributes(mf, values, "pyscf.mf")
    assert mf.conv_tol == 1e-8
    assert mf.init_guess == "1e-8"


@pytest.mark.parametrize("quantity", ["charge", "spin"])
def test_open_shell_iao_conserves_charge_and_spin(quantity):
    dft = pytest.importorskip("pyscf.dft")
    gto = pytest.importorskip("pyscf.gto")
    from mlmm.workflows.dft import _compute_atomic_charges, _compute_atomic_spin_densities

    mol = gto.M(atom="O 0 0 0; H 0 0 0.97", basis="def2-svp", spin=1, verbose=0)
    mf = dft.UKS(mol, xc="b3lyp")
    mf.grids.level = 1
    mf.kernel()
    assert mf.converged
    populations = _compute_atomic_charges if quantity == "charge" else _compute_atomic_spin_densities
    np.testing.assert_allclose(sum(populations(mol, mf)["iao"]), getattr(mol, quantity), atol=1e-8, rtol=0.0)


@pytest.mark.parametrize(("alias", "filename", "argument", "dtype"), [
    ("mp:small", "mp-small.model", "model", "float64"),
    ("anicc", "ani500k_large_CC.model", "model_path", "float64"),
    ("anicc", "ani500k_large_CC.model", "model_path", "float32"),
])
def test_mace_foundations_use_local_weights(monkeypatch, tmp_path, alias, filename, argument, dtype):
    pytest.importorskip("parmed")
    from mlmm.backends import mlmm_calc

    local = tmp_path / "mace" / filename
    local.parent.mkdir()
    local.touch()
    monkeypatch.setenv("MLMM_MODEL_DIR", str(tmp_path))
    calls = {}
    calculators = ModuleType("mace.calculators")
    calculators.mace_anicc = calculators.mace_mp = lambda **kwargs: calls.update(kwargs) or object()
    calculators.mace_off = calculators.mace_omol = object()
    calculators.MACECalculator = lambda **kwargs: object()
    foundations = ModuleType("mace.calculators.foundations_models")
    foundations.mace_mp_urls = {"small": "https://example.invalid/mp-small.model"}
    monkeypatch.setitem(sys.modules, "mace", ModuleType("mace"))
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)
    monkeypatch.setitem(sys.modules, "mace.calculators.foundations_models", foundations)
    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)

    mlmm_calc._MACEBackend(mace_model=alias, ml_device=torch.device("cpu"), mace_dtype=dtype)
    assert calls.get(argument) == str(local)


def test_yaml_pyscf_exponent_survives_backend_settings_roundtrip():
    import yaml

    config = yaml.safe_load("dft: {pyscf: {mf: {conv_tol: 1e-8}}}")
    settings = resolve_dft_settings(config)
    reloaded = resolve_dft_settings({"dft_settings": settings.to_dict()})
    assert reloaded.conv_tol == 1e-8
