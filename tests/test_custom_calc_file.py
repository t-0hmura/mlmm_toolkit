"""Smoke + unit tests for the ``--calc-file`` custom ML-region backend.

Exercises loading an arbitrary ASE Calculator from a user Python file and using
it as the ML-region engine of the ML/MM ONIOM coupling (for example:
couple GFN-xTB / DFTB+ / any ASE engine). Uses a dependency-free, element-
agnostic toy harmonic calculator so the test needs no MLIP weights or GPU.
"""

from __future__ import annotations

import textwrap
from pathlib import Path
import sys

import numpy as np
import pytest
import torch

from mlmm.backends import apply_calc_file_to_calc_cfg

# Toy ASE calculator: V = 0.5 * sum(pos**2) eV, F = -pos eV/Ang.
TOY_CALC = textwrap.dedent(
    '''
    import numpy as np
    from ase.calculators.calculator import Calculator, all_changes


    class ToyHarmonic(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            pos = atoms.get_positions()
            self.results["energy"] = 0.5 * float(np.sum(pos ** 2))
            self.results["forces"] = -pos


    def get_calculator(charge=0, spin=1, device="auto", **kwargs):
        return ToyHarmonic()
    '''
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_load_ase_calculator(tmp_path: Path) -> None:
    from mlmm.backends.custom import load_ase_calculator

    calc_file = _write(tmp_path / "toy.py", TOY_CALC)
    ase_calc = load_ase_calculator(str(calc_file))
    assert hasattr(ase_calc, "get_potential_energy")
    assert hasattr(ase_calc, "get_forces")


def test_loaded_calculator_module_is_released(tmp_path: Path) -> None:
    from mlmm.backends.custom import load_ase_calculator

    before = {name for name in sys.modules if name.startswith("mlmm_calc_file_")}
    calc_file = _write(tmp_path / "toy.py", TOY_CALC)

    load_ase_calculator(str(calc_file))

    after = {name for name in sys.modules if name.startswith("mlmm_calc_file_")}
    assert after == before


def test_calculator_class_export_is_instantiated(tmp_path: Path) -> None:
    from ase.calculators.calculator import Calculator

    from mlmm.backends.custom import load_ase_calculator

    calc_file = _write(
        tmp_path / "class_calc.py",
        "from ase.calculators.emt import EMT\nget_calculator = EMT\n",
    )

    assert isinstance(load_ase_calculator(str(calc_file)), Calculator)


def test_load_ase_calculator_errors(tmp_path: Path) -> None:
    from mlmm.backends.custom import load_ase_calculator

    missing = _write(tmp_path / "no_factory.py", "x = 1\n")
    with pytest.raises(ValueError):
        load_ase_calculator(str(missing))

    not_a_calc = _write(tmp_path / "bad.py", "def get_calculator(**kw):\n    return 42\n")
    with pytest.raises(ValueError):
        load_ase_calculator(str(not_a_calc))


def test_custom_backend_eval(tmp_path: Path) -> None:
    from ase import Atoms

    from mlmm.backends.mlmm_calc import _CustomBackend

    calc_file = _write(tmp_path / "toy.py", TOY_CALC)
    backend = _CustomBackend(
        calc_file=str(calc_file),
        model_charge=0,
        model_mult=1,
        ml_device=torch.device("cpu"),
    )
    coord = np.array([[0.0, 0.0, 0.0], [0.0, 0.757, 0.587], [0.0, -0.757, 0.587]])
    atoms = Atoms(symbols=["O", "H", "H"], positions=coord)
    energy, forces, _ = backend.eval(atoms, need_grad=True)
    assert abs(energy - 0.5 * float(np.sum(coord ** 2))) < 1e-9
    assert np.allclose(forces, -coord)


def test_apply_calc_file_switches_backend() -> None:
    cfg = {"backend": "uma", "uma_model": "uma-s-1p1"}
    apply_calc_file_to_calc_cfg(cfg, "/path/to/toy.py", "get_calculator")
    assert cfg["backend"] == "custom"
    assert cfg["calc_file"] == "/path/to/toy.py"
    assert cfg["calc_factory"] == "get_calculator"
    assert "uma_model" not in cfg  # per-backend model defaults dropped

    # No calc-file -> the --backend selection is untouched.
    cfg2 = {"backend": "uma"}
    apply_calc_file_to_calc_cfg(cfg2, None, None)
    assert cfg2["backend"] == "uma"


@pytest.mark.parametrize("initial_backend", ["uma", "aimnet2"])
def test_custom_backend_rejects_unified_precision_consistently(
    initial_backend: str,
) -> None:
    from mlmm.backends import apply_precision_to_calc_cfg

    cfg = {"backend": initial_backend}
    apply_calc_file_to_calc_cfg(cfg, "/path/to/toy.py", "get_calculator")

    with pytest.raises(ValueError, match="not supported with --calc-file"):
        apply_precision_to_calc_cfg(cfg, "fp32")


def test_custom_backend_rejects_strict_determinism(monkeypatch) -> None:
    from mlmm.backends import _determinism
    from mlmm.backends.mlmm_calc import _create_ml_backend

    monkeypatch.setattr(_determinism, "is_deterministic_requested", lambda: False)
    monkeypatch.setattr(_determinism, "is_deterministic_active", lambda: True)

    with pytest.raises(ValueError, match="not supported with --calc-file"):
        _create_ml_backend(
            "custom",
            calc_file="/path/to/toy.py",
            ml_device=torch.device("cpu"),
        )


def test_custom_calculator_provenance_uses_loader_default_factory() -> None:
    from mlmm.core.utils import calculator_provenance

    provenance = calculator_provenance({
        "backend": "custom",
        "calc_file": "/tmp/toy.py",
    })

    assert provenance["mlip_backend"] == "custom"
    assert provenance["mlip_model"] == "toy.py:get_calculator"
    assert provenance["mlip_precision"] is None


@pytest.mark.parametrize(
    ("backend", "key", "value", "expected"),
    [
        ("uma", "uma_precision", "fp64", "fp64"),
        ("uma", "uma_precision", "tf32", "tf32"),
        ("orb", "orb_precision", "float32-high", "tf32"),
        ("orb", "orb_precision", "float32-highest", "fp32"),
        ("mace", "mace_dtype", "float32", "fp32"),
        ("aimnet2", None, "fp32", "fp32"),
    ],
)
def test_calculator_provenance_records_effective_precision(
    backend, key, value, expected
) -> None:
    from mlmm.core.utils import calculator_provenance

    cfg = {"backend": backend}
    if key is not None:
        cfg[key] = value
    assert calculator_provenance(cfg)["mlip_precision"] == expected


def test_sp_yaml_custom_factory_is_not_overwritten_by_cli_default(
    tmp_path: Path,
) -> None:
    from click.testing import CliRunner

    from mlmm.cli import cli as root_cli

    calc_file = _write(
        tmp_path / "toy_build.py", TOY_CALC.replace("def get_calculator", "def build")
    )
    input_pdb = _write(
        tmp_path / "carbon.pdb",
        "HETATM    1  C1  MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
    )
    parm = _write(tmp_path / "empty.parm7", "placeholder\n")
    config = _write(
        tmp_path / "config.yaml",
        f"calc:\n  calc_file: {calc_file}\n  calc_factory: build\n",
    )

    result = CliRunner().invoke(
        root_cli,
        [
            "sp",
            "-i",
            str(input_pdb),
            "--parm",
            str(parm),
            "-q",
            "0",
            "-m",
            "1",
            "--config",
            str(config),
            "--show-config",
        ],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    assert "backend: custom" in result.output
    assert "calc_factory: build" in result.output


def test_sp_accepts_legacy_mlmm_yaml_section(tmp_path: Path) -> None:
    from click.testing import CliRunner

    from mlmm.cli import cli as root_cli

    input_pdb = _write(
        tmp_path / "carbon.pdb",
        "HETATM    1  C1  MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
    )
    parm = _write(tmp_path / "empty.parm7", "placeholder\n")
    config = _write(
        tmp_path / "config.yaml",
        "mlmm:\n  use_cmap: false\n",
    )

    result = CliRunner().invoke(
        root_cli,
        [
            "sp",
            "-i",
            str(input_pdb),
            "--parm",
            str(parm),
            "-q",
            "0",
            "-m",
            "1",
            "--config",
            str(config),
            "--show-config",
        ],
        catch_exceptions=False,
    )

    assert result.exit_code == 0, result.output
    assert "use_cmap: false" in result.output


# A model with its own electrostatic embedding, in the QM/MM interface of ASE:
# one charge of +1 e in the field of the point charges.
EMBEDDING_CALC = textwrap.dedent(
    '''
    import numpy as np
    from ase.calculators.calculator import Calculator, all_changes
    from scipy.special import erf

    K, WIDTH = 14.3996454784, {width}


    class PointCharges:
        def __init__(self, charges):
            self.charges = charges

        def set_positions(self, positions):
            self.positions = positions

        def get_forces(self, calculator):
            return calculator.point_charge_forces


    class ChargeInField(Calculator):
        implemented_properties = ["energy", "forces"]
        embedding_smearing_width = WIDTH
        point_charges = None

        def embed(self, charges):
            self.point_charges = PointCharges(charges)
            return self.point_charges

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            pos = atoms.get_positions()
            energy, forces = 0.5 * float(np.sum(pos ** 2)), -pos
            if self.point_charges is not None:
                d = pos[0] - self.point_charges.positions
                r = np.linalg.norm(d, axis=1)
                a = None if WIDTH is None else 0.5 / WIDTH
                kernel = 1.0 / r if a is None else erf(a * r) / r
                slope = -kernel / r
                if a is not None:
                    slope += 2.0 * a / np.sqrt(np.pi) * np.exp(-((a * r) ** 2)) / r
                energy += K * float(np.sum(self.point_charges.charges * kernel))
                pair = -K * (self.point_charges.charges * slope / r)[:, None] * d
                forces = forces + pair.sum(axis=0)
                self.point_charge_forces = -pair
            self.results = {{"energy": energy, "forces": forces}}


    def get_calculator(**kwargs):
        return ChargeInField()
    '''
)


def _ion_pair_core(tmp_path: Path, calc_text: str, **options):
    from test_dft_embedding_charges import _ion_pair

    from mlmm.backends.mlmm_calc import MLMMCore

    pdb, parm7, model, coords = _ion_pair(tmp_path, 3.0)
    core = MLMMCore(
        input_pdb=str(pdb), real_parm7=str(parm7), model_pdb=str(model), model_charge=1,
        backend="custom", calc_file=str(_write(tmp_path / "model.py", calc_text)),
        ml_device="cpu", mm_device="cpu", mm_threads=1, use_bfactor_layers=False,
        H_double=True, return_partial_hessian=False, **options,
    )
    return core, np.asarray(coords, dtype=float)


@pytest.mark.parametrize("width", [None, 1.5])
def test_calculator_with_embed_uses_its_own_embedding(tmp_path: Path, width) -> None:
    core, coords = _ion_pair_core(tmp_path, EMBEDDING_CALC.format(width=width), embedcharge=True)
    plain, _ = _ion_pair_core(tmp_path, EMBEDDING_CALC.format(width=width))
    try:
        assert core.embedding_method == "calculator" and core._embed_correction is None
        # The model holds the force-field charge of the ion, so that its field term
        # and the one taken out of MODEL-low cancel at every position of the MM atom.
        for shift in (0.0, 0.7, 3.0):
            moved = coords + np.array([[0.1, 0.2, 0.0], [shift, 0.0, 0.3]])
            embedded = core.compute(moved, return_forces=True)
            mechanical = plain.compute(moved, return_forces=True)
            assert embedded["energy"] == pytest.approx(mechanical["energy"], abs=2.0e-5)
            assert np.allclose(embedded["forces"], mechanical["forces"], atol=2.0e-5)
        hessian = np.asarray(core.compute(moved, return_forces=True, return_hessian=True)["hessian"])
        reference = np.asarray(plain.compute(moved, return_forces=True, return_hessian=True)["hessian"])
        assert np.allclose(hessian, reference, atol=1.0e-3)
        assert abs(reference).max() > 0.1
    finally:
        core.cleanup()
        plain.cleanup()


def test_calculator_without_embed_keeps_the_xtb_correction(tmp_path: Path) -> None:
    core, _ = _ion_pair_core(tmp_path, TOY_CALC, embedcharge=True)
    try:
        assert core.embedding_method == "xtb" and core._embed_correction is not None
    finally:
        core.cleanup()


def test_embedding_without_point_charge_forces_stops(tmp_path: Path) -> None:
    text = EMBEDDING_CALC.format(width=None).replace(
        "return calculator.point_charge_forces", "return np.zeros((0, 3))")
    core, coords = _ion_pair_core(tmp_path, text, embedcharge=True)
    try:
        with pytest.raises(ValueError, match="1 point charges"):
            core.compute(coords, return_forces=True)
    finally:
        core.cleanup()
