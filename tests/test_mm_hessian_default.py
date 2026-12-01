"""The default MM Hessian of hessian_ff is analytical (regression guard).

v0.3.3 made the default a central finite difference: six MM force evaluations of
the whole system per Hessian atom, about 4,000 s per Hessian on a 21,666-atom
enzyme against 4.5 s for the analytical hessian_ff Hessian.
"""

from __future__ import annotations

from types import MethodType

import numpy as np
import pytest
import yaml
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from mlmm.backends import normalize_calculator_methods
from mlmm.backends.mlmm_calc import MLMMCore, normalize_mm_hessian_mode
from mlmm.core.defaults import MLMM_CALC_KW
from mlmm.io.hessian_cache import _potential_identity


def test_default_mm_fd_follows_the_backend() -> None:
    assert MLMM_CALC_KW["mm_fd"] is None
    assert MLMM_CALC_KW["mm_hessian_mode"] is None
    assert MLMM_CALC_KW["mm_backend"] == "hessian_ff"
    assert (
        normalize_mm_hessian_mode(
            MLMM_CALC_KW["mm_hessian_mode"],
            mm_fd=MLMM_CALC_KW["mm_fd"],
            mm_backend=MLMM_CALC_KW["mm_backend"],
        )
        == "analytical"
    )


@pytest.mark.parametrize(
    ("raw", "mm_fd", "mm_backend", "expected"),
    [
        (None, None, None, "analytical"),
        (None, None, "hessian_ff", "analytical"),
        (None, None, "HESSIAN_FF", "analytical"),
        (None, None, "openmm", "finite_difference"),
        (None, True, "hessian_ff", "finite_difference"),
        (None, False, "openmm", "analytical"),
        ("analytical", True, "hessian_ff", "analytical"),
        ("finite_difference", None, "hessian_ff", "finite_difference"),
        ("none", None, "hessian_ff", "none"),
    ],
)
def test_mm_hessian_mode_default_and_overrides(raw, mm_fd, mm_backend, expected) -> None:
    assert (
        normalize_mm_hessian_mode(raw, mm_fd=mm_fd, mm_backend=mm_backend)
        == expected
    )


@pytest.mark.parametrize(
    ("overrides", "expected"),
    [
        ({}, "analytical"),
        ({"mm_backend": "openmm"}, "finite_difference"),
        ({"mm_fd": True}, "finite_difference"),
        ({"mm_backend": "openmm", "mm_fd": False}, "analytical"),
    ],
)
def test_yaml_normalisation_resolves_the_backend_default(overrides, expected) -> None:
    calc_cfg = {**MLMM_CALC_KW, **overrides}
    normalize_calculator_methods(calc_cfg)
    # An unset mode is left for MLMMCore, which sees the final mm_backend.
    assert calc_cfg["mm_hessian_mode"] is None
    assert (
        normalize_mm_hessian_mode(
            calc_cfg["mm_hessian_mode"],
            mm_fd=calc_cfg.get("mm_fd"),
            mm_backend=calc_cfg.get("mm_backend"),
        )
        == expected
    )


def test_yaml_normalisation_does_not_fix_the_mode_before_the_cli_backend() -> None:
    # v0.8.0 candidate b9925083 resolved None to "analytical" here, before
    # --mm-backend openmm reached calc_cfg, and irc --mm-backend openmm stopped.
    calc_cfg = dict(MLMM_CALC_KW)
    normalize_calculator_methods(calc_cfg)
    calc_cfg["mm_backend"] = "openmm"
    assert (
        normalize_mm_hessian_mode(
            calc_cfg["mm_hessian_mode"],
            mm_fd=calc_cfg.get("mm_fd"),
            mm_backend=calc_cfg["mm_backend"],
        )
        == "finite_difference"
    )


def test_hessian_cache_identity_records_the_analytical_default() -> None:
    identity = _potential_identity(dict(MLMM_CALC_KW))
    assert identity["mm_hessian_mode"] == "analytical"
    assert "mm_fd_delta" not in identity


class _RecordingMM(Calculator):
    """MM stand-in that records which Hessian path the ML/MM core calls."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, calls: list) -> None:
        super().__init__()
        self.calls = calls
        self.device = "cpu"

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.calls.append("forces")
        self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}

    def analytical_hessian(self, atoms, *, info_path=None, dtype=np.float64, return_partial_hessian=False):
        self.calls.append("analytical")
        n = 3 * len(atoms)
        return np.zeros((n, n), dtype=dtype), (np.arange(len(atoms)) if return_partial_hessian else None)

    def finite_difference_hessian(self, atoms, **kwargs):  # pragma: no cover - must not run
        raise AssertionError("the default MM Hessian must not use finite differences")


def test_default_core_calls_the_analytical_mm_hessian() -> None:
    calls: list = []
    core = object.__new__(MLMMCore)
    core.mm_hessian_mode = normalize_mm_hessian_mode(
        MLMM_CALC_KW["mm_hessian_mode"],
        mm_fd=MLMM_CALC_KW["mm_fd"],
        mm_backend=MLMM_CALC_KW["mm_backend"],
    )
    core.mm_fd = core.mm_hessian_mode == "finite_difference"
    core.mm_fd_dir = None
    core.mm_fd_delta = MLMM_CALC_KW["mm_fd_delta"]
    core.effective_hess_freeze_atoms = []
    core.H_np_dtype = np.float64
    core.calc_real_low = _RecordingMM(calls)
    core.calc_model_low = _RecordingMM(calls)
    core._eval_mm_low = MethodType(MLMMCore._eval_mm_low, core)

    atoms_real = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    atoms_model = Atoms("H", positions=[[0.0, 0.0, 0.0]])
    out = core._eval_mm_low(atoms_real, atoms_model, need_forces=True, return_hessian=True)

    assert calls.count("analytical") == 2
    assert out.timing["mm_hessian_mode"] == "analytical"
    # Forces for the real and model layers only: no displaced geometries.
    assert calls.count("forces") == 2


def test_all_writes_only_calculator_dft_keys_for_children(tmp_path) -> None:
    from mlmm.core.dft_settings import (
        _CALCULATOR_DFT_FIELDS,
        DFTSettings,
        resolve_dft_settings,
    )
    from mlmm.workflows.all import _inject_coord_type_into_args_yaml

    settings = DFTSettings(
        functional="wb97m-v",
        basis="def2-svp",
        embedcharge=True,
        embedcharge_cutoff=8.0,
        charge=-1,
        multiplicity=1,
    ).to_dict()
    settings["save_scf_checkpoint"] = False
    settings["checkpoint_path"] = None
    assert set(settings) - _CALCULATOR_DFT_FIELDS  # the six child-rejected keys are present

    args_yaml = tmp_path / "args.yaml"
    args_yaml.write_text("{}\n", encoding="utf-8")
    written = _inject_coord_type_into_args_yaml(args_yaml, None, dft_settings=settings)
    cfg = yaml.safe_load(written.read_text(encoding="utf-8"))

    assert cfg["calc"]["backend"] == "dft"
    assert set(cfg["calc"]["dft"]) <= _CALCULATOR_DFT_FIELDS
    # The child accepts the written section (v0.7.0 raised BadParameter here).
    resolve_dft_settings(cfg["calc"])
