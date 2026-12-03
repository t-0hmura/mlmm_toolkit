from __future__ import annotations

from types import ModuleType
import sys

import pytest
import torch

from mlmm.backends import mlmm_calc


@pytest.mark.parametrize("dtype", ["float32", "float64"])
def test_mace_anicc_uses_supported_factory_signature(
    monkeypatch,
    dtype: str,
) -> None:
    captured = {}
    calculators = ModuleType("mace.calculators")

    def mace_anicc(**kwargs):
        captured["factory"] = kwargs
        return "raw-model" if kwargs.get("return_raw_model") else "calculator"

    class FakeMACECalculator:
        def __init__(self, **kwargs):
            captured["calculator"] = kwargs

    calculators.mace_anicc = mace_anicc
    calculators.mace_mp = lambda **_kwargs: object()
    calculators.mace_off = lambda **_kwargs: object()
    calculators.mace_omol = lambda **_kwargs: object()
    calculators.MACECalculator = FakeMACECalculator
    mace_package = ModuleType("mace")
    mace_package.__path__ = []

    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)
    monkeypatch.setitem(sys.modules, "mace", mace_package)
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)

    mlmm_calc._MACEBackend(
        mace_model="MACE-ANICC",
        mace_dtype=dtype,
        ml_device=torch.device("cpu"),
    )

    if dtype == "float64":
        assert captured == {"factory": {"device": "cpu"}}
    else:
        assert captured == {
            "factory": {"device": "cpu", "return_raw_model": True},
            "calculator": {
                "models": "raw-model",
                "device": "cpu",
                "default_dtype": "float32",
            },
        }


@pytest.mark.parametrize("size", ["small", "medium", "large"])
def test_mace_off23_display_alias_maps_to_upstream_size(
    monkeypatch, size
) -> None:
    captured = {}
    calculators = ModuleType("mace.calculators")
    calculators.mace_anicc = lambda **_kwargs: object()
    calculators.mace_mp = lambda **_kwargs: object()
    calculators.mace_omol = lambda **_kwargs: object()
    calculators.mace_off = (
        lambda **kwargs: captured.update(kwargs) or object()
    )
    calculators.MACECalculator = object
    mace_package = ModuleType("mace")
    mace_package.__path__ = []

    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)
    monkeypatch.setitem(sys.modules, "mace", mace_package)
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)

    mlmm_calc._MACEBackend(
        mace_model=f"MACE-OFF23_{size}",
        mace_dtype="float64",
        ml_device=torch.device("cpu"),
    )

    assert captured == {
        "model": size,
        "device": "cpu",
        "default_dtype": "float64",
    }


@pytest.mark.parametrize("spec,factory,expected", [
    ("omol:/tmp/MACE-Variant.model", "omol", "/tmp/MACE-Variant.model"),
    ("omol:https://example.test/MACE-Variant.model", "omol", "https://example.test/MACE-Variant.model"),
    ("omol:MACE-OMOL-0", "omol", "extra_large"),
    ("MACE-OMOL-0", "omol", "extra_large"),
    ("mace-omol-ft.model", "off", "mace-omol-ft.model"),
    ("extra_large", "off", "extra_large"),
    ("mace_omol_0", "off", "mace_omol_0"),
    ("maceomol0", "off", "maceomol0"),
])
def test_mace_omol_preserves_custom_model_spelling(monkeypatch, spec, factory, expected):
    calculators = ModuleType("mace.calculators")
    calculators.MACECalculator = calculators.mace_anicc = calculators.mace_mp = object()
    calculators.mace_off = lambda *, model, **kwargs: ("off", model)
    calculators.mace_omol = lambda *, model, **kwargs: ("omol", model)
    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)
    monkeypatch.setitem(sys.modules, "mace", ModuleType("mace"))
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)

    backend = mlmm_calc._MACEBackend(mace_model=spec, ml_device=torch.device("cpu"))
    assert backend._ase_calc == (factory, expected)


def test_mace_centering_preserves_fixed_atom_distances():
    import numpy as np
    from ase import Atoms
    from ase.constraints import FixAtoms

    atoms = Atoms("H2", positions=[[10, 0, 0], [11, 0, 0]], constraint=FixAtoms([0]))
    centered = mlmm_calc._MACEBackend._centered(atoms)

    np.testing.assert_allclose(centered.positions, [[-0.5, 0, 0], [0.5, 0, 0]])
    assert centered.get_distance(0, 1) == atoms.get_distance(0, 1)
    np.testing.assert_array_equal(centered.constraints[0].get_indices(), [0])
    assert atoms.positions[0, 0] == 10.0
