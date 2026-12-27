"""MLMM_MODEL_DIR: MLIP weights read from shared directories."""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import torch

from mlmm.backends import mlmm_calc
from mlmm.backends.model_dir import (
    MODEL_DIR_ENV,
    find_local_weights,
    model_dir_roots,
    use_local_weights,
    weights_file_from_url,
)


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"weights")
    return path


# ---------------------------------------------------------------------------
# Lookup
# ---------------------------------------------------------------------------


def test_nothing_is_found_without_the_variable(monkeypatch, tmp_path):
    _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    monkeypatch.delenv(MODEL_DIR_ENV, raising=False)
    assert model_dir_roots() == ()
    assert find_local_weights("uma", "uma-s-1p2p1.pt") is None


def test_backend_subdirectory_is_searched_before_the_root(monkeypatch, tmp_path):
    nested = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "uma-s-1p2p1.pt") == nested


def test_a_flat_directory_is_found(monkeypatch, tmp_path):
    flat = _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "uma-s-1p2p1.pt") == flat


def test_roots_are_searched_in_order(monkeypatch, tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    in_first = _touch(first / "orb" / "w.ckpt")
    _touch(second / "w.ckpt")
    in_second = _touch(second / "x.model")
    monkeypatch.setenv(MODEL_DIR_ENV, f"{first}{os.pathsep}{second}")
    assert find_local_weights("orb", "w.ckpt") == in_first
    assert find_local_weights("mace", "x.model") == in_second


def test_a_missing_root_is_reported_and_skipped(monkeypatch, tmp_path):
    flat = _touch(tmp_path / "w.pt")
    missing = tmp_path / "missing"
    monkeypatch.setenv(MODEL_DIR_ENV, f"{missing}{os.pathsep}{os.pathsep}{tmp_path}")
    with pytest.warns(UserWarning, match="missing"):
        assert find_local_weights("uma", "w.pt") == flat


def test_a_directory_with_the_file_name_is_ignored(monkeypatch, tmp_path):
    (tmp_path / "uma" / "w.pt").mkdir(parents=True)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "w.pt") is None


def test_a_relative_root_gives_an_absolute_path(monkeypatch, tmp_path):
    _touch(tmp_path / "weights" / "w.pt")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(MODEL_DIR_ENV, "weights")
    found = find_local_weights("uma", "w.pt")
    assert found is not None and found.is_absolute()
    assert found == tmp_path / "weights" / "w.pt"


def test_only_the_base_name_of_a_file_is_looked_up(monkeypatch, tmp_path):
    _touch(tmp_path / "outside.pt")
    root = tmp_path / "root"
    root.mkdir()
    monkeypatch.setenv(MODEL_DIR_ENV, str(root))
    assert find_local_weights("uma", "../outside.pt") is None
    assert find_local_weights("uma", None) is None
    assert find_local_weights("uma", "") is None


def test_a_symlink_to_a_file_is_found(monkeypatch, tmp_path):
    target = _touch(tmp_path / "store" / "uma-s-1p2p1.pt")
    link = tmp_path / "shared" / "uma" / "uma-s-1p2p1.pt"
    link.parent.mkdir(parents=True)
    link.symlink_to(target)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path / "shared"))

    assert find_local_weights("uma", "uma-s-1p2p1.pt") == link


def test_a_file_missing_from_the_directory_is_reported(monkeypatch, tmp_path, capsys):
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    assert use_local_weights("orb", "orbmol-v2.ckpt") is None
    assert "orbmol-v2.ckpt is not in MLMM_MODEL_DIR" in capsys.readouterr().out


def test_nothing_is_reported_without_the_variable(capsys):
    assert use_local_weights("orb", "orbmol-v2.ckpt") is None
    assert capsys.readouterr().out == ""


def test_file_name_comes_from_the_end_of_the_url():
    url = "https://example.org/forcefields/orbmol-v2-a-2026.ckpt?download=1#x"
    assert weights_file_from_url(url) == "orbmol-v2-a-2026.ckpt"
    assert weights_file_from_url("https://example.org/") is None
    assert weights_file_from_url(None) is None


# ---------------------------------------------------------------------------
# UMA
# ---------------------------------------------------------------------------


_REFS = {
    "atom_refs": {"subfolder": "references", "filename": "iso_atom_elem_refs.yaml"},
    "form_elem_refs": {"subfolder": "references", "filename": "form_elem_refs.yaml"},
}
_REGISTRY = {
    "uma-s-1p2p1": SimpleNamespace(filename="uma-s-1p2p1.pt", **_REFS),
    "uma-s-1p2p1-ft-d4rev": SimpleNamespace(
        filename="uma-s-1p2p1-ft-d4rev.pt", atom_refs=None, form_elem_refs=None
    ),
}


class _Settings:
    def __init__(self, **kwargs):
        self.kwargs = kwargs


def _install_fake_fairchem(monkeypatch, *, workers: int = 1) -> list:
    calls: list = []

    def hub_predict_unit(model, **kwargs):
        calls.append(("hub", model))
        return object()

    def hub_path(model):
        calls.append(("hub-path", model))
        return "/hub/checkpoint.pt"

    def hub_refs(model, reference_type="atom_refs", *args, **kwargs):
        calls.append(("hub-refs", model, reference_type))
        return {"refs": {}}

    def local_predict_unit(path, **kwargs):
        calls.append(("local", str(path), kwargs))
        return object()

    def parallel_predict_unit(**kwargs):
        calls.append(("parallel", kwargs))
        return object()

    pretrained = SimpleNamespace(
        _MODEL_CKPTS=SimpleNamespace(checkpoints=_REGISTRY),
        get_predict_unit=hub_predict_unit,
        pretrained_checkpoint_path_from_name=hub_path,
        get_reference_energies=hub_refs,
    )
    monkeypatch.setattr(mlmm_calc, "HAS_FAIRCHEM", True)
    monkeypatch.setattr(mlmm_calc, "pretrained_mlip", pretrained, raising=False)
    monkeypatch.setattr(mlmm_calc, "load_predict_unit", local_predict_unit, raising=False)
    monkeypatch.setattr(mlmm_calc, "ParallelMLIPPredictUnit", parallel_predict_unit)
    monkeypatch.setattr(mlmm_calc, "_UMAInferenceSettings", _Settings)
    monkeypatch.setattr(mlmm_calc, "AtomicData", object, raising=False)
    monkeypatch.setattr(mlmm_calc, "data_list_collater", object(), raising=False)
    if workers > 1:
        # The stub stands in for the Ray-backed predictor, so Ray need not be installed.
        find_spec = importlib.util.find_spec
        monkeypatch.setattr(
            importlib.util,
            "find_spec",
            lambda name, *args: object() if name == "ray" else find_spec(name, *args),
        )
    return calls


def _write_references(directory: Path) -> None:
    references = directory / "references"
    references.mkdir(parents=True, exist_ok=True)
    (references / "iso_atom_elem_refs.yaml").write_text("omol_elem_refs:\n  1: -13.6\n")
    (references / "form_elem_refs.yaml").write_text("refs:\n  omat:\n    H: -1.0\n")


def test_uma_loads_local_weights_and_references(monkeypatch, tmp_path):
    calls = _install_fake_fairchem(monkeypatch)
    checkpoint = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _write_references(checkpoint.parent)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._UMABackend(ml_device=torch.device("cpu"))

    assert [call[0] for call in calls] == ["local"]
    _, path, kwargs = calls[0]
    assert path == str(checkpoint)
    assert kwargs["device"] == "cpu"
    assert isinstance(kwargs["inference_settings"], _Settings)
    assert kwargs["atom_refs"] == {"omol_elem_refs": {1: -13.6}}
    # As fairchem's own get_predict_unit: the "refs" entry of the file.
    assert kwargs["form_elem_refs"] == {"omat": {"H": -1.0}}


def test_uma_without_local_references_warns(monkeypatch, tmp_path):
    calls = _install_fake_fairchem(monkeypatch)
    checkpoint = _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.warns(UserWarning, match="iso_atom_elem_refs.yaml"):
        mlmm_calc._UMABackend(ml_device=torch.device("cpu"))

    assert [call[0] for call in calls] == ["local"]
    assert calls[0][1] == str(checkpoint)
    assert calls[0][2]["atom_refs"] is None
    assert calls[0][2]["form_elem_refs"] is None


def test_uma_rejects_a_broken_reference_file(monkeypatch, tmp_path):
    _install_fake_fairchem(monkeypatch)
    _touch(tmp_path / "uma-s-1p2p1.pt")
    _write_references(tmp_path)
    (tmp_path / "references" / "iso_atom_elem_refs.yaml").write_text("omol_elem_refs: [1,\n")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ValueError, match="Cannot read the UMA reference energies .*iso_atom"):
        mlmm_calc._UMABackend(ml_device=torch.device("cpu"))


def test_uma_rejects_form_elem_refs_without_refs(monkeypatch, tmp_path):
    _install_fake_fairchem(monkeypatch)
    _touch(tmp_path / "uma-s-1p2p1.pt")
    _write_references(tmp_path)
    (tmp_path / "references" / "form_elem_refs.yaml").write_text("omat:\n  H: -1.0\n")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ValueError, match="not a FAIR-Chem form_elem_refs file"):
        mlmm_calc._UMABackend(ml_device=torch.device("cpu"))


def test_uma_model_without_references_loads_silently(monkeypatch, tmp_path, recwarn):
    calls = _install_fake_fairchem(monkeypatch)
    _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._UMABackend(uma_model="uma-s-1p2p1-ft-d4rev", ml_device=torch.device("cpu"))

    assert [call[0] for call in calls] == ["local"]
    assert not [w for w in recwarn if "references" in str(w.message)]


def test_uma_parallel_predictor_gets_the_local_checkpoint(monkeypatch, tmp_path):
    calls = _install_fake_fairchem(monkeypatch, workers=2)
    checkpoint = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _write_references(checkpoint.parent)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._UMABackend(ml_device=torch.device("cpu"), workers=2)

    assert [call[0] for call in calls] == ["parallel"]
    kwargs = calls[0][1]
    assert kwargs["inference_model_path"] == str(checkpoint)
    assert kwargs["atom_refs"] == {"omol_elem_refs": {1: -13.6}}
    # As the download route (_uma_reference_energies): the whole file.
    assert kwargs["form_elem_refs"] == {"refs": {"omat": {"H": -1.0}}}


@pytest.mark.parametrize("workers", [1, 2])
def test_uma_downloads_when_the_file_is_absent(monkeypatch, tmp_path, workers):
    calls = _install_fake_fairchem(monkeypatch, workers=workers)
    _touch(tmp_path / "uma" / "uma-s-1p2.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._UMABackend(ml_device=torch.device("cpu"), workers=workers)

    if workers == 1:
        assert calls == [("hub", "uma-s-1p2p1")]
    else:
        assert [call[0] for call in calls] == ["hub-path", "hub-refs", "hub-refs", "parallel"]
        assert calls[-1][1]["inference_model_path"] == "/hub/checkpoint.pt"


def test_uma_local_weights_need_load_predict_unit(monkeypatch, tmp_path):
    _install_fake_fairchem(monkeypatch)
    monkeypatch.setattr(mlmm_calc, "load_predict_unit", None, raising=False)
    _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ImportError, match="load_predict_unit"):
        mlmm_calc._UMABackend(uma_model="uma-s-1p2p1-ft-d4rev", ml_device=torch.device("cpu"))


def test_uma_announces_the_local_file(monkeypatch, tmp_path, capsys):
    _install_fake_fairchem(monkeypatch)
    checkpoint = _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._UMABackend(uma_model="uma-s-1p2p1-ft-d4rev", ml_device=torch.device("cpu"))

    assert f"[backend] Using local weights: {checkpoint}" in capsys.readouterr().out


# ---------------------------------------------------------------------------
# ORB
# ---------------------------------------------------------------------------


class ConservativeForcefieldRegressor:
    pass


_ORB_URL = "https://example.org/forcefields/orbmol-v2-test-20260523.ckpt"


def _install_fake_orb(monkeypatch) -> list:
    calls: list = []

    def orbmol_v2(weights_path=_ORB_URL, device=None, precision="float32-high", compile=None):
        calls.append({"weights_path": weights_path, "device": device})
        return ConservativeForcefieldRegressor()

    pretrained = ModuleType("orb_models.forcefield.pretrained")
    pretrained.ORB_PRETRAINED_MODELS = {"orbmol-v2": orbmol_v2}
    calculator = ModuleType("orb_models.forcefield.inference.calculator")

    class ORBCalculator:
        def __init__(self, model, *, device=None):
            self.model, self.device = model, device

    calculator.ORBCalculator = ORBCalculator
    inference = ModuleType("orb_models.forcefield.inference")
    inference.calculator = calculator
    forcefield = ModuleType("orb_models.forcefield")
    forcefield.pretrained = pretrained
    forcefield.inference = inference
    package = ModuleType("orb_models")
    package.forcefield = forcefield
    for name, module in (
        ("orb_models", package),
        ("orb_models.forcefield", forcefield),
        ("orb_models.forcefield.pretrained", pretrained),
        ("orb_models.forcefield.inference", inference),
        ("orb_models.forcefield.inference.calculator", calculator),
    ):
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setattr(mlmm_calc, "HAS_ORB", True)
    return calls


def test_orb_passes_the_local_file_as_weights_path(monkeypatch, tmp_path):
    calls = _install_fake_orb(monkeypatch)
    weights = _touch(tmp_path / "orb" / "orbmol-v2-test-20260523.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._OrbBackend(orb_model="orbmol-v2", ml_device=torch.device("cpu"))

    assert calls == [{"weights_path": str(weights), "device": "cpu"}]


def test_orb_keeps_its_download_url_without_a_local_file(monkeypatch, tmp_path):
    calls = _install_fake_orb(monkeypatch)
    _touch(tmp_path / "orb" / "orbmol-v2-older.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._OrbBackend(orb_model="orbmol-v2", ml_device=torch.device("cpu"))

    assert calls == [{"weights_path": _ORB_URL, "device": "cpu"}]


def test_orb_loader_without_weights_path_is_called_as_before(monkeypatch, tmp_path):
    _install_fake_orb(monkeypatch)
    calls: list = []

    def orb_v3_without_weights_path(device=None, precision="float32-high", compile=None):
        calls.append({"device": device})
        return ConservativeForcefieldRegressor()

    pretrained = sys.modules["orb_models.forcefield.pretrained"]
    pretrained.ORB_PRETRAINED_MODELS["orbmol-v2"] = orb_v3_without_weights_path
    _touch(tmp_path / "orb" / "orbmol-v2-test-20260523.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._OrbBackend(orb_model="orbmol-v2", ml_device=torch.device("cpu"))

    assert calls == [{"device": "cpu"}]


# ---------------------------------------------------------------------------
# MACE
# ---------------------------------------------------------------------------


def _install_fake_mace(monkeypatch) -> list:
    from mlmm.io import summary

    # The backend records each model's family for citations; keep the fakes out.
    monkeypatch.setattr(summary, "_MACE_MODEL_IS_POLAR", {})
    calls: list = []

    def factory(name):
        def build(**kwargs):
            calls.append((name, kwargs["model"]))
            return object()

        return build

    calculators = ModuleType("mace.calculators")
    for name in ("mace_anicc", "mace_mp", "mace_off", "mace_omol"):
        setattr(calculators, name, factory(name))
    calculators.MACECalculator = object
    foundations = ModuleType("mace.calculators.foundations_models")
    foundations.mace_polar = factory("mace_polar")
    package = ModuleType("mace")
    package.__path__ = []
    monkeypatch.setattr(mlmm_calc, "HAS_MACE", True)
    monkeypatch.setitem(sys.modules, "mace", package)
    monkeypatch.setitem(sys.modules, "mace.calculators", calculators)
    monkeypatch.setitem(sys.modules, "mace.calculators.foundations_models", foundations)
    return calls


@pytest.mark.parametrize(
    ("model", "factory", "file_name", "alias"),
    [
        ("MACE-OMOL-0", "mace_omol", "MACE-omol-0-extra-large-1024.model", "extra_large"),
        ("omol:extra_large", "mace_omol", "MACE-omol-0-extra-large-1024.model", "extra_large"),
        ("MACE-POLAR-1-M", "mace_polar", "MACE-POLAR-1-M.model", "polar-1-m"),
        ("MACE-OFF23_small", "mace_off", "MACE-OFF23_small.model", "small"),
        ("off:medium", "mace_off", "MACE-OFF23_medium.model", "medium"),
        ("omol:", "mace_omol", "MACE-omol-0-extra-large-1024.model", None),
    ],
)
def test_mace_passes_the_local_file_as_model(
    monkeypatch, tmp_path, model, factory, file_name, alias
):
    calls = _install_fake_mace(monkeypatch)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._MACEBackend(mace_model=model, ml_device=torch.device("cpu"))
    weights = _touch(tmp_path / "mace" / file_name)
    mlmm_calc._MACEBackend(mace_model=model, ml_device=torch.device("cpu"))

    assert calls == [(factory, alias), (factory, str(weights))]


def test_mace_model_not_in_the_table_is_passed_unchanged(monkeypatch, tmp_path):
    calls = _install_fake_mace(monkeypatch)
    own_file = _touch(tmp_path / "elsewhere" / "my-omol.model")
    _touch(tmp_path / "mace" / "my-omol.model")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._MACEBackend(mace_model=f"omol:{own_file}", ml_device=torch.device("cpu"))

    assert calls == [("mace_omol", str(own_file))]


# ---------------------------------------------------------------------------
# AIMNet2
# ---------------------------------------------------------------------------


def _install_fake_aimnet(monkeypatch) -> list:
    calls: list = []

    class AIMNet2Calculator:
        def __init__(self, *, model, device):
            calls.append(model)

    class AIMNet2ASE:
        def __init__(self, *, base_calc, charge, mult):
            self.base_calc = base_calc

    aimnet = ModuleType("aimnet")
    aimnet.__path__ = []
    calculators = ModuleType("aimnet.calculators")
    calculators.AIMNet2Calculator = AIMNet2Calculator
    calculators.AIMNet2ASE = AIMNet2ASE
    aimnet.calculators = calculators
    monkeypatch.setitem(sys.modules, "aimnet", aimnet)
    monkeypatch.setitem(sys.modules, "aimnet.calculators", calculators)
    monkeypatch.setattr(mlmm_calc, "HAS_AIMNET2", True)
    return calls


@pytest.mark.parametrize(
    ("model", "file_name"),
    [
        ("aimnet2", "aimnet2_wb97m_d3_0.pt"),
        ("aimnet2-2025", "aimnet2_2025_b973c_d3_0.pt"),
        ("aimnet2-nse", "aimnet2nse_wb97m_0.pt"),
        ("aimnet2-pd", "aimnet2-pd_0.pt"),
    ],
)
def test_aimnet2_passes_the_local_file_as_model(monkeypatch, tmp_path, model, file_name):
    calls = _install_fake_aimnet(monkeypatch)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    mlmm_calc._AIMNet2Backend(aimnet2_model=model, ml_device=torch.device("cpu"))
    weights = _touch(tmp_path / "aimnet2" / file_name)
    mlmm_calc._AIMNet2Backend(aimnet2_model=model, ml_device=torch.device("cpu"))

    assert calls == [model, str(weights)]
