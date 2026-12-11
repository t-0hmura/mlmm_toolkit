"""ML-region identity at the CLI and structure-bridge boundaries."""

from dataclasses import replace
from pathlib import Path
import shutil

import numpy as np
import pytest
from click.testing import CliRunner

from mlmm.cli import cli
from mlmm.core.utils import prepare_input_structure, resolve_ml_layer_assignment
from mlmm.io.pdb_indexing import resolve_mlmm_atoms
from mlmm.io.structure_formats import (
    CoordinateTemplate,
    read_pdb_atom_sites,
    write_mmcif_frames,
)
from mlmm.workflows import all as all_workflow
from mlmm.workflows import dft, path_search


def _carbon(serial, chain, residue, x):
    return (
        f"HETATM{serial:>5}  C1  LIG {chain}{residue:>4}    "
        f"{x:8.3f}   0.000   0.000  1.00  0.00           C\n"
    )


@pytest.fixture
def structures(tmp_path):
    import parmed

    rows = [_carbon(i + 1, chain, 101 + i, i * 10) for i, chain in enumerate("ABA")]
    pdb = tmp_path / "full.pdb"
    pdb.write_text("".join(rows) + "END\n")
    model = tmp_path / "selection.pdb"
    model.write_text(rows[0] + "END\n")
    cif = tmp_path / "full.cif"
    records, _ = read_pdb_atom_sites(pdb)
    write_mmcif_frames(
        [np.array([(r.x, r.y, r.z) for r in records])],
        CoordinateTemplate(tuple(records), pdb, "pdb", "test input"),
        cif,
    )
    structure = parmed.load_file(str(pdb))
    carbon = parmed.AtomType("C", 1, 12.011, 6)
    carbon.set_lj_params(0.086, 1.908)
    for atom in structure.atoms:
        atom.type = "C"
        atom.atom_type = carbon
    parm = tmp_path / "full.parm7"
    parmed.amber.AmberParm.from_structure(structure).save(str(parm))
    return pdb, cif, model, parm


def _resolve(full, model, out_dir):
    return resolve_ml_layer_assignment(
        source_path=Path(full), out_dir_path=out_dir, model_pdb=model,
        model_indices=None, detect_layer=False, hess_cutoff=None,
        movable_cutoff=None, calc_cfg={}, protected_inputs=(),
    )[0]


def test_all_accepts_pocket_grouped_by_chain(structures, tmp_path):
    pdb, _, _, parm = structures
    result = CliRunner().invoke(cli, [
        "all", "-i", str(pdb), "-c", "A:LIG:101,B:LIG:102,A:LIG:103",
        "--ligand-charge", "LIG:0", "--tsopt", "--parm", str(parm),
        "-q", "0", "-m", "1", "--dry-run", "--out-dir", str(tmp_path / "out"),
    ])
    assert result.exit_code == 0, (result.output, result.exception)


@pytest.mark.parametrize("from_extract", [False, True], ids=["author-model", "extract"])
def test_all_cif_resolves_same_ml_region_in_tsopt(structures, tmp_path, monkeypatch, from_extract):
    _, cif, model, parm = structures
    selected = []

    def check_tsopt(hei_pdb, charge, spin, real_parm7, model_pdb, *args, **kwargs):
        resolved = _resolve(hei_pdb, model_pdb, tmp_path / "child_model")
        records, _ = read_pdb_atom_sites(resolved)
        selected.extend((record.resseq, record.atom_name) for record in records)
        raise RuntimeError("Stopped after TSOPT model validation")

    monkeypatch.setattr(all_workflow, "_run_tsopt_on_hei", check_tsopt)
    source = ["-c", "A:LIG:101", "--ligand-charge", "LIG:0"] if from_extract else [
        "--model-pdb", str(model),
    ]
    result = CliRunner().invoke(cli, [
        "all", "-i", str(cif), *source, "--tsopt", "--parm", str(parm),
        "-q", "0", "-m", "1", "--out-dir", str(tmp_path / "out"),
    ])
    assert selected == [("1", "C1")], (result.output, result.exception)


@pytest.mark.parametrize("suffix", ["pdb", "cif"])
def test_extract_cif_selection_is_reusable(structures, tmp_path, suffix):
    _, cif, _, _ = structures
    model = tmp_path / f"extracted.{suffix}"
    result = CliRunner().invoke(cli, [
        "extract", "-i", str(cif), "-c", "A:LIG:103", "--ligand-charge",
        "LIG:0", "-o", str(model),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    saved_model = tmp_path / f"saved.{suffix}"
    shutil.copyfile(model, saved_model)
    with prepare_input_structure(cif) as prepared:
        resolved = _resolve(prepared.source_path, saved_model, tmp_path / "resolved")
        records, _ = read_pdb_atom_sites(resolved)
    assert [(r.resseq, r.x) for r in records] == [("3", 20.0)]


@pytest.mark.parametrize("residue", ["A000", "10000"], ids=["hybrid36", "overflow"])
def test_large_author_number_model_pdb_uses_structure_reader(tmp_path, residue):
    full_pdb = tmp_path / "source.pdb"
    full_pdb.write_text(_carbon(1, "A", "A000", 0) + "END\n")
    records, _ = read_pdb_atom_sites(full_pdb)
    record = replace(records[0], resseq="+010000")
    cif = tmp_path / "source.cif"
    write_mmcif_frames(
        [np.array([[0., 0., 0.]])],
        CoordinateTemplate((record,), full_pdb, "pdb", "test input"),
        cif,
    )
    model = tmp_path / "model.pdb"
    model.write_text(_carbon(1, "A", residue, 0) + "END\n")
    with prepare_input_structure(cif) as prepared:
        resolved = _resolve(prepared.source_path, model, tmp_path / "out")
        model_records, _ = read_pdb_atom_sites(resolved)
    assert [r.resseq for r in model_records] == ["1"]


def test_manual_links_use_author_identifiers(structures, tmp_path):
    _, cif, model, parm = structures
    with prepare_input_structure(cif) as prepared:
        resolved = _resolve(prepared.source_path, model, tmp_path / "out")
        workspace = dft._prepare_ml_region_workspace(
            input_pdb=prepared.source_path, real_parm7=parm, model_pdb=resolved,
            link_mlmm=[["LIG 101 C1", "B:LIG:102:C1"]],
            calc_kwargs={"model_charge": 0, "model_mult": 2},
        )
        try:
            assert workspace.link_pairs == [(1, 2)]
        finally:
            workspace.cleanup()


def test_dft_pdb_companions_keep_input_residue_number(structures, tmp_path, monkeypatch):
    pytest.importorskip("pyscf")
    import pyscf.gto

    pdb, _, model, parm = structures
    normalized = tmp_path / "hybrid.pdb"
    normalized.write_text(pdb.read_text().replace("HETATM    1", "HETATMA0000"))
    out = tmp_path / "out"

    def stop_before_scf():
        raise RuntimeError("Stopped after writing DFT structures")

    monkeypatch.setattr(pyscf.gto, "Mole", stop_before_scf)
    result = CliRunner().invoke(cli, [
        "dft", "-i", str(normalized), "--model-pdb", str(model), "--parm", str(parm),
        "-q", "0", "-m", "1", "--out-dir", str(out),
    ])
    assert "Stopped after writing DFT structures" in result.output
    for name in ("without", "with"):
        records, _ = read_pdb_atom_sites(out / f"ml_region_{name}_linkH.pdb")
        assert [(r.chain_id, r.resseq, r.atom_name) for r in records] == [("A", "101", "C1")]


def test_internal_model_path_is_stable_on_repeated_resolution(structures, tmp_path):
    _, cif, model, _ = structures
    out = tmp_path / "out"
    with prepare_input_structure(cif) as prepared:
        first = _resolve(prepared.source_path, model, out)
        second = _resolve(prepared.source_path, model, out)
    assert first == second
    assert list(out.iterdir()) == [first]


def test_path_search_indices_follow_prepared_reference(structures, tmp_path, monkeypatch):
    pdb, _, _, parm = structures
    first, *rest = pdb.read_text().splitlines(keepends=True)
    reference = tmp_path / "alternate.pdb"
    alternate_rows = [first[:16] + label + first[17:] for label in ("A", "B")]
    reference.write_text("".join([*alternate_rows, *rest]))
    xyz = tmp_path / "geometry.xyz"
    xyz.write_text("3\n\nC 0 0 0\nC 10 0 0\nC 20 0 0\n")
    selected = []
    resolve = path_search.resolve_ml_layer_assignment

    def record_selection(**kwargs):
        model, layers = resolve(**kwargs)
        with prepare_input_structure(reference) as prepared:
            selected.extend(resolve_mlmm_atoms(prepared.source_path, model, []).model_indices)
        return model, layers

    monkeypatch.setattr(path_search, "resolve_ml_layer_assignment", record_selection)
    result = CliRunner().invoke(cli, [
        "path-search", "-i", str(xyz), str(xyz), "--ref-pdb", str(reference), str(reference),
        "--parm", str(parm), "--model-indices", "3", "--model-indices-one-based",
        "-q", "0", "-m", "1", "--dry-run", "--out-dir", str(tmp_path / "path"),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    assert selected == [3]


def test_sp_derives_charge_from_cif_model(structures, tmp_path):
    _, cif, _, parm = structures
    model = tmp_path / "selection.cif"
    runner = CliRunner()
    result = runner.invoke(cli, [
        "extract", "-i", str(cif), "-c", "A:LIG:101", "-l", "LIG:2", "-o", str(model),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    result = runner.invoke(cli, [
        "sp", "-i", str(cif), "--parm", str(parm), "--model-pdb", str(model),
        "-l", "LIG:2", "-m", "1", "--dry-run", "--out-dir", str(tmp_path / "sp"),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    assert "Total: +2" in result.output


def test_wrapped_pdb_accepts_extracted_model(tmp_path):
    pdb = tmp_path / "wrapped.pdb"
    pdb.write_text(
        _carbon(1, "A", 101, 0) + _carbon(2, "A", 102, 10)
        + _carbon(3, "A", 101, 20) + "END\n"
    )
    model = tmp_path / "pocket.pdb"
    result = CliRunner().invoke(cli, [
        "extract", "-i", str(pdb), "-c", "A:LIG:102", "-r", "11", "-l", "LIG:0",
        "-o", str(model),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    assert "REMARK 999 MLMM INTERNAL ATOM IDENTIFIERS" in model.read_text()
    with prepare_input_structure(pdb) as prepared:
        resolved = _resolve(prepared.source_path, model, tmp_path / "model")
        assert resolve_mlmm_atoms(prepared.source_path, resolved, []).model_indices == (1, 2, 3)


def test_single_command_reorders_extracted_model(structures, tmp_path):
    pdb, _, _, _ = structures
    model = tmp_path / "pocket.pdb"
    result = CliRunner().invoke(cli, [
        "extract", "-i", str(pdb), "-c", "A:LIG:101,B:LIG:102,A:LIG:103", "-l", "LIG:0",
        "-o", str(model),
    ])
    assert result.exit_code == 0, (result.output, result.exception)
    records, _ = read_pdb_atom_sites(model)
    assert [record.resseq for record in records] == ["101", "103", "102"]
    with prepare_input_structure(pdb) as prepared:
        resolved = _resolve(prepared.source_path, model, tmp_path / "model")
        assert resolve_mlmm_atoms(prepared.source_path, resolved, []).model_indices == (1, 2, 3)
