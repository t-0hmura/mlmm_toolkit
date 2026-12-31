"""CPU regressions for structure preparation and extraction."""

import json
import os
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from threading import Event, current_thread

import numpy as np
import pytest
from click.testing import CliRunner

from mlmm.cli import cli
from mlmm.domain.bond_summary import _load_geom
from mlmm.workflows import extract


def _atom(serial, name, x, *, residue="LIG", element="C"):
    return (
        f"HETATM{serial:5d} {name:^4s} {residue:>3s} A   1    "
        f"{x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {element:>2s}\n"
    )


@pytest.mark.parametrize(("residue", "atoms", "expected"), [
    ("NME", [("N", "N"), ("H", "H"), ("C", "C"), ("H1", "H"), ("H2", "H"), ("H3", "H")], 0),
    ("ALA", [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB1", "H"), ("HB2", "H"), ("HB3", "H"),
        ("NT", "N"), ("HNT", "H"), ("CAT", "C"), ("HT1", "H"), ("HT2", "H"), ("HT3", "H"),
    ], 0),
    ("ALA", [
        ("N", "N"), ("HT1", "H"), ("HT2", "H"), ("HT3", "H"),
        ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB1", "H"), ("HB2", "H"), ("HB3", "H"),
    ], 1),
])
def test_full_structure_charge_distinguishes_termini_from_methyl_caps(
    tmp_path, residue, atoms, expected,
):
    from mlmm.workflows.charge_prep import _derive_charge_from_ligand_charge

    source = tmp_path / "input.pdb"
    source.write_text(
        "".join(_atom(i, name, float(i), residue=residue, element=element)
                for i, (name, element) in enumerate(atoms, 1))
        + _atom(len(atoms) + 1, "C1", 10.0) + "END\n"
    )
    charge = _derive_charge_from_ligand_charge(source, "LIG:0", select_bfactor_layer=False)
    assert charge == expected


@pytest.mark.parametrize(("residue", "both", "expected"), [
    ("HIS", True, None), ("HID", True, None), ("HIE", True, None),
    ("HIS", False, 0), ("HIP", True, 1), ("HIP", False, None),
])
def test_extract_strict_histidine_protonation_composition(
    tmp_path, residue, both, expected,
):
    from click import ClickException

    source = tmp_path / "input.pdb"
    sidechain = [
        ("CB", "C"), ("HB2", "H"), ("HB3", "H"),
        ("CG", "C"), ("ND1", "N"), ("HD1", "H"),
        ("CE1", "C"), ("HE1", "H"), ("NE2", "N"),
        ("CD2", "C"), ("HD2", "H"),
    ]
    if both:
        sidechain.append(("HE2", "H"))
    content = "".join(
        _atom(idx, aname, float(idx), residue=residue, element=elem)
        for idx, (aname, elem) in enumerate(sidechain, 1)
    )
    source.write_text(content + "END\n")

    if expected is None:
        with pytest.raises(ClickException, match="composition does not match"):
            extract.extract_api([str(source)], residue, [str(tmp_path / "out.pdb")], radius=0)
    else:
        result = extract.extract_api([str(source)], residue, [str(tmp_path / "out.pdb")], radius=0)
        assert result["charge_summary"]["total_charge"] == expected


@pytest.mark.parametrize(("input_kind", "input_count", "merged"), [
    ("plain", 1, False), ("plain", 2, False), ("plain", 2, True),
    ("mmcif", 1, False), ("normalized", 1, False),
    ("mmcif", 2, False), ("mmcif", 2, True),
])
def test_extract_guards_only_written_cif_companions(tmp_path, input_kind, input_count, merged):
    from mlmm.io.structure_formats import (
        CoordinateTemplate, read_pdb_atom_sites, write_mmcif_frames,
    )
    import numpy as np

    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    records, _ = read_pdb_atom_sites(source)
    template = CoordinateTemplate(tuple(records), source, "pdb", "center")
    center = tmp_path / "center.cif"
    coords = np.array([[1.0, 0.0, 0.0]])
    write_mmcif_frames([coords], template, center)
    previous = center.read_bytes()

    if input_kind == "mmcif":
        source = tmp_path / "input.cif"
        write_mmcif_frames([coords], template, source)
    elif input_kind == "normalized":
        source.write_text(_atom(100_000, "C1", 1.0) + "END\n")
    sources = [source]
    if input_count == 2:
        other = source.with_name(f"other{source.suffix}")
        other.write_bytes(source.read_bytes())
        sources.append(other)

    output = center.with_suffix(".pdb")
    outputs = [output]
    if input_count == 2 and not merged:
        outputs.insert(0, tmp_path / "first.pdb")
    result = CliRunner().invoke(cli, [
        "extract", "-i", *map(str, sources), "-c", str(center), "-o", *map(str, outputs),
    ])

    if input_kind == "plain":
        assert result.exit_code == 0, result.output
        assert all(path.is_file() for path in outputs)
    else:
        assert result.exit_code == 2, result.output
        assert "aliases extract output" in result.output
        assert all(not path.exists() for path in outputs)
    assert center.read_bytes() == previous


@pytest.mark.parametrize(
    ("route", "expected_bohr"),
    [("", None), ("Units=Ang", None), ("Units=Bohr", 1.4), ("uNiTs(AU)", 1.4),
     ("Units = ( Bohrs, Deg )", 1.4), ("Units(Rad,Angstrom)", None)],
)
def test_gaussian_cartesian_units(tmp_path, route, expected_bohr):
    from pysisyphus.constants import ANG2BOHR

    gjf = tmp_path / "coords.gjf"
    gjf.write_text(
        f"# HF/STO-3G\n{route or 'NoSymm'}\n\nTitle Units=ignored\n\n"
        "0 1\nH 0 0 0\nH 0 0 1.4\n\n"
    )
    assert _load_geom(str(gjf)).coords3d[1, 2] == pytest.approx(
        1.4 * ANG2BOHR if expected_bohr is None else expected_bohr
    )


def test_gaussian_rejects_unknown_cartesian_units(tmp_path):
    gjf = tmp_path / "coords.gjf"
    gjf.write_text("# HF/STO-3G Units=Nanometers\n\nTitle\n\n0 1\nH 0 0 0\n\n")
    with pytest.raises(ValueError, match="Unsupported Gaussian Units"):
        _load_geom(str(gjf))


def test_parallel_extract_residue_charges_are_local(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0, residue="ZZZ") + "END\n")
    select = extract.select_residues
    first_entered, second_entered, first_done = Event(), Event(), Event()

    def synchronized_select(*args, **kwargs):
        if current_thread().name.startswith("first"):
            first_entered.set()
            assert second_entered.wait(5)
        else:
            second_entered.set()
            assert first_done.wait(5)
        return select(*args, **kwargs)

    def charge(name, value):
        result = extract.extract_api(
            [str(source)], "ZZZ", [str(tmp_path / f"{name}.pdb")],
            modified_residue=f"ZZZ:{value}", add_linkh=False, selection="radius",
        )
        return result["charge_summary"]["total_charge"]

    monkeypatch.setattr(extract, "select_residues", synchronized_select)
    # Isolate the baseline leak from the rest of the suite.
    monkeypatch.setattr(extract, "AMINO_ACIDS", extract.AMINO_ACIDS.copy())
    with ThreadPoolExecutor(1, thread_name_prefix="first") as first, ThreadPoolExecutor(
        1, thread_name_prefix="second"
    ) as second:
        first_task = first.submit(charge, "first", 1)
        assert first_entered.wait(5)
        second_task = second.submit(charge, "second", 2)
        try:
            first_charge = first_task.result(timeout=8)
        finally:
            first_done.set()
        second_charge = second_task.result(timeout=8)

    assert (first_charge, second_charge, extract.AMINO_ACIDS.get("ZZZ")) == (1, 2, None)


@pytest.mark.parametrize("input_count", [1, 2])
def test_bad_extract_charge_preserves_outputs(tmp_path, input_count):
    sources = [tmp_path / f"input{i}.pdb" for i in range(input_count)]
    outputs = [tmp_path / f"out{i}.pdb" for i in range(input_count)]
    for source in sources:
        source.write_text(_atom(1, "C1", 1.0) + "END\n")
    for output in outputs:
        output.write_bytes(b"previous PDB\n")
        output.with_suffix(".cif").write_bytes(b"previous CIF\n")

    args = ["extract", "-c", "LIG", "-l", "LIG:bad"]
    for source in sources:
        args.extend(["-i", str(source)])
    for output in outputs:
        args.extend(["-o", str(output)])
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2, result.output
    for output in outputs:
        assert output.read_bytes() == b"previous PDB\n"
        assert output.with_suffix(".cif").read_bytes() == b"previous CIF\n"


def test_extract_preserves_duplicate_atom_names(tmp_path):
    from mlmm.io.structure_formats import read_mmcif_atom_sites

    source = tmp_path / "input.pdb"
    output = tmp_path / "out.pdb"
    source.write_text(_atom(1, "C1", 1.0) + _atom(2, "C1", 2.0) + "END\n")
    result = extract.extract_api([str(source)], "LIG", [str(output)], add_linkh=False)
    assert result["counts"][0]["kept_atoms"] == 2
    records = read_mmcif_atom_sites(output.with_suffix(".cif"))
    assert [(atom.atom_name, atom.x) for atom in records] == [("C1", 1.0), ("C1", 2.0)]


def test_link_h_serial_fits_pdb_columns():
    line = extract._format_linkH_block([(1.25, 2.5, -3.75)], 99_999).splitlines()[0]
    assert line[6:12] == "    1 "
    assert line[12:16].strip() == "HL"
    assert float(line[30:38]) == 1.25


@pytest.mark.parametrize(("suffix", "empty"), [(".cif", False), (".mmcif", False), (".cif", True)])
def test_extract_explicit_cif_output(tmp_path, monkeypatch, suffix, empty):
    from mlmm.io.structure_formats import read_mmcif_atom_sites

    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    output = tmp_path / f"model{suffix}"
    if empty:
        monkeypatch.setattr(extract.AS_Select, "accept_atom", lambda self, atom: False)

    result = extract.extract_api([str(source)], "LIG", [str(output)])
    assert result["outputs"] == [str(output)]
    assert not output.with_suffix(".pdb").exists()
    if empty:
        assert output.read_text() == "data_mlmm\n#\n"
    else:
        assert [(atom.atom_name, atom.x) for atom in read_mmcif_atom_sites(output)] == [("C1", 1.0)]


def test_extract_leaves_unwritten_cif_alone(tmp_path):
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    output = tmp_path / "model.pdb"
    companion = output.with_suffix(".cif")
    companion.write_text("data_existing\n")

    result = extract.extract_api([str(source)], "LIG", [str(output)])
    assert result["outputs"] == [str(output)]
    assert companion.read_text() == "data_existing\n"


@pytest.mark.parametrize("expand", ["input", "output", "center", "selected"])
def test_extract_expands_quoted_tilde(tmp_path, expand):
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    output = tmp_path / "out" / "model.pdb"
    paths = {
        "input": str(source),
        "output": str(output),
        "center": str(source) if expand == "center" else "LIG",
        "selected": str(source) if expand == "selected" else "",
    }
    paths[expand] = "~/" + os.path.relpath(paths[expand], Path.home())
    args = ["-i", paths["input"], "-c", paths["center"], "-o", paths["output"]]
    if paths["selected"]:
        args.extend(["--selected-resn", paths["selected"]])
    result = CliRunner().invoke(cli, ["extract", *args, "--out-json"])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert output.is_file()
    assert output.with_name("result.json").is_file()


def test_extract_numbers_repeated_input_basenames(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for path, x in (("a/complex.pdb", 1.0), ("b/complex.pdb", 2.0), ("complex_01.pdb", 3.0)):
        source = tmp_path / path
        source.parent.mkdir(exist_ok=True)
        source.write_text(_atom(1, "C1", x) + "END\n")

    result = CliRunner().invoke(cli, [
        "extract", "-i", "a/complex.pdb", "b/complex.pdb", "complex_01.pdb",
        "-c", "LIG", "--out-json",
    ])
    assert result.exit_code == 0, result.output or repr(result.exception)
    files = json.loads((tmp_path / "result.json").read_text())["files"]
    expected = {"pocket_complex_01.pdb": 3.0, "pocket_complex_02.pdb": 1.0, "pocket_complex_03.pdb": 2.0}
    assert files == {name: name for name in expected}
    for name, x in expected.items():
        assert float((tmp_path / name).read_text().splitlines()[0][30:38]) == x


def test_extract_uses_distinct_cif_companion_names(tmp_path):
    from mlmm.io.structure_formats import (
        CoordinateTemplate,
        read_mmcif_atom_sites,
        read_pdb_atom_sites,
        write_mmcif_frames,
    )
    import numpy as np

    pdb = tmp_path / "input.pdb"
    pdb.write_text(_atom(1, "C1", 1.0) + "END\n")
    records, _ = read_pdb_atom_sites(pdb)
    template = CoordinateTemplate(tuple(records), pdb, "pdb", "test")
    inputs = [tmp_path / "a.cif", tmp_path / "b.cif"]
    for path, x in zip(inputs, (1.0, 2.0)):
        write_mmcif_frames([np.array([[x, 0.0, 0.0]])], template, path)
    outputs = [tmp_path / "out.pdb1", tmp_path / "out.pdb2"]

    result = extract.extract_api([str(path) for path in inputs], "LIG", [str(path) for path in outputs])
    companions = [tmp_path / "out.pdb1.cif", tmp_path / "out.pdb2.cif"]
    assert result["outputs"] == [str(path) for pair in zip(outputs, companions) for path in pair]
    assert [read_mmcif_atom_sites(path)[0].x for path in companions] == [1.0, 2.0]


def test_extract_result_files_keep_equal_basenames(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    result = CliRunner().invoke(cli, [
        "extract", "-i", "input.pdb", "input.pdb", "input.pdb", "-c", "LIG",
        "-o", "a/model.pdb", "-o", "b/model.pdb", "-o", "b/unique.pdb", "--out-json",
    ])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert json.loads((tmp_path / "a" / "result.json").read_text())["files"] == {
        "model.pdb": "a/model.pdb", "../b/model.pdb": "b/model.pdb", "unique.pdb": "b/unique.pdb",
    }


def test_extract_log_preserves_sibling_path(tmp_path, monkeypatch):
    work_dir = tmp_path / "job"
    work_dir.mkdir()
    monkeypatch.chdir(work_dir)
    source = work_dir / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    output = tmp_path / "job_out" / "model.pdb"

    result = CliRunner().invoke(cli, ["extract", "-i", "input.pdb", "-c", "LIG", "-o", str(output)])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert f"saved to {output}" in result.output


def test_extract_api_rejects_empty_input():
    with pytest.raises(ValueError, match="at least one input"):
        extract.extract_api([], "LIG")


@pytest.mark.parametrize("verbosity", ["1", "2"])
def test_extract_uppercase_help_omits_version_header(tmp_path, verbosity):
    result = subprocess.run(
        [sys.executable, "-m", "mlmm", "extract", "-v", verbosity, "--HELP"],
        cwd=tmp_path, capture_output=True, text=True, check=True,
    )
    assert result.stdout.lstrip().startswith("Usage:")
    assert "ver. " not in result.stdout



def test_extract_help_describes_cif_output():
    result = CliRunner().invoke(cli, ["extract", "--help"])
    assert result.exit_code == 0, result.output or repr(result.exception)
    help_text = " ".join(result.output.split())
    assert ".cif or .mmcif" in help_text
    assert "repeated atom names" in help_text
    assert "after choosing alternate locations and the first MODEL" in help_text


@pytest.mark.parametrize("swapped", [False, True])
def test_extract_multi_compares_full_mmcif_atom_names(tmp_path, swapped):
    from mlmm.io.structure_formats import (
        AtomSiteRecord, CoordinateTemplate, write_mmcif_frames,
    )

    def write(name, atom_names, coords):
        path = tmp_path / name
        records = tuple(
            AtomSiteRecord("HETATM", "C", atom, "", "LIG", "A", "1", "", 1.0, 0.0) for atom in atom_names
        )
        write_mmcif_frames([np.array(coords)], CoordinateTemplate(records, path, "mmcif", "test"), path)
        return str(path)

    # The names share their first four characters.
    names = ["CARB1", "CARB2"]
    inputs = [
        write("reactant.cif", names, [[0.0, 0, 0], [1.5, 0, 0]]),
        write("product.cif", names[::-1] if swapped else names, [[1.6, 0, 0], [0.1, 0, 0]]),
    ]
    output = str(tmp_path / "model.pdb")
    if swapped:
        with pytest.raises(ValueError, match="Atom order mismatch"):
            extract.extract_api(inputs, "LIG", [output], add_linkh=False)
    else:
        extract.extract_api(inputs, "LIG", [output], add_linkh=False)
