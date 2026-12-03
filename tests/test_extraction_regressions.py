"""CPU regressions for structure preparation and extraction."""

from concurrent.futures import ThreadPoolExecutor
from threading import Event, current_thread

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
            modified_residue=f"ZZZ:{value}", add_linkh=False,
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
