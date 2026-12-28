"""``extract`` gives the same model whatever the order of the atom_site rows of an mmCIF file."""

from __future__ import annotations

from pathlib import Path

import pytest

from mlmm.workflows.extract import extract_api, load_structure
from test_selection_rule import ASP_SITE, BACKBONE_SITE, PRO_SITE, _peptide_rows, _write_rows

_LIGAND = [("HETATM", f"C{i}", "LIG", 200, xyz) for i, xyz in enumerate((ASP_SITE, BACKBONE_SITE, PRO_SITE), 1)]
_COLUMNS = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
            "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z auth_seq_id auth_comp_id auth_asym_id "
            "auth_atom_id").split()


def _cif(path, rows):
    lines = ["data_test\n", "loop_\n", *(f"_atom_site.{column}\n" for column in _COLUMNS)]
    for i, (record, name, resname, resseq, (x, y, z)) in enumerate(rows, start=1):
        seq = resseq if record == "ATOM" else "."
        lines.append(f"{record} {i} {name[0]} {name} . {resname} A 1 {seq} ? {x:.3f} {y:.3f} {z:.3f} "
                     f"{resseq} {resname} A {name}\n")
    path.write_text("".join(lines) + "#\n", encoding="utf-8")
    return str(path)


def _model(source, output, **options):
    result = extract_api([source], "LIG", [str(output)], add_linkh=True, ligand_charge="LIG:0", **options)
    lines = [line for line in output.read_text(encoding="utf-8").splitlines() if line.startswith(("ATOM", "HETATM"))]
    atoms = [(line[12:20], line[30:54]) for line in lines]
    return atoms, result["charge_summary"]["total_charge"], result["uncapped_boundaries"]


@pytest.mark.parametrize("options", [{"radius": 3.5}, {"selection": "rule"}], ids=["radius", "rule"])
def test_residues_out_of_sequence_order_give_the_same_model(tmp_path, options):
    rows = _peptide_rows()
    blocks = [[row for row in rows if row[3] == n] for n in range(1, 15)]
    expected = _model(_cif(tmp_path / "0.cif", rows + _LIGAND), tmp_path / "model0.pdb", **options)
    assert len(expected[0]) > 30 and expected[2] == []
    for i, order in enumerate((blocks[::-1], blocks[7:] + blocks[:7], blocks[::2] + blocks[1::2]), start=1):
        source = _cif(tmp_path / f"{i}.cif", [row for block in order for row in block] + _LIGAND)
        assert _model(source, tmp_path / f"model{i}.pdb", **options) == expected


def test_residues_keep_their_row_order_when_the_numbers_restart(tmp_path):
    # A tag numbered 901-903 before residue 1, and two chains under one label_asym_id.
    tagged = [row[:3] + (900 + row[3] if row[3] < 4 else row[3] - 3, row[4]) for row in _peptide_rows()]
    far = [row[:4] + (tuple(c + 50.0 for c in row[4]),) for row in _peptide_rows()]
    for name, rows in (("tag", tagged), ("two", _peptide_rows() + far)):
        structure = load_structure(_cif(tmp_path / f"{name}.cif", rows), name)
        assert [atom.coord[0] for atom in structure.get_atoms()] == pytest.approx([row[4][0] for row in rows], abs=1e-3)


def test_inputs_with_one_row_order_are_read_in_one_order(tmp_path):
    # Residues 2, 1, 3 in both files; the C-N distance is a peptide bond only in the first.
    paths = []
    for tag, shift in (("a", 0.0), ("b", 1.07)):
        rows = [("ATOM", "N", "ALA", 2, (1.33 + shift, 0.0, 0.0)), ("ATOM", "CA", "ALA", 2, (2.1 + shift, 1.2, 0.0)),
                ("ATOM", "CA", "ALA", 1, (-0.8, 1.2, 0.0)), ("ATOM", "C", "ALA", 1, (0.0, 0.0, 0.0)),
                ("ATOM", "CA", "ALA", 3, (9.0, 9.0, 9.0))]
        paths.append(_cif(tmp_path / f"{tag}.cif", rows))
    result = extract_api(paths, "A:1,A:2,A:3", [str(tmp_path / "m.pdb")], radius=0.0, add_linkh=False)
    assert len(result["counts"]) == 2


def test_inputs_with_different_row_orders_are_rejected(tmp_path):
    rows = [("ATOM", "CA", "ALA", 1, (0.0, 0.0, 0.0)), ("ATOM", "C", "ALA", 1, (1.4, 0.0, 0.0)),
            ("ATOM", "N", "ALA", 2, (2.73, 0.0, 0.0)), ("ATOM", "CA", "ALA", 2, (4.1, 0.0, 0.0))]
    paths = [_cif(tmp_path / "a.cif", rows), _cif(tmp_path / "b.cif", rows[2:] + rows[:2])]
    with pytest.raises(ValueError, match="order"):
        extract_api(paths, "A:1,A:2", [str(tmp_path / "m.pdb")], radius=0.0, add_linkh=False)


@pytest.mark.parametrize("suffix", ["pdb", "cif"])
@pytest.mark.parametrize("options", [{"radius": 3.5}, {"selection": "rule"}], ids=["radius", "rule"])
def test_atoms_listed_after_their_residue_stay_with_it(tmp_path, options, suffix):
    # Heavy atoms of the peptide, the ligand, then all hydrogens of the peptide.
    rows = _peptide_rows()
    heavy, hydrogens = ([row for row in rows if row[1].startswith("H") is flag] for flag in (False, True))
    write = _cif if suffix == "cif" else lambda path, atoms: str(_write_rows(path, atoms))
    models = [_model(write(tmp_path / f"{i}.{suffix}", atoms), tmp_path / f"model{i}.pdb", **options)
              for i, atoms in enumerate((rows + _LIGAND, heavy + _LIGAND + hydrogens))]
    assert models[0][2] == []
    assert (sorted(models[1][0]), *models[1][1:]) == (sorted(models[0][0]), *models[0][1:])


def test_charge_of_a_file_with_atoms_after_their_residue(tmp_path):
    # ASP 3 counts once, although its hydrogens follow the other residues.
    from mlmm.core.utils import prepare_input_structure
    from mlmm.workflows.all import _derive_charge_from_ligand_charge_when_extract_skipped

    rows = [row for row in _peptide_rows() if row[3] in (2, 3, 4)]
    heavy, hydrogens = ([row for row in rows if row[1].startswith("H") is flag] for flag in (False, True))
    for name, atoms in (("plain.cif", rows + _LIGAND), ("last.cif", heavy + _LIGAND + hydrogens)):
        prepared = prepare_input_structure(Path(_cif(tmp_path / name, atoms)))
        try:
            assert _derive_charge_from_ligand_charge_when_extract_skipped(prepared.source_path, "LIG:0") == -1
        finally:
            prepared.cleanup()


def test_pdb_and_mmcif_inputs_with_a_late_ligand_hydrogen_are_read_together(tmp_path):
    rows = [("HETATM", "C1", "LIG", 1, (0.0, 0.0, 0.0)), ("ATOM", "CA", "ALA", 2, (7.0, 3.0, 0.0)),
            ("HETATM", "H1", "LIG", 1, (1.0, 0.0, 0.0))]
    pdb = tmp_path / "a.pdb"
    pdb.write_text("".join(
        f"{record:<6s}{i:5d}  {name:<3s} {resname} A{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2s}\n"
        for i, (record, name, resname, resseq, (x, y, z)) in enumerate(rows, 1)) + "END\n", encoding="utf-8")
    result = extract_api([str(pdb), _cif(tmp_path / "b.cif", rows)], "A:1,A:2", [str(tmp_path / "m.pdb")],
                         radius=0.0, add_linkh=False)
    assert len(result["counts"]) == 2


def test_models_written_in_different_orders_are_rejected(tmp_path):
    # Residue 3 occurs twice, and the peptide bond that asks for sorting exists in one file only.
    paths = []
    for tag, shift in (("r", 0.0), ("p", 1.07)):
        source = tmp_path / f"{tag}.cif"
        _cif(source, [("ATOM", "N", "ALA", 2, (1.33 + shift, 0.0, 0.0)), ("ATOM", "CA", "ALA", 2, (2.1 + shift, 1.2, 0.0)),
                      ("ATOM", "CA", "ALA", 1, (-0.8, 1.2, 0.0)), ("ATOM", "C", "ALA", 1, (0.0, 0.0, 0.0)),
                      ("ATOM", "CA", "ALA", 3, (9.0, 9.0, 9.0)), ("ATOM", "CA", "ALA", 13, (19.0, 9.0, 9.0))])
        source.write_text(source.read_text().replace(" A 1 13 ? ", " A 1 3 ? "), encoding="utf-8")
        paths.append(str(source))
    with pytest.raises(ValueError, match="order"):
        extract_api(paths, "A:1,A:2,A:3,A:13", [str(tmp_path / f"m{i}.pdb") for i in range(2)], radius=0.0, add_linkh=False)
