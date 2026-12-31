"""Tests for the rule-based selection (``--selection rule``)."""

from __future__ import annotations

import json

import pytest
from click.testing import CliRunner

from mlmm.workflows.extract import cli, extract_api
from mlmm.workflows.selection import PeptideUnit, Unit, fit_atom_range
from test_extract_boundary import _PEPTIDE, _atom_line


def extract_rule(*args, **options):
    return extract_api(*args, **{"selection": "rule", "add_linkh": True, **options})


# A center carbon 3.0 Å from the ALA 2 main-chain O and from no other heavy atom.
BACKBONE_SITE = (10.259, 3.981, -5.061)
# A center carbon within 3.5 Å of the ASP 3 OD1 only; ASP 3 OD1/OD2 are 2.9-3.0 Å from the ALA 2 N.
ASP_SITE = (5.623, 8.381, -0.518)
# A center carbon 3.0 Å from the GLY 6 N and at least 3.8 Å from every other heavy atom.
GLY_SITE = (17.716, 8.438, 5.476)
# A water 2.9 Å from the ALA 13 main-chain O (at least 4.0 Å from other heavy atoms) and a
# center O 3.0 Å from that water (at least 4.9 Å from the peptide).
CO_WATER = (21.678, -4.866, 24.926)
CO_CENTER = (19.245, -3.635, 26.178)
# A center carbon 3.2–3.4 Å from the GLU 12 carboxylate; LYS 14 NZ (salt bridge
# with GLU 12, 2.7 Å) is 4.7 Å away.
GLU_SITE = (25.065, -3.546, 17.205)


def _write(path, ligand, waters=()):
    lines = []
    serial = 0
    for serial, row in enumerate(_PEPTIDE.splitlines(), start=1):
        resseq, resname, name, x, y, z = row.split()
        lines.append(_atom_line("ATOM", serial, name, resname, int(resseq), (float(x), float(y), float(z)), name[0]))
    lines.append("TER\n")
    for name, xyz in ligand:
        serial += 1
        lines.append(_atom_line("HETATM", serial, name, "LIG", 200, xyz, name[0]))
    for index, xyz in enumerate(waters, start=1):
        serial += 1
        lines.append(_atom_line("HETATM", serial, "O", "HOH", 300 + index, xyz, "O"))
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return path


def _residues(path):
    """{(resname, resseq): [atom names]} of the peptide and waters in a model."""
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() not in {"LKH", "LIG"}:
            out.setdefault((line[17:20].strip(), int(line[22:26])), []).append(line[12:16].strip())
    return out


def _n_atoms(path):
    return sum(1 for line in path.read_text(encoding="utf-8").splitlines()
               if line.startswith(("ATOM", "HETATM")))


def _heavy_names(residues, key):
    return {a for a in residues[key] if not a.startswith("H")}


def test_main_chain_contact_keeps_only_the_peptide_unit_on_that_side(tmp_path):
    # The ALA 2 O touches the center: only the peptide unit ALA 2 C(=O)-ASP 3 N(H) is kept,
    # not the one to MET 1.
    source = _write(tmp_path / "in.pdb", [("C1", BACKBONE_SITE)])
    output = tmp_path / "model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])

    residues = _residues(output)
    assert set(residues) == {("ALA", 2), ("ASP", 3)}
    assert _heavy_names(residues, ("ALA", 2)) == {"CA", "C", "O", "CB"}
    assert _heavy_names(residues, ("ASP", 3)) == {"N", "CA"}
    assert result["charge_summary"]["total_charge"] == 0  # ASP 3 is a neutral main-chain fragment
    assert result["uncapped_boundaries"] == []


def test_main_chain_hydrogen_bonds_keep_one_peptide_unit(tmp_path):
    # N-H: the ALA 2 N donates to the ASP 3 carboxylate (first sphere), so the unit
    # MET 1 C(=O)-ALA 2 N(H) is kept, without the ALA 2 side chain.
    source = _write(tmp_path / "in.pdb", [("C1", ASP_SITE)])
    output = tmp_path / "model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])
    residues = _residues(output)
    assert set(residues) == {("MET", 1), ("ALA", 2), ("ASP", 3)}
    assert _heavy_names(residues, ("MET", 1)) == {"CA", "C", "O"}
    assert _heavy_names(residues, ("ALA", 2)) == {"N", "CA"}
    assert _heavy_names(residues, ("ASP", 3)) == {"CB", "CG", "OD1", "OD2"}
    assert result["charge_summary"]["total_charge"] == -1

    # C=O: a first-sphere water binds the ALA 13 O, so the unit ALA 13 C(=O)-LYS 14 N(H)
    # is kept, without either side chain.
    source = _write(tmp_path / "co.pdb", [("O1", CO_CENTER)], waters=[CO_WATER])
    output = tmp_path / "co_model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])
    residues = _residues(output)
    assert set(residues) == {("ALA", 13), ("LYS", 14), ("HOH", 301)}
    assert _heavy_names(residues, ("ALA", 13)) == {"CA", "C", "O"}
    assert _heavy_names(residues, ("LYS", 14)) == {"N", "CA"}
    assert result["charge_summary"]["total_charge"] == 0  # LYS 14 is a neutral main-chain fragment


def test_glycine_enters_through_a_peptide_unit(tmp_path):
    from Bio import PDB

    from mlmm.core.residue_data import AMINO_ACIDS
    from mlmm.workflows.selection import classify_residues

    source = _write(tmp_path / "in.pdb", [("C1", GLY_SITE)])
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(source))
    center = [r for r in structure.get_residues() if r.get_resname() == "LIG"]
    units, _fill = classify_residues(structure, center, True, amino_acids=AMINO_ACIDS)
    assert [type(u) for u in units] == [PeptideUnit]
    (unit, info), = units.items()
    names = [structure[f[1]][f[2]].child_dict[f[3]].get_resname() for f in (unit.n_side, unit.c_side)]
    assert names == ["LYS", "GLY"] and (info.sphere, info.polar) == (1, False)

    output = tmp_path / "model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])
    residues = _residues(output)
    assert set(residues) == {("LYS", 5), ("GLY", 6)}
    assert _heavy_names(residues, ("LYS", 5)) == {"CA", "C", "O"}
    assert _heavy_names(residues, ("GLY", 6)) == {"N", "CA"}
    assert result["charge_summary"]["total_charge"] == 0  # LYS 5 has no side chain


def test_hydrogen_bond_partner_is_a_second_sphere_polar_unit(tmp_path):
    from Bio import PDB

    from mlmm.core.residue_data import AMINO_ACIDS
    from mlmm.workflows.selection import classify_residues

    # W301 binds the center O (first sphere), W302 binds W301 (second sphere), W303 binds
    # only W302 (two hops: a --min-atoms candidate, not a unit).
    ligand = [("O1", (40.0, 40.0, 40.0)), ("C1", (41.4, 40.0, 40.0))]
    waters = [(40.0, 40.0, 37.0), (40.0, 40.0, 34.0), (40.0, 40.0, 31.0)]
    source = _write(tmp_path / "in.pdb", ligand, waters=waters)
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(source))
    center = [r for r in structure.get_residues() if r.get_resname() == "LIG"]
    units, fill = classify_residues(structure, center, True, amino_acids=AMINO_ACIDS)
    by_seq = {f[3][1]: u for f, u in units.items()}
    assert set(by_seq) == {301, 302}
    assert (by_seq[301].sphere, by_seq[301].reason) == (1, "water")
    assert (by_seq[302].sphere, by_seq[302].polar, by_seq[302].reason) == (2, True, "hydrogen bond")
    assert by_seq[302].tier == 1  # second sphere, polar
    assert fill[0][0][3][1] == 303

    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)])
    assert set(_residues(output)) == {("HOH", 301), ("HOH", 302)}


def test_first_sphere_side_chain_and_salt_bridge_partner(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    output = tmp_path / "model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])

    residues = _residues(output)
    assert set(residues) == {("GLU", 12), ("LYS", 14)}
    for key in residues:
        assert not {"N", "CA", "C", "O"} & set(residues[key])
    assert result["charge_summary"]["total_charge"] == 0
    assert result["uncapped_boundaries"] == []


def test_max_atoms_removes_second_sphere_first(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    full = tmp_path / "full.pdb"
    extract_rule([str(source)], "LIG", [str(full)])
    n_full = _n_atoms(full)

    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)], max_atoms=n_full - 1)
    assert set(_residues(output)) == {("GLU", 12)}
    assert _n_atoms(output) <= n_full - 1

    # The one-atom center alone fits max_atoms=1; a two-atom center does not.
    extract_rule([str(source)], "LIG", [str(tmp_path / "tiny.pdb")], max_atoms=1)
    assert _n_atoms(tmp_path / "tiny.pdb") == 1
    two = _write(tmp_path / "two.pdb", [("C1", GLU_SITE), ("C2", (40.0, 40.0, 40.0))])
    with pytest.raises(ValueError, match="more than --max-atoms"):
        extract_rule([str(two)], "LIG", [str(tmp_path / "none.pdb")], max_atoms=1)


def test_max_atoms_counts_the_link_hydrogen_on_a_kept_nitrogen(tmp_path):
    # The N1-C1 bond is cut, and the calculation puts a link hydrogen on N1.
    source = tmp_path / "in.pdb"
    source.write_text(
        "HETATM    1  N1  LIG A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "HETATM    2  C1  LNK A   2       1.350   0.000   0.000  1.00  0.00           C\n"
        "END\n", encoding="utf-8")
    output = tmp_path / "model.pdb"
    with pytest.raises(ValueError, match="more than --max-atoms"):
        extract_rule([str(source)], "LIG", [str(output)], max_atoms=1, add_linkh=False)
    extract_rule([str(source)], "LIG", [str(output)], max_atoms=2, add_linkh=False)
    assert _n_atoms(output) == 2


def test_min_atoms_adds_residues_within_max_atoms(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)], min_atoms=80, max_atoms=120)
    assert 80 <= _n_atoms(output) <= 120
    assert {("GLU", 12), ("LYS", 14)} < set(_residues(output))


def test_waters_follow_the_polar_contact_rule(tmp_path):
    # O1 and C1 of the center are far from the peptide; W301 is 3.0 Å from O1,
    # W302 is 3.0 Å from C1 and 4.4 Å from O1.
    ligand = [("O1", (40.0, 40.0, 40.0)), ("C1", (41.4, 40.0, 40.0))]
    source = _write(tmp_path / "in.pdb", ligand, waters=[(40.0, 40.0, 37.0), (44.4, 40.0, 40.0)])
    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)])
    assert set(_residues(output)) == {("HOH", 301)}

    extract_rule([str(source)], "LIG", [str(tmp_path / "dry.pdb")], include_h2o=False)
    assert set(_residues(tmp_path / "dry.pdb")) == set()


def test_fit_atom_range_removes_by_tier_then_distance():
    units = {
        "first_polar_near": Unit(1, True, 2.0, "shell"),
        "first_polar_far": Unit(1, True, 3.0, "shell"),
        "first_nonpolar": Unit(1, False, 3.4, "shell"),
        "second_polar": Unit(2, True, 6.0, "salt bridge"),
        "second_nonpolar": Unit(2, False, 5.0, "nearest"),
    }

    def count(ids):
        return 10 + 10 * len(ids)

    kept, n_atoms, removed, added = fit_atom_range(units, [], count, max_atoms=25, min_atoms=0)
    assert [fid for fid, _ in removed] == [
        "second_nonpolar", "second_polar", "first_nonpolar", "first_polar_far",
    ]
    assert kept == {"first_polar_near"} and n_atoms == 20 and added == []


def test_fit_atom_range_adds_in_order_and_stops_at_what_does_not_fit():
    units = {"a": Unit(1, True, 2.0, "shell")}
    fill = [("b", Unit(2, True, 3.0, "hydrogen bond")), ("big", Unit(2, True, 4.0, "hydrogen bond")),
            ("c", Unit(2, False, 5.0, "nearest"))]
    sizes = {"a": 10, "big": 100, "b": 10, "c": 10}

    def count(ids):
        return sum(sizes[i] for i in ids)

    kept, n_atoms, removed, added = fit_atom_range(units, fill, count, max_atoms=50, min_atoms=40)
    assert [fid for fid, _ in added] == ["b"]
    assert kept == {"a", "b"} and n_atoms == 20 and removed == []


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--selection", "rule", "-r", "4.0"], "-r/--radius can be used only with --selection radius."),
        (["--selection", "rule", "--exclude-backbone"], "--exclude-backbone can be used only with"),
        (["--selection", "rule", "-r", "4.0", "--radius-het2het", "3"], "-r/--radius, --radius-het2het can"),
        (["-r", "4.0", "--max-atoms", "200"], "-r/--radius (selection by radius) cannot be combined with --max-atoms"),
        (["--selection", "radius", "--min", "20"], "--min-atoms can be used only with --selection rule."),
        (["--min-atoms", "600"], "--min-atoms 600 is larger than --max-atoms 500."),
    ],
)
def test_cli_rejects_options_of_the_other_selection(tmp_path, extra, message):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    result = CliRunner().invoke(cli, ["-i", str(source), "-c", "LIG", "-o", str(tmp_path / "m.pdb"), *extra])
    assert result.exit_code == 2
    assert message in " ".join(result.output.split())
    assert not (tmp_path / "m.pdb").exists()


def test_options_of_the_radius_selection_choose_it(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])

    def by_cli(*extra):
        out = tmp_path / "cli.pdb"
        result = CliRunner().invoke(cli, ["-i", str(source), "-c", "LIG", "-o", str(out), *extra])
        assert result.exit_code == 0, result.output
        return out.read_bytes()

    def by_api(**options):
        out = tmp_path / "api.pdb"
        extract_api([str(source)], "LIG", [str(out)], **options)
        return out.read_bytes()

    rule = by_api(selection="rule", max_atoms=500)
    assert by_cli() == by_api() == rule
    for flags, options in (
        (("-r", "4.0"), {"radius": 4.0}),
        (("--radius-het2het", "4.0"), {"radius_het2het": 4.0}),
        (("--exclude-backbone",), {"exclude_backbone": True}),
        (("--no-exclude-backbone",), {"exclude_backbone": False}),
    ):
        radius = by_api(selection="radius", **options)
        assert by_cli(*flags) == by_api(**options) == radius != rule


@pytest.mark.parametrize("options, message", [
    ({"selection": "other"}, "selection must be 'radius' or 'rule'"),
    ({"min_atoms": 600}, "min_atoms 600 is larger than max_atoms 500"),
])
def test_api_rejects_invalid_selection_arguments(tmp_path, options, message):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    with pytest.raises(ValueError, match=message):
        extract_api([str(source)], "LIG", [str(tmp_path / "m.pdb")], **options)


def test_max_and_min_are_short_names_and_result_json_records_the_range(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    for tag, names in (("long", ("--max-atoms", "--min-atoms")), ("short", ("--max", "--min"))):
        (tmp_path / tag).mkdir()
        result = CliRunner().invoke(cli, [
            "-i", str(source), "-c", "LIG", "-o", str(tmp_path / tag / "m.pdb"), "--selection", "rule",
            names[0], "60", names[1], "40", "--out-json"])
        assert result.exit_code == 0 and "(range 40-60)" in result.output, result.output
        assert "second-sphere units (residues, waters and peptide units)." in result.output
        recorded = json.loads((tmp_path / tag / "result.json").read_text(encoding="utf-8"))
        assert (recorded["selection"], recorded["max_atoms"], recorded["min_atoms"]) == ("rule", 60, 40)
        assert not {"radius", "exclude_backbone"} & set(recorded)
    assert (tmp_path / "long" / "m.pdb").read_text() == (tmp_path / "short" / "m.pdb").read_text()


def test_result_json_of_the_radius_selection_keeps_its_keys(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    result = CliRunner().invoke(
        cli, ["-i", str(source), "-c", "LIG", "-o", str(tmp_path / "m.pdb"), "-r", "4.0", "--out-json"])
    assert result.exit_code == 0, result.output
    recorded = json.loads((tmp_path / "result.json").read_text(encoding="utf-8"))
    assert (recorded["radius"], recorded["exclude_backbone"]) == (4.0, False)
    assert not {"selection", "max_atoms", "min_atoms"} & set(recorded)


def test_two_structures_share_one_rule_selection(tmp_path):
    sources = [_write(tmp_path / f"in{i}.pdb", [("C1", BACKBONE_SITE)]) for i in range(2)]
    outputs = [tmp_path / f"model{i}.pdb" for i in range(2)]
    result = extract_rule([str(p) for p in sources], "LIG", [str(p) for p in outputs])

    first, second = (_residues(p) for p in outputs)
    assert first == second
    assert set(first) == {("ALA", 2), ("ASP", 3)}
    assert result["charge_summary"]["total_charge"] == 0


def test_mmcif_input_gives_the_same_model(tmp_path):
    import numpy as np

    from mlmm.io.structure_formats import (
        CoordinateTemplate, read_pdb_atom_sites, write_mmcif_frames,
    )

    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    records, _ = read_pdb_atom_sites(source)
    template = CoordinateTemplate(tuple(records), source, "pdb", "input")
    xyz = np.array([[r.x, r.y, r.z] for r in records])
    cif = tmp_path / "in.cif"
    write_mmcif_frames([xyz], template, cif)

    from_pdb, from_cif = tmp_path / "from_pdb.pdb", tmp_path / "from_cif.pdb"
    a = extract_rule([str(source)], "LIG", [str(from_pdb)])
    b = extract_rule([str(cif)], "LIG", [str(from_cif)])
    assert _residues(from_pdb) == _residues(from_cif)
    assert a["charge_summary"] == b["charge_summary"]


def test_fill_candidates_keep_atoms_in_the_model(tmp_path):
    from Bio import PDB

    from mlmm.core.residue_data import AMINO_ACIDS
    from mlmm.workflows.selection import BACKBONE_HEAVY, classify_residues

    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(source))
    center = [r for r in structure.get_residues() if r.get_resname() == "LIG"]
    units, fill = classify_residues(structure, center, True, amino_acids=AMINO_ACIDS)

    assert fill
    for fid, unit in fill:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        side = [a for a in res if a.get_name() not in BACKBONE_HEAVY and a.element != "H"]
        assert side, f"{res.get_resname()} {fid[3][1]} has no atom left without its main chain"
        if unit.reason == "hydrogen bond":
            assert any(a.element in ("N", "O") for a in side)


def test_fit_atom_range_removes_by_six_tiers():
    units = {
        "glu_first": Unit(1, True, 3.0, "shell", charged=True),
        "ser_first": Unit(1, True, 2.0, "shell"),
        "phe_first": Unit(1, False, 3.4, "shell"),
        "lys_second": Unit(2, True, 5.0, "salt bridge", charged=True),
        "asn_second": Unit(2, True, 4.0, "metal coordination"),
    }

    kept, _, removed, _ = fit_atom_range(units, [], lambda ids: 10 * len(ids), max_atoms=10, min_atoms=0)
    assert [fid for fid, _ in removed] == ["asn_second", "phe_first", "lys_second", "ser_first"]
    assert kept == {"glu_first"}


def test_chargeable_residues_are_classified_by_type(tmp_path):
    from Bio import PDB

    from mlmm.core.residue_data import AMINO_ACIDS
    from mlmm.workflows.selection import classify_residues

    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(source))
    center = [r for r in structure.get_residues() if r.get_resname() == "LIG"]
    units, _fill = classify_residues(structure, center, True, amino_acids=AMINO_ACIDS)
    by_name = {structure[f[1]][f[2]].child_dict[f[3]].get_resname(): u for f, u in units.items()}
    assert by_name["GLU"].tier == 5   # first sphere, chargeable
    assert by_name["LYS"].tier == 3   # second sphere (salt bridge), chargeable


# A center carbon 3.0 Å from the PRO 4 CG and more than 5 Å from every other heavy atom.
PRO_SITE = (12.239, 11.973, -2.789)


def test_proline_n_side_neighbor_keeps_only_the_peptide_bond(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", PRO_SITE)])
    output = tmp_path / "model.pdb"
    result = extract_rule([str(source)], "LIG", [str(output)])

    residues = _residues(output)
    assert set(residues) == {("ASP", 3), ("PRO", 4)}
    assert {a for a in residues[("ASP", 3)] if not a.startswith("H")} == {"CA", "C", "O"}
    assert result["charge_summary"]["total_charge"] == 0  # ASP 3 has no side chain


def test_altloc_input_keeps_residue_numbers_in_the_output_pdb(tmp_path):
    plain = _write(tmp_path / "plain.pdb", [("C1", GLU_SITE)])
    lines = []
    for line in plain.read_text(encoding="utf-8").splitlines(keepends=True):
        if line.startswith("ATOM"):
            resseq = int(line[22:26])
            number, icode = (113, "A") if resseq == 14 else (100 + resseq, " ")
            line = f"{line[:22]}{number:>4}{icode}{line[27:]}"
            if line[17:20] == "GLU" and line[12:16].strip() == "OE1":
                x = float(line[30:38])
                lines.append(f"{line[:16]}A{line[17:54]}{0.6:>6.2f}{line[60:]}")
                line = f"{line[:16]}B{line[17:30]}{x + 0.2:>8.3f}{line[38:54]}{0.4:>6.2f}{line[60:]}"
        lines.append(line)
    lines = [f"{l[:6]}{i:>5}{l[11:]}" if l.startswith(("ATOM", "HETATM")) else l
             for i, l in enumerate(lines, start=1)]
    source = tmp_path / "altloc.pdb"
    source.write_text("".join(lines), encoding="utf-8")
    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)])

    ids = {(line[17:20].strip(), line[21], line[22:27].strip())
           for line in output.read_text(encoding="utf-8").splitlines()
           if line.startswith(("ATOM", "HETATM")) and line[17:20] != "LKH"}
    assert ids == {("GLU", "A", "112"), ("LYS", "A", "113A"), ("LIG", "A", "200")}


def _one_residue(tmp_path, resname, names):
    from Bio import PDB

    path = tmp_path / f"{resname}.pdb"
    path.write_text("".join(
        _atom_line("ATOM", i, name, resname, 1, (1.5 * i, 0.0, 0.0), name[0])
        for i, name in enumerate(names, start=1)
    ) + "END\n", encoding="utf-8")
    return next(PDB.PDBParser(QUIET=True).get_structure("s", str(path)).get_residues())


HIS_HEAVY = ["N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"]


@pytest.mark.parametrize(
    ("resname", "names", "expected"),
    [
        ("HIS", HIS_HEAVY, [(1, {"ND1", "NE2"})]),                        # no H: read as a cation
        ("HIS", HIS_HEAVY + ["H", "HD1", "HE1", "HD2"], []),               # HD1 only: neutral
        ("HIS", HIS_HEAVY + ["H", "HE2", "HE1", "HD2"], []),               # HE2 only: neutral
        ("HIS", HIS_HEAVY + ["H", "HD1", "HE2", "HE1", "HD2"], [(1, {"ND1", "NE2"})]),
        ("HIP", HIS_HEAVY, [(1, {"ND1", "NE2"})]),
        ("HID", HIS_HEAVY, []),
        ("ALA", ["N", "CA", "C", "O", "CB", "OXT"], [(-1, {"O", "OXT"})]),
        ("LYS", ["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ", "OXT"],
         [(1, {"NZ"}), (-1, {"O", "OXT"})]),
        ("CSD", ["N", "CA", "C", "O", "CB", "SG", "OD1", "OD2"], [(-1, {"OD1", "OD2"})]),
        ("ALA", ["N", "CA", "C", "O", "CB"], []),
    ],
)
def test_charged_groups_for_salt_bridges(tmp_path, resname, names, expected):
    from mlmm.workflows.selection import _charged_groups

    groups = _charged_groups(_one_residue(tmp_path, resname, names))
    assert [(sign, {a.get_name() for a in atoms}) for sign, atoms in groups] == expected


def test_c_terminal_main_chain_of_a_selected_residue_brings_no_salt_bridge(tmp_path):
    # ALA 1 touches the center with CB only, so its C-terminal O/OXT stay out of the model;
    # LYS 5 NZ is 2.8 Å from that OXT and far from the center and from CB.
    rows = [
        ("ATOM", "N", "ALA", 1, (0.0, 0.0, 0.0)), ("ATOM", "CA", "ALA", 1, (1.46, 0.0, 0.0)),
        ("ATOM", "C", "ALA", 1, (2.0, 1.42, 0.0)), ("ATOM", "O", "ALA", 1, (1.3, 2.42, 0.0)),
        ("ATOM", "OXT", "ALA", 1, (3.25, 1.6, 0.0)), ("ATOM", "CB", "ALA", 1, (2.0, -0.8, 1.2)),
    ]
    for i, name in enumerate(("NZ", "CE", "CD", "CG", "CB", "CA", "N")):
        rows.append(("ATOM", name, "LYS", 5, (4.25 + 1.5 * i, 4.2, 0.0)))
    rows += [("ATOM", "C", "LYS", 5, (11.75, 5.7, 0.0)), ("ATOM", "O", "LYS", 5, (11.75, 6.9, 0.0)),
             ("HETATM", "C1", "LIG", 200, (2.0, -2.3, 3.6))]
    source = tmp_path / "in.pdb"
    source.write_text("".join(_atom_line(rec, i, name, resname, resseq, xyz, name[0])
                              for i, (rec, name, resname, resseq, xyz) in enumerate(rows, start=1))
                      + "END\n", encoding="utf-8")
    output = tmp_path / "model.pdb"
    extract_rule([str(source)], "LIG", [str(output)], ligand_charge="ALA:0,LYS:1")

    residues = _residues(output)
    assert set(residues) == {("ALA", 1)}
    assert _heavy_names(residues, ("ALA", 1)) == {"CB"}


def _peptide_rows(rename=None, skip=(), max_resseq=None):
    """(record, name, resname, resseq, xyz) rows of the test peptide."""
    rows = []
    for row in _PEPTIDE.splitlines():
        resseq, resname, name, x, y, z = row.split()
        resseq = int(resseq)
        if (max_resseq is not None and resseq > max_resseq) or (resseq, name) in skip:
            continue
        resname = (rename or {}).get(resseq, resname)
        rows.append(("ATOM", name, resname, resseq, (float(x), float(y), float(z))))
    return rows


def _write_rows(path, rows):
    path.write_text("".join(_atom_line(rec, i, name, resname, resseq, xyz, name[0])
                            for i, (rec, name, resname, resseq, xyz) in enumerate(rows, start=1))
                    + "END\n", encoding="utf-8")
    return path


def test_side_chain_polarity_does_not_count_the_main_chain(tmp_path):
    # ALA 1 touches the center carbon with CB only; its main-chain O is 3.0 Å from the center O.
    from Bio import PDB
    from mlmm.workflows.selection import classify_residues

    rows = [("ATOM", "N", "ALA", 1, (0.0, 0.0, 0.0)), ("ATOM", "CA", "ALA", 1, (1.46, 0.0, 0.0)),
            ("ATOM", "C", "ALA", 1, (2.0, 1.42, 0.0)), ("ATOM", "O", "ALA", 1, (1.3, 2.42, 0.0)),
            ("ATOM", "CB", "ALA", 1, (2.0, -0.8, 1.2)),
            ("HETATM", "C1", "LIG", 200, (2.0, -2.3, 3.6)), ("HETATM", "O1", "LIG", 200, (1.3, 2.42, 3.0))]
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(_write_rows(tmp_path / "in.pdb", rows)))
    residues = {r.get_resname(): r for r in structure.get_residues()}
    units, _ = classify_residues(structure, [residues["LIG"]], True)

    assert units[residues["ALA"].get_full_id()].polar is False
    assert [u.polar for uid, u in units.items() if isinstance(uid, PeptideUnit)] == [True]


def test_fit_atom_range_does_not_report_a_unit_that_comes_back():
    a, b = ("s", 0, "A", (" ", 1, " ")), ("s", 0, "A", (" ", 2, " "))
    units = {a: Unit(sphere=2, polar=False, distance=5.0, reason="x"),   # removed first
             b: Unit(sphere=2, polar=True, distance=5.0, reason="x")}

    def count(ids):  # a is always in the model, as a --selected-resn residue is
        return 37 + (5 if b in ids else 0)

    kept, n_atoms, removed, added = fit_atom_range(units, [], count, max_atoms=40, min_atoms=0)
    assert (kept, n_atoms, [fid for fid, _ in removed], added) == ({a}, 37, [b], [])


def test_fit_atom_range_removes_a_disulfide_pair():
    a, b = ("s", 0, "A", (" ", 1, " ")), ("s", 0, "A", (" ", 2, " "))
    units = {a: Unit(sphere=2, polar=False, distance=5.0, reason="x"),
             b: Unit(sphere=2, polar=False, distance=6.0, reason="x")}

    def count(ids):  # each CYS brings the other
        return 2 + (9 if a in ids or b in ids else 0)

    kept, n_atoms, removed, added = fit_atom_range(units, [], count, max_atoms=10, min_atoms=0)
    assert (kept, n_atoms, [fid for fid, _ in removed]) == (set(), 2, [b, a])  # farther first


def test_fit_atom_range_fills_up_to_min_atoms_after_removals():
    x, z, w = (("s", 0, "A", (" ", i, " ")) for i in (1, 2, 3))
    units = {x: Unit(sphere=2, polar=False, distance=5.0, reason="x")}
    fill = [(z, Unit(sphere=2, polar=True, distance=4.0, reason="hydrogen bond")),
            (w, Unit(sphere=2, polar=False, distance=6.0, reason="nearest"))]
    size = {x: 20, z: 8, w: 10}

    def count(ids):
        return 10 + sum(size[i] for i in ids)

    kept, n_atoms, removed, added = fit_atom_range(units, fill, count, max_atoms=25, min_atoms=22)
    assert (kept, n_atoms, [fid for fid, _ in removed], [fid for fid, _ in added]) == ({z}, 18, [x], [z])


def test_end_cap_reached_by_a_peptide_unit_is_kept_whole(tmp_path):
    # NME 3 built on residue 3; the center touches the ALA 2 main-chain O (unit ALA 2 - NME 3).
    xyz = {(resseq, name): pos for _, name, _, resseq, pos in _peptide_rows()}
    rows = _peptide_rows(max_resseq=2)
    rows += [("ATOM", "N", "NME", 3, xyz[(3, "N")]), ("ATOM", "H", "NME", 3, xyz[(3, "H")]),
             ("ATOM", "CH3", "NME", 3, xyz[(3, "CA")]), ("ATOM", "HH31", "NME", 3, xyz[(3, "HA")])]
    rows.append(("HETATM", "C1", "LIG", 200, BACKBONE_SITE))
    output = tmp_path / "model.pdb"
    result = extract_rule([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)], ligand_charge="NME:0")

    assert set(_residues(output)[("NME", 3)]) == {"N", "H", "CH3", "HH31"}
    assert result["uncapped_boundaries"] == []


def test_proline_brought_for_a_proline_brings_its_own_n_side_neighbor(tmp_path):
    # Residue 3 renamed PRO: PRO 4 brings PRO 3, whose ring N needs ALA 2.
    rows = _peptide_rows(rename={3: "PRO"}, skip={(3, "H")}) + [("HETATM", "C1", "LIG", 200, PRO_SITE)]
    output = tmp_path / "model.pdb"
    result = extract_rule([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)], ligand_charge="PRO:0")

    residues = _residues(output)
    assert {("ALA", 2), ("PRO", 3), ("PRO", 4)} <= set(residues)
    assert _heavy_names(residues, ("ALA", 2)) == {"CA", "C", "O"}
    assert result["uncapped_boundaries"] == []


@pytest.mark.parametrize(("metal", "distance", "coordinates"), [
    ("ZN", 2.1, True), ("ZN", 2.9, False), ("PB", 2.9, True), ("PB", 3.1, False),
    ("K", 3.1, True), ("K", 3.3, False), ("CS", 3.4, True), ("CS", 3.6, False),
])
def test_water_on_a_metal_center_is_first_sphere(tmp_path, metal, distance, coordinates):
    from Bio import PDB
    from mlmm.workflows.selection import classify_residues

    rows = [("HETATM", metal, metal, 200, (0.0, 0.0, 0.0)), ("HETATM", "O", "HOH", 301, (distance, 0.0, 0.0))]
    path = tmp_path / "in.pdb"
    path.write_text("".join(_atom_line(rec, i, name, resname, resseq, xyz, metal if name == metal else "O")
                            for i, (rec, name, resname, resseq, xyz) in enumerate(rows, start=1))
                    + "END\n", encoding="utf-8")
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(path))
    residues = {r.get_resname(): r for r in structure.get_residues()}
    units, _ = classify_residues(structure, [residues[metal]], True)

    water = units.get(residues["HOH"].get_full_id())
    assert (water is not None) == coordinates
    if coordinates:
        assert (water.sphere, water.polar) == (1, True)


# A center carbon 3.3 Å from the ACE 1 methyl (built on MET 1 CA) and 4.8 Å from every other heavy atom.
ACE_SITE = (2.884, 6.153, 1.735)


def test_end_cap_touching_a_center_with_its_methyl_is_kept_whole(tmp_path):
    xyz = {(resseq, name): pos for _, name, _, resseq, pos in _peptide_rows()}
    rows = [("ATOM", "CH3", "ACE", 1, xyz[(1, "CA")]), ("ATOM", "C", "ACE", 1, xyz[(1, "C")]),
            ("ATOM", "O", "ACE", 1, xyz[(1, "O")]), ("ATOM", "H1", "ACE", 1, xyz[(1, "HA")])]
    rows += [r for r in _peptide_rows() if r[3] >= 2]
    rows.append(("HETATM", "C1", "LIG", 200, ACE_SITE))
    output = tmp_path / "model.pdb"
    result = extract_rule([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)], ligand_charge="ACE:0")

    residues = _residues(output)
    assert set(residues[("ACE", 1)]) == {"CH3", "C", "O", "H1"}
    assert result["uncapped_boundaries"] == []


def test_cli_reports_centers_above_the_atom_limit_as_a_usage_error(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE), ("C2", (40.0, 40.0, 40.0))])
    result = CliRunner().invoke(cli, [
        "-i", str(source), "-c", "LIG", "-o", str(tmp_path / "m.pdb"), "--selection", "rule", "--max", "1"])
    assert result.exit_code == 2
    assert result.output.splitlines()[-1] == (
        "Error: The centers and --selected-resn alone give 2 atoms, more than --max-atoms 1.")
