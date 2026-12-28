import shutil

import click
import pytest
from click.testing import CliRunner

from mlmm.workflows import mm_parm


@pytest.mark.skipif(shutil.which("tleap") is None, reason="needs AmberTools")
def test_leap_known_peptide_keeps_its_topology_with_ligand_options(tmp_path):
    import parmed

    (tmp_path / "peptide.in").write_text("\n".join([
        *mm_parm.LEAPRC_LINES[:2],
        "m = sequence { ACE ALA SEP ALA NME }",
        "savepdb m peptide.pdb", "quit", "",
    ]))
    leap_log = tmp_path / "peptide.log"
    assert mm_parm.run(["tleap", "-f", "peptide.in"], cwd=tmp_path, logfile=leap_log) == 0
    pdb = tmp_path / "peptide.pdb"
    assert any(line[12:16].strip() == "H" and line[17:20] == "SEP"
               for line in pdb.read_text().splitlines())

    def build(name, *options):
        out = tmp_path / name
        result = CliRunner().invoke(mm_parm.cli, ["-i", str(pdb), "--out-prefix", str(out), *options])
        assert result.exit_code == 0, result.output + repr(result.exception)
        if options:
            assert "SEP matched no residue needing parameters" in result.output
            assert "the value was not used" in result.output
        return parmed.load_file(f"{out}.parm7")

    def describe(top):
        bonds = {tuple(sorted((bond.atom1.idx, bond.atom2.idx))) for bond in top.bonds}
        return len(top.atoms), bonds, sum(atom.charge for atom in top.atoms)

    reference = build("reference")
    count, bonds, charge = describe(reference)
    assert [residue.name for residue in reference.residues] == ["ACE", "ALA", "SEP", "ALA", "NME"]
    for left, right in zip(reference.residues, reference.residues[1:]):
        carbon = next(atom.idx for atom in left.atoms if atom.name == "C")
        nitrogen = next(atom.idx for atom in right.atoms if atom.name == "N")
        assert tuple(sorted((carbon, nitrogen))) in bonds
    print(f"Without -l: {count} atoms, {len(bonds)} bonds, total charge {charge:.0f} e")
    for name, options in [
        ("charge", ["-l", "SEP:-2"]),
        ("charge_and_multiplicity", ["-l", "SEP:-2", "--ligand-mult", "SEP:3"]),
    ]:
        top = build(name, *options)
        actual_count, actual_bonds, actual_charge = describe(top)
        print(f"With {' '.join(options)}: {actual_count} atoms, {len(actual_bonds)} bonds, "
              f"total charge {actual_charge:.0f} e")
        assert (actual_count, actual_bonds, actual_charge) == (count, bonds, charge)
        assert top.parm_data == reference.parm_data


def _pdb(tmp_path, residues):
    source = tmp_path / "input.pdb"
    lines = []
    for index, (name, atoms) in enumerate(residues, 1):
        for atom, x in atoms:
            element = atom[0]
            lines.append(
                f"HETATM{len(lines) + 1:5d} {atom:>4s} {name} A{index:4d}    "
                f"{x:8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00          {element:>2s}\n"
            )
    source.write_text("".join(lines) + "END\n")
    return source


def _route(source, tmp_path, charge, mult, *, add_ter, charge_method="abcg2", shares=None):
    work = tmp_path / "work"
    work.mkdir()
    return mm_parm.ambertools_route(
        source, str(tmp_path / "out"), charge, mult, False, work, "ff19SB", add_ter,
        charge_method=charge_method, total_charge_shares=shares,
    )


def _unknown_on_first_pass(monkeypatch, name):
    calls = []

    def leap(cmd, cwd, logfile):
        assert cmd == ["tleap", "-f", "tleap_1.in"]
        calls.append(cmd[0])
        logfile.write_text(f"Unknown residue: {name}\n")
        return 1

    monkeypatch.setattr(mm_parm, "run", leap)
    return calls


@pytest.mark.parametrize("mult", [2, 3])
@pytest.mark.parametrize("method", ["abcg2", "bcc"])
def test_open_shell_charge_request_fails_for_unknown_ligand(monkeypatch, tmp_path, mult, method):
    source = _pdb(tmp_path, [("LIG", [("C", 0.), ("O", 1.2)])])
    calls = _unknown_on_first_pass(monkeypatch, "LIG")
    with pytest.raises(click.ClickException, match=r"multiplicity.*sqm.*--parm"):
        _route(source, tmp_path, {"LIG": 0}, {"LIG": mult}, add_ter=True,
               charge_method=method)
    assert calls == ["tleap"]


@pytest.mark.parametrize("add_ter", [False, True])
@pytest.mark.parametrize("listed_first", [False, True])
@pytest.mark.parametrize("via_share", [False, True])
def test_unknown_peptide_bonded_residue_cannot_be_parametrized_as_ligand(
    monkeypatch, tmp_path, add_ter, listed_first, via_share,
):
    names = ("DSN", "ALA") if listed_first else ("ALA", "DSN")
    source = _pdb(tmp_path, [(names[0], [("N", 0.), ("CA", 1.4), ("C", 2.9), ("O", 3.2)]),
                             (names[1], [("N", 4.25), ("CA", 5.7), ("C", 7.2)])])

    calls = _unknown_on_first_pass(monkeypatch, "DSN")
    charges = {"DSN": 0}
    with pytest.raises(click.ClickException, match=r"DSN.*peptide.*--parm"):
        _route(source, tmp_path, {} if via_share else charges, {}, add_ter=add_ter,
               shares=charges if via_share else None)
    assert calls == ["tleap"]
    if add_ter:
        assert "\nTER\n" not in (tmp_path / "work" / "fixed_withTER.pdb").read_text()


def test_unknown_peptide_bonded_residue_is_rejected_without_a_charge_option(monkeypatch, tmp_path):
    source = _pdb(tmp_path, [("ALA", [("N", 0.), ("CA", 1.4), ("C", 2.9), ("O", 3.2)]),
                             ("XAA", [("N", 4.25), ("CA", 5.7), ("C", 7.2)])])
    calls = _unknown_on_first_pass(monkeypatch, "XAA")
    with pytest.raises(click.ClickException, match=r"XAA.*peptide.*--parm"):
        _route(source, tmp_path, {}, {}, add_ter=False)
    assert calls == ["tleap"]


@pytest.mark.parametrize("add_h", [False, True])
def test_explicit_peptide_bond_across_ter_is_rejected(monkeypatch, tmp_path, add_h):
    source = _pdb(tmp_path, [("ALA", [("C", 0.)]), ("DSN", [("N", 1.35)])])
    first, second, _ = source.read_text().splitlines()
    source.write_text(f"{first}\nTER\n{second}\nCONECT    1    2\nEND\n")
    calls = _unknown_on_first_pass(monkeypatch, "DSN")
    if add_h:
        monkeypatch.setattr(mm_parm, "missing_ambertools_commands", lambda _paths: [])
        monkeypatch.setattr(
            mm_parm, "add_hydrogens_with_pdbfixer",
            lambda pdb, dst, ph: dst.write_text(f"{first}\nTER\n{second}\nEND\n"),
        )
        result = CliRunner().invoke(mm_parm.cli, [
            "-i", str(source), "-l", "DSN:0", "--add-h", "--no-add-ter",
            "--out-prefix", str(tmp_path / "complex"),
        ])
        assert result.exit_code == 1
        assert "DSN A   2 is peptide-bonded" in result.output
    else:
        with pytest.raises(click.ClickException, match=r"DSN.*peptide"):
            _route(source, tmp_path, {"DSN": 0}, {}, add_ter=False)
    assert calls == ["tleap"]


def test_ter_is_added_around_free_occurrence_of_listed_name(monkeypatch, tmp_path, capsys):
    source = _pdb(tmp_path, [
        ("ALA", [("C", 0.)]), ("LIG", [("N", 1.35), ("CA", 2.8), ("C", 4.3)]),
        ("ALA", [("N", 5.65)]), ("OTH", [("P", 10.)]),
        ("LIG", [("N", 20.), ("CA", 21.4), ("C", 22.9)]), ("OTH", [("P", 30.)]),
    ])

    def leap(cmd, cwd, logfile):
        assert cmd == ["tleap", "-f", "tleap_1.in"]
        logfile.write_text("")
        for output in ("complex.parm7", "complex.inpcrd"):
            (cwd / output).write_text("output")
        return 0

    monkeypatch.setattr(mm_parm, "run", leap)
    _route(source, tmp_path, {"LIG": 0}, {}, add_ter=True)
    assert "the value was not used" in capsys.readouterr().err
    lines = (tmp_path / "work" / "fixed_withTER.pdb").read_text().splitlines()
    boundaries = [int(line[22:26]) for line, following in zip(lines, lines[1:]) if following == "TER"]
    assert boundaries == [4, 5]


@pytest.mark.parametrize("name", ["DSN", "LIG"])
def test_free_residue_with_backbone_atom_names_still_parametrizes(monkeypatch, tmp_path, name):
    source = _pdb(tmp_path, [("ALA", [("C", 0.)]),
                             (name, [("N", 8.), ("CA", 9.4), ("C", 10.9)])])
    calls = []

    def leap(cmd, cwd, logfile):
        calls.append(cmd[0])
        if logfile.name == "tleap_2.log":
            for output in ("complex.parm7", "complex.inpcrd", "complex.pdb"):
                (cwd / output).write_text("output")
        return 0

    def parametrize(resname, charge, mult, workdir, charge_method):
        calls.append(resname)
        return workdir / f"{resname}.mol2", workdir / f"{resname}.frcmod"

    monkeypatch.setattr(mm_parm, "run", leap)
    monkeypatch.setattr(mm_parm, "parse_tleap_unknown_residues", lambda _log: {name})
    monkeypatch.setattr(mm_parm, "antechamber_parametrize", parametrize)
    assert all(product.is_file() for product in
               _route(source, tmp_path, {name: 0}, {}, add_ter=True))
    assert calls == ["tleap", name, "tleap"]


def test_ligand_multiplicity_error_is_visible_at_the_cli(monkeypatch, tmp_path):
    source = _pdb(tmp_path, [("LIG", [("C", 0.), ("O", 1.2)])])
    monkeypatch.setattr(mm_parm, "missing_ambertools_commands", lambda _paths: [])
    monkeypatch.setattr(mm_parm, "add_hydrogens_with_pdbfixer",
                        lambda pdb, dst, ph: shutil.copyfile(pdb, dst))
    calls = _unknown_on_first_pass(monkeypatch, "LIG")
    result = CliRunner().invoke(mm_parm.cli, [
        "-i", str(source), "--ligand-mult", "LIG:3", "--add-h",
        "--out-prefix", str(tmp_path / "complex"),
    ])
    assert result.exit_code == 1
    assert calls == ["tleap"]
    assert "Error: Residue LIG requests spin multiplicity 3." in result.output
    assert "via --parm" in result.output
