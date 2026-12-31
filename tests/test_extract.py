"""Boundary and utility tests for mlmm.workflows.extract."""

from __future__ import annotations

import io
import sys

import pytest

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="mlmm requires Python >= 3.12",
)


def _atom_line(
    serial: int,
    atom: str,
    resname: str,
    chain: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    record: str = "ATOM",
) -> str:
    return (
        f"{record:<6}{serial:>5} {atom:<4} {resname:>3} {chain:1}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{20.00:>6.2f}          {element:>2}\n"
    )


def _sample_pdb(*, swap_first_two_atoms: bool = False, drop_last_atom: bool = False) -> str:
    lines = [
        _atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N", "ATOM"),
        _atom_line(2, "CA", "ALA", "A", 1, 1.46, 0.0, 0.0, "C", "ATOM"),
        _atom_line(3, "C1", "GPP", "A", 2, 2.50, 0.0, 0.0, "C", "HETATM"),
        _atom_line(4, "ZN", "ZN", "A", 3, 4.50, 0.0, 0.0, "ZN", "HETATM"),
    ]
    if swap_first_two_atoms:
        lines[0], lines[1] = lines[1], lines[0]
    if drop_last_atom:
        lines = lines[:-1]
    lines.extend(["TER\n", "END\n"])
    return "".join(lines)


def _linear_peptide_pdb():
    names = {112: "CYS", 113: "THR", 114: "ASP"}
    sidechains = {
        "ALA": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB1", "H", 1.45, 2.55, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
        ),
        "CYS": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
            ("SG", "S", 1.45, 3.30, 0.0),
            ("HG", "H", 1.45, 4.60, 0.0),
        ),
        "THR": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB", "H", 0.55, 1.50, 0.6),
            ("OG1", "O", 1.45, 2.90, 0.0),
            ("HG1", "H", 1.45, 3.85, 0.0),
            ("CG2", "C", 2.55, 2.20, 0.6),
            ("HG21", "H", 2.55, 3.25, 0.6),
            ("HG22", "H", 3.45, 2.20, 1.1),
            ("HG23", "H", 2.55, 1.70, 1.5),
        ),
        "ASP": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
            ("CG", "C", 1.45, 3.00, 0.0),
            ("OD1", "O", 0.50, 3.80, 0.0),
            ("OD2", "O", 2.40, 3.80, 0.0),
        ),
    }
    lines = []
    serial = 1
    for offset, resseq in enumerate(range(108, 119)):
        base = offset * 4.2
        rn = names.get(resseq, "ALA")
        backbone = (
            ("N", "N", base, 0.0, 0.0),
            ("H", "H", base, -1.0, 0.0),
            ("CA", "C", base + 1.45, 0.0, 0.0),
            ("HA", "H", base + 1.45, -1.0, 0.0),
            ("C", "C", base + 2.90, 0.0, 0.0),
            ("O", "O", base + 3.50, 0.8, 0.0),
        )
        for atom, element, x, y, z in (*backbone, *((a, e, base + dx, dy, dz) for a, e, dx, dy, dz in sidechains[rn])):
            lines.append(
                _atom_line(
                    serial, atom, rn, "A", resseq,
                    x, y, z, element,
                )
            )
            serial += 1
    lines.append(_atom_line(serial, "C1", "PRD", "A", 200, 100.0, 0.0, 0.0, "C", "HETATM"))
    lines.extend(("TER\n", "END\n"))
    return "".join(lines)


def _residue_atoms(path):
    from Bio import PDB

    structure = PDB.PDBParser(QUIET=True).get_structure("model", path)
    return {
        residue.id[1]: {atom.get_name() for atom in residue}
        for residue in structure.get_residues()
        if residue.get_parent().id == "A"
    }


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_amino_acid_centers_preserve_contiguous_peptide(tmp_path, n_inputs):
    from mlmm.workflows.extract import extract_api

    sources = [tmp_path / f"state_{index}.pdb" for index in range(n_inputs)]
    outputs = [tmp_path / f"model_{index}.pdb" for index in range(n_inputs)]
    for source in sources:
        source.write_text(_linear_peptide_pdb(), encoding="utf-8")

    result = extract_api(
        [str(path) for path in sources],
        center="A:PRD,A:CYS:112,A:ASP:114",
        output=[str(path) for path in outputs],
        radius=2.6,
        add_linkh=True,
    )

    for output in outputs:
        atoms = _residue_atoms(output)
        for resseq in range(111, 116):
            assert {"N", "CA", "C"} <= atoms[resseq]
        assert "N" not in atoms[110]
        assert "C" not in atoms[116]
    assert result["n_link_hydrogens"] == 2


@pytest.mark.parametrize("exclude_backbone", [False, True])
def test_zero_radius_cuts_isolated_amino_acid_center_like_other_residues(
    tmp_path, exclude_backbone
):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.pdb"
    output = tmp_path / "model.pdb"
    source.write_text(_linear_peptide_pdb(), encoding="utf-8")
    result = extract_api(
        [str(source)], center="A:CYS:112", output=[str(output)],
        radius=0.0, exclude_backbone=exclude_backbone, add_linkh=True,
    )

    atoms = _residue_atoms(output)
    assert set(atoms) == {112}
    assert atoms[112] == {"CB", "HB2", "HB3", "SG", "HG"}
    assert result["n_link_hydrogens"] == 1
    assert result["uncapped_boundaries"] == []


@pytest.mark.parametrize("add_linkh", [True, False])
@pytest.mark.parametrize(
    ("kept_element", "other_element", "expect_warning"),
    [("N", "C", True), ("C", "N", False), ("C", "C", False), ("N", "ZN", False)],
)
def test_model_boundary_warns_for_covalent_cut_outside_link_positions(
    tmp_path, capsys, kept_element, other_element, expect_warning, add_linkh
):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.pdb"
    source.write_text(
        _atom_line(
            1, kept_element, "ONE", "A", 1, 0.0, 0.0, 0.0,
            kept_element, "HETATM",
        )
        + _atom_line(
            2, other_element, "TWO", "A", 2, 1.4, 0.0, 0.0,
            other_element, "HETATM",
        )
        + "END\n",
        encoding="utf-8",
    )
    result = extract_api(
        [str(source)],
        center="A:ONE:1",
        output=[str(tmp_path / "model.pdb")],
        radius=0.0,
        add_linkh=add_linkh,
    )

    warning = capsys.readouterr().err
    assert ("outside the carbon cut positions" in warning) is expect_warning
    assert len(result["uncapped_boundaries"]) == int(expect_warning)
    assert result["n_link_hydrogens"] == int(add_linkh and kept_element == "C")
    if expect_warning:
        assert result["uncapped_boundaries"][0]["kept"] == f"A:ONE:1:{kept_element}"


def _parse_structure(pdb_text: str, name: str):
    from Bio import PDB

    parser = PDB.PDBParser(QUIET=True)
    return parser.get_structure(name, io.StringIO(pdb_text))


def test_parse_res_tokens_accepts_supported_formats():
    from mlmm.workflows.extract import _parse_res_tokens

    parsed = _parse_res_tokens("123,123A,A:45,B:67C")
    assert parsed == [
        (None, 123, None),
        (None, 123, "A"),
        ("A", 45, None),
        ("B", 67, "C"),
    ]


@pytest.mark.parametrize("spec", ["", " ", "A:", "A-10", "A:1:2", "foo"])
def test_parse_res_tokens_rejects_invalid(spec):
    from mlmm.workflows.extract import _parse_res_tokens

    # ValueError is intentional — `resolve_substrate_residues` upstream
    # catches this to fall back to resname-based dispatch. CLI users still
    # see a clean error via render_cli_exception at the cli tail.
    with pytest.raises(ValueError):
        _parse_res_tokens(spec)


def test_parse_ligand_charge_option_numeric_and_mapping():
    from mlmm.workflows.extract import _parse_ligand_charge_option

    total, mapping = _parse_ligand_charge_option("-3")
    assert total == -3.0
    assert mapping is None

    total, mapping = _parse_ligand_charge_option("gpp:-3, mmt:-1")
    assert total is None
    assert mapping == {"GPP": -3.0, "MMT": -1.0}


def test_parse_ligand_charge_option_rejects_invalid_mapping():
    import click
    from mlmm.workflows.extract import _parse_ligand_charge_option

    # Invalid selectors use click.BadParameter for a clean command-line error.
    with pytest.raises(click.BadParameter, match="Invalid --ligand-charge token"):
        _parse_ligand_charge_option("GPP")


def test_strip_trailing_end_normalizes_newline():
    from mlmm.workflows.extract import _strip_trailing_END

    text = "ATOM\nEND\nEND\n"
    out = _strip_trailing_END(text)
    assert out == "ATOM\n"


def test_assert_atom_ordering_identical_passes_for_identical_structures():
    from mlmm.workflows.extract import _assert_atom_ordering_identical

    s1 = _parse_structure(_sample_pdb(), "s1")
    s2 = _parse_structure(_sample_pdb(), "s2")
    _assert_atom_ordering_identical([s1, s2])


def test_assert_atom_ordering_identical_raises_for_mismatch():
    from mlmm.workflows.extract import _assert_atom_ordering_identical

    s1 = _parse_structure(_sample_pdb(), "s1")
    s2 = _parse_structure(_sample_pdb(swap_first_two_atoms=True), "s2")

    with pytest.raises(ValueError, match="Atom order mismatch"):
        _assert_atom_ordering_identical([s1, s2])


def test_assert_atom_ordering_identical_raises_for_atom_count_mismatch():
    from mlmm.workflows.extract import _assert_atom_ordering_identical

    s1 = _parse_structure(_sample_pdb(), "s1")
    s2 = _parse_structure(_sample_pdb(drop_last_atom=True), "s2")

    with pytest.raises(ValueError, match="Atom count mismatch"):
        _assert_atom_ordering_identical([s1, s2])


def test_compute_charge_summary_total_charge_distribution():
    from mlmm.workflows.extract import compute_charge_summary

    structure = _parse_structure(_sample_pdb(), "s")
    all_res = list(structure.get_residues())
    selected_ids = {r.get_full_id() for r in all_res}
    substrate_ids = {r.get_full_id() for r in all_res if r.get_resname().upper() == "GPP"}

    summary = compute_charge_summary(
        structure,
        selected_ids,
        substrate_ids,
        ligand_charge=-2.0,
    )

    assert summary["protein_charge"] == 0.0
    assert summary["ligand_total_charge"] == -2.0
    assert summary["ion_total_charge"] == 2.0
    assert summary["total_charge"] == 0.0
    assert summary["unknown_residue_charges"]["GPP"] == -2.0


def test_compute_charge_summary_mapping_mode():
    from mlmm.workflows.extract import compute_charge_summary

    structure = _parse_structure(_sample_pdb(), "s")
    all_res = list(structure.get_residues())
    selected_ids = {r.get_full_id() for r in all_res}
    substrate_ids = {r.get_full_id() for r in all_res if r.get_resname().upper() == "GPP"}

    summary = compute_charge_summary(
        structure,
        selected_ids,
        substrate_ids,
        ligand_charge={"GPP": -3},
    )

    assert summary["ligand_total_charge"] == -3.0
    assert summary["ion_total_charge"] == 2.0
    assert summary["total_charge"] == -1.0


def test_compute_charge_summary_does_not_override_known_ion(monkeypatch):
    from mlmm.workflows import extract as extract_module

    structure = _parse_structure(_sample_pdb(), "s")
    all_res = list(structure.get_residues())
    selected_ids = {r.get_full_id() for r in all_res}
    substrate_ids = {
        r.get_full_id() for r in all_res if r.get_resname().upper() == "GPP"
    }
    warnings = []
    monkeypatch.setattr(
        extract_module,
        "_echo_warning",
        lambda msg, *args: warnings.append(
            extract_module._format_echo_message(msg, *args)
        ),
    )

    summary = extract_module.compute_charge_summary(
        structure,
        selected_ids,
        substrate_ids,
        ligand_charge="GPP:-3,ZN:3",
    )

    assert summary["ligand_total_charge"] == -3.0
    assert summary["ion_total_charge"] == 2.0
    assert summary["total_charge"] == -1.0
    assert len(warnings) == 1
    assert "ZN" in warnings[0]
    assert "matched no unknown" in warnings[0]


def test_compute_charge_summary_accepts_exact_known_ion_mapping(monkeypatch):
    from mlmm.workflows import extract as extract_module

    structure = _parse_structure(_sample_pdb(), "s")
    all_res = list(structure.get_residues())
    selected_ids = {r.get_full_id() for r in all_res}
    substrate_ids = {
        r.get_full_id() for r in all_res if r.get_resname().upper() == "GPP"
    }
    warnings = []
    monkeypatch.setattr(
        extract_module,
        "_echo_warning",
        lambda msg, *args: warnings.append(
            extract_module._format_echo_message(msg, *args)
        ),
    )

    summary = extract_module.compute_charge_summary(
        structure,
        selected_ids,
        substrate_ids,
        ligand_charge="GPP:-3,ZN:2",
    )

    assert summary["total_charge"] == -1.0
    assert warnings == []


def test_compute_charge_summary_terminus_cap_charges():
    """A kept terminal cap carries the ionized-terminus formal charge the internal
    residue charge omits: C-terminus carboxylate (OXT) -> -1, N-terminus ammonium
    (H1/H2/H3) -> +1. No correction unless the cap is kept (keep_ncap/ccap)."""
    from mlmm.workflows.extract import compute_charge_summary

    lines = [
        # chain A: C-terminal ALA (has OXT)
        _atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _atom_line(2, "H", "ALA", "A", 1, -0.5, -0.8, 0.0, "H"),
        _atom_line(3, "CA", "ALA", "A", 1, 1.5, 0.0, 0.0, "C"),
        _atom_line(4, "HA", "ALA", "A", 1, 1.5, 0.0, 1.0, "H"),
        _atom_line(5, "C", "ALA", "A", 1, 2.0, 1.4, 0.0, "C"),
        _atom_line(6, "O", "ALA", "A", 1, 1.3, 2.4, 0.0, "O"),
        _atom_line(7, "OXT", "ALA", "A", 1, 3.3, 1.4, 0.0, "O"),
        _atom_line(8, "CB", "ALA", "A", 1, 2.1, -1.2, 0.0, "C"),
        _atom_line(9, "HB1", "ALA", "A", 1, 2.1, -2.2, 0.0, "H"),
        _atom_line(10, "HB2", "ALA", "A", 1, 3.1, -1.2, 0.0, "H"),
        _atom_line(11, "HB3", "ALA", "A", 1, 1.5, -1.2, -0.9, "H"),
        "TER\n",
        # chain B: N-terminal ALA (has H1/H2/H3)
        _atom_line(12, "N", "ALA", "B", 1, 10.0, 0.0, 0.0, "N"),
        _atom_line(13, "H1", "ALA", "B", 1, 9.5, 0.8, 0.0, "H"),
        _atom_line(14, "H2", "ALA", "B", 1, 9.5, -0.8, 0.0, "H"),
        _atom_line(15, "H3", "ALA", "B", 1, 10.8, 0.0, 0.0, "H"),
        _atom_line(16, "CA", "ALA", "B", 1, 11.5, 0.0, 0.0, "C"),
        _atom_line(17, "HA", "ALA", "B", 1, 11.5, 0.0, 1.0, "H"),
        _atom_line(18, "C", "ALA", "B", 1, 12.0, 1.4, 0.0, "C"),
        _atom_line(19, "O", "ALA", "B", 1, 11.3, 2.4, 0.0, "O"),
        _atom_line(20, "CB", "ALA", "B", 1, 12.1, -1.2, 0.0, "C"),
        _atom_line(21, "HB1", "ALA", "B", 1, 12.1, -2.2, 0.0, "H"),
        _atom_line(22, "HB2", "ALA", "B", 1, 13.1, -1.2, 0.0, "H"),
        _atom_line(23, "HB3", "ALA", "B", 1, 11.5, -1.2, -0.9, "H"),
        "TER\n", "END\n",
    ]
    structure = _parse_structure("".join(lines), "term")
    res = list(structure.get_residues())
    cterm = next(r.get_full_id() for r in res if r.get_parent().id == "A")
    nterm = next(r.get_full_id() for r in res if r.get_parent().id == "B")
    sel = {r.get_full_id() for r in res}

    # caps not kept -> both ALA neutral (regression target: previously dropped)
    assert compute_charge_summary(structure, sel, set())["protein_charge"] == 0.0
    # C-cap kept (OXT) -> -1 carboxylate
    assert compute_charge_summary(structure, sel, set(), keep_ccap_ids={cterm})["protein_charge"] == -1.0
    # N-cap kept (NH3+) -> +1 ammonium
    assert compute_charge_summary(structure, sel, set(), keep_ncap_ids={nterm})["protein_charge"] == 1.0
    # both kept -> net 0
    assert compute_charge_summary(
        structure, sel, set(), keep_ncap_ids={nterm}, keep_ccap_ids={cterm}
    )["protein_charge"] == 0.0
def test_chain_resname_selector_limits_repeated_ligands_to_requested_chain():
    import io
    from Bio import PDB
    from mlmm.workflows.extract import resolve_substrate_residues

    pdb_text = (
        "HETATM    1  C1  SAM A  10       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C1  SAM A  20       1.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  C1  SAM B  10       2.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    structure = PDB.PDBParser(QUIET=True).get_structure(
        "repeated", io.StringIO(pdb_text)
    )
    assert [r.id[1] for r in resolve_substrate_residues(structure, "A:SAM")] == [10, 20]
    exact = resolve_substrate_residues(structure, "A:SAM:20")
    assert len(exact) == 1 and exact[0].get_parent().id == "A" and exact[0].id[1] == 20


def test_chain_resname_parser_accepts_ccd_and_negative_ids():
    from mlmm.workflows.extract import _parse_chain_resname_tokens

    assert _parse_chain_resname_tokens("A:1AB:-2C") == [("A", "1AB", -2, "C")]


def test_valid_selector_not_found_is_not_reinterpreted_as_resname():
    import io
    import pytest
    from Bio import PDB
    from mlmm.workflows.extract import resolve_substrate_residues

    structure = PDB.PDBParser(QUIET=True).get_structure(
        "single",
        io.StringIO(
            "HETATM    1  C1  SAM A  10       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
        ),
    )
    with pytest.raises(ValueError, match="A:999"):
        resolve_substrate_residues(structure, "A:999")
    with pytest.raises(ValueError, match="A:SAM:999"):
        resolve_substrate_residues(structure, "A:SAM:999")


def test_extract_cli_executes_real_command_path(tmp_path):
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli

    input_path = tmp_path / "complex.pdb"
    output_path = tmp_path / "pocket.pdb"
    input_path.write_text(_sample_pdb(), encoding="utf-8")

    result = CliRunner().invoke(
        root_cli,
        [
            "extract",
            "-i",
            str(input_path),
            "-c",
            "GPP",
            "-l",
            "GPP:-3",
            "--no-add-linkh",
            "-o",
            str(output_path),
        ],
    )

    assert result.exit_code == 0, result.output
    assert output_path.is_file()
    assert "GPP" in output_path.read_text(encoding="utf-8")


def _audit_structure(tmp_path, rows, name="input"):
    lines = []
    for serial, (atom, residue, number, x, element, record, chain, icode, segid) in enumerate(rows, 1):
        line = _atom_line(serial, atom, residue[:3], chain, number, x, 0.0, 0.0, element, record)
        line = line[:17] + f"{residue:>3}" + (" " if len(residue) < 4 else "") + line[21:]
        lines.append(line[:21] + chain + line[22:26] + icode + line[27:72] + f"{segid:4}" + line[76:])
    path = tmp_path / f"{name}.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return path


def test_extract_mixed_center_and_forced_selectors(tmp_path):
    from mlmm.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "SAM", 1, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "LIG", 2, 10.0, "C", "HETATM", "A", " ", ""),
        ("C1", "DRG", 3, 20.0, "C", "HETATM", "A", " ", ""),
        ("C1", "XXX", 4, 30.0, "C", "HETATM", "A", " ", ""),
    ])
    for n_inputs in (1, 2):
        outputs = [tmp_path / f"out{index}.pdb" for index in range(n_inputs)]
        extract_api(
            [str(source)] * n_inputs, "SAM,A:2", [str(path) for path in outputs],
            selected_resn="DRG,A:4", radius=0.0,
        )
        for output in outputs:
            assert {line[17:20] for line in output.read_text().splitlines()
                    if line.startswith("HETATM")} == {"SAM", "LIG", "DRG", "XXX"}


@pytest.mark.parametrize(("selector", "expected"), [("12A", "12A"), ("A:12A", "12A"), ("13P", "13P")])
def test_extract_digit_prefixed_residue_names(tmp_path, selector, expected):
    from mlmm.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("C1", "12A", 51, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "13P", 52, 5.0, "C", "HETATM", "A", " ", ""),
    ])
    residues = resolve_substrate_residues(load_structure(str(source), "test"), selector)
    assert [res.get_resname() for res in residues] == [expected]


def test_extract_ambiguous_numeric_residue_name(tmp_path):
    from mlmm.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("C1", "004", 51, 0.0, "C", "HETATM", "A", " ", ""),
        ("CB", "PRO", 4, 5.0, "C", "ATOM", "A", " ", ""),
    ])
    structure = load_structure(str(source), "test")
    with pytest.raises(ValueError, match="matches residue number.*and residue name.*A:004:51"):
        resolve_substrate_residues(structure, "004")
    assert [res.get_resname() for res in resolve_substrate_residues(structure, "A:004:51")] == ["004"]


def test_extract_rejects_empty_center_list(tmp_path):
    import click

    from mlmm.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", "")])
    output = tmp_path / "empty_model.pdb"
    with pytest.raises(click.BadParameter, match="names no residue"):
        extract_api([str(source)], ",", [str(output)])
    assert not output.exists()


@pytest.mark.parametrize("selector", ["A:SER:60", "A:60", "60"])
def test_extract_omitted_insertion_code_selects_blank(tmp_path, selector):
    from mlmm.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("CB", "SER", 60, 0.0, "C", "ATOM", "A", " ", ""),
        ("CB", "SER", 60, 5.0, "C", "ATOM", "A", "A", ""),
    ])
    structure = load_structure(str(source), "test")
    assert [res.id[2] for res in resolve_substrate_residues(structure, selector)] == [" "]
    assert [res.id[2] for res in resolve_substrate_residues(structure, "A:SER:60A")] == ["A"]


def test_extract_insertion_code_required_for_blank_chain(tmp_path):
    from mlmm.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [("CB", "SER", 60, 5.0, "C", "ATOM", " ", "A", "")])
    structure = load_structure(str(source), "test")
    with pytest.raises(ValueError, match="Add the insertion code, for example '60A'"):
        resolve_substrate_residues(structure, "60")


def _asp_sidechain_entries(resname, resseq, x0, chain, segid):
    return [
        ("CB", resname, resseq, x0, "C", "ATOM", chain, " ", segid),
        ("HB2", resname, resseq, x0 + 0.1, "H", "ATOM", chain, " ", segid),
        ("HB3", resname, resseq, x0 - 0.1, "H", "ATOM", chain, " ", segid),
        ("CG", resname, resseq, x0 + 0.2, "C", "ATOM", chain, " ", segid),
        ("OD1", resname, resseq, x0 + 0.3, "O", "ATOM", chain, " ", segid),
        ("OD2", resname, resseq, x0 + 0.4, "O", "ATOM", chain, " ", segid),
    ]


@pytest.mark.parametrize("normalize", [False, True])
def test_extract_distinct_segments_keep_both_aspartates_with_charge_override(tmp_path, normalize):
    from mlmm.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "LIG", 9, 0.0, "C", "HETATM", " ", " ", ""),
        *_asp_sidechain_entries("ASP", 1, 2.0, " ", "ONE"),
        *_asp_sidechain_entries("ASP", 1, -2.0, " ", "TWO"),
    ])
    if normalize:
        text = source.read_text()
        source.write_text(text[:6] + "A0000" + text[11:])
    for ligand_charge in (None, "LIG:0"):
        output = tmp_path / "single.pdb"
        result = extract_api([str(source)], "LIG", [str(output)], ligand_charge=ligand_charge)
        assert result["charge_summary"]["total_charge"] == -2.0
        assert sum(line.startswith("ATOM") and line[12:16].strip() == "CB" for line in output.read_text().splitlines()) == 2
    outputs = [tmp_path / f"multi{index}.pdb" for index in range(2)]
    result = extract_api([str(source)] * 2, "LIG", [str(path) for path in outputs])
    assert result["charge_summary"]["protein_charge"] == -2.0
    for output in outputs:
        assert sum(line.startswith("ATOM") and line[12:16].strip() == "CB" for line in output.read_text().splitlines()) == 2


def test_extract_multiple_inputs_keep_the_near_copy_of_repeated_residue(tmp_path):
    from mlmm.workflows.extract import extract_api

    inputs = [
        _audit_structure(tmp_path, [
            ("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", ""),
            *_asp_sidechain_entries("ASP", 2, 2.0, "A", segment),
            ("CB", "ALA", 9999, 70.0, "C", "ATOM", "A", " ", ""),
            *_asp_sidechain_entries("ASP", 2, 80.0, "A", segment),
        ], name=f"input{index}")
        for index, segment in enumerate(("PROA", ""))
    ]
    outputs = [tmp_path / f"model{index}.pdb" for index in range(2)]
    extract_api([str(path) for path in inputs], "LIG", [str(path) for path in outputs])
    for output in outputs:
        assert [float(line[30:38]) for line in output.read_text().splitlines()
                if line.startswith("ATOM") and line[17:20] == "ASP" and line[12:16].strip() == "CB"] == [2.0]


def test_extract_mixed_case_aspartate_retains_protein_charge_with_override(tmp_path):
    from mlmm.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", ""),
        *_asp_sidechain_entries("Asp", 2, 2.0, "A", ""),
    ])
    result = extract_api([str(source)], "LIG", [str(tmp_path / "model.pdb")], ligand_charge="LIG:-2")
    assert result["charge_summary"]["protein_charge"] == -1.0
    assert result["charge_summary"]["total_charge"] == -3.0


def test_extract_charge_summary_distinguishes_charged_and_neutral_sam(tmp_path, capsys):
    from mlmm.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "SAM", 1, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "SAM", 2, 5.0, "C", "HETATM", "A", " ", ""),
    ])
    result = extract_api(
        [str(source)], "A:SAM:1", [str(tmp_path / "model.pdb")],
        selected_resn="A:SAM:2", ligand_charge=1,
    )
    assert result["charge_summary"]["unknown_residue_charges"] == {"A:1 SAM": 1.0, "A:2 SAM": 0.0}
    assert "[extract] Ligand charges: A:1 SAM: 1, A:2 SAM: 0" in capsys.readouterr().out
