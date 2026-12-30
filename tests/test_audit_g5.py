"""CPU regressions for topology preparation and ONIOM I/O."""

import subprocess
from types import SimpleNamespace

import click
import numpy as np
import pytest
from click.testing import CliRunner

from mlmm.workflows import define_layer, mm_parm, oniom_export, oniom_import


def _atom(index, ff_type, element, charge=0.0, radius=1.5, epsilon=0.1):
    return SimpleNamespace(
        idx=index, atom_type=ff_type, atomic_number=element, charge=charge,
        rmin=radius, epsilon=epsilon, xx=float(index), xy=0.0, xz=0.0,
    )


def _bond(first, second, k=340.0, req=1.09):
    return SimpleNamespace(atom1=first, atom2=second, type=SimpleNamespace(k=k, req=req))


def test_gaussian_ion_type_does_not_contain_charge_delimiter():
    atoms = [
        _atom(0, "Cl-", 17, -1),
        _atom(1, "Br-", 35, -1),
        _atom(2, "I-", 53, -1),
        _atom(3, "F-", 9, -1),
        _atom(4, "Na+", 11, 1),
    ]
    parm = SimpleNamespace(atoms=atoms, bonds=[])
    coords, _ = oniom_export._write_gaussian_coordinates(parm, {0}, {0})
    parameters = oniom_export._write_gaussian_ff_params(parm)
    vdw_types = {line.split()[1] for line in parameters.splitlines() if line.startswith("VDW ")}
    for line, atom in zip(coords.splitlines(), atoms):
        _, label, charge = line.split()[0].split("-", 2)
        assert label.isalnum()
        assert float(charge) == atom.charge
        assert label in vdw_types
    assert len(vdw_types) == len(atoms)


def test_gaussian_triangular_water_keeps_bonds_and_has_all_angle_parameters():
    oxygen, h1, h2 = [_atom(i, t, e) for i, (t, e) in enumerate(
        (("OW", 8), ("HW", 1), ("HW", 1))
    )]
    parm = SimpleNamespace(
        atoms=[oxygen, h1, h2], angles=[],
        bonds=[_bond(oxygen, h1, 553, 0.9572), _bond(oxygen, h2, 553, 0.9572),
               _bond(h1, h2, 553, 1.5136)],
    )
    _, connectivity = oniom_export._write_gaussian_coordinates(parm, set(), set())
    parameters = oniom_export._write_gaussian_ff_params(parm)
    assert connectivity.splitlines() == ["1 2 1.0 3 1.0", "2 3 1.0", "3"]
    assert "HrmStr1 HW HW 553.000000 1.513600" in parameters
    angles = {
        tuple(line.split()[1:4]): float(line.split()[4])
        for line in parameters.splitlines() if line.startswith("HrmBnd1 ")
    }
    assert angles == {("HW", "OW", "HW"): 0.0, ("HW", "HW", "OW"): 0.0}


@pytest.mark.parametrize("preset", ["ff14SB", "ff19SB"])
def test_gaussian_alpha_carbon_link_has_amber_parameters(tmp_path, preset):
    pmd = pytest.importorskip("parmed")
    _leap(tmp_path, preset, "unit = sequence { ALA ALA ALA }\n"
         "saveamberparm unit peptide.parm7 peptide.rst7")
    parm = pmd.load_file(str(tmp_path / "peptide.parm7"), xyz=str(tmp_path / "peptide.rst7"))
    middle = parm.residues[1]
    ca = next(atom for atom in middle.atoms if atom.name == "CA")
    cb = next(atom for atom in middle.atoms if atom.name == "CB")
    sidechain = {cb.idx, *(atom.idx for atom in cb.bond_partners if atom.name.startswith("H"))}
    qm = {atom.idx for atom in parm.atoms} - sidechain
    specs = oniom_export._build_link_atom_specs(parm, qm)
    coords, _ = oniom_export._write_gaussian_coordinates(parm, qm, qm, link_specs=specs)
    assert coords.splitlines()[cb.idx].split()[-2:] == ["H-H1", str(ca.idx + 1)]
    # Gaussian's independent CMAP check requires a CMAP-free topology.
    if parm.cmaps:
        parm.cmaps.clear()
        parm.write_parm(str(tmp_path / "peptide.parm7"))
    layer_pdb = tmp_path / "layered.pdb"
    parm.save(str(layer_pdb))
    lines = layer_pdb.read_text().splitlines(keepends=True)
    atom_lines = [i for i, line in enumerate(lines) if line.startswith(("ATOM  ", "HETATM"))]
    for atom_index, line_index in enumerate(atom_lines):
        line = lines[line_index]
        lines[line_index] = line[:60] + ("  0.00" if atom_index in qm else " 10.00") + line[66:]
    layer_pdb.write_text("".join(lines))
    output = tmp_path / "job.gjf"
    oniom_export.export_gaussian(
        tmp_path / "peptide.parm7", None, output, input_path=layer_pdb,
    )
    text = output.read_text()
    parent_type = ca.type
    assert f"HrmStr1 {parent_type} H1 340.000000 1.090000" in text or (
        f"HrmStr1 H1 {parent_type} 340.000000 1.090000" in text
    )
    assert f"HrmBnd1 H1 {parent_type} H1 35.000000 109.500000" in text
    assert any(line.startswith("AmbTrs ") and parent_type in line.split()[2:4]
               and "H1" in (line.split()[1], line.split()[4])
               for line in text.splitlines())


def test_gaussian_preserves_distinct_gaff2_and_lipid_atom_types():
    atoms = [
        _atom(0, "ca", 6, radius=1.8606, epsilon=0.0988),
        _atom(1, "cA", 6, radius=1.908, epsilon=0.1094),
    ]
    parm = SimpleNamespace(atoms=atoms, bonds=[])
    coords, _ = oniom_export._write_gaussian_coordinates(parm, {0}, {0})
    parameters = oniom_export._write_gaussian_ff_params(parm)
    labels = [line.split()[0].split("-")[1] for line in coords.splitlines()]
    assert labels[0] == "LCA"
    assert len({label.upper() for label in labels}) == len(atoms)
    assert f"VDW {labels[0]} 1.860600 0.098800" in parameters
    assert f"VDW {labels[1]} 1.908000 0.109400" in parameters


def test_gaussian_renaming_avoids_collision_with_native_type_labels():
    atoms = [_atom(0, "ca", 6), _atom(1, "cA", 6), _atom(2, "UCA", 6), _atom(3, "T1", 6)]
    parm = SimpleNamespace(atoms=atoms, bonds=[_bond(atoms[0], atoms[1])])
    coords, _ = oniom_export._write_gaussian_coordinates(parm, {0}, {0})
    labels = [line.split()[0].split("-")[1] for line in coords.splitlines()]
    assert labels[0] == "LCA"
    assert labels[2:] == ["UCA", "T1"]
    assert len(set(labels)) == len(atoms)
    pair = " ".join(sorted(labels[:2]))
    assert f"HrmStr1 {pair} " in oniom_export._write_gaussian_ff_params(parm)


def _leap(tmp_path, preset, commands):
    if mm_parm.which("tleap") is None:
        pytest.skip("AmberTools tleap is required")
    leap_input = tmp_path / "make.in"
    leap_input.write_text(f"source leaprc.protein.{preset}\n{commands}\nquit\n")
    result = subprocess.run(
        [mm_parm.which("tleap"), "-f", leap_input.name], cwd=tmp_path,
        text=True, capture_output=True, timeout=30,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def _route(tmp_path, pdb, preset="ff19SB"):
    if mm_parm.missing_ambertools_commands():
        pytest.skip("AmberTools is required")
    work = tmp_path / "work"
    work.mkdir()
    try:
        return mm_parm.ambertools_route(
            pdb, str(tmp_path / "built"), {}, {}, False, work, preset, True,
            charge_method="bcc",
        )[0]
    except RuntimeError as error:
        logs = "\n".join(
            line for path in sorted(work.glob("tleap_*.log"))
            for line in path.read_text().splitlines()
            if "FATAL" in line or "Unknown residue" in line
        )
        pytest.fail(f"{error}\n{logs}")


def test_mm_parm_renames_amide_h_at_missing_loop(tmp_path):
    pmd = pytest.importorskip("parmed")
    _leap(tmp_path, "ff19SB", "unit = sequence { ALA ALA ALA ALA ALA ALA }\n"
         "savepdb unit peptide.pdb")
    source = tmp_path / "gap.pdb"
    lines = (tmp_path / "peptide.pdb").read_text().splitlines(keepends=True)
    source.write_text("".join(_first_residue_h1(line) for line in lines if not (
        line.startswith("ATOM") and int(line[22:26]) in {3, 4}
    )))
    assert any(line[12:16].strip() == "H" and line[22:26].strip() == "5"
               for line in source.read_text().splitlines())
    parm = pmd.load_file(str(_route(tmp_path, source)))
    assert {"H1", "H2", "H3"} <= {atom.name for atom in parm.residues[2].atoms}
    assert "OXT" in {atom.name for atom in parm.residues[1].atoms}


def test_mm_parm_removes_hg_from_bonded_cysteines(tmp_path):
    pmd = pytest.importorskip("parmed")
    _leap(tmp_path, "ff19SB", "unit = sequence { ACE CYS NME }\nsavepdb unit cysteine.pdb")
    chain = [line for line in (tmp_path / "cysteine.pdb").read_text().splitlines()
             if line.startswith("ATOM")]
    sg_x = next(float(line[30:38]) for line in chain if line[12:16].strip() == "SG")
    chain_a = [line[:21] + "A" + line[22:] for line in chain]
    chain_b = [
        f"{line[:6]}{i:5d}{line[11:21]}B{int(line[22:26]) + 10:4d}{line[26:30]}"
        f"{2 * (sg_x + 1) - float(line[30:38]):8.3f}{line[38:]}"
        for i, line in enumerate(chain, len(chain) + 1)
    ]
    source = tmp_path / "disulfide.pdb"
    source.write_text("\n".join([*chain_a, "TER", *chain_b, "END", ""]))
    parm = pmd.load_file(str(_route(tmp_path, source)))
    cysteines = [residue for residue in parm.residues if residue.name == "CYX"]
    assert len(cysteines) == 2
    assert all(atom.name != "HG" for residue in cysteines for atom in residue.atoms)
    assert any(bond.atom1.name == bond.atom2.name == "SG" for bond in parm.bonds)


def _pdb_record(serial, atom, residue, resid, xyz, element):
    x, y, z = xyz
    residue_field = residue if len(residue) == 4 else f"{residue:>3s} "
    return (f"HETATM{serial:5d} {atom:>4s} {residue_field}A{resid:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n")


def _first_residue_h1(line):
    if line.startswith("ATOM") and line[22:26].strip() == "1" and line[12:16].strip() == "H":
        return line[:12] + " H1 " + line[16:]
    return line


def test_mm_parm_unlisted_ligand_does_not_change_c_terminus(tmp_path):
    pmd = pytest.importorskip("parmed")
    _leap(tmp_path, "ff19SB", "unit = sequence { ALA ALA }\nsavepdb unit peptide.pdb")
    chain = [_first_residue_h1(line[:21] + "A" + line[22:])
             for line in (tmp_path / "peptide.pdb").read_text().splitlines(keepends=True)
             if line.startswith("ATOM") and line[12:16].strip() != "OXT"]
    methanol = [
        ("C1", (0, 0, 0), "C"), ("O1", (1.42, 0, 0), "O"),
        ("H1", (-0.37, 1.02, 0), "H"), ("H2", (-0.37, -0.51, 0.89), "H"),
        ("H3", (-0.37, -0.51, -0.89), "H"), ("H4", (1.74, -0.45, 0.78), "H"),
    ]
    source = tmp_path / "ligand.pdb"
    source.write_text("".join(chain + [
        _pdb_record(i, atom, "LIG", 3, (x + 20, y, z), element)
        for i, (atom, (x, y, z), element) in enumerate(methanol, len(chain) + 1)
    ]) + "END\n")
    parm = pmd.load_file(str(_route(tmp_path, source)))
    assert [residue.name for residue in parm.residues] == ["ALA", "ALA", "LIG"]
    assert "OXT" in {atom.name for atom in parm.residues[1].atoms}
    assert sum(atom.charge for atom in parm.atoms) == pytest.approx(0, abs=1e-4)


@pytest.mark.parametrize("preset", ["ff14SB", "ff19SB"])
def test_mm_parm_prepares_water_and_ion_aliases_with_native_parameters(tmp_path, preset):
    pmd = pytest.importorskip("parmed")
    waters = [
        ("SOL", ("OW", "HW1", "HW2")), ("TIP", ("OH2", "H1", "H2")),
        ("H2O", ("O", "1H", "2H")), ("DOD", ("O", "D1", "D2")),
        ("TIP3", ("O", "H1", "H2")),
    ]
    records = [
        ("NA", "NA+", 1, (5, 0, 0), "Na"),
        ("CL", "CL-", 2, (10, 0, 0), "Cl"),
        ("BE", "BE", 3, (15, 0, 0), "Be"),
    ]
    for resid, (name, (oxygen, h1, h2)) in enumerate(waters, 4):
        x = 5.0 * resid
        records.extend([
            (oxygen, name, resid, (x, 0, 0), "O"),
            (h1, name, resid, (x + 0.96, 0, 0), "H"),
            (h2, name, resid, (x - 0.24, 0.93, 0), "H"),
        ])
    source = tmp_path / "solvent.pdb"
    source.write_text("".join(_pdb_record(i, *row) for i, row in enumerate(records, 1)) + "END\n")
    parm = pmd.load_file(str(_route(tmp_path, source, preset)))
    assert sorted(atom.type for atom in parm.atoms) == sorted(
        ["OW", "HW", "HW"] * len(waters) + ["Na+", "Cl-", "Be2+"]
    )
    ions = {atom.type: atom.charge for atom in parm.atoms if atom.type not in {"OW", "HW"}}
    assert ions == pytest.approx({"Na+": 1, "Cl-": -1, "Be2+": 2})
    assert len(parm.bonds) == 3 * len(waters)


def test_mm_parm_reports_leap_error_after_temp_cleanup(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(_pdb_record(1, "C1", "LIG", 1, (0, 0, 0), "C") + "END\n")
    monkeypatch.setattr(mm_parm, "missing_ambertools_commands", lambda *_: [])
    run_dirs = []

    def failing_leap(cmd, cwd, logfile):
        run_dirs.append(cwd)
        logfile.write_text("Checking Unit.\nFATAL: Atom CA does not have a type.\n")
        return 31

    monkeypatch.setattr(mm_parm, "run", failing_leap)
    result = CliRunner().invoke(mm_parm.cli, ["-i", str(source), "-o", str(tmp_path / "built")])
    assert result.exit_code != 0
    assert run_dirs and not run_dirs[0].exists()
    assert "FATAL: Atom CA does not have a type." in result.output + str(result.exception)


def test_oniom_import_keeps_dotted_xyz_prefixes(tmp_path):
    runner = CliRunner()
    for step, x in (("R", 0.0), ("TS", 1.0)):
        gjf = tmp_path / f"step1.{step}.gjf"
        gjf.write_text(
            "#p oniom(hf/sto-3g:amber)\n\nONIOM\n\n0 1 0 1 0 1\n"
            f"C-CT-0.0 0 {x} 0 0 H\n\n"
        )
        result = runner.invoke(
            oniom_import.cli, ["-i", str(gjf), "-o", str(tmp_path / gjf.stem)]
        )
        assert result.exit_code == 0, result.output
    products = sorted(tmp_path.glob("*.xyz"))
    assert [path.name for path in products] == ["step1.R.xyz", "step1.TS.xyz"]
    assert [float(path.read_text().splitlines()[2].split()[1]) for path in products] == [0.0, 1.0]


def test_oniom_import_pdb_serial_overflow_preserves_fields(tmp_path):
    out = tmp_path / "layered.pdb"
    coords = np.tile([1.25, -2.5, 12.75], (100_001, 1))
    oniom_import._write_layered_pdb_without_ref(out, coords, ["C"] * len(coords), {99_999}, set())
    lines = out.read_text().splitlines()
    assert len(lines) == len(coords) + 1
    last_decimal, first_overflow, following = lines[-4:-1]
    assert last_decimal[6:11] == "99999"
    for line in (last_decimal, first_overflow, following):
        assert line[11] == " "
        assert [float(line[start:start + 8]) for start in (30, 38, 46)] == [1.25, -2.5, 12.75]
        assert line[76:78].strip() == "C"
    assert float(first_overflow[60:66]) == oniom_import.BFACTOR_ML


def test_define_layer_rejects_reversed_index_range():
    with pytest.raises(click.BadParameter, match="9-5"):
        define_layer._parse_indices_string("1-3,9-5", one_based=True)
