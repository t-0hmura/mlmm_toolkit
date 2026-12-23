"""CPU regressions for ML/MM structure setup and publication."""

from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

DATA = Path(__file__).resolve().parents[1] / "hessian_ff" / "tests" / "data" / "small"


@pytest.mark.parametrize("engine", ["gaussian", "orca"])
def test_oniom_export_validates_same_element_atom_identity(tmp_path, engine):
    pmd = pytest.importorskip("parmed")
    from mlmm.backends.mlmm_calc import apply_cmap_policy
    from mlmm.workflows import oniom_export

    parm = pmd.load_file(str(DATA / "p_complex.parm7"))
    apply_cmap_policy(parm, False)
    topology = tmp_path / "system.parm7"
    parm.save(str(topology))
    (tmp_path / "system.ORCAFF.prms").write_text("existing parameters\n")
    export = getattr(oniom_export, f"export_{engine}")
    original = DATA / "p_complex_layered.pdb"
    output = tmp_path / "output.in"
    export(topology, None, output, input_path=original)
    previous = output.read_bytes()

    text = original.read_text().splitlines(keepends=True)
    assert [text[i][12:16].strip() for i in (4, 7)] == ["CA", "C"]
    text[4], text[7] = text[7], text[4]
    swapped = tmp_path / "swapped.pdb"
    swapped.write_text("".join(text))
    with pytest.raises(ValueError, match="Atom-order mismatch"):
        export(topology, None, output, input_path=swapped)
    assert output.read_bytes() == previous
    export(topology, None, output, input_path=swapped, element_check=False)
    assert output.read_bytes() != previous


def test_define_layer_separates_an_ion_from_a_residue_with_its_number(tmp_path):
    from click.testing import CliRunner
    from mlmm.cli import cli

    def atom(record, serial, name, residue, number, x, element):
        return (
            f"{record:6s}{serial:5d} {name:4s} {residue:>3s} A{number:4d}    "
            f"{x:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{0:6.2f}          {element:>2s}\n"
        )

    source, output = tmp_path / "in.pdb", tmp_path / "out.pdb"
    source.write_text(
        atom("ATOM", 1, " N  ", "GLY", 5, 19.0, "N") + atom("ATOM", 2, " CA ", "GLY", 5, 20.4, "C")
        + atom("HETATM", 3, "CA  ", "CA", 5, 2.4, "CA") + atom("HETATM", 4, " O1 ", "LIG", 10, 0.0, "O") + "END\n"
    )
    result = CliRunner().invoke(cli, [
        "define-layer", "-i", str(source), "--model-indices", "4", "--movable-cutoff", "8", "-o", str(output),
    ])
    assert result.exit_code == 0, result.output
    layers = [float(line[60:66]) for line in output.read_text().splitlines() if line.startswith(("ATOM", "HETATM"))]
    assert layers == [20.0, 20.0, 10.0, 0.0]


def test_orca_export_reuses_only_the_force_field_file_of_its_topology(tmp_path, monkeypatch, capsys):
    pmd = pytest.importorskip("parmed")
    from types import SimpleNamespace

    from mlmm.backends.mlmm_calc import apply_cmap_policy
    from mlmm.workflows import oniom_export

    parm = pmd.load_file(str(DATA / "p_complex.parm7"))
    apply_cmap_policy(parm, False)
    topologies = []
    for name in ("original", "changed"):
        (tmp_path / name).mkdir()
        topologies.append(tmp_path / name / "system.parm7")
        parm.save(str(topologies[-1]))
        parm.atoms[0].charge += 0.125
        parm.atoms[1].charge -= 0.125
    converted = []

    def convert(argv, *, cwd, **_kwargs):
        converted.append(Path(argv[-1]))
        (Path(cwd) / "system.ORCAFF.prms").write_text(f"from {argv[-1]}\n")
        return SimpleNamespace(returncode=0, stdout="")

    monkeypatch.setattr(oniom_export.shutil, "which", lambda _name: "orca_mm")
    monkeypatch.setattr(oniom_export.subprocess, "run", convert)
    prms = tmp_path / "system.ORCAFF.prms"

    def export(topology, name):
        oniom_export.export_orca(
            topology, None, tmp_path / name, input_path=DATA / "p_complex_layered.pdb"
        )
        return (tmp_path / name).read_text()

    first = export(topologies[0], "first.inp")
    assert export(topologies[0], "again.inp") == first
    assert converted == topologies[:1]
    with pytest.raises(ValueError, match="made from a topology other than"):
        export(topologies[1], "second.inp")
    assert not (tmp_path / "second.inp").exists()
    assert prms.read_text() == f"from {topologies[0]}\n"
    prms.unlink()
    assert str(prms) in export(topologies[1], "second.inp")
    assert converted == topologies
    assert "check that it was made from" not in capsys.readouterr().out


@pytest.mark.parametrize("failure", ["replace", "alias"])
def test_mm_parm_preserves_previous_generation_on_pdb_failure(tmp_path, monkeypatch, failure):
    from mlmm.core import result_commit
    from mlmm.workflows import mm_parm

    source = DATA / "p_complex_layered.pdb"
    out = tmp_path / "out"
    pdb = out.with_suffix(".pdb")
    destinations = [out.with_suffix(ext) for ext in (".parm7", ".rst7", ".pdb")]
    for destination in destinations[:2]:
        destination.write_bytes(destination.suffix.encode())
    if failure == "alias":
        pdb.symlink_to(destinations[0])
        expected_error = "Amber output paths must be distinct"
    else:
        pdb.write_bytes(b".pdb")
        expected_error = "PDB publication failed"
    previous = [destination.read_bytes() for destination in destinations]

    def leap(_args, cwd, logfile):
        copyfile(DATA / "p_complex.parm7", cwd / "complex.parm7")
        (cwd / "complex.inpcrd").write_text("new restart\n")
        copyfile(source, cwd / "complex.pdb")
        logfile.write_text("")
        return 0

    replace = result_commit._replace_exact

    def fail_pdb(staged, destination):
        if destination == pdb:
            raise OSError("PDB publication failed")
        replace(staged, destination)

    monkeypatch.setattr(mm_parm, "ambertools_command_paths", lambda: {
        command: command for command in ("tleap", "antechamber", "parmchk2")
    })
    monkeypatch.setattr(mm_parm, "run", leap)
    monkeypatch.setattr(result_commit, "_replace_exact", fail_pdb)
    args = mm_parm.Args(source, str(out), {}, {}, False, False, False, False,
                       7.0, "ff19SB", out_prefix_given=True)
    with pytest.raises(OSError, match=expected_error):
        mm_parm.run_pipeline(args)
    assert [path.read_bytes() for path in destinations] == previous


def test_define_layer_rejects_ambiguous_partial_atom_match(tmp_path):
    from mlmm.workflows.define_layer import define_layers

    atom = "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    second = atom.replace("    1", "    2", 1).replace("0.000", "1.000", 1)
    full = tmp_path / "full.pdb"
    model = tmp_path / "model.pdb"
    out = tmp_path / "out.pdb"
    full.write_text(atom + second + "END\n")
    model.write_text(second + "END\n")
    with pytest.raises(ValueError, match="matches 2 input atoms.*indices"):
        define_layers(full, out, model_pdb=model)
    assert not out.exists()
    result = define_layers(full, out, model_indices=[1])
    assert result["ml_indices"] == [1]


def test_layer_and_embedding_cutoffs_keep_boundary_and_avoid_pair_matrix(monkeypatch):
    from ase import Atoms

    from mlmm.backends.mlmm_calc import MLMMCore
    from mlmm.workflows.define_layer import compute_layer_indices_by_residue

    xyz = np.array([[0., 0., 0.], [10., 0., 0.], [1., 0., 0.],
                    [np.nextafter(1., np.inf), 0., 0.], [9.4, .8, 0.],
                    [100., 0., 0.], [90., 0., 0.]])
    residues = [1, 2, 1, 1, 3, 3, 4]
    atoms = [{"idx": i, "coord": coord, "res_key": residue}
             for i, (coord, residue) in enumerate(zip(xyz, residues))]
    norm = np.linalg.norm
    shapes = []

    def counted_norm(array, *args, **kwargs):
        shapes.append(np.shape(array))
        return norm(array, *args, **kwargs)

    reference = norm(xyz[2:, None] - xyz[None, :2], axis=2).min(axis=1) <= 1.
    expected = tuple(i for i, inside in enumerate(reference, 2) if inside)
    monkeypatch.setattr(np.linalg, "norm", counted_norm)
    layers = compute_layer_indices_by_residue(atoms, [0, 1], 1.0)
    assert layers["movable_mm_indices"] == sorted({*expected, 5} if 4 in expected else expected)
    assert len(shapes) < len(xyz) - 2  # only cutoff-boundary rows need exact checks

    core = MLMMCore.__new__(MLMMCore)
    core.selection_indices = [0, 1]
    core.embedcharge_cutoff = 1.0
    core._embedding_reference_positions = xyz
    core._embedding_near_mm = set()
    ase_atoms = Atoms("C7", positions=xyz)
    assert core.embedding_point_charge_indices(ase_atoms) == expected
    assert all(len(shape) < 3 for shape in shapes)
    ase_atoms.translate([10, 10, 10])
    assert core.embedding_point_charge_indices(ase_atoms) == expected


def test_oniom_coordinates_update_without_per_atom_access(monkeypatch):
    from ase import Atoms
    from mlmm.backends.mlmm_calc import MLMMCore

    core = MLMMCore.__new__(MLMMCore)
    core.ml_ID = ["2", "4"]
    core.selection_indices = [1, 3]
    core.mlmm_links = []
    core.freeze_atoms = []
    core._charge_check_done = True
    core._atoms_real_tpl = Atoms("C4")
    core._atoms_model_tpl = Atoms("C2")
    core._atoms_model_LH_tpl = Atoms("C2")
    xyz = np.arange(12, dtype=float).reshape(4, 3)
    getitem = Atoms.__getitem__
    accesses = []

    def counted_getitem(self, idx):
        if isinstance(idx, (int, np.integer)):
            accesses.append(idx)
        return getitem(self, idx)

    monkeypatch.setattr(Atoms, "__getitem__", counted_getitem)
    real, model, capped, *_ = core._prep_3_layer_atoms(xyz)
    np.testing.assert_array_equal(real.positions, xyz)
    np.testing.assert_array_equal(model.positions, xyz[[1, 3]])
    np.testing.assert_array_equal(capped.positions, xyz[[1, 3]])
    assert accesses == []

    core.mlmm_links = [(2, 1)]
    core.link_atom_method = "scaled"
    core._link_g_factors = [0.5]
    core._atoms_model_LH_tpl = Atoms("C2H")
    _, _, capped, *_ = core._prep_3_layer_atoms(xyz)
    np.testing.assert_array_equal(capped.positions, [xyz[1], xyz[3], (xyz[0] + xyz[1]) / 2])


@pytest.mark.parametrize("header", ["", "2\ncomment\n"])
def test_integer_xyz_rows_with_or_without_header(tmp_path, header):
    from hessian_ff.loaders import load_coords

    source = tmp_path / "coords.xyz"
    source.write_text(header + "0 0 0\n1 2 3\n")
    np.testing.assert_array_equal(load_coords(source, natom=2), [[0, 0, 0], [1, 2, 3]])
