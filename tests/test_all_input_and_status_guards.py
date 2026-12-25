"""Guards against dropped force-field terms, wrong elements, held atoms and unconverged steps."""

from __future__ import annotations

from copy import copy
from pathlib import Path
from types import SimpleNamespace

import click
import numpy as np
import pytest
from click.testing import CliRunner

parmed = pytest.importorskip("parmed")

from mlmm.backends import mlmm_calc
from mlmm.cli.app import cli as root_cli
from mlmm.core.dft_settings import drop_defaults_given_in_pyscf
from mlmm.core.utils import require_movable_atoms_in_hessian
from mlmm.workflows import path_search

SMOKE = Path(__file__).parent / "smoke"
PARM7 = SMOKE / "p_complex.parm7"
LAYERED = SMOKE / "p_complex_layered.pdb"


def _model_pdb(path: Path) -> Path:
    lines = [l for l in LAYERED.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    path.write_text("\n".join(l for l in lines if float(l[60:66]) < 1) + "\nEND\n")
    return path


def test_model_topology_keeps_the_c4_terms_of_12_6_4_parameters(tmp_path):
    from parmed.amber import AmberFormat

    real = AmberFormat(str(PARM7))
    n_types = real.parm_data["POINTERS"][1]
    n_pairs = n_types * (n_types + 1) // 2
    real.add_flag("LENNARD_JONES_CCOEF", "5E16.8", data=[float(i + 1) for i in range(n_pairs)])
    parm7 = tmp_path / "c4.parm7"
    real.write_parm(str(parm7))
    top = parmed.load_file(str(parm7), xyz=str(LAYERED))
    for selection in (list(range(5, 25)), list(range(40, 70))):  # fewer atom types than the whole
        model = tmp_path / "model.parm7"
        mlmm_calc.write_model_parm7(top, selection, parm7, tmp_path / "x.rst7", model, tmp_path / "m.rst7", True)
        cut = AmberFormat(str(model)).parm_data
        n_cut = cut["POINTERS"][1]

        def value(data, n, i, j):
            types = data["ATOM_TYPE_INDEX"]
            slot = data["NONBONDED_PARM_INDEX"][n * (types[i] - 1) + types[j] - 1]
            return data["LENNARD_JONES_CCOEF"][slot - 1]

        for a in range(0, len(selection), 3):
            for b in range(0, len(selection), 4):
                assert value(cut, n_cut, a, b) == value(real.parm_data, n_types, selection[a], selection[b])


def test_ml_elements_read_from_the_pdb_must_match_the_parm7(tmp_path, monkeypatch):
    monkeypatch.setattr(mlmm_calc, "_create_ml_backend", lambda *a, **kw: SimpleNamespace(close=lambda: None))
    read = mlmm_calc.read

    def misread(path, *args, **kwargs):
        # A carbon named CA from column 13 of a PDB without elements is read as calcium.
        atoms = read(path, *args, **kwargs)
        if Path(path).name == "model.pdb":
            atoms[atoms.get_chemical_symbols().index("C")].symbol = "Ca"
        return atoms

    options = dict(input_pdb=str(LAYERED), real_parm7=str(PARM7), use_bfactor_layers=True,
                   model_pdb=str(_model_pdb(tmp_path / "model.pdb")), model_charge=-1, model_mult=1, ml_device="cpu")
    mlmm_calc.mlmm(**options).close()
    monkeypatch.setattr(mlmm_calc, "read", misread)
    with pytest.raises(ValueError, match="is read as Ca from the PDB but is C in the parm7"):
        mlmm_calc.mlmm(**options)


def test_movable_atoms_outside_the_hessian_stop_the_run():
    require_movable_atoms_in_hessian("RFO without microiteration", set())
    with pytest.raises(click.ClickException, match=r"RFO without microiteration needs every .* 3, 8\."):
        require_movable_atoms_in_hessian("RFO without microiteration", {7, 2})


@pytest.mark.parametrize("basis, symbol, valence", [
    ("def2-svp", "Zn", 30), ("def2-tzvpd", "I", 25), ("ma-def2-tzvp", "I", 25), ("def2-mtzvp", "Ru", 16),
    ("def2mtzvp", "Rb", 9), ("def2-svp", "Lu", 43), ("aug-cc-pvtz-pp", "I", 25), ("cc-pwcvtz-pp", "I", 25),
    ("stuttgartrsc", "Zn", 20), ("ccecp-cc-pvdz", "I", 7), ("cc-pvtz", "Zn", 30),
    ("lanl2dz", "Zn", 12), ("LANL2DZ", "I", 7), ("cc-pvdz-pp", "Hg", 20), ("6-31g*", "Zn", 30), ("lanl2dz", "O", 8),
    ("ccECP-He-cc-pVDZ", "Cl", 15), ("ccecp-reg-cc-pvdz", "Li", 3), ("ccecp28-cc-pvdz", "In", 21),
    ("ccecp36-cc-pvdz", "Sr", 2), ("bfd-vdz", "O", 6), ("unc-def2-svp", "I", 25)])
def test_each_basis_gets_the_ecp_it_was_made_for(basis, symbol, valence) -> None:
    gto = pytest.importorskip("pyscf.gto")
    from mlmm.core.dft_settings import automatic_ecp

    try:
        gto.basis.load(basis.removeprefix("unc-"), symbol)
    except RuntimeError:  # BasisNotFoundError; the oldest supported PySCF has fewer sets
        pytest.skip(f"this PySCF has no {basis} for {symbol}")
    mol = gto.Mole()
    mol.atom, mol.basis, mol.verbose = [(symbol, (0.0, 0.0, 0.0))], basis, 0
    mol.ecp = automatic_ecp(basis, [symbol]) or {}
    mol.spin = None
    mol.build()
    assert mol.nelectron == valence


def test_a_valence_basis_without_a_known_ecp_stops() -> None:
    pytest.importorskip("pyscf")
    from mlmm.core.dft_settings import automatic_ecp

    with pytest.raises(click.BadParameter, match="effective core potential for I"):
        automatic_ecp("pob-tzvp-rev2", ["C", "I"])
    with pytest.raises(click.BadParameter, match="effective core potential for Cu"):
        automatic_ecp("cc-pvdz-pp-nr", ["Cu"])
    assert automatic_ecp("pob-tzvp-rev2", ["C", "Zn"]) is None


@pytest.mark.parametrize("option", ["forward", "backward"])
def test_all_rejects_a_one_sided_irc(tmp_path, option):
    config = tmp_path / "irc.yaml"
    config.write_text(f"irc:\n  {option}: false\n")
    result = CliRunner().invoke(root_cli, [
        "all", "-i", str(LAYERED), "--parm", str(PARM7), "-q", "-1", "--tsopt",
        "--config", str(config), "--dry-run", "-o", str(tmp_path / "out")])
    assert result.exit_code == 2 and f"irc.{option}" in result.output


def test_all_accepts_a_grid_level_given_only_in_pyscf_detail(tmp_path):
    config = tmp_path / "dft.yaml"
    config.write_text("dft:\n  engine: cpu\n  func_basis: hf/sto-3g\n  pyscf:\n    grids:\n      level: 1\n")
    result = CliRunner().invoke(root_cli, [
        "all", "-i", str(LAYERED), "--parm", str(PARM7), "-q", "-1", "--tsopt", "--dft",
        "--config", str(config), "--dry-run", "-o", str(tmp_path / "out")])
    assert result.exit_code == 0, result.output
    settings = {"grid_level": 3, "pyscf": {"grids": {"level": 1}}}
    assert drop_defaults_given_in_pyscf(dict(settings), {"grid_level"})["grid_level"] == 3
    assert "grid_level" not in drop_defaults_given_in_pyscf(dict(settings), set())


class Image(SimpleNamespace):
    def copy(self):
        return copy(self)


@pytest.mark.parametrize("coarse, ends, refined, expected", [
    (True, True, True, True), (False, True, True, False), (True, False, True, False), (True, True, False, False)])
def test_a_segment_converges_only_when_all_its_steps_do(tmp_path, monkeypatch, coarse, ends, refined, expected):
    def mep(converged):
        images = [Image(energy=e) for e in (0.0, 1.0, 0.0)]
        return SimpleNamespace(images=images, energies=[0.0, 1.0, 0.0], hei_idx=1, is_converged=converged)

    changes = iter([True, True, False, False])
    primary = mep(coarse)
    monkeypatch.setattr(path_search, "_run_mep_between", lambda *_a, **_k: primary)
    monkeypatch.setattr(path_search, "_refine_between", lambda *_a, **_k: mep(refined))
    monkeypatch.setattr(path_search, "_optimize_single", lambda geometry, *_a, **_k: (geometry, ends))
    monkeypatch.setattr(path_search, "_has_bond_change", lambda *_a, **_k: (next(changes), "Bond formed"))
    monkeypatch.setattr(path_search, "_stitch_paths", lambda parts, **_k: parts[0])
    result = path_search._build_multistep_path(
        primary.images[0], primary.images[-1], None, geom_cfg={}, gs_cfg={}, stopt_cfg={},
        single_opt_kind="lbfgs", single_opt_cfg={}, bond_cfg={},
        search_cfg={"max_depth": 3, "stitch_rmsd_thresh": 1e-4, "bridge_rmsd_thresh": 1e-4},
        refine_mode_kind="peak", out_dir=tmp_path, ref_pdb_path=None, depth=0, seg_counter=[0],
        branch_tag="pair_00", mep_mode_kind="gsm", calc_cfg={}, dmf_cfg={})
    assert [s.converged for s in result.segments] == [expected]


def test_free_energies_of_every_segment_use_one_set_of_layers(tmp_path, monkeypatch):
    import _all_stub_harness as harness

    run = harness.run_all(tmp_path, monkeypatch, frames=(0.0, 2.0, 4.0), model_pdb=False,
                          bfactors=(0.0, 10.0), extra=("--tsopt", "--thermo"))
    assert run.result.exit_code == 0, run.result.output
    references = {}
    for name, args in run.calls:
        if name == "freq":
            state = Path(harness.option(args, "--out-dir"))
            references.setdefault(str(state.parent), {})[state.name] = harness.option(args, "--ref-pdb")
    assert references and all(set(states) == {"R", "TS", "P"} for states in references.values())
    # The movable atoms come from this file, so R, TS and P must share it.
    assert all(len(set(states.values())) == 1 for states in references.values()), references


def test_the_charge_of_a_model_pdb_follows_modified_residue(tmp_path, monkeypatch):
    """-c with --model-pdb: the total comes from the model, with the --modified-residue table."""
    import _all_stub_harness as harness

    run = harness.run_all(tmp_path, monkeypatch, bfactors=(0.0, 10.0), charge=False, extra=(
        "-c", "A:1", "--modified-residue", "MOL:-2", "--tsopt"))
    assert run.result.exit_code == 0, run.result.output
    assert {harness.option(args, "-q") for _name, args in run.calls} == {"-2"}


def test_hessian_atoms_do_not_count_as_movable_atoms_outside_it():
    from types import SimpleNamespace

    from mlmm.core.utils import movable_atoms_outside_hessian as outside

    core = SimpleNamespace(movable_mm_indices=[4, 5, 6, 7], hess_mm_indices=[4, 5])
    assert outside(SimpleNamespace(core=core), [7]) == {6}
    core.hess_mm_indices = [4, 5, 6, 7]
    assert outside(SimpleNamespace(core=core), []) == set()
    assert outside(object(), []) == set()


def test_scans_and_path_preoptimization_need_every_movable_atom_in_the_hessian(tmp_path):
    from types import SimpleNamespace

    from mlmm.workflows import path_opt, scan_common

    calculator = SimpleNamespace(core=SimpleNamespace(movable_mm_indices=[4, 5], hess_mm_indices=[4]))
    restrained = SimpleNamespace(calculator=SimpleNamespace(base=calculator), freeze_atoms=[])
    with pytest.raises(click.ClickException, match="scan with RFO needs every .* 6"):
        scan_common.make_scan_rfo(restrained, {}, {}, max_step_bohr=0.1, out_dir=tmp_path, prefix="", calc_cfg={})
    with pytest.raises(click.ClickException, match="single structure needs every .* 6"):
        path_opt._make_single_optimizer(SimpleNamespace(calculator=calculator, freeze_atoms=[]), "rfo", {}, {})


def test_terminal_charge_of_a_modified_residue(tmp_path):
    """A C-terminal residue known only from --modified-residue keeps its carboxylate charge."""
    from test_extract_boundary import _write_peptide

    from mlmm.workflows import extract
    from mlmm.workflows.all import _derive_charge_from_ligand_charge_when_extract_skipped as charge

    _write_peptide(tmp_path / "raw.pdb")
    (tmp_path / "input.pdb").write_text((tmp_path / "raw.pdb").read_text().replace(" LYS ", " K01 "))
    model = tmp_path / "model.pdb"
    result = extract.extract_api([str(tmp_path / "input.pdb")], "A:14", [str(model)], radius=0.0,
                                 modified_residue="K01:1", add_linkh=False)
    assert "OXT" in model.read_text()
    assert charge(model, "", "K01:1") == result["charge_summary"]["total_charge"]


@pytest.mark.parametrize("primary, moved_axis", [(None, 1), (0, 1), (1, 0)])
def test_flatten_keeps_the_mode_that_the_optimizer_chose(monkeypatch, primary, moved_axis):
    """Two imaginary modes, along x and y of one atom; the kept one must not move."""
    import torch

    from mlmm.workflows import tsopt
    from pysisyphus.Geometry import Geometry

    geometry = Geometry(["H"], np.zeros(3))
    monkeypatch.setattr(tsopt, "_calc_energy", lambda geom, *_a, **_k: -float(np.sum(geom.cart_coords ** 2)))
    modes = torch.eye(3, dtype=torch.float64)
    moved = tsopt._flatten_once_with_modes_for_geom(
        geometry, np.array([1.0]), {}, np.array([-100.0, -50.0, 200.0]), modes, 5.0, 0.1, 0.0, 10, 0,
        reference_mode=np.array([1.0, 0.0, 0.0]), primary_index=primary)
    assert moved
    assert np.flatnonzero(np.abs(geometry.cart_coords) > 1e-6).tolist() == [moved_axis]
