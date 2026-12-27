"""``all -l <number>`` reaches the topology; the ff19SB set keeps its own LJ values."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from mlmm.cli.app import cli as root_cli
from mlmm.workflows import all as all_workflow
from mlmm.workflows import mm_parm


def _residue(serial, name, number, x, atoms=(("P", "P"), ("O1", "O"))):
    return "".join(
        f"HETATM{serial + k:5d}  {atom:<3s} {name} A{number:4d}    "
        f"{x + 1.5 * k:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00          {element:>2s}\n"
        for k, (atom, element) in enumerate(atoms)
    )


def _shares(tmp_path, charge, *names, summary=None):
    pdb = tmp_path / "ml_region.pdb"
    pdb.write_text(
        "".join(_residue(1 + 2 * k, name, 1 + k, 20.0 * k) for k, name in enumerate(names))
        + "END\n"
    )
    return all_workflow._mm_total_charge_shares(charge, summary, pdb)


def test_total_charge_of_one_residue_name(tmp_path):
    assert _shares(tmp_path, "-2", "MPX") == {"MPX": -2}
    assert _shares(tmp_path, "-4", "MPX", "MPX") == {"MPX": -2}


def test_total_charge_that_does_not_fix_each_residue(tmp_path):
    assert _shares(tmp_path, "-2", "MPX", "LGX") == {"MPX": None, "LGX": None}
    assert _shares(tmp_path, "-3", "MPX", "MPX") == {"MPX": None}


@pytest.mark.parametrize("charge", [None, "", "0", "MPX:-2", "MPX=-2,LGX=1"])
def test_no_shares_without_a_nonzero_total(tmp_path, charge):
    assert _shares(tmp_path, charge, "MPX", "LGX") == {}


def test_total_charge_goes_to_the_residues_chosen_by_extract(tmp_path):
    # Extraction gives the total to the substrate and 0 to the other residues.
    summary = {"unknown_residue_charges": {"GPX": -3.0, "LGX": 0.0}}
    assert _shares(tmp_path, "-3", "GPX", "LGX", summary=summary) == {"GPX": -3}
    summary = {"unknown_residue_charges": {"A:301 GPX": -3.0, "B:301 GPX": 0.0}}
    assert _shares(tmp_path, "-3", "GPX", summary=summary) == {"GPX": None}


def _route(monkeypatch, tmp_path, unknown, shares, ligand_charge=None):
    """Run ``ambertools_route`` on fake LEaP output; return the charges it used."""
    pdb = tmp_path / "in.pdb"
    pdb.write_text(_residue(1, "MPX", 1, 0.0) + _residue(3, "DAX", 2, 20.0) + "END\n")
    work = tmp_path / "work"
    work.mkdir()
    used = []

    def fake_run(cmd, cwd=None, logfile=None):
        if cmd[0] == "tleap":
            for name in mm_parm._TLEAP_REQUIRED_OUTPUTS:
                (work / name).write_text("x\n")
        return 0

    def fake_parametrize(name, charge, mult, workdir, charge_method):
        used.append((name, charge))
        return workdir / f"{name}.mol2", workdir / f"{name}.frcmod"

    monkeypatch.setattr(mm_parm, "run", fake_run)
    monkeypatch.setattr(mm_parm, "parse_tleap_unknown_residues", lambda log: set(unknown))
    monkeypatch.setattr(mm_parm, "antechamber_parametrize", fake_parametrize)
    mm_parm.ambertools_route(
        pdb, str(tmp_path / "out"), ligand_charge or {}, {}, False, work, "ff19SB", True,
        total_charge_shares=shares,
    )
    return used, (work / "fixed_withTER.pdb").read_text()


def test_total_charge_gives_the_build_of_the_named_charge(monkeypatch, tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    total = _route(monkeypatch, tmp_path / "a", ["MPX"], {"MPX": -2})
    named = _route(monkeypatch, tmp_path / "b", ["MPX"], None, {"MPX": -2})
    assert total == named
    assert total[0] == [("MPX", -2)]


def test_undetermined_charge_stops_only_for_residues_leap_does_not_know(monkeypatch, tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    with pytest.raises(RuntimeError, match="DAX:<charge>,MPX:<charge>"):
        _route(monkeypatch, tmp_path / "a", ["MPX"], {"MPX": None, "DAX": None})
    used, _ = _route(monkeypatch, tmp_path / "b", [], {"MPX": None, "DAX": None})
    assert used == []


needs_tleap = pytest.mark.skipif(shutil.which("tleap") is None, reason="needs AmberTools")


def _topology(tmp_path, name, lines, sequence):
    import parmed

    work = tmp_path / name
    work.mkdir()
    (work / mm_parm.FF19SB_LJ_FRCMOD_NAME).write_text(mm_parm.FF19SB_LJ_FRCMOD)
    (work / "leap.in").write_text(
        "\n".join([*lines, f"m = sequence {{ {sequence} }}",
                   "saveamberparm m m.parm7 m.rst7", "quit", ""])
    )
    assert mm_parm.run(["tleap", "-f", "leap.in"], cwd=work, logfile=work / "leap.log") == 0
    top = parmed.load_file(str(work / "m.parm7"))
    return top, (
        [(a.type, round(a.rmin, 4), round(a.epsilon, 4), round(a.charge, 5)) for a in top.atoms],
        [(b.atom1.idx, b.atom2.idx, b.type.k, b.type.req) for b in top.bonds],
        [(a.atom1.idx, a.atom2.idx, a.atom3.idx, a.type.k, a.type.theteq) for a in top.angles],
        sorted((d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx,
                d.type.per, d.type.phi_k, d.type.phase) for d in top.dihedrals),
        len(top.cmaps),
    )


@needs_tleap
@pytest.mark.parametrize("reference, sequence", [
    (1, "NALA ARG ASN ASP CYS GLN GLU GLY HID HIE HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL CYM CVAL"),
    (2, "NALA SEP TPO PTR CVAL"),
])
def test_ff19sb_set_gives_the_ff19sb_parameters(tmp_path, reference, sequence):
    _, full = _topology(tmp_path, "full", mm_parm.LEAPRC_LINES, sequence)
    _, own = _topology(tmp_path, "own", mm_parm.LEAPRC_LINES[:reference], sequence)
    assert full == own


@needs_tleap
@pytest.mark.parametrize("leaprc, sequence", [
    ("source leaprc.RNA.OL3", "A5 C G U A3"),
    ("source leaprc.DNA.OL21", "DA5 DC DG DT DA3"),
])
def test_ff19sb_set_keeps_the_nucleic_acid_parameters(tmp_path, leaprc, sequence):
    _, full = _topology(tmp_path, "full", mm_parm.LEAPRC_LINES, sequence)
    _, own = _topology(tmp_path, "own", [leaprc], sequence)
    assert full == own


@pytest.mark.parametrize("args", [
    ["-i", "r_complex.pdb", "p_complex.pdb", "-c", "PRE"],
    ["-i", "r_complex_layered.pdb", "p_complex_layered.pdb", "-q", "-1"],
])
@pytest.mark.parametrize("charge, shares", [("-2", {"PRE": -2}), ("PRE:-2", {})])
def test_all_hands_the_total_charge_to_mm_parm(monkeypatch, tmp_path, args, charge, shares):
    smoke = Path(__file__).resolve().parent / "smoke"
    captured = {}

    class _StopAtMmParm(Exception):
        pass

    def fake_build(**kwargs):
        captured.update(kwargs)
        raise _StopAtMmParm

    monkeypatch.setattr(all_workflow, "_missing_ambertools_commands", lambda _paths: [])
    monkeypatch.setattr(all_workflow, "_build_mm_parm7", fake_build)
    args = [str(smoke / a) if a.endswith(".pdb") else a for a in args]
    CliRunner().invoke(root_cli, ["all", *args, "-l", charge, "-o", str(tmp_path / "out")])
    assert captured["ligand_charge_expr"] == charge
    assert captured["total_charge_shares"] == shares
