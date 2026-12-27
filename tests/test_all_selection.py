"""``all`` with ``--selection rule``: usage errors, dry run, extraction and the settings that --resume checks."""

from __future__ import annotations

import json

import pytest
from click.testing import CliRunner

from _all_stub_harness import run_all
from mlmm.cli import cli as root_cli
from mlmm.workflows import all as all_workflow
from mlmm.workflows.extract import extract_api
from test_selection_rule import GLU_SITE, _residues, _write

RULE = ("--selection", "rule", "--max", "40", "--min", "3")


@pytest.mark.parametrize("extra, message", [
    (["--selection", "rule", "-r", "4.0"], "-r/--radius can be used only with --selection radius."),
    (["--selection", "rule", "--no-exclude-backbone"], "--exclude-backbone can be used only with --selection radius."),
    (["--selection", "radius", "--max-atoms", "200"], "--max-atoms can be used only with --selection rule."),
    (["-r", "4.0", "--max-atoms", "200"], "-r/--radius (selection by radius) cannot be combined with --max-atoms (selection by rule)."),
    (["--min", "600"], "--min-atoms 600 is larger than --max-atoms 500."),
])
def test_all_rejects_options_of_the_other_selection(tmp_path, extra, message):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    out = tmp_path / "out"
    result = CliRunner().invoke(
        root_cli, ["all", "-i", str(source), "-c", "LIG", "--tsopt", "--out-dir", str(out), *extra])
    assert result.exit_code == 2
    assert message in " ".join(result.output.split())
    assert not out.exists()


def _record_models(monkeypatch):
    """Call the real extraction and keep the options and the text of each model."""
    calls = []

    def record(**options):
        result = extract_api(**options)
        calls.append((options, [open(path, encoding="utf-8").read() for path in options["output"]]))
        return result

    monkeypatch.setattr(all_workflow, "extract_api", record)
    return calls


def test_dry_run_checks_the_rule_model(tmp_path, monkeypatch):
    monkeypatch.setattr(all_workflow, "_missing_ambertools_commands", lambda *_a, **_k: [])
    calls = _record_models(monkeypatch)
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE), ("H1", (26.1, -3.6, 17.4))])
    args = ["all", "-i", str(source), "-c", "LIG", "-l", "LIG:-1", "-m", "1", "--tsopt", "--dry-run",
            "--out-dir", str(tmp_path / "out")]

    result = CliRunner().invoke(root_cli, [*args, *RULE])
    assert result.exit_code == 0, result.output
    model = tmp_path / "model.pdb"
    extract_api([str(source)], "LIG", [str(model)], ligand_charge="LIG:-1",
                selection="rule", max_atoms=40, min_atoms=3)
    (options, models), = calls
    assert (options["selection"], options["max_atoms"], options["min_atoms"]) == ("rule", 40, 3)
    assert models == [model.read_text(encoding="utf-8")]
    assert set(_residues(model)) == {("GLU", 12), ("LYS", 14)}

    # Without --selection the model is chosen by rule, and by radius when an option of that selection is given.
    for extra, options in (([], {"selection": "rule"}), (["-r", "4.0"], {"radius": 4.0})):
        calls.clear()
        assert CliRunner().invoke(root_cli, [*args, *extra]).exit_code == 0
        extract_api([str(source)], "LIG", [str(model)], ligand_charge="LIG:-1", **options)
        assert calls[0][1] == [model.read_text(encoding="utf-8")]


def _run(tmp_path, monkeypatch, extra):
    return run_all(tmp_path, monkeypatch, extra=["-c", "MOL", *extra], model_pdb=False)


def test_settings_of_the_rule_selection_are_recorded_and_checked_on_resume(tmp_path, monkeypatch):
    calls = _record_models(monkeypatch)
    first = _run(tmp_path, monkeypatch, ["--tsopt", *RULE[:4]])
    assert first.result.exit_code == 0, first.result.output
    assert (calls[0][0]["selection"], calls[0][0]["max_atoms"], calls[0][0]["min_atoms"]) == ("rule", 40, 0)
    request = first.summary["resume_identity"]["path_request"]
    assert (request["selection"], request["max_atoms"], request["min_atoms"]) == ("rule", 40, 0)

    resume = ["--tsopt", "--resume-segment", "1"]
    for other in ([], ["--selection", "rule"], ["--selection", "rule", "--max", "40", "--min", "1"]):
        refused = _run(tmp_path, monkeypatch, [*resume, *other]).result
        assert refused.exit_code != 0
        assert "cannot reuse the saved MEP because path_request changed" in " ".join(refused.output.split())
    same = _run(tmp_path, monkeypatch, [*resume, *RULE[:4]]).result
    assert same.exit_code == 0, same.output


def test_recorded_settings_of_the_radius_selection_keep_their_keys(tmp_path, monkeypatch):
    # A run saved without the keys of --selection rule still resumes.
    first = _run(tmp_path, monkeypatch, ["--tsopt", "-r", "2.6"])
    assert first.result.exit_code == 0, first.result.output
    request = first.summary["resume_identity"]["path_request"]
    assert request["radius"] == 2.6
    assert not {"selection", "max_atoms", "min_atoms"} & set(request)

    resume = ["--tsopt", "--resume-segment", "1"]
    assert _run(tmp_path, monkeypatch, resume).result.exit_code != 0
    assert _run(tmp_path, monkeypatch, [*resume, "--selection", "radius"]).result.exit_code == 0


def test_rule_model_becomes_the_ml_region(tmp_path):
    # The peptide pieces of a rule model keep their atoms and residue numbers in the ML region.
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    pocket, region = tmp_path / "pocket.pdb", tmp_path / "region.pdb"
    extract_api([str(source)], "LIG", [str(pocket)], selection="rule", max_atoms=120, min_atoms=100, add_linkh=True)
    all_workflow._write_ml_region_definition(pocket, region)
    resolved = tmp_path / "resolved"
    resolved.mkdir()
    all_workflow._resolve_all_ml_region(source, region, resolved)

    def atoms(path):
        return [(line[12:16].strip(), line[17:27], line[30:54]) for line in path.read_text(encoding="utf-8").splitlines()
                if line.startswith(("ATOM", "HETATM")) and line[17:20] != "LKH"]

    assert atoms(region) == atoms(pocket)
    assert set(atoms(region)) < set(atoms(source))


@pytest.mark.parametrize("extra", [["--dry-run"], []], ids=["dry-run", "run"])
def test_all_reports_centers_above_the_atom_limit_as_a_usage_error(tmp_path, monkeypatch, extra):
    monkeypatch.setattr(all_workflow, "_missing_ambertools_commands", lambda *_a, **_k: [])
    result = run_all(tmp_path, monkeypatch, parm=False, model_pdb=False,
                     extra=["-c", "MOL", "--tsopt", "--selection", "rule", "--max", "1", *extra]).result
    assert result.exit_code == 2
    assert result.output.splitlines()[-1] == (
        "Error: The centers and --selected-resn alone give 2 atoms, more than --max-atoms 1.")
