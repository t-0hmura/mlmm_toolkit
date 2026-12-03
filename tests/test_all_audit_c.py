import fcntl
import importlib
import json
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from mlmm.cli.app import cli
from mlmm.core.utils import load_yaml_dict

workflow = importlib.import_module("mlmm.workflows.all")

from _all_stub_harness import option, pdb_text, run_all
from test_all_resume_saved_parm7 import _stub_mm_parm


def run(tmp_path, monkeypatch, *extra):
    _stub_mm_parm(monkeypatch, [])
    result = run_all(tmp_path, monkeypatch, frames=(0.0, 2.0, 0.0, 2.0),
                     extra=("--tsopt", *extra), parm=False)
    return result.out, result.result.exit_code, result.result.output, result.calls


def read_summary(out):
    return json.loads((out / "summary.json").read_text())


@pytest.mark.parametrize(("method", "extra"), [
    ("b3lyp/def2-svp", ()),
    ("pbe/def2-svp", ()),
    ("b3lyp/def2-svp", ("--dft-grid-level", "5")),
    ("b3lyp/def2-svp", ("--dft-max-cycle", "200")),
])
def test_resume_aggregates_only_matching_dft_settings(tmp_path, monkeypatch, method, extra):
    _, code, output, _ = run(tmp_path, monkeypatch, "--thermo", "--dft",
                            "--dft-func-basis", "b3lyp/def2-svp")
    assert code == 0, output
    out, code, output, _ = run(tmp_path, monkeypatch, "--thermo", "--dft",
                              "--dft-func-basis", method, *extra, "--resume-segment", "2")
    assert code == 0, output
    summary = read_summary(out)
    matching = method == "b3lyp/def2-svp" and "--dft-grid-level" not in extra
    assert len(summary["post_segments"]) == 3
    assert all("dft" in segment for segment in summary["post_segments"])
    assert (out / "energy_diagram_DFT_all.png").exists() is matching
    assert (out / "energy_diagram_G_DFT_plus_MLIP_all.png").exists() is matching


def test_interrupted_invalidation_can_resume_again(tmp_path, monkeypatch):
    out, code, output, _ = run(tmp_path, monkeypatch)
    assert code == 0, output
    completed = read_summary(out)["post_segments"]
    original = workflow.invalidate_from_segment

    def interrupt(*args):
        original(*args)
        raise SystemExit(130)

    with monkeypatch.context() as patch:
        patch.setattr(workflow, "invalidate_from_segment", interrupt)
        _, code, _, _ = run(tmp_path, patch, "--resume-segment", "2")
        assert code == 130
    assert read_summary(out)["post_segments"] == completed[:1]
    _, code, output, calls = run(tmp_path, monkeypatch, "--resume")
    assert code == 0, output
    assert sum(name == "tsopt" for name, _ in calls) == 2
    assert len(read_summary(out)["post_segments"]) == 3


def test_all_checks_selected_ts_optimizer_conflict_in_dry_run(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(pdb_text(0.0))
    config = tmp_path / "config.yaml"
    config.write_text("opt:\n  thresh: gau_loose\nhessian_dimer:\n  thresh: gau_tight\n")
    args = ["all", "-i", str(source), "-q", "0", "-m", "1", "--tsopt",
            "--dry-run", "--opt-mode-post", "grad", "--config", str(config),
            "-o", str(tmp_path / "out")]
    monkeypatch.setattr(workflow, "_missing_ambertools_commands", lambda *a, **k: [])
    args += ["--model-pdb", str(source), "--no-detect-layer"]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2, result.output
    assert "opt.thresh and hessian_dimer.thresh conflict" in result.output


def test_locked_output_keeps_legacy_mep(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(pdb_text(0.0))
    out = tmp_path / "out"
    lock = out / "_work" / ".run.lock"
    lock.parent.mkdir(parents=True)
    legacy = out / "mep.pdb"
    legacy.write_text("old trajectory")
    with lock.open("w") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        result = CliRunner().invoke(cli, ["all", "-i", str(source), "-q", "0",
                                         "-m", "1", "--tsopt", "-o", str(out)])
    assert result.exit_code == 1, result.output
    assert "already using output directory" in result.output
    assert legacy.read_text() == "old trajectory"


def test_all_log_uses_command_output_default(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(pdb_text(0.0))
    monkeypatch.chdir(tmp_path)
    wrong = tmp_path / "elsewhere"
    config = tmp_path / "config.yaml"
    config.write_text(f"all:\n  out_dir: {wrong}\n")
    lock = tmp_path / "result_all" / "_work" / ".run.lock"
    lock.parent.mkdir(parents=True)
    with lock.open("w") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        result = CliRunner().invoke(cli, ["all", "-i", str(source), "-q", "0",
                                         "-m", "1", "--tsopt", "--config", str(config)])
    assert result.exit_code == 1, result.output
    assert "already using output directory" in result.output
    assert (lock.parent.parent / "run.log").is_file()
    assert not (wrong / "run.log").exists()


@pytest.mark.parametrize("body", ["calc:\n  spin: 3\n  spin: 1\n", "opt: {}\nopt: {}\n"])
def test_yaml_rejects_duplicate_explicit_keys(tmp_path, body):
    config = tmp_path / "config.yaml"
    config.write_text(body)
    with pytest.raises(click.BadParameter, match="duplicate key"):
        load_yaml_dict(config)


@pytest.mark.parametrize("body", ["[]", "false", "0", "null"])
def test_yaml_rejects_non_mapping_root(tmp_path, body):
    config = tmp_path / "config.yaml"
    config.write_text(body)
    with pytest.raises((ValueError, click.BadParameter), match="root.*mapping"):
        load_yaml_dict(config)


def test_yaml_keeps_empty_document_and_merge_overrides(tmp_path):
    config = tmp_path / "config.yaml"
    for empty_document in ("# empty\n", "---\n# empty\n...\n"):
        config.write_text(empty_document)
        assert load_yaml_dict(config) == {}
    config.write_text(
        "defaults: &defaults {spin: 3}\n"
        "override: &override {<<: *defaults, spin: 1}\n"
        "calc: {<<: *override}\n"
    )
    assert load_yaml_dict(config)["calc"]["spin"] == 1


def test_all_no_plot_skips_trajectory_plot_calls(tmp_path, monkeypatch):
    original = workflow.run_trj2fig
    calls = []

    def record(*args, **kwargs):
        calls.append(args)
        return original(*args, **kwargs)

    # The existing pipeline fixture installs its renderer before invoking all.
    original_invoke = CliRunner.invoke

    def invoke_with_spy(self, *args, **kwargs):
        monkeypatch.setattr(workflow, "run_trj2fig", record)
        return original_invoke(self, *args, **kwargs)

    monkeypatch.setattr(CliRunner, "invoke", invoke_with_spy)
    _, code, output, children = run(tmp_path, monkeypatch, "--no-plot")
    assert code == 0, output
    assert any(name == "irc" for name, _ in children)
    assert not calls


def test_trj2fig_no_plot_keeps_csv_and_skips_figure(tmp_path, monkeypatch):
    trj2fig = importlib.import_module("mlmm.io.trj2fig")
    source = tmp_path / "irc.xyz"
    source.write_text("1\nE=-2.0 unit=hartree\nH 0 0 0\n")
    csv = tmp_path / "energy.csv"
    png = tmp_path / "energy.png"
    figures = []
    monkeypatch.setattr(trj2fig, "build_figure", lambda *args: figures.append(args))
    from mlmm.core.plotting import add_plot_option

    @click.command()
    @add_plot_option()
    def plot():
        trj2fig.run_trj2fig(source, [csv, png], "kcal", "init", False)

    result = CliRunner().invoke(plot, ["--no-plot"])
    assert result.exit_code == 0, result.output
    assert "-2.00000000" in csv.read_text()
    assert not png.exists()
    assert not figures


def test_aggregate_irc_plots_reversed_energy_series_without_temporary_xyz(tmp_path, monkeypatch):
    trj2fig = importlib.import_module("mlmm.io.trj2fig")
    first = tmp_path / "first.xyz"
    second = tmp_path / "second.xyz"
    for path, energies in [(first, (-2.0, -2.5)), (second, (-3.0, -3.25))]:
        path.write_text("".join(f"1\nE={energy} unit=hartree\nH 0 0 0\n" for energy in energies))
    out = tmp_path / "irc_plot_all.png"
    writes = []
    rendered = []
    write = Path.write_text

    def capture_write(path, *args, **kwargs):
        writes.append(path)
        return write(path, *args, **kwargs)

    def capture_image(fig, path, **kwargs):
        rendered.append((list(fig.data[0].y), path, kwargs))

    monkeypatch.setattr(Path, "write_text", capture_write)
    monkeypatch.setattr(trj2fig, "write_plotly_image", capture_image)
    monkeypatch.setattr(workflow, "write_plotly_image", capture_image)
    workflow._merge_irc_trajectories_to_single_plot([(first, True), (second, False)], out)
    expected, _, _ = trj2fig.transform_series([-2.5, -2.0, -3.0, -3.25], "init", "kcal", False)
    assert rendered == [(expected, out, {"scale": 2})]
    assert not writes


def test_resume_does_not_use_modified_mep_pdb_for_endpoint_assignment(tmp_path, monkeypatch):
    out, code, output, _ = run(tmp_path, monkeypatch)
    assert code == 0, output
    prior = read_summary(out)["post_segments"][1]["endpoint_assignment"]
    assert prior["reversed"] is True
    path = out / "_work" / "path_opt" / "mep_seg_02.pdb"
    path.write_text("".join(
        f"MODEL     {i:4d}\n" + pdb_text(frame).removesuffix("END\n") + "ENDMDL\n"
        for i, frame in enumerate((0.0, 2.0), 1)
    ) + "END\n")
    _, code, output, _ = run(tmp_path, monkeypatch, "--resume-segment", "2")
    assert code == 0, output
    assert read_summary(out)["post_segments"][1]["endpoint_assignment"] == prior



def test_dft_comparison_ignores_execution_settings():
    saved = {"functional": "b3lyp", "grid_level": 3, "max_cycle": 100,
             "lowmem": True, "scf_stepwise_grid": True, "engine": "pyscf(cpu)"}
    current = {**saved, "max_cycle": 200, "lowmem": False,
               "scf_stepwise_grid": False, "engine": "gpu4pyscf"}
    assert workflow._common_dft_settings([saved, current]) is saved
    assert workflow._common_dft_settings([saved, {**current, "grid_level": 5}]) is None
    assert workflow._common_dft_settings([saved, {}]) is None



@pytest.mark.parametrize(("mode", "section"), [("grad", "hessian_dimer"), ("hess", "rsirfo")])
@pytest.mark.parametrize("explicit", [False, True])
def test_all_ts_threshold_inherits_only_explicit_downstream_setting(
    tmp_path, monkeypatch, mode, section, explicit
):
    source = tmp_path / "input.pdb"
    source.write_text(pdb_text(0.0))
    config = tmp_path / "config.yaml"
    config.write_text(f"{section}:\n  thresh: gau_tight\n")
    monkeypatch.setattr(workflow, "_missing_ambertools_commands", lambda *a, **k: [])
    args = [
        "all", "-i", str(source), "-q", "0", "-m", "1", "--tsopt", "--dry-run",
        "--opt-mode-post", mode, "--model-pdb", str(source), "--no-detect-layer",
        "--config", str(config), "-o", str(tmp_path / "out"),
    ]
    if explicit:
        args.extend(["--thresh-post", "baker"])
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == (2 if explicit else 0), result.output
    assert (f"opt.thresh and {section}.thresh conflict" in result.output) is explicit


@pytest.mark.parametrize("plot", [True, False])
def test_path_search_dmf_respects_plot_option(tmp_path, monkeypatch, plot):
    from test_dmf_result_contract import _Geom, _SharedCalculator, _install_fake_dmf
    from mlmm.core.plotting import add_plot_option
    from mlmm.workflows import path_search

    _install_fake_dmf(monkeypatch, status=0, reason=b"Solve succeeded")
    calls = []

    def render(_trajectory, outputs, **kwargs):
        calls.append(outputs[0])
        outputs[0].write_bytes(b"PNG")

    monkeypatch.setattr(path_search, "run_trj2fig", render)

    @click.command()
    @add_plot_option()
    def command():
        path_search._run_dmf_between(
            _Geom([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
            _Geom([[3.0, 0.0, 0.0], [0.0, 0.0, 2.0]]),
            _SharedCalculator(), {"model_charge": -1, "model_mult": 2},
            tmp_path, "seg", None, 3, {"backend": "cpu", "ipopt_options": {}},
        )

    result = CliRunner().invoke(command, [] if plot else ["--no-plot"])
    assert result.exit_code == 0, result.output
    image = tmp_path / "seg_mep" / "mep_plot.png"
    assert calls == ([image] if plot else [])
    assert image.exists() is plot
    assert image.with_name("final_geometries_trj.xyz").is_file()
