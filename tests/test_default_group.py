"""Unit tests for shared DefaultGroup behavior."""

from __future__ import annotations

from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from mlmm.cli.help_pages import (
    _configure_subcommand_help_visibility,
    _ensure_help_advanced_option,
)
from mlmm.cli.bool_compat import normalize_bool_argv as _normalize_bool_argv_impl
from mlmm.cli.default_group import DefaultGroup


def _normalize_passthrough(args, *_):
    return args, False


def _normalize_with_legacy_flag(args, *_):
    return args, True


def _make_group(
    *,
    default: str | None = None,
    lazy_subcommands: dict[str, tuple[str, str, str]] | None = None,
    normalize_bool_argv=_normalize_passthrough,
    primary_help_options: dict[str, frozenset[str]] | None = None,
    parser_wrapper_subcommands: frozenset[str] | None = None,
    parser_wrapper_bool_option_providers=None,
) -> click.Group:
    @click.group(
        cls=DefaultGroup,
        default=default,
        lazy_subcommands=lazy_subcommands or {},
        command_bool_value_options={},
        command_bool_toggle_options={},
        command_bool_toggle_negative_aliases={},
        parser_wrapper_subcommands=parser_wrapper_subcommands or frozenset(),
        parser_wrapper_bool_option_providers=parser_wrapper_bool_option_providers or {},
        subcommand_primary_help_options=primary_help_options or {},
        normalize_bool_argv=normalize_bool_argv,
        ensure_help_advanced_option=_ensure_help_advanced_option,
        configure_subcommand_help_visibility=_configure_subcommand_help_visibility,
    )
    def cli() -> None:
        """Test CLI."""

    return cli


def test_default_subcommand_is_inserted_when_no_args() -> None:
    cli = _make_group(default="all")

    @cli.command(name="all")
    def all_cmd() -> None:
        click.echo("all-called")

    runner = CliRunner()
    result = runner.invoke(cli, [])
    assert result.exit_code == 0
    assert "all-called" in result.output


def test_run_log_is_written_during_the_run_and_appends_on_rerun(tmp_path: Path) -> None:
    cli = _make_group()
    seen_during_run: list[str] = []

    @cli.command(name="work")
    @click.option("-o", "--out-dir", default="result_work")
    @click.option("--tag", default="first")
    def work_cmd(out_dir: str, tag: str) -> None:
        Path(out_dir).mkdir(parents=True, exist_ok=True)
        click.echo(f"work-{tag}")
        seen_during_run.append((Path(out_dir) / "run.log").read_text(encoding="utf-8"))

    out = tmp_path / "result"
    assert CliRunner().invoke(cli, ["work", "-o", str(out)]).exit_code == 0
    assert CliRunner().invoke(cli, ["work", "-o", str(out), "--tag", "second"]).exit_code == 0

    assert "work-first" in seen_during_run[0]
    log = (out / "run.log").read_text(encoding="utf-8")
    assert log.count("[command] mlmm work") == 2
    assert log.index("work-first") < log.index("--tag second") < log.index("work-second")


def test_run_log_keeps_c_library_child_and_logging_output(tmp_path: Path) -> None:
    import subprocess
    import sys
    import textwrap

    out = tmp_path / "result"
    script = textwrap.dedent(
        """
        import ctypes, logging, os, subprocess, sys, time
        from pathlib import Path
        from mlmm.cli import default_group as dg

        out = Path(sys.argv[1])
        out.mkdir()
        dg._C_FLUSH_INTERVAL_SECONDS = 0.2
        handler = logging.StreamHandler(sys.stderr)  # bound before the capture, like torch's
        log = logging.getLogger("bound-early")
        log.addHandler(handler)
        sink = dg._RunLogSink(out, "[command] mlmm probe\\n")
        with dg._capture_run_log(sink):
            print("python-stdout")
            os.write(1, b"fd-stdout\\n")
            os.write(2, b"fd-stderr\\n")
            subprocess.run([sys.executable, "-c", "print('child-output')"], check=True)
            log.warning("logging-stderr")
            ctypes.CDLL(None).puts(b"c-stdio-output")
            time.sleep(1.0)
            print("during:" + str("c-stdio-output" in (out / "run.log").read_text()))
        sink.close()
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(out)], capture_output=True, text=True, timeout=120
    )
    assert result.returncode == 0, result.stderr
    log = (out / "run.log").read_text(encoding="utf-8")
    for text in ("python-stdout", "fd-stdout", "fd-stderr", "child-output",
                 "logging-stderr", "c-stdio-output", "during:True"):
        assert text in log, text
    assert "python-stdout" in result.stdout and "fd-stderr" in result.stderr


def test_run_log_helper_does_not_import_modules_from_the_working_directory(tmp_path: Path) -> None:
    import os
    import subprocess
    import sys
    import textwrap

    work = tmp_path / "work"
    work.mkdir()
    # A user file named like a module the helper imports.
    (work / "select.py").write_text(
        "raise RuntimeError('the select.py of the working directory was imported')\n",
        encoding="utf-8",
    )
    out = tmp_path / "result"
    script = textwrap.dedent(
        """
        import os, sys
        from pathlib import Path
        from mlmm.cli import default_group as dg

        out = Path(sys.argv[1])
        out.mkdir()
        sink = dg._RunLogSink(out, "[command] mlmm probe\\n")
        with dg._capture_run_log(sink):
            os.write(1, b"fd-stdout\\n")
        sink.close()
        """
    )
    # Like the console script, the command itself has no working directory on sys.path.
    env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1]))
    result = subprocess.run(
        [sys.executable, "-P", "-c", script, str(out)],
        cwd=work, env=env, capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert "select.py of the working directory" not in result.stderr
    assert "fd-stdout" in (out / "run.log").read_text(encoding="utf-8")


def test_run_log_keeps_the_output_of_a_command_killed_by_a_signal(tmp_path: Path) -> None:
    import signal
    import subprocess
    import sys
    import textwrap

    out = tmp_path / "result"
    script = textwrap.dedent(
        """
        import os, resource, sys
        from pathlib import Path
        from mlmm.cli import default_group as dg

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        out = Path(sys.argv[1])
        out.mkdir()
        sink = dg._RunLogSink(out, "[command] mlmm probe\\n")
        with dg._capture_run_log(sink):
            print("python-stdout", flush=True)
            # What a C++ library prints just before abort().
            os.write(2, b"terminate called after throwing an instance\\n")
            os.abort()
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(out)], capture_output=True, text=True, timeout=120
    )
    assert result.returncode == -signal.SIGABRT
    log = (out / "run.log").read_text(encoding="utf-8")
    for text in ("python-stdout", "terminate called after throwing"):
        assert text in log, text
    assert "terminate called after throwing" in result.stderr


def test_run_log_does_not_wait_for_a_process_that_outlives_the_command(tmp_path: Path) -> None:
    import subprocess
    import sys
    import textwrap

    out = tmp_path / "result"
    script = textwrap.dedent(
        """
        import subprocess
        import sys
        from pathlib import Path
        from mlmm.cli import default_group as dg

        helpers = []

        class ObservedTee(dg._FdTee):
            def __init__(self, sink):
                super().__init__(sink)
                helpers.append(self._process)

        dg._FdTee = ObservedTee
        out = Path(sys.argv[1])
        out.mkdir()
        sink = dg._RunLogSink(out, "[command] mlmm probe\\n")
        child = None
        try:
            with dg._capture_run_log(sink):
                # Like a PNG export's resource tracker, the child inherits
                # the log pipes. It stays alive until we signal it via stdin.
                child = subprocess.Popen(
                    [sys.executable, "-c", "import sys; sys.stdin.buffer.read(1)"],
                    stdin=subprocess.PIPE,
                )
                print("python-stdout")
            assert child.poll() is None, "child exited before the release signal"
            assert len(helpers) == 1 and helpers[0].poll() == 0, "log helper did not finish"
        finally:
            if child is not None:
                child.communicate(input=b"R", timeout=30)
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", script, str(out)], capture_output=True, text=True, timeout=120
    )
    assert result.returncode == 0, result.stderr
    assert "python-stdout" in (out / "run.log").read_text(encoding="utf-8")


def test_help_does_not_trigger_default_subcommand() -> None:
    cli = _make_group(default="all")

    @cli.command(name="all")
    def all_cmd() -> None:
        click.echo("all-called")

    runner = CliRunner()
    result = runner.invoke(cli, ["--help"])
    assert result.exit_code == 0
    assert "all-called" not in result.output
    assert "Commands:" in result.output


def test_help_after_default_command_option_uses_default_subcommand() -> None:
    cli = _make_group(default="all")

    @cli.command(name="all")
    @click.option("-i", "input_path")
    def all_cmd(input_path: str | None) -> None:
        click.echo(f"input={input_path}")

    runner = CliRunner()
    result = runner.invoke(cli, ["-i", "reactant.pdb", "--help"])
    assert result.exit_code == 0
    assert "-i TEXT" in result.output
    assert "Commands:" not in result.output


def test_legacy_bool_syntax_does_not_emit_deprecation_message() -> None:
    cli = _make_group(normalize_bool_argv=_normalize_with_legacy_flag)

    @cli.command()
    def ping() -> None:
        click.echo("ping-called")

    runner = CliRunner()
    result = runner.invoke(cli, ["ping"])
    assert result.exit_code == 0
    assert "ping-called" in result.output
    assert "Legacy bool syntax '--flag True/False'" not in result.output


def test_help_advanced_shows_hidden_options() -> None:
    primary = {"scan": frozenset({"--input", "--help-advanced"})}
    cli = _make_group(primary_help_options=primary)

    @cli.command(name="scan")
    @click.option("--input")
    @click.option("--advanced-opt")
    def scan_cmd(input: str | None, advanced_opt: str | None) -> None:
        _ = (input, advanced_opt)
        click.echo("scan-called")

    runner = CliRunner()
    short = runner.invoke(cli, ["scan", "--help"])
    assert short.exit_code == 0
    assert "--help-advanced" in short.output
    assert "--input" in short.output
    assert "--advanced-opt" not in short.output

    advanced = runner.invoke(cli, ["scan", "--help-advanced"])
    assert advanced.exit_code == 0
    assert "--advanced-opt" in advanced.output


def test_lazy_import_failure_is_reported_as_click_exception() -> None:
    cli = _make_group(
        lazy_subcommands={
            "broken": (
                "optional_mlmm_plugin.__this_module_should_not_exist__",
                "cli",
                "Broken command",
            )
        }
    )

    runner = CliRunner()
    result = runner.invoke(cli, ["broken"])
    assert result.exit_code != 0
    assert "Command 'broken' is unavailable because the module could not be imported." in result.output
    assert "Missing dependency:" in result.output


@pytest.mark.parametrize(
    "missing_name",
    [
        "mlmm.internal_missing",
        "pysisyphus.internal_missing",
        "thermoanalysis.internal_missing",
        "hessian_ff.internal_missing",
    ],
)
def test_lazy_internal_missing_module_is_not_masked(
    monkeypatch: pytest.MonkeyPatch,
    missing_name: str,
) -> None:
    from mlmm.cli import default_group

    cli = _make_group(
        lazy_subcommands={"broken": ("mlmm.workflows.broken", "cli", "Broken command")}
    )

    def _raise_internal_missing(*_args, **_kwargs):
        raise ModuleNotFoundError(
            f"No module named {missing_name!r}", name=missing_name
        )

    monkeypatch.setattr(default_group.importlib, "import_module", _raise_internal_missing)
    with pytest.raises(ModuleNotFoundError) as exc_info:
        cli.get_command(click.Context(cli), "broken")
    assert exc_info.value.name == missing_name


def test_lazy_plain_import_error_is_not_masked(monkeypatch: pytest.MonkeyPatch) -> None:
    from mlmm.cli import default_group

    cli = _make_group(
        lazy_subcommands={"broken": ("external_plugin", "cli", "Broken command")}
    )

    def _raise_plain_import_error(*_args, **_kwargs):
        raise ImportError("missing symbol inside imported module")

    monkeypatch.setattr(default_group.importlib, "import_module", _raise_plain_import_error)
    with pytest.raises(ImportError, match="missing symbol"):
        cli.get_command(click.Context(cli), "broken")


def test_bool_toggle_accepts_value_style_syntax_via_auto_detection() -> None:
    cli = _make_group(normalize_bool_argv=_normalize_bool_argv_impl)

    @cli.command(name="scan")
    @click.option("--detect-layer/--no-detect-layer", default=True)
    def scan_cmd(detect_layer: bool) -> None:
        click.echo(f"detect_layer={detect_layer}")

    runner = CliRunner()
    result_false = runner.invoke(cli, ["scan", "--detect-layer", "False"])
    assert result_false.exit_code == 0
    assert "detect_layer=False" in result_false.output

    result_no = runner.invoke(cli, ["scan", "--no-detect-layer"])
    assert result_no.exit_code == 0
    assert "detect_layer=False" in result_no.output


def test_single_flag_accepts_no_prefix_and_value_style_syntax() -> None:
    cli = _make_group(normalize_bool_argv=_normalize_bool_argv_impl)

    @cli.command(name="add-elem-info")
    @click.option("--overwrite", is_flag=True, default=False)
    def add_elem_info_cmd(overwrite: bool) -> None:
        click.echo(f"overwrite={overwrite}")

    runner = CliRunner()
    result_value_false = runner.invoke(cli, ["add-elem-info", "--overwrite", "False"])
    assert result_value_false.exit_code == 0
    assert "overwrite=False" in result_value_false.output

    result_no = runner.invoke(cli, ["add-elem-info", "--no-overwrite"])
    assert result_no.exit_code == 0
    assert "overwrite=False" in result_no.output


def test_toggle_with_non_no_negative_alias_accepts_no_prefix_and_values() -> None:
    cli = _make_group(normalize_bool_argv=_normalize_bool_argv_impl)

    @cli.command(name="define-layer")
    @click.option("--one-based/--zero-based", default=True)
    def define_layer_cmd(one_based: bool) -> None:
        click.echo(f"one_based={one_based}")

    runner = CliRunner()
    result_false = runner.invoke(cli, ["define-layer", "--one-based", "False"])
    assert result_false.exit_code == 0
    assert "one_based=False" in result_false.output

    result_no = runner.invoke(cli, ["define-layer", "--no-one-based"])
    assert result_no.exit_code == 0
    assert "one_based=False" in result_no.output


def test_parser_wrapper_bool_provider_enables_value_style_normalization() -> None:
    cli = _make_group(
        normalize_bool_argv=_normalize_bool_argv_impl,
        parser_wrapper_subcommands=frozenset({"extract"}),
        parser_wrapper_bool_option_providers={"extract": lambda: frozenset({"--verbose"})},
    )

    @cli.command(
        name="extract",
        context_settings={"ignore_unknown_options": True, "allow_extra_args": True},
    )
    @click.pass_context
    def extract_cmd(ctx: click.Context) -> None:
        click.echo("|".join(ctx.args))

    runner = CliRunner()
    result = runner.invoke(cli, ["extract", "--verbose", "False"])
    assert result.exit_code == 0
    assert "--no-verbose" in result.output
    assert "--verbose|False" not in result.output
