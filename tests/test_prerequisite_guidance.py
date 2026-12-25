"""A missing compiler ends with a message that says what to install."""

from __future__ import annotations

import re
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from mlmm.core import prerequisites as pre

# The patterns a gate or a user can search for; one per kind.
HEADERS = {
    pre.KIND_C_COMPILER: r"Missing system prerequisite: C compiler \(gcc\)\.",
    pre.KIND_CXX_COMPILER: r"Missing system prerequisite: C\+\+ compiler \(g\+\+\)\.",
    pre.KIND_CUDA: r"Missing system prerequisite: CUDA build tools\.",
}

# Errors exactly as the container run printed them (torch 2.13.0, Triton 3.7.1).
TRITON_C = (
    "Failed to find C compiler. Please specify via CC environment variable "
    "or set triton.knobs.build.impl."
)
INDUCTOR_C = f"RuntimeError: {TRITON_C}"
INDUCTOR_CXX = (
    "InvalidCxxCompiler: No working C++ compiler found in "
    "torch._inductor.config.cpp.cxx: (None, 'g++')"
)


class InductorError(Exception):
    """Stand-in with the name and message shape of torch._inductor.exc.InductorError."""


def _wrapped(inner: str) -> Exception:
    return InductorError(inner)


@pytest.fixture(autouse=True)
def _default_console_state(monkeypatch):
    """Run every test at the default verbosity with the console gate off.

    The CLI keeps its verbosity and console gate in module globals and never resets them, so other tests leave them
    behind: test_utils.py-style tests end at -v 0, which silences even errors once any CLI test has installed the patched
    click.echo. These tests read the messages from stderr, so they must not depend on what ran before; monkeypatch puts
    the previous values back afterwards.
    """
    from mlmm.core import utils

    for module, name, value in (
        (utils, "_VERBOSE_LEVEL", 2),
        (utils, "_GATE_ACTIVE", False),
        (utils, "_PIPELINE_MODE", False),
        (utils, "_CHILD_MODE", False),
    ):
        monkeypatch.setattr(module, name, value)


# ---------------------------------------------------------------------------
# The message
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("kind", sorted(HEADERS))
def test_message_names_what_is_missing_and_where_to_read_more(kind):
    text = pre.guidance(kind, "RuntimeError: original failure")
    assert re.match(HEADERS[kind], text)
    assert [other for other, pattern in HEADERS.items() if re.search(pattern, text)] == [kind]
    assert f"  Details: {pre.DOCS_URL}" in text
    assert text.endswith("  Original error: RuntimeError: original failure")


def test_message_links_to_a_docs_section_that_exists():
    page = Path(__file__).parents[1] / "docs" / "installation.md"
    assert pre.DOCS_URL.endswith("/installation.html#system-prerequisites")
    assert "(system-prerequisites)=\n" in page.read_text(encoding="utf-8")


def test_compiler_messages_give_the_install_commands():
    gpu = pre.guidance(pre.KIND_C_COMPILER)
    assert "UMA on a GPU, and ORB with --compile, compile code at run time for speed" in gpu
    cpu = pre.guidance(pre.KIND_CXX_COMPILER)
    assert "With --compile, UMA and ORB compile CPU kernels at run time for speed" in cpu
    for kind in (pre.KIND_C_COMPILER, pre.KIND_CXX_COMPILER, pre.KIND_CUDA):
        text = pre.guidance(kind)
        assert "module load" in text
        assert "conda install -c conda-forge cuda-nvcc" in text
        assert "reactivate the environment" in text


def test_original_error_is_one_bounded_line():
    long = "RuntimeError: " + "x" * 500 + "\nsecond line"
    line = pre.guidance(pre.KIND_C_COMPILER, long).splitlines()[-1]
    assert line.startswith("  Original error: RuntimeError: xxx")
    assert line.endswith("...") and len(line) < 330


# ---------------------------------------------------------------------------
# Recognizing the errors
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("error", "kind"),
    [
        (RuntimeError(TRITON_C), pre.KIND_C_COMPILER),
        (_wrapped(INDUCTOR_C), pre.KIND_C_COMPILER),
        (_wrapped(INDUCTOR_CXX), pre.KIND_CXX_COMPILER),
        (_wrapped("fatal error: cuda.h: No such file or directory"), pre.KIND_CUDA),
        (_wrapped("Cannot find ptxas"), pre.KIND_CUDA),
        (RuntimeError("ptxas: command not found"), pre.KIND_CUDA),
        # Triton's launcher build without cuda.h (the conda env of 2026-10-25 without cuda-nvcc).
        (_wrapped("CalledProcessError: Command '['/env/bin/gcc', '/tmp/tmp9c2eap4f/cuda_utils.c', '-O3', "
                  "'-shared']' returned non-zero exit status 1."), pre.KIND_CUDA),
        (pre.MissingPrerequisiteError(pre.KIND_CUDA, "Cannot find ptxas"), pre.KIND_CUDA),
    ],
)
def test_known_failures_get_their_message(error, kind):
    text = pre.prerequisite_message(error)
    assert text is not None and re.search(HEADERS[kind], text)


@pytest.mark.parametrize(
    "error",
    [
        ValueError("bad value"),
        RuntimeError("compiler flags are invalid"),
        RuntimeError("CUDA out of memory"),
        RuntimeError("ptxas fatal: invalid value for --gpu-name"),
        click.UsageError("missing option"),
        click.ClickException("Path pre-alignment failed: shapes differ"),
    ],
)
def test_other_errors_are_left_alone(error):
    assert pre.prerequisite_message(error) is None


def test_cause_and_context_are_searched():
    try:
        try:
            raise _wrapped(INDUCTOR_C)
        except InductorError:
            raise RuntimeError("[dmf] optimization failed")
    except RuntimeError as implicit:
        assert re.search(HEADERS[pre.KIND_C_COMPILER], pre.prerequisite_message(implicit))

    explicit = click.ClickException("Path pre-alignment failed")
    explicit.__cause__ = _wrapped(INDUCTOR_CXX)
    assert re.search(HEADERS[pre.KIND_CXX_COMPILER], pre.prerequisite_message(explicit))

    loop = RuntimeError("loop")
    loop.__cause__ = loop
    assert pre.prerequisite_message(loop) is None


def test_the_original_error_line_quotes_the_innermost_match():
    try:
        try:
            raise _wrapped(INDUCTOR_C)
        except InductorError as inner:
            raise click.ClickException(f"Path pre-alignment failed: {inner}") from inner
    except click.ClickException as wrapper:
        last = pre.prerequisite_message(wrapper).splitlines()[-1]
    assert last.startswith("  Original error: InductorError: RuntimeError: Failed to find C compiler")

    missing = pre.MissingPrerequisiteError(pre.KIND_CUDA, "RuntimeError: Cannot find ptxas")
    wrapped = click.ClickException(str(missing))
    wrapped.__cause__ = missing
    last = pre.prerequisite_message(wrapped).splitlines()[-1]
    assert last == "  Original error: RuntimeError: Cannot find ptxas"


def test_a_suppressed_context_is_not_searched():
    try:
        try:
            raise _wrapped(INDUCTOR_C)
        except InductorError:
            raise RuntimeError("something else") from None
    except RuntimeError as unrelated:
        assert pre.prerequisite_message(unrelated) is None


def test_the_prerequisite_error_survives_pickling():
    import pickle

    original = pre.MissingPrerequisiteError(pre.KIND_CUDA, "Cannot find ptxas")
    restored = pickle.loads(pickle.dumps(original))
    assert restored.kind == pre.KIND_CUDA and str(restored) == str(original)


def test_exit_if_missing_prerequisite_exits_one_and_prints_to_stderr(capsys):
    pre.exit_if_missing_prerequisite(ValueError("not ours"))
    assert capsys.readouterr().err == ""
    with pytest.raises(SystemExit) as stop:
        pre.exit_if_missing_prerequisite(_wrapped(INDUCTOR_C))
    assert stop.value.code == 1
    assert re.search(HEADERS[pre.KIND_C_COMPILER], capsys.readouterr().err)


# The patterns above are copied from the container run; these use the real classes.


def test_triton_without_a_compiler_raises_the_matched_error(monkeypatch, tmp_path):
    build = pytest.importorskip("triton.runtime.build")
    monkeypatch.delenv("CC", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError) as caught:
        build.compile_module_from_src(f"/* {tmp_path.name} */", "probe")
    assert re.search(HEADERS[pre.KIND_C_COMPILER], pre.prerequisite_message(caught.value))


def test_inductor_without_a_cxx_compiler_raises_the_matched_error():
    inductor = pytest.importorskip("torch._inductor.exc")
    error = inductor.InductorError(inductor.InvalidCxxCompiler(), None)
    assert re.search(HEADERS[pre.KIND_CXX_COMPILER], pre.prerequisite_message(error))


# ---------------------------------------------------------------------------
# What the commands print: the guidance, exit status 1, no traceback
# ---------------------------------------------------------------------------


def _assert_guidance_only(output: str, kind: str) -> None:
    assert re.search(HEADERS[kind], output), output
    assert "Traceback" not in output and "Unhandled" not in output, output


def test_an_error_that_escapes_a_command_reaches_the_guidance(monkeypatch, tmp_path):
    """The all pipeline has no handler of its own: a wrapped error is found through its cause."""
    from mlmm.cli import cli as root_cli
    from mlmm.io import energy_diagram

    def wrapped(**kwargs):
        try:
            raise _wrapped(INDUCTOR_CXX)
        except InductorError as exc:
            raise click.ClickException(f"Path pre-alignment failed: {exc}") from exc

    monkeypatch.setattr(energy_diagram, "build_energy_diagram", wrapped)
    result = CliRunner().invoke(
        root_cli, ["energy-diagram", "-i", "0", "-i", "5", "-o", str(tmp_path / "e.png")],
    )
    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    _assert_guidance_only(result.output, pre.KIND_CXX_COMPILER)
    assert "\nError:" not in result.output


def test_a_usage_error_keeps_its_exit_status_and_message(tmp_path):
    from mlmm.cli import cli as root_cli

    result = CliRunner().invoke(
        root_cli, ["energy-diagram", "-i", "0", "-i", "5", "-o", str(tmp_path / "e.xyz")],
    )
    assert result.exit_code == 2
    assert "Unsupported output extension" in result.output
    assert "Missing system prerequisite" not in result.output


# ---------------------------------------------------------------------------
# The shared renderer of the commands (mlmm/cli/decorators.py)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("inner", "kind"),
    [(INDUCTOR_C, pre.KIND_C_COMPILER), (INDUCTOR_CXX, pre.KIND_CXX_COMPILER)],
)
def test_render_cli_exception_prints_the_guidance(tmp_path, capsys, inner, kind):
    import json

    from mlmm.cli.decorators import render_cli_exception

    with pytest.raises(SystemExit) as stop:
        render_cli_exception(
            _wrapped(inner), label="TS optimization", out_dir=tmp_path, command="tsopt",
        )
    assert stop.value.code == 1
    _assert_guidance_only(capsys.readouterr().err, kind)
    assert json.loads((tmp_path / "result.json").read_text())["error_type"] == "InductorError"


def test_render_cli_exception_still_shows_the_traceback_of_other_errors(capsys):
    from mlmm.cli.decorators import render_cli_exception

    with pytest.raises(SystemExit) as stop:
        render_cli_exception(RuntimeError("an internal bug"), label="optimization")
    assert stop.value.code == 1
    err = capsys.readouterr().err
    assert "Unhandled error during optimization" in err and "an internal bug" in err
    assert "Missing system prerequisite" not in err


def test_a_stage_wrapped_by_all_prints_the_guidance_once(monkeypatch, tmp_path):
    """A stage prints the guidance and exits; all turns that exit into its own error line."""
    from mlmm.cli import cli as root_cli
    from mlmm.cli.decorators import render_cli_exception
    from mlmm.io import energy_diagram

    def stage(**kwargs):
        try:
            try:
                raise _wrapped(INDUCTOR_C)
            except Exception as exc:
                render_cli_exception(exc, label="path optimization")
        except SystemExit as stop:
            raise click.ClickException(f"[all] path-opt exit code {stop.code}.")

    monkeypatch.setattr(energy_diagram, "build_energy_diagram", stage)
    result = CliRunner().invoke(
        root_cli, ["energy-diagram", "-i", "0", "-i", "5", "-o", str(tmp_path / "e.png")],
    )
    assert result.exit_code == 1
    assert result.output.count("Missing system prerequisite") == 1, result.output
    assert "Error: [all] path-opt exit code 1." in result.output


def test_path_opt_dmf_without_a_compiler_keeps_the_error_record(monkeypatch, tmp_path):
    """The guidance exit still leaves the DMF failure in result.json."""
    import json
    from types import SimpleNamespace

    from mlmm.cli import cli as root_cli
    from mlmm.workflows import path_opt

    toy = Path(__file__).resolve().parents[1] / "examples" / "toy_system"
    if not (toy / "p_toy.parm7").exists():
        pytest.skip("toy_system example inputs not present")

    def no_compiler(*args, **kwargs):
        raise RuntimeError(TRITON_C)

    monkeypatch.setattr(path_opt, "mlmm", lambda **kwargs: SimpleNamespace(core=None))
    monkeypatch.setattr(path_opt, "_run_dmf_mep", no_compiler)
    out_dir = tmp_path / "out"
    result = CliRunner().invoke(root_cli, [
        "path-opt", "-i", str(toy / "r_toy.pdb"), str(toy / "p_toy.pdb"),
        "--parm", str(toy / "p_toy.parm7"), "-q", "-1", "-m", "1",
        "--mep-mode", "dmf", "--no-preopt", "--out-dir", str(out_dir),
    ])
    assert result.exit_code == 1
    _assert_guidance_only(result.output, pre.KIND_C_COMPILER)
    record = json.loads((out_dir / "result.json").read_text(encoding="utf-8"))
    assert (record["error_type"], record["error_label"]) == ("RuntimeError", "DMFError")
