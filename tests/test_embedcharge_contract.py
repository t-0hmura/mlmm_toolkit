"""Active contracts for the optional embedcharge paths."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from _repo_files import require_repo_files
from mlmm.cli import cli as root_cli
from mlmm.core.defaults import MLMM_CALC_KW


_FIXTURE_DIR = (
    Path(__file__).resolve().parents[1] / "hessian_ff" / "tests" / "data" / "small"
)
_STRUCTURE = _FIXTURE_DIR / "p_complex_layered.pdb"
_TOPOLOGY = _FIXTURE_DIR / "p_complex.parm7"


def _base_args(command: str) -> list[str]:
    require_repo_files("hessian_ff/tests/data")
    args = [
        command,
        "-i",
        str(_STRUCTURE),
    ]
    if command == "all":
        args.append(str(_STRUCTURE))
    return [
        *args,
        "--parm",
        str(_TOPOLOGY),
        "-q",
        "-1",
        "-m",
        "1",
        "--dry-run",
    ]


@pytest.mark.parametrize("command", ["all", "dft"])
def test_cli_accepts_embedcharge_in_mlip_and_dft_paths(command: str) -> None:
    result = CliRunner().invoke(
        root_cli,
        [*_base_args(command), "--embedcharge", "--embedcharge-cutoff", "8.0"],
    )
    assert result.exit_code == 0, result.output


def test_yaml_embedcharge_remains_active(tmp_path: Path) -> None:
    config = tmp_path / "embedcharge.yaml"
    config.write_text(
        yaml.safe_dump(
            {"calc": {"embedcharge": True, "embedcharge_cutoff": 8.0}}
        ),
        encoding="utf-8",
    )
    result = CliRunner().invoke(
        root_cli,
        [*_base_args("all"), "--config", str(config)],
    )
    assert result.exit_code == 0, result.output


def test_embedcharge_defaults_are_opt_in() -> None:
    assert MLMM_CALC_KW["embedcharge"] is False
    # No distance cutoff by default: every MM atom except those 1-2 bonds from
    # the ML region is a point charge (ONIOM-EE, as in Gaussian).
    assert MLMM_CALC_KW["embedcharge_cutoff"] is None


@pytest.mark.parametrize("command", [
    "opt", "tsopt", "freq", "irc", "sp", "path-opt", "path-search", "scan", "scan2d", "scan3d"])
def test_commands_with_a_hessian_take_embedcharge_hessian(command: str) -> None:
    assert MLMM_CALC_KW["embedcharge_hessian"] is None
    assert "--embedcharge-hessian" in {name for p in root_cli.get_command(None, command).params for name in p.opts}
    module = command.replace("-", "_")
    source = Path(__file__).resolve().parents[1] / "mlmm" / "workflows" / f"{module}.py"
    assert 'calc_cfg["embedcharge_hessian"] = embedcharge_hessian.lower()' in source.read_text(encoding="utf-8")


def test_all_hands_embedcharge_hessian_to_its_stages(tmp_path: Path) -> None:
    from mlmm.workflows.all import _inject_coord_type_into_args_yaml

    config = tmp_path / "c.yaml"
    config.write_text(yaml.safe_dump({"calc": {"embedcharge": True, "embedcharge_hessian": "approx"}}))
    for given, option, expected in ((config, "full", "full"), (config, None, "approx"), (None, "approx", "approx")):
        written = _inject_coord_type_into_args_yaml(given, None, embedcharge_hessian=option)
        assert yaml.safe_load(Path(written).read_text())["calc"]["embedcharge_hessian"] == expected


@pytest.mark.parametrize("extra, message", [
    (["--embedcharge-hessian", "exact"], "Invalid value"),
    (["-b", "dft", "--embedcharge", "--embedcharge-hessian", "approx"], "supports only 'full'"),
])
def test_embedcharge_hessian_errors_before_the_run(extra: list[str], message: str) -> None:
    result = CliRunner().invoke(root_cli, [*_base_args("all"), *extra])
    assert result.exit_code == 2, result.output
    assert message in " ".join(result.output.split())


@pytest.mark.parametrize("command", ["all", "freq"])
@pytest.mark.parametrize("extra", [[], ["-b", "dft"]])
def test_embedcharge_hessian_full_is_accepted(command: str, extra: list[str]) -> None:
    result = CliRunner().invoke(root_cli, [
        *_base_args(command), *extra, "--embedcharge", "--embedcharge-hessian", "full"])
    assert result.exit_code == 0, result.output
