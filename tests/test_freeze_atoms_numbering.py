"""geom.freeze_atoms of the YAML file and --freeze-atoms name the same atoms in every command."""
from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from _repo_files import require_repo_files
from mlmm.backends import mlmm_calc
from mlmm.cli import cli as root_cli

DATA = Path(__file__).resolve().parents[1] / "hessian_ff" / "tests" / "data" / "small"


@pytest.mark.parametrize("command", ["opt", "tsopt", "freq", "irc"])
def test_yaml_and_cli_freeze_the_same_atoms(command: str, tmp_path: Path, monkeypatch) -> None:
    require_repo_files("hessian_ff/tests/data")
    frozen = []

    def record(self, *args, **kwargs):
        frozen.append(sorted(int(i) for i in kwargs.get("freeze_atoms") or []))
        raise RuntimeError("stop before the calculation")

    monkeypatch.setattr(mlmm_calc.MLMMCore, "__init__", record)
    config = tmp_path / "c.yaml"
    args = [
        command, "-i", str(DATA / "p_complex_layered.pdb"), "--parm", str(DATA / "p_complex.parm7"),
        "-q", "-1", "-m", "1", "--config", str(config), "--out-dir", str(tmp_path / "out"),
    ]
    for text, extra in (("geom:\n  freeze_atoms: [1, 5, 9]\n", []), ("{}\n", ["--freeze-atoms", "1,5,9"])):
        config.write_text(text, encoding="utf-8")
        before = len(frozen)
        result = CliRunner().invoke(root_cli, [*args, *extra])
        assert len(frozen) > before, result.output
        assert {0, 4, 8} <= set(frozen[-1]), (extra, frozen[-1])
        assert 1 not in frozen[-1] and 5 not in frozen[-1]
