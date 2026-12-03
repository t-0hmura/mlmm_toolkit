"""Regression tests for the executable documentation smoke sanitizer."""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest
from _repo_files import require_repo_files


def _load_smoke_module():
    require_repo_files(".github/scripts/smoke_docs_commands.py")
    path = Path(__file__).parents[1] / ".github" / "scripts" / "smoke_docs_commands.py"
    spec = importlib.util.spec_from_file_location("mlmm_smoke_docs_commands", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_dynamic_smoke_preserves_all_input_mode(tmp_path: Path) -> None:
    smoke = _load_smoke_module()
    fixture = smoke._prepare_fixture_files(tmp_path)

    endpoint = smoke._sanitize_all_args(
        ["all", "-i", "R.pdb", "P.pdb", "-c", "LIG"], fixture
    )
    staged_scan = smoke._sanitize_all_args(
        [
            "all",
            "-i",
            "R.pdb",
            "-c",
            "LIG",
            "--scan-lists",
            "[(1, 2, 1.5)]",
        ],
        fixture,
    )

    endpoint_i = endpoint.index("-i")
    assert endpoint[endpoint_i + 1 : endpoint_i + 3] == [
        str(fixture["r_pdb"]),
        str(fixture["p_pdb"]),
    ]
    scan_i = staged_scan.index("-i")
    assert staged_scan[scan_i + 1] == str(fixture["r_pdb"])
    assert staged_scan[scan_i + 2] == "-c"
    assert staged_scan[staged_scan.index("--scan-lists") + 1] == "[(1,2,1.5)]"


def test_dynamic_smoke_normalizes_parm_alias_and_skips_resume(tmp_path: Path) -> None:
    smoke = _load_smoke_module()
    fixture = smoke._prepare_fixture_files(tmp_path)

    args = smoke._sanitize_all_args(
        ["all", "-i", "R.pdb", "P.pdb", "--parm7", "system.parm7"],
        fixture,
    )
    assert args.count("--parm7") == 1
    assert "--parm" not in args
    assert args[args.index("--parm7") + 1] == str(fixture["parm7"])

    selected = smoke._select_executable_all_commands(
        [
            "mlmm all -i R.pdb P.pdb --parm7 system.parm7",
            "mlmm all -i R.pdb P.pdb --resume-segment 3 --out-dir prior",
        ]
    )
    assert selected == ["mlmm all -i R.pdb P.pdb --parm7 system.parm7"]


@pytest.mark.parametrize(
    ("inputs", "extensions"),
    [
        (["TS.pdb"], [".pdb"]),
        (["R.xyz", "P.xyz"], [".xyz", ".xyz"]),
        (["R.cif", "I.mmcif", "P.cif"], [".cif", ".mmcif", ".cif"]),
    ],
)
def test_dynamic_smoke_preserves_count_and_structure_formats(tmp_path, inputs, extensions):
    smoke = _load_smoke_module()
    fixture = smoke._prepare_fixture_files(tmp_path)
    args = smoke._sanitize_all_args(["all", "-i", *inputs, "--tsopt"], fixture)

    start = args.index("-i") + 1
    stop = next(i for i in range(start, len(args)) if args[i].startswith("-"))
    paths = [Path(value) for value in args[start:stop]]
    assert [path.suffix for path in paths] == extensions
    assert len(set(paths)) == len(extensions)
    assert all(path.is_file() for path in paths)


def test_dynamic_smoke_rejects_an_unexpected_plan(monkeypatch):
    smoke = _load_smoke_module()

    def run(*args, **kwargs):
        return subprocess.CompletedProcess(args, 0, "[all] Planned stages: path_opt.\n", "")

    monkeypatch.setattr(smoke.subprocess, "run", run)
    with pytest.raises(RuntimeError, match="expected ts-only"):
        smoke._run_all_dry_run_smoke([f"{smoke.TOOL_NAME} all -i TS.pdb --tsopt"])
