"""mm-parm charge method: ABCG2 by default, AM1-BCC only when requested."""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from mlmm.workflows import mm_parm


_LIGAND_PDB = (
    "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
    "HETATM    2  O1  LIG A   1       1.430   0.000   0.000  1.00  0.00           O\n"
    "HETATM    3  H1  LIG A   1      -0.360   1.030   0.000  1.00  0.00           H\n"
    "HETATM    4  H2  LIG A   1      -0.360  -0.510   0.890  1.00  0.00           H\n"
    "HETATM    5  H3  LIG A   1      -0.360  -0.510  -0.890  1.00  0.00           H\n"
    "HETATM    6  H4  LIG A   1       1.750   0.000   0.900  1.00  0.00           H\n"
    "END\n"
)


def _capture_antechamber(monkeypatch, tmp_path: Path, **kwargs) -> list:
    (tmp_path / "LIG.pdb").write_text(_LIGAND_PDB, encoding="utf-8")
    calls: list = []

    def fake_run(cmd, cwd=None, logfile=None):
        calls.append(list(cmd))
        if cmd[0] == "antechamber":
            (tmp_path / "LIG.mol2").write_text("", encoding="utf-8")
        else:
            (tmp_path / "LIG.frcmod").write_text("", encoding="utf-8")
        return 0

    monkeypatch.setattr(mm_parm, "run", fake_run)
    mm_parm.antechamber_parametrize("LIG", 0, 1, tmp_path, **kwargs)
    return calls


def _charge_flag(cmd: list) -> str:
    return cmd[cmd.index("-c") + 1]


def test_antechamber_uses_abcg2_by_default(monkeypatch, tmp_path) -> None:
    calls = _capture_antechamber(monkeypatch, tmp_path)
    assert calls[0][0] == "antechamber"
    assert _charge_flag(calls[0]) == "abcg2"
    assert calls[0][calls[0].index("-at") + 1] == "gaff2"


@pytest.mark.parametrize("method, flag", [("bcc", "bcc"), ("BCC", "bcc"), ("abcg2", "abcg2")])
def test_antechamber_uses_requested_charge_method(monkeypatch, tmp_path, method, flag) -> None:
    calls = _capture_antechamber(monkeypatch, tmp_path, charge_method=method)
    assert _charge_flag(calls[0]) == flag


def test_unknown_charge_method_is_rejected(monkeypatch, tmp_path) -> None:
    with pytest.raises(ValueError, match="Unknown charge method"):
        _capture_antechamber(monkeypatch, tmp_path, charge_method="resp")


def test_args_and_route_default_to_abcg2() -> None:
    import inspect

    assert mm_parm.DEFAULT_CHARGE_METHOD == "abcg2"
    assert mm_parm.Args.__dataclass_fields__["charge_method"].default == "abcg2"
    route = inspect.signature(mm_parm.ambertools_route).parameters["charge_method"]
    assert route.default == "abcg2"


def test_route_forwards_charge_method_to_antechamber(monkeypatch, tmp_path) -> None:
    source = tmp_path / "in.pdb"
    source.write_text(_LIGAND_PDB, encoding="utf-8")
    seen: list = []
    leap_calls: list = []

    def fake_run(cmd, cwd=None, logfile=None):
        leap_calls.append(list(cmd))
        if logfile is not None:
            logfile.write_text("unknown LIG", encoding="utf-8")
        return 1 if len(leap_calls) > 1 else 0

    monkeypatch.setattr(mm_parm, "run", fake_run)
    monkeypatch.setattr(mm_parm, "parse_tleap_unknown_residues", lambda _path: {"LIG"})
    monkeypatch.setattr(mm_parm, "extract_first_residue_pdb", lambda *_args: True)

    def fake_parametrize(*args):
        seen.append(args)
        return tmp_path / "LIG.mol2", tmp_path / "LIG.frcmod"

    monkeypatch.setattr(mm_parm, "antechamber_parametrize", fake_parametrize)
    for method in ("abcg2", "bcc"):
        seen.clear()
        leap_calls.clear()
        with pytest.raises(RuntimeError):
            mm_parm.ambertools_route(
                source, str(tmp_path / "out"), {"LIG": 0}, {}, False, tmp_path,
                "ff19SB", False, charge_method=method,
            )
        assert seen and seen[0][4] == method


def test_cli_option_default_and_choices() -> None:
    result = CliRunner().invoke(mm_parm.cli, ["--help"])
    assert result.exit_code == 0
    assert "--charge-method" in result.output
    assert "abcg2" in result.output and "bcc" in result.output
    option = next(p for p in mm_parm.cli.params if p.name == "charge_method")
    assert option.default == "abcg2"
    bad = CliRunner().invoke(mm_parm.cli, ["-i", "missing.pdb", "--charge-method", "resp"])
    assert bad.exit_code == 2


def test_cli_passes_charge_method_to_pipeline(monkeypatch, tmp_path) -> None:
    pdb = tmp_path / "in.pdb"
    pdb.write_text(_LIGAND_PDB, encoding="utf-8")
    captured: list = []
    monkeypatch.setattr(mm_parm, "run_pipeline", lambda args: captured.append(args))
    for extra, expected in (([], "abcg2"), (["--charge-method", "bcc"], "bcc")):
        captured.clear()
        result = CliRunner().invoke(mm_parm.cli, ["-i", str(pdb), *extra])
        assert result.exit_code == 0, result.output
        assert captured[0].charge_method == expected


def test_all_auto_build_uses_default_charge_method(monkeypatch, tmp_path) -> None:
    from mlmm.workflows import all as all_mod

    captured: list = []

    def fake_mm_run(args):
        captured.append(args)
        Path(f"{args.out_prefix}.parm7").write_text("", encoding="utf-8")
        Path(f"{args.out_prefix}.rst7").write_text("", encoding="utf-8")

    monkeypatch.setattr(all_mod, "_mm_run", fake_mm_run)
    pdb = tmp_path / "in.pdb"
    pdb.write_text(_LIGAND_PDB, encoding="utf-8")
    all_mod._build_mm_parm7(pdb, "LIG:0", None, tmp_path / "mm", "ff19SB", True, False)
    assert captured[0].charge_method == "abcg2"
