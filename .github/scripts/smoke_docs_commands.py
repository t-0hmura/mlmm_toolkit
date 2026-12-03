#!/usr/bin/env python3
"""Lightweight smoke tests for commands embedded in docs markdown files."""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

from click.testing import CliRunner

REPO_ROOT = Path(__file__).resolve().parents[2]
DOCS_ROOT = REPO_ROOT / "docs"
TOOL_NAME = "mlmm"
CLI_MODULE = "mlmm"
DOCS_SMOKE_COMMAND_TIMEOUT_SEC = float(os.environ.get("DOCS_SMOKE_COMMAND_TIMEOUT_SEC", "120"))

sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from mlmm.cli import cli as root_cli  # noqa: E402
from mlmm.core.utils import collect_option_values  # noqa: E402

from docs_command_contract import (  # noqa: E402
    extract_docs_commands,
    subcommand_from_tokens as _subcommand_from_tokens,
    validate_option_names,
)


_ALL_ONLY_PATH_EXTS = {".pdb", ".cif", ".mmcif", ".xyz", ".gjf", ".yaml", ".yml", ".json"}


def _prepare_fixture_files(tmp: Path) -> dict[str, Path]:
    pdb_text = (
        "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C2  LIG A   1       1.400   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    r_pdb = tmp / "R.pdb"
    p_pdb = tmp / "P.pdb"
    xyz = tmp / "input.xyz"
    cif = tmp / "input.cif"
    mmcif = tmp / "input.mmcif"
    gjf = tmp / "input.gjf"
    cfg = tmp / "config.yaml"
    parm7 = tmp / "fixture.parm7"
    calc_file = tmp / "my_calc.py"
    out_dir = tmp / "result_all"

    r_pdb.write_text(pdb_text, encoding="utf-8")
    p_pdb.write_text(pdb_text, encoding="utf-8")
    xyz.write_text("2\n\nC 0.0 0.0 0.0\nC 1.4 0.0 0.0\n", encoding="utf-8")
    from Bio.PDB import MMCIFIO, PDBParser

    writer = MMCIFIO()
    writer.set_structure(PDBParser(QUIET=True).get_structure("fixture", r_pdb))
    writer.save(str(cif))
    mmcif.write_bytes(cif.read_bytes())
    gjf.write_text(
        "%chk=test\n#p hf/3-21g\n\nTitle\n\n0 1\nC 0.0 0.0 0.0\nC 1.4 0.0 0.0\n\n",
        encoding="utf-8",
    )
    cfg.write_text("extract:\n  radius: 2.6\n", encoding="utf-8")
    calc_file.write_text(
        "from ase.calculators.emt import EMT\n\n"
        "def get_calculator(**kwargs):\n"
        "    return EMT()\n",
        encoding="utf-8",
    )
    # all --dry-run now performs the real topology atom-count/order check.
    # Build a minimal, parameterized two-atom Amber topology so staged scans
    # can name a real pair without requiring AmberTools executables. PDB bond
    # inference has no force-field BondType, so omit that inferred bond: the
    # dry-run contract under test is atom count/order, not bonded parameters.
    import parmed as pmd
    from parmed.topologyobjects import AtomType

    structure = pmd.load_file(str(r_pdb))
    atom_type = AtomType("C", 1, 12.011, 6)
    atom_type.set_lj_params(0.1, 1.7)
    for atom in structure.atoms:
        atom.atom_type = atom_type
        atom.type = "C"
    structure.bonds.clear()
    pmd.amber.AmberParm.from_structure(structure).save(str(parm7))
    out_dir.mkdir(parents=True, exist_ok=True)

    return {
        "r_pdb": r_pdb,
        "p_pdb": p_pdb,
        "xyz": xyz,
        "cif": cif,
        "mmcif": mmcif,
        "gjf": gjf,
        "config": cfg,
        "parm7": parm7,
        "calc_file": calc_file,
        "out_dir": out_dir,
    }


def _fixture_input(value: str, index: int, fixture: dict[str, Path]) -> str:
    extension = Path(value).suffix.lower()
    key = extension.removeprefix(".")
    if extension == ".pdb":
        if index == 1:
            return str(fixture["p_pdb"])
        key = "r_pdb"

    template = fixture[key]
    if index == 0:
        return str(template)

    path = template.with_name(f"{index + 1}_{template.name}")
    if not path.exists():
        path.write_bytes(template.read_bytes())
    return str(path)


def _sanitize_all_args(args: list[str], fixture: dict[str, Path]) -> list[str]:
    out: list[str] = []
    input_count = 0
    saw_dry_run = False
    saw_center = False
    saw_parm = False
    i = 0
    while i < len(args):
        tok = args[i]
        if tok in {"--version", "-h", "--help"}:
            i += 1
            continue
        if tok in {"-c", "--center"}:
            # Pin the center to the fixture's LIG residue: documented examples
            # may name real cofactors that the synthetic smoke PDB cannot hold,
            # and the dry-run pre-check only needs a resolvable center to test
            # that the command parses and plans.
            saw_center = True
            out.extend([tok, "LIG"])
            i += 2
            continue
        if tok == "--selected-resn":
            # Named residues in doc examples do not exist in the LIG fixture.
            i += 2
            continue
        if tok in {"-l", "--ligand-charge", "-q", "--charge"}:
            # Skip explicit charge inputs tied to the example's real residues;
            # the extractor derives a charge consistent with the LIG fixture.
            i += 2
            continue
        if tok in {"-s", "--scan-lists"}:
            out.append(tok)
            i += 1
            n_values = 0
            while i < len(args) and not args[i].startswith("-"):
                out.append(f"[(1,2,{1.5 + 0.1 * n_values:.1f})]")
                n_values += 1
                i += 1
            continue
        if tok in {"--parm7", "--parm"}:
            saw_parm = True
            out.extend(["--parm7", str(fixture["parm7"])])
            i += 2
            continue
        if tok in {"-i", "--input"}:
            out.append(tok)
            i += 1
            while i < len(args) and not args[i].startswith("-"):
                out.append(_fixture_input(args[i], input_count, fixture))
                input_count += 1
                i += 1
            continue
        if tok == "--config":
            out.extend([tok, str(fixture["config"])])
            i += 2
            continue
        if tok == "--calc-file":
            out.extend([tok, str(fixture["calc_file"])])
            i += 2
            continue
        if tok == "--out-dir":
            out.extend([tok, str(fixture["out_dir"])])
            i += 2
            continue
        if tok == "--dry-run":
            saw_dry_run = True
            out.append(tok)
            i += 1
            continue
        if tok == "--no-dry-run":
            saw_dry_run = True
            out.append("--dry-run")
            i += 1
            continue
        if (not tok.startswith("-")) and Path(tok).suffix.lower() in _ALL_ONLY_PATH_EXTS:
            ext = Path(tok).suffix.lower()
            if ext == ".pdb":
                out.append(str(fixture["r_pdb"]))
            elif ext in {".cif", ".mmcif", ".xyz", ".gjf"}:
                out.append(str(fixture[ext[1:]]))
            else:
                out.append(str(fixture["config"]))
            i += 1
            continue

        out.append(tok)
        i += 1

    if not input_count:
        out.extend(["-i", str(fixture["r_pdb"])])
        if not collect_option_values(args, ("-s", "--scan-lists")):
            out.append(str(fixture["p_pdb"]))
    if not saw_center:
        out.extend(["-c", "LIG"])
    if not saw_parm:
        out.extend(["--parm7", str(fixture["parm7"])])
    if not saw_dry_run:
        out.append("--dry-run")
    if "--out-dir" not in out:
        out.extend(["--out-dir", str(fixture["out_dir"])])
    return out


def _run_help_smoke(commands: list[str]) -> None:
    runner = CliRunner()
    subcommands = sorted({_subcommand_from_tokens(shlex.split(cmd)) for cmd in commands})
    for subcmd in subcommands:
        result = runner.invoke(root_cli, [subcmd, "--help"], catch_exceptions=False)
        if result.exit_code != 0:
            raise RuntimeError(
                f"[help-smoke] failed for '{TOOL_NAME} {subcmd} --help':\n{result.output}"
            )
    print(f"[help-smoke] validated {len(subcommands)} subcommands from docs.")


def _select_executable_all_commands(commands: list[str]) -> list[str]:
    """Select ``all`` examples that can run without prior artifacts."""

    selected: set[str] = set()
    for cmd in commands:
        tokens = shlex.split(cmd)
        if not tokens or tokens[0] != TOOL_NAME or "--resume" in tokens or "--resume-segment" in tokens:
            continue
        if {"-h", "--help", "--help-advanced", "--version"}.intersection(tokens):
            continue
        if len(tokens) >= 2 and tokens[1] == "all":
            selected.add(cmd)
            continue
        if len(tokens) >= 2 and tokens[1].startswith("-"):
            if any(tok in {"-i", "--input"} for tok in tokens[1:]):
                selected.add(cmd)
    return sorted(selected)


def _expected_mode(args: list[str]) -> str:
    if collect_option_values(args, ("-s", "--scan-lists")):
        return "scan"
    if len(collect_option_values(args, ("-i", "--input"))) == 1:
        return "ts-only"
    return "endpoint"


def _planned_mode(stdout: str) -> str | None:
    prefix = "[all] Planned stages: "
    for line in stdout.splitlines():
        if line.startswith(prefix):
            stages = set(line.removeprefix(prefix).removesuffix(".").split(" -> "))
            if {"path_opt", "path_search"} & stages:
                return "scan" if "scan" in stages else "endpoint"
            if {"tsopt", "irc"} <= stages and "scan" not in stages:
                return "ts-only"
    return None


def _run_all_dry_run_smoke(commands: list[str]) -> None:
    try:
        probe = subprocess.run(
            [sys.executable, "-m", CLI_MODULE, "all", "--help"],
            cwd=REPO_ROOT,
            text=True,
            capture_output=True,
            timeout=DOCS_SMOKE_COMMAND_TIMEOUT_SEC,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            "[dry-run-smoke] timeout while probing availability for "
            f"'{TOOL_NAME} all --help' ({DOCS_SMOKE_COMMAND_TIMEOUT_SEC:g}s)."
        ) from exc
    probe_output = f"{probe.stdout}\n{probe.stderr}"
    if "Command 'all' is unavailable" in probe_output or "Missing dependency:" in probe_output:
        raise RuntimeError(
            "[dry-run-smoke] required 'all' command is unavailable in this environment."
        )

    all_cmds = _select_executable_all_commands(commands)
    if not all_cmds:
        raise RuntimeError("No 'all' command examples found in docs.")

    with tempfile.TemporaryDirectory(prefix=f"{TOOL_NAME}_docs_smoke_") as tmpdir:
        fixture = _prepare_fixture_files(Path(tmpdir))
        # Many EN/JA pages intentionally repeat the same canonical invocation.
        # Sanitize first and execute each distinct CLI contract once.
        cases: dict[tuple[str, ...], tuple[str, str]] = {}
        for raw in all_cmds:
            tokens = shlex.split(raw)
            if not tokens or tokens[0] != TOOL_NAME:
                continue
            args = tokens[1:]
            if not args or args[0].startswith("-"):
                args = ["all", *args]
            if args[0] != "all":
                continue
            dry_args = _sanitize_all_args(args, fixture)
            cases.setdefault(tuple(dry_args), (raw, _expected_mode(args)))

        for dry_args_tuple, (raw, expected_mode) in cases.items():
            dry_args = list(dry_args_tuple)
            try:
                completed = subprocess.run(
                    [sys.executable, "-m", CLI_MODULE, *dry_args],
                    cwd=REPO_ROOT,
                    text=True,
                    capture_output=True,
                    timeout=DOCS_SMOKE_COMMAND_TIMEOUT_SEC,
                )
            except subprocess.TimeoutExpired as exc:
                raise RuntimeError(
                    f"[dry-run-smoke] timeout for docs command ({DOCS_SMOKE_COMMAND_TIMEOUT_SEC:g}s):\n"
                    f"  {raw}\n"
                    f"sanitized args:\n"
                    f"  {TOOL_NAME} {' '.join(dry_args)}"
                ) from exc
            if completed.returncode != 0:
                raise RuntimeError(
                    f"[dry-run-smoke] failed for docs command:\n  {raw}\n"
                    f"sanitized args:\n  {TOOL_NAME} {' '.join(dry_args)}\n\n"
                    f"stdout:\n{completed.stdout}\n\nstderr:\n{completed.stderr}"
                )
            if _planned_mode(completed.stdout) != expected_mode:
                raise RuntimeError(
                    f"[dry-run-smoke] expected {expected_mode} for docs command:\n  {raw}\n"
                    f"stdout:\n{completed.stdout}\n\nstderr:\n{completed.stderr}"
                )
    print(
        f"[dry-run-smoke] validated {len(all_cmds)} docs examples "
        f"through {len(cases)} distinct plans "
        f"(timeout={DOCS_SMOKE_COMMAND_TIMEOUT_SEC:g}s)."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()

    authored = extract_docs_commands()
    if not authored:
        raise RuntimeError("No commands were extracted from docs markdown code fences.")

    # Static validation retains EVERY authored command (including bracket-bearing
    # and data-literal examples); execution eligibility is classified separately.
    errors = validate_option_names(authored, root_cli)
    if errors:
        raise RuntimeError(
            "[option-smoke] docs option validation failed:\n" + "\n".join(errors)
        )
    print(f"[option-smoke] validated option names in {len(authored)} docs examples.")

    _run_help_smoke([cmd.text for cmd in authored])
    _run_all_dry_run_smoke([cmd.text for cmd in authored if cmd.executable])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
