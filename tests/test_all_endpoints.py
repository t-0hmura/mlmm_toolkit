import re
from pathlib import Path

import pytest

import _all_stub_harness as stub


_COLUMNS = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
            "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z auth_seq_id auth_comp_id auth_asym_id "
            "auth_atom_id").split()


def _cif(path, positions):
    rows = [f"HETATM {i} {name[0]} {name} . MOL A 1 . ? {x:.3f} {y:.3f} {z:.3f} 1 MOL A {name}"
            for i, (name, (x, y, z)) in enumerate(zip(("C1", "O1"), positions), 1)]
    header = ["data_x", "loop_", *(f"_atom_site.{column}" for column in _COLUMNS)]
    path.write_text("\n".join([*header, *rows, "#"]) + "\n", encoding="utf-8")
    return path


def _first_x(path):
    """x of the first atom of a structure file."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if path.suffix == ".xyz":
        return float(lines[2].split()[1])
    row = next(line for line in lines if line.startswith("HETATM"))
    if path.suffix == ".pdb":
        return float(row[30:38])
    return float(next(value for value in row.split() if re.fullmatch(r"-?\d+\.\d{3,}", value)))


def _reverse_the_order(monkeypatch):
    """Make endpoint optimization take the higher IRC end below the other one."""
    def wrap():
        original = stub.all_workflow._run_cli_main

        def child(name, cli, args, **kwargs):
            code = original(name, cli, args, **kwargs)
            if name == "opt":
                out = Path(stub.option(args, "--out-dir"))
                if stub.read_frame(out / "final_geometry.xyz") == 2:
                    stub.write(out / "final_geometry.xyz", stub.xyz_text(3))
                    stub.write(out / "final_geometry.pdb", stub.pdb_text(3))
            return code

        monkeypatch.setattr(stub.all_workflow, "_run_cli_main", child)

    return wrap


def test_ts_only_assigns_converged_endpoints_by_optimized_energy(tmp_path, monkeypatch):
    run = stub.run_all(tmp_path, monkeypatch, frames=(1,), extra=("--tsopt", "--dump"),
                       wrap=_reverse_the_order(monkeypatch))
    assert run.result.exit_code == 0, run.result.output
    summary = run.summary
    assignment = summary["endpoint_assignment"]
    assert assignment["right_role"] == "product"
    assert assignment["left_energy_hartree"] == pytest.approx(stub.mlmm_energy(0))
    assert assignment["right_energy_hartree"] == pytest.approx(stub.mlmm_energy(3))
    segment = summary["segments"][0]
    factor = stub.all_workflow.AU2KCALPERMOL
    assert segment["delta_kcal"] == pytest.approx(-0.045 * factor, abs=0.01)
    assert segment["barrier_kcal"] == pytest.approx(0.025 * factor, abs=0.01)
    segment_root = run.out / "segments" / "seg_01"
    assert stub.read_frame(segment_root / "structures" / "reactant.xyz") == 0
    assert stub.read_frame(segment_root / "structures" / "reactant_irc_trj.xyz") == 0
    assert stub.read_frame(segment_root / "structures" / "product_irc_trj.xyz") == 2
    assert stub.read_frame(segment_root / "endpoint_opt" / "R" / "final_geometry.xyz") == 0
    assert stub.read_frame(segment_root / "endpoint_opt" / "P" / "final_geometry.xyz") == 3


@pytest.mark.parametrize("frames", [(1,), (0, 2)])
def test_thermo_reports_endpoint_imaginary_modes(tmp_path, monkeypatch, frames):
    original = stub._thermo_payload

    def thermo(frame, role):
        payload = original(frame, role)
        payload["num_imag_freq"] = {"R": 2, "TS": 1, "P": 0}[role]
        return payload

    monkeypatch.setattr(stub, "_thermo_payload", thermo)
    run = stub.run_all(tmp_path, monkeypatch, frames=frames, extra=("--tsopt", "--thermo"))
    summary = run.summary
    assert summary["scientific_status"] == "success", run.result.output
    assert summary["post_segments"][0]["endpoint_imaginary_modes"] == {"R": 2, "P": 0}
    assert "imaginary modes" in run.result.output
    assert "Endpoint imaginary modes: R=2, P=0" in (run.out / "summary.log").read_text()


def test_every_format_of_the_irc_ends_follows_the_optimized_order(tmp_path, monkeypatch):
    class Runner(stub.CliRunner):
        def invoke(self, cli, args, **kwargs):
            args = list(args)
            source = args.index("-i") + 1
            args[source] = str(_cif(Path(args[source]).with_suffix(".cif"), stub.coords(1)))
            return super().invoke(cli, args, **kwargs)

    monkeypatch.setattr(stub, "CliRunner", Runner)
    run = stub.run_all(tmp_path, monkeypatch, frames=(1,), extra=("--tsopt",),
                       wrap=_reverse_the_order(monkeypatch))
    assert run.result.exit_code == 0, run.result.output
    structures = run.out / "segments" / "seg_01" / "structures"
    for role in ("reactant_irc", "product_irc"):
        values = {suffix: _first_x(structures / f"{role}{suffix}") for suffix in (".xyz", ".pdb", ".cif")}
        assert len(set(values.values())) == 1, values
    assert _first_x(structures / "reactant_irc.cif") != _first_x(structures / "product_irc.cif")


def test_a_failed_endpoint_does_not_deny_the_ts(tmp_path, monkeypatch):
    run = stub.run_all(tmp_path, monkeypatch, extra=("--tsopt",), behaviour=stub.Behaviour(opt={"R": "error"}))
    line = next(line for line in run.result.output.splitlines() if "Highest local barrier" in line)
    assert line.endswith("method MEP; estimate from the path)")


def test_resume_without_a_center_ignores_how_residues_are_chosen(tmp_path, monkeypatch):
    first = stub.run_all(tmp_path, monkeypatch, extra=("--tsopt", "--selection", "radius"))
    assert first.result.exit_code == 0, first.result.output
    resumed = stub.run_all(tmp_path, monkeypatch, extra=("--tsopt", "--resume-segment", "1"))
    assert resumed.result.exit_code == 0, resumed.result.output
