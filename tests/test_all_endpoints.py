from pathlib import Path

import pytest

import _all_stub_harness as stub


def test_ts_only_assigns_converged_endpoints_by_optimized_energy(tmp_path, monkeypatch):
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

    run = stub.run_all(tmp_path, monkeypatch, frames=(1,), extra=("--tsopt", "--dump"), wrap=wrap)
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
