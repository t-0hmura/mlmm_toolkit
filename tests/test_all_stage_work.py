import json

import pytest

import _all_stub_harness as stub


@pytest.mark.parametrize("machine_energies, evaluations", [(False, 5), (True, 0)])
def test_all_reuses_child_energies_without_loading_probe_models(
    tmp_path, monkeypatch, machine_energies, evaluations,
):
    loads = []
    calls = []

    class Calculator(stub.EnergyCalculator):
        def get_energy(self, *args):
            calls.append(1)
            return super().get_energy(*args)

    def create(**_kwargs):
        loads.append(1)
        return Calculator()

    def wrap():
        original = stub.all_workflow._run_cli_main

        def child(name, cli, args, **kwargs):
            code = original(name, cli, args, **kwargs)
            out = stub.Path(stub.option(args, "--out-dir"))
            if machine_energies and name in ("irc", "opt"):
                result = out / "result.json"
                data = json.loads(result.read_text())
                if name == "irc":
                    data.update(energy_first_hartree=-1.0, energy_ts_hartree=-0.975,
                                energy_last_hartree=-0.99)
                else:
                    data["energy_hartree"] = stub.mlmm_energy(
                        stub.read_frame(out / "final_geometry.xyz")
                    )
                result.write_text(json.dumps(data))
            return code

        monkeypatch.setattr(stub.all_workflow, "_run_cli_main", child)
        monkeypatch.setattr(stub.all_workflow, "_mlmm_calc", create)

    run = stub.run_all(tmp_path, monkeypatch, frames=(1,), extra=("--tsopt",), wrap=wrap)
    assert run.result.exit_code == 0, run.result.output
    result = run.summary["post_segments"][0]
    assert result["mlip"]["energies_au"] == pytest.approx([-0.99, -0.975, -1.0], abs=1e-10)
    assert (len(loads), len(calls)) == ((3 if evaluations else 0), evaluations)

