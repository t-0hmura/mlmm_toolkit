"""``all --tsopt --dft`` without ``--thermo`` reports the ML(DFT)/MM total.

The DFT child reports the ML-region DFT energy and the subtractive ML(DFT)/MM
total. The stub gives the total an MM term that differs between R, TS and P,
so the two barriers differ; the headline barrier and reaction energy must use
the total, while ``post_segments[].dft`` keeps the ML-region values.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
import yaml

from _all_stub_harness import dft_energy, option, read_frame, run_all

AU2KCAL = 627.509474


def mm_term(frame: float) -> float:
    """E_REAL_low - E_MODEL_low (Eh), different for R, TS and P."""
    return -0.5 - 0.006 * frame


def add_mm_term(monkeypatch):
    stub = subprocess.run

    def run(cmd, *args, **kwargs):
        result = stub(cmd, *args, **kwargs)
        cmd = [str(part) for part in cmd]
        if cmd[1:4] == ["-m", "mlmm", "dft"]:
            path = Path(option(cmd[4:], "--out-dir")) / "result.yaml"
            frame = read_frame(Path(option(cmd[4:], "-i")))
            data = yaml.safe_load(path.read_text())
            data["mlmm_energy"]["E_total_ml_dft_mm_hartree"] = dft_energy(frame) + mm_term(frame)
            path.write_text(yaml.safe_dump(data, sort_keys=False))
        return result

    monkeypatch.setattr(subprocess, "run", run)


def dft_results(out: Path):
    found = {}
    for state in ("R", "TS", "P"):
        (path,) = out.glob(f"segments/seg_01/dft/{state}/result.yaml")
        data = yaml.safe_load(path.read_text())
        found[state] = (
            data["energy"]["hartree"],
            data["mlmm_energy"]["E_total_ml_dft_mm_hartree"],
        )
    return found


@pytest.mark.parametrize("frames", [(0.0, 2.0), (1.0,)], ids=["mep", "ts_only"])
def test_dft_headline_uses_ml_dft_mm_total(tmp_path, monkeypatch, frames):
    run = run_all(tmp_path, monkeypatch, frames=frames, extra=("--tsopt", "--dft"),
                  wrap=lambda: add_mm_term(monkeypatch))
    assert run.result.exit_code == 0, run.result.output[-3000:]
    summary = run.summary
    energies = dft_results(run.out)
    model = {state: values[0] for state, values in energies.items()}
    total = {state: values[1] for state, values in energies.items()}
    total_barrier = (total["TS"] - total["R"]) * AU2KCAL
    total_delta = (total["P"] - total["R"]) * AU2KCAL
    model_barrier = (model["TS"] - model["R"]) * AU2KCAL
    assert abs(total_barrier - model_barrier) > 1.0

    rls = summary["rate_limiting_step"]
    assert rls["method"] == "DFT"
    assert rls["barrier_kcal"] == pytest.approx(round(total_barrier, 2), abs=1e-9)
    assert summary["overall_reaction_energy_method"] == "DFT"
    assert summary["overall_reaction_energy_kcal"] == pytest.approx(
        round(total_delta, 2), abs=1e-9
    )
    assert f"Highest local barrier: {total_barrier:.2f} kcal/mol" in run.result.output
    assert f"Reaction energy: {total_delta:.2f} kcal/mol" in run.result.output

    (segment,) = summary["post_segments"]
    assert segment["dft"]["barrier_kcal"] == pytest.approx(model_barrier, rel=1e-9)
    assert segment["dft_mlmm"]["barrier_kcal"] == pytest.approx(total_barrier, rel=1e-9)
    assert segment["dft_mlmm"]["delta_kcal"] == pytest.approx(total_delta, abs=1e-9)
