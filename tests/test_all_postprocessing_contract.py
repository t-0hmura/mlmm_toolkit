import re
import click
import pytest
import yaml
from click.testing import CliRunner
from pathlib import Path

from _repo_files import require_repo_files
from mlmm.workflows.all import (
    _derive_pipeline_status,
    _pipeline_aggregate_truth,
    _reject_redundant_dft_postprocessing,
    _validate_postprocessing_dependencies,
)


def test_all_rejects_post_dft_when_primary_backend_is_dft() -> None:
    with pytest.raises(click.UsageError, match="separate process/job"):
        _reject_redundant_dft_postprocessing(
            effective_backend="dft", do_dft=True
        )
    _reject_redundant_dft_postprocessing(
        effective_backend="uma", do_dft=True
    )


@pytest.mark.parametrize("via_yaml", [False, True])
def test_all_cli_rejects_redundant_dft_before_pipeline(tmp_path, via_yaml) -> None:
    require_repo_files("tests/smoke")
    from mlmm.workflows.all import cli as all_cli

    root = Path(__file__).resolve().parents[1]
    pdb = root / "tests" / "smoke" / "p_complex_layered.pdb"
    parm = root / "tests" / "smoke" / "p_complex.parm7"
    args = [
        "-i", str(pdb), "-i", str(pdb), "--parm", str(parm),
        "-q", "0", "--dft", "--dry-run", "--out-dir", str(tmp_path / "result"),
    ]
    if via_yaml:
        config = tmp_path / "dft.yaml"
        config.write_text("calc:\n  backend: dft\n", encoding="utf-8")
        args.extend(["--config", str(config)])
    else:
        args.extend(["-b", "dft"])

    result = CliRunner().invoke(all_cli, args)

    assert result.exit_code == 2
    assert "separate process/job" in result.output


@pytest.mark.parametrize("toggle", ["--convert-files"])
def test_all_post_dft_accepts_explicit_convert_files_forwarding(
    tmp_path, toggle
) -> None:
    require_repo_files("tests/smoke")
    from mlmm.workflows.all import cli as all_cli

    root = Path(__file__).resolve().parents[1]
    pdb = root / "tests" / "smoke" / "p_complex_layered.pdb"
    parm = root / "tests" / "smoke" / "p_complex.parm7"
    result = CliRunner().invoke(
        all_cli,
        [
            "-i", str(pdb), "-i", str(pdb), "--parm", str(parm),
            "-q", "-1", "--tsopt", "--dft", toggle,
            "--dft-func-basis", "hf/sto-3g", "--dft-engine", "cpu",
            "--dry-run", "--out-dir", str(tmp_path / "result"),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "--dry-run completed" in result.output


def test_all_show_config_separates_canonical_primary_and_post_dft(tmp_path, monkeypatch) -> None:
    require_repo_files("tests/smoke")
    from mlmm.cli.app import cli as root_cli

    root = Path(__file__).resolve().parents[1]
    pdb = root / "tests" / "smoke" / "p_complex_layered.pdb"
    parm = root / "tests" / "smoke" / "p_complex.parm7"
    from mlmm.core import utils

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(utils, "_base_dir", tmp_path)
    post_out = tmp_path / "post_dft"
    result = CliRunner().invoke(
        root_cli,
        [
            "all", "-i", str(pdb), "-i", str(pdb), "--parm", str(parm),
            "-q", "-1", "--tsopt", "--dft",
            "--dft-func-basis", "hf/sto-3g", "--dft-engine", "cpu",
            "--dft-out-dir", str(post_out), "--show-config", "--dry-run",
            "--out-dir", str(tmp_path / "result"),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "primary_calculator:" in result.output
    assert "primary_method_label: ML/MM" in result.output
    assert "post_dft:" in result.output
    assert "functional: hf" in result.output
    assert "basis: sto-3g" in result.output
    assert "charge: -1" in result.output
    assert "engine: cpu" in result.output
    block = re.search(r"^post_dft:\n(?: +[^\n]*\n)+", result.output, re.MULTILINE)
    assert block is not None
    post_dft = yaml.safe_load(block[0])["post_dft"]
    assert Path(post_dft["out_dir_override"]).resolve() == post_out


def test_all_show_config_primary_dft_uses_explicit_state(tmp_path) -> None:
    require_repo_files("tests/smoke")
    from mlmm.workflows.all import cli as all_cli

    root = Path(__file__).resolve().parents[1]
    pdb = root / "tests" / "smoke" / "p_complex_layered.pdb"
    parm = root / "tests" / "smoke" / "p_complex.parm7"
    result = CliRunner().invoke(
        all_cli,
        [
            "-i", str(pdb), "-i", str(pdb), "--parm", str(parm),
            "-q", "-2", "-m", "2", "-b", "dft",
            "--func-basis", "hf/sto-3g", "--engine", "cpu",
            "--show-config", "--dry-run", "--out-dir", str(tmp_path / "result"),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "primary_method_label: DFT/MM" in result.output
    assert "charge: -2" in result.output
    assert "multiplicity: 2" in result.output
    assert "post_dft: null" in result.output


@pytest.mark.parametrize(
    ("do_thermo", "do_dft"),
    [(True, False), (False, True), (True, True)],
)
def test_all_rejects_ts_labeled_postprocessing_without_tsopt(
    do_thermo, do_dft
):
    with pytest.raises(click.UsageError, match="require `--tsopt`"):
        _validate_postprocessing_dependencies(
            do_tsopt=False,
            do_thermo=do_thermo,
            do_dft=do_dft,
        )


@pytest.mark.parametrize(
    ("do_tsopt", "do_thermo", "do_dft"),
    [(False, False, False), (True, False, False), (True, True, True)],
)
def test_all_accepts_scientifically_defined_postprocessing_combinations(
    do_tsopt, do_thermo, do_dft
):
    _validate_postprocessing_dependencies(
        do_tsopt=do_tsopt,
        do_thermo=do_thermo,
        do_dft=do_dft,
    )


def test_missing_requested_post_segment_is_partial_and_unobserved():
    summary = {
        "segments": [
            {"index": 1, "kind": "seg", "converged": True},
            {"index": 2, "kind": "seg", "converged": True},
        ],
        "energy_diagrams": [{"name": "MEP"}],
    }
    post_segments = [
        {
            "index": 1,
            # A real `all --tsopt` record always carries the TS decision; the
            # aggregate fails closed without it.
            "tsopt": {"optimization_status": "converged", "continue_irc": True},
            "mlip": {},
            "irc_traj": "seg_01/irc.trj",
            "irc": {"usable": True, "traj": "seg_01/irc.trj"},
            "endpoint_assignment": {"connectivity_validated": True},
            "endpoint_opt": {
                "reactant_converged": True,
                "product_converged": True,
                "connectivity_validated": True,
            },
            "ts_imag": {"n_imag": 1},
            "gibbs_mlip": {},
        }
    ]
    config = {"tsopt": True, "thermo": True, "dft": False}

    status, reasons = _derive_pipeline_status(
        summary,
        post_segments=post_segments,
        config=config,
    )
    truth = _pipeline_aggregate_truth(
        summary,
        post_segments=post_segments,
        config=config,
        legacy_status=status,
        legacy_reasons=reasons,
    )

    assert status == "partial"
    assert any("segment 2" in reason and "record is missing" in reason for reason in reasons)
    assert truth.scientific_status == "partial"
    assert truth.expected_item_ids == ("segment_1", "segment_2")
    assert truth.observed_item_ids == ("segment_1",)


@pytest.mark.parametrize("bond_changes", ["", "(no covalent changes detected)", "forming 1-2"])
def test_bond_diagnostics_do_not_suppress_requested_postprocessing(bond_changes):
    from mlmm.workflows.all import _is_reactive_segment

    segment = {"index": 1, "kind": "seg", "converged": True,
               "bond_changes": bond_changes}
    assert _is_reactive_segment(segment)
    assert not _is_reactive_segment({**segment, "kind": "bridge"})
    summary = {"segments": [segment], "energy_diagrams": [{"name": "MEP"}]}
    config = {"tsopt": True}
    status, reasons = _derive_pipeline_status(summary, post_segments=[], config=config)
    truth = _pipeline_aggregate_truth(summary, post_segments=[], config=config,
                                      legacy_status=status, legacy_reasons=reasons)
    assert status == "partial"
    assert "segment 1: requested post-processing record is missing" in reasons
    assert truth.scientific_status != "success"
    assert truth.expected_item_ids == ("segment_1",)


def test_kink_segment_is_not_a_requested_ts_segment():
    from mlmm.workflows.all import _is_reactive_segment

    kink = {"index": 2, "tag": "seg_000_kink", "kind": "kink", "converged": True,
            "barrier_kcal": None, "bond_changes": "(no covalent changes detected)"}
    assert not _is_reactive_segment(kink)
    summary = {
        "segments": [
            {"index": 1, "tag": "seg_001_refine", "kind": "seg",
             "converged": True, "bond_changes": "forming 1-2"},
            kink,
        ],
        "energy_diagrams": [{"name": "MEP"}],
    }
    # Only the reactive segment gets a post-processing record, as in `all`.
    post_segments = [
        {
            "index": 1,
            "tsopt": {"optimization_status": "converged", "continue_irc": True},
            "mlip": {},
            "irc_traj": "seg_01/irc.trj",
            "irc": {"usable": True, "traj": "seg_01/irc.trj"},
            "endpoint_assignment": {"connectivity_validated": True},
            "endpoint_opt": {
                "reactant_converged": True,
                "product_converged": True,
                "connectivity_validated": True,
            },
            "ts_imag": {"n_imag": 1},
        }
    ]
    config = {"tsopt": True, "thermo": False, "dft": False}

    status, reasons = _derive_pipeline_status(
        summary, post_segments=post_segments, config=config,
    )
    truth = _pipeline_aggregate_truth(
        summary, post_segments=post_segments, config=config,
        legacy_status=status, legacy_reasons=reasons,
    )

    assert not any("segment 2" in reason for reason in reasons)
    assert status == "success"
    assert truth.scientific_status == "success"
    assert truth.expected_item_ids == ("segment_1",)


def test_failed_segment_dft_is_partial() -> None:
    summary = {
        "segments": [{"index": 1, "kind": "seg", "converged": True}],
        "energy_diagrams": [{"name": "MEP"}],
    }
    post = [{
        "index": 1,
        "mlip": {},
        "irc_traj": "seg_01/irc.trj",
        "ts_imag": {"n_imag": 1},
        "dft": {"scientific_status": "failed", "failed_states": ["TS"]},
    }]

    status, reasons = _derive_pipeline_status(
        summary,
        post_segments=post,
        config={"tsopt": True, "thermo": False, "dft": True},
    )

    assert status == "partial"
    assert "segment 1: DFT failed (TS)" in reasons
