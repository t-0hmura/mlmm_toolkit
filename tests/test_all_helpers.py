"""Unit tests for mlmm.workflows._all_helpers and the `mlmm all` internals in
mlmm.workflows.all."""

from __future__ import annotations

import tempfile
from pathlib import Path

import click
import pytest
import yaml


def test_element_fix_paths_do_not_collide_for_same_basename(tmp_path: Path) -> None:
    from mlmm.workflows.all import _element_fix_path

    first = _element_fix_path(tmp_path, Path("reactant/input.pdb"), 1)
    second = _element_fix_path(tmp_path, Path("product/input.pdb"), 2)

    assert first != second
    assert first.name == "001_input.pdb"
    assert second.name == "002_input.pdb"


def test_mm_parm_topology_keeps_the_input_name(tmp_path: Path, monkeypatch) -> None:
    import mlmm.workflows.all as all_workflow

    def fake_mm_run(args) -> None:
        for suffix in (".parm7", ".rst7"):
            Path(f"{args.out_prefix}{suffix}").write_text("", encoding="utf-8")

    monkeypatch.setattr(all_workflow, "_mm_run", fake_mm_run)
    repaired = all_workflow._element_fix_path(tmp_path / "add_elem_info", Path("r_complex.pdb"), 1)
    parm7, rst7 = all_workflow._build_mm_parm7(
        pdb=repaired,
        ligand_charge_expr=None,
        ligand_mult_expr=None,
        out_dir=tmp_path / "mm_parm",
        ff_set="ff19SB",
        add_ter=True,
        keep_temp=False,
        name="r_complex",
    )

    assert (parm7.name, rst7.name) == ("r_complex.parm7", "r_complex.rst7")


@pytest.mark.parametrize("frames", [(1.0,), (0.0, 2.0)], ids=["tsopt-only", "mep"])
@pytest.mark.parametrize("xyz_inputs", [True, False], ids=["xyz", "pdb"])
def test_segment_copies_take_the_xyz_of_each_saved_structure(
    tmp_path: Path, monkeypatch, frames, xyz_inputs
) -> None:
    from _all_stub_harness import run_all

    # The published R/TS/P are the saved XYZ (PDB inputs: its PDB companion),
    # never the PDB text under an .xyz name.
    run = run_all(tmp_path, monkeypatch, frames=frames, extra=["--tsopt"], xyz_inputs=xyz_inputs)
    assert run.result.exit_code == 0, run.result.output[-3000:]
    segment = run.out / "segments" / "seg_01"
    for state in ("reactant", "ts", "product"):
        saved = segment / "structures" / f"{state}.xyz"
        if xyz_inputs:
            published = segment / f"seg_01_{state}.xyz"
            assert published.read_text(encoding="utf-8") == saved.read_text(encoding="utf-8")
            assert not (segment / f"seg_01_{state}.pdb").exists()
        else:
            published = segment / f"seg_01_{state}.pdb"
            assert published.read_bytes() == saved.with_suffix(".pdb").read_bytes()
            assert published.read_text(encoding="utf-8").startswith(("ATOM", "HETATM", "MODEL", "REMARK", "CRYST1"))
            assert not (segment / f"seg_01_{state}.xyz").exists()


def test_hei_pocket_pdb_takes_the_mmcif_template_of_the_topology(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )
    from mlmm.workflows.all import _ensure_hei_pocket_pdb

    topology = tmp_path / "layered.pdb"
    hei = tmp_path / "hei_seg_01.pdb"
    topology.write_text("END\n", encoding="utf-8")
    hei.write_text("END\n", encoding="utf-8")
    template = object()
    register_coordinate_template(topology, template)
    try:
        assert _ensure_hei_pocket_pdb(tmp_path, 1, topology) == hei
        assert coordinate_template_for(hei) is template
    finally:
        unregister_coordinate_template(topology)
        unregister_coordinate_template(hei)


def test_role_checkpoint_refresh_updates_every_manifest_alias(tmp_path: Path) -> None:
    from mlmm.workflows._run_session import InvocationManifest
    from mlmm.workflows.all import _save_role_scf_checkpoint

    checkpoint = (tmp_path / "state.chk").resolve()
    metadata = checkpoint.with_suffix(".chk.json")
    manifest = InvocationManifest()
    manifest.declare("child.checkpoint", [checkpoint])
    manifest.declare("child.checkpoint.metadata", [metadata])

    class Calculator:
        generation = 0

        def save_scf_checkpoint(self, path, _geometry):
            self.generation += 1
            destination = Path(path)
            checkpoint_tmp = destination.with_name(destination.name + ".tmp")
            metadata_path = Path(str(path) + ".json")
            metadata_tmp = metadata_path.with_name(metadata_path.name + ".tmp")
            checkpoint_tmp.write_text(
                f"checkpoint-{self.generation}\n", encoding="utf-8"
            )
            metadata_tmp.write_text(
                f'{{"generation": {self.generation}}}\n', encoding="utf-8"
            )
            checkpoint_tmp.replace(destination)
            metadata_tmp.replace(metadata_path)

    calculator = Calculator()
    calculator.save_scf_checkpoint(checkpoint, object())
    manifest.claim_one("child.checkpoint")
    manifest.claim_one("child.checkpoint.metadata")
    old_digest = manifest.produced["child.checkpoint"][1].sha256

    saved = _save_role_scf_checkpoint(
        calculator,
        object(),
        checkpoint,
        manifest=manifest,
        key="role.checkpoint",
    )

    assert saved == checkpoint
    assert manifest.produced["child.checkpoint"][1].sha256 != old_digest
    assert (
        manifest.produced["child.checkpoint"][1].sha256
        == manifest.produced["role.checkpoint"][1].sha256
    )
    assert (
        manifest.produced["child.checkpoint.metadata"][1].sha256
        == manifest.produced["role.checkpoint.metadata"][1].sha256
    )


def test_tsopt_dft_checkpoint_is_evaluated_before_child_handoff(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    from mlmm.workflows import all as all_workflow

    events: list[str] = []
    captured: list[str] = []

    class _StopHere(RuntimeError):
        pass

    class _Prepared:
        geom_path = tmp_path / "hei.xyz"

        def cleanup(self):
            events.append("cleanup")

    class _Geom:
        calculator = None

        def set_calculator(self, calculator):
            self.calculator = calculator

        @property
        def energy(self):
            events.append("evaluate")
            return -1.0

    class _Calculator:
        def save_scf_checkpoint(self, destination, _geometry):
            events.append("save")
            destination = Path(destination)
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text("checkpoint\n", encoding="utf-8")
            destination.with_suffix(".chk.json").write_text(
                "{}\n", encoding="utf-8"
            )

        def close(self):
            events.append("close")

    def _capture(_name, _command, args, **_kwargs):
        captured.extend(args)
        raise _StopHere

    monkeypatch.setattr(
        all_workflow, "prepare_input_structure", lambda _path: _Prepared()
    )
    monkeypatch.setattr(all_workflow, "geom_loader", lambda *_args, **_kwargs: _Geom())
    monkeypatch.setattr(all_workflow, "_mlmm_calc", lambda **_kwargs: _Calculator())
    monkeypatch.setattr(all_workflow, "_run_cli_main", _capture)
    template = all_workflow._ResolvedCalculatorTemplate.from_mapping(
        {
            "backend": "dft",
            "dft_settings": {
                "func_basis": "hf/sto-3g",
                "engine": "cpu",
                "save_scf_checkpoint": True,
            },
        }
    )

    with pytest.raises(_StopHere):
        all_workflow._run_tsopt_on_hei(
            tmp_path / "hei.pdb",
            0,
            1,
            tmp_path / "system.parm7",
            tmp_path / "model.pdb",
            True,
            None,
            tmp_path / "segment",
            "hess",
            resolved_calc_template=template,
            backend="dft",
        )

    checkpoint = tmp_path / "segment" / "ts" / "_work" / "dft_scf" / "state.chk"
    assert events[:3] == ["evaluate", "save", "close"]
    assert events[-1] == "cleanup"
    assert captured[captured.index("--scf-checkpoint") + 1] == str(checkpoint)
    assert "--save-scf-checkpoint" in captured

from mlmm.workflows._all_helpers import (
    append_backend_forwarding_args,
    build_dft_overrides,
    build_energy_level_dict,
    build_freq_overrides,
    build_path_child_argv,
    build_pipeline_summary_payload,
    build_scan_child_argv,
    build_tsopt_overrides,
    build_thermo_symmetry_provenance,
    copy_path_outputs_to_root,
    promote_diag_for_root,
    resolve_dft_func_basis_forwarding,
    resolve_post_thresh_forwarding,
    has_complete_segment_energy_series,
)
from mlmm.workflows.all import _resolve_post_optimizer_mode


def test_ts_status_validates_existing_finite_structure_and_energy(tmp_path: Path) -> None:
    import numpy as np
    from types import SimpleNamespace
    from mlmm.workflows.all import _tsopt_result_validity, _validated_ts_kind

    structure = tmp_path / "ts.pdb"
    structure.write_text("END\n", encoding="utf-8")
    geometry = SimpleNamespace(cart_coords=np.zeros(6))
    validity = _tsopt_result_validity(
        {"energy_hartree": -1.25}, geometry, structure
    )
    record = {
        "optimization_status": "converged",
        "hessian_status": "completed",
        "n_imaginary_modes": 1,
        **validity,
    }

    assert validity == {
        "energy_hartree": -1.25,
        "energy_valid": True,
        "structure_valid": True,
    }
    assert _validated_ts_kind(record) == ("first_order", 1)
    assert _validated_ts_kind({**record, "n_imaginary_modes": 2}) == (
        "higher_order", 2
    )
    assert _validated_ts_kind({**record, "energy_valid": False}) == (None, None)


def test_all_freeze_atoms_merge_yaml_and_cli_into_child_config(
    tmp_path: Path,
) -> None:
    from mlmm.workflows.all import (
        _inject_coord_type_into_args_yaml,
        _resolve_all_freeze_atoms,
    )

    source = tmp_path / "all.yaml"
    source.write_text(
        yaml.safe_dump({"geom": {"freeze_atoms": [2, 4]}}),
        encoding="utf-8",
    )
    resolved = _resolve_all_freeze_atoms(
        {"geom": {"freeze_atoms": [2, 4]}},
        "1,4,6",
    )
    assert resolved == [0, 1, 3, 5]

    effective = _inject_coord_type_into_args_yaml(
        source,
        None,
        freeze_atoms=resolved,
    )
    assert effective is not None
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    assert payload["geom"]["freeze_atoms"] == [1, 2, 4, 6]


def test_backend_forwarding_preserves_explicit_embedcharge_options() -> None:
    argv: list[str] = []
    append_backend_forwarding_args(
        argv,
        backend="orb",
        embedcharge=True,
        embedcharge_cutoff=8.0,
        embedcharge_explicit=True,
        link_atom_method=None,
        mm_backend=None,
        use_cmap=None,
    )
    assert argv == [
        "--backend", "orb", "--embedcharge", "--embedcharge-cutoff", "8.0"
    ]


def test_backend_forwarding_does_not_override_yaml_embedcharge_default() -> None:
    argv: list[str] = []
    append_backend_forwarding_args(
        argv,
        backend=None,
        embedcharge=False,
        embedcharge_cutoff=None,
        embedcharge_explicit=False,
        link_atom_method=None,
        mm_backend=None,
        use_cmap=None,
        args_yaml=Path("effective.yaml"),
    )
    assert argv == ["--config", "effective.yaml"]


def _path_child_kwargs() -> dict:
    return {
        "mep_mode": "dmf",
        "dmf_backend": "cpu",
        "max_nodes": 31,
        "gsm_param": "energy",
        "max_cycles_gsm": 47,
        "max_cycles_dmf": 47,
        "climb": False,
        "dump": False,
        "pre_opt": False,
        "convert_files": False,
        "thresh": "gau_tight",
        "thresh_gsm": "gau",
        "thresh_dmf": "loose",
    }


_PATH_COMMON_CASES = (
    ("dmf_backend", ["--dmf-backend", "cpu"]),
    ("max_nodes", ["--max-nodes", "31"]),
    ("gsm_param", ["--gsm-param", "energy"]),
    ("max_cycles_dmf", ["--max-cycles-dmf", "47"]),
    ("climb", ["--no-climb"]),
    ("dump", ["--no-dump"]),
    ("pre_opt", ["--no-preopt"]),
    ("convert_files", ["--no-convert-files"]),
    ("thresh", ["--thresh", "gau_tight"]),
    ("thresh_gsm", ["--thresh-gsm", "gau"]),
    ("thresh_dmf", ["--thresh-dmf", "loose"]),
)


@pytest.mark.parametrize(("parameter", "expected"), _PATH_COMMON_CASES)
def test_path_child_forwards_each_explicit_field_once(
    parameter: str,
    expected: list[str],
) -> None:
    argv = build_path_child_argv(
        {parameter},
        **_path_child_kwargs(),
    )
    assert argv == ["--mep-mode", "dmf", *expected]
    assert argv.count(expected[0]) == 1


def test_path_children_omit_parent_opt_mode() -> None:
    assert build_path_child_argv(
        {"opt_mode"},
        **_path_child_kwargs(),
    ) == ["--mep-mode", "dmf"]


def test_path_child_forwards_only_the_selected_algorithm_cycle_budget() -> None:
    kwargs = _path_child_kwargs()
    assert build_path_child_argv(
        {"max_cycles_dmf"}, **kwargs
    ) == ["--mep-mode", "dmf", "--max-cycles-dmf", "47"]
    assert build_path_child_argv(
        {"max_cycles_gsm"}, **kwargs
    ) == ["--mep-mode", "dmf"]

    kwargs["mep_mode"] = "gsm"
    assert build_path_child_argv(
        {"max_cycles_gsm"}, **kwargs
    ) == ["--mep-mode", "gsm", "--max-cycles-gsm", "47"]


def test_path_defaults_leave_pipeline_owned_and_yaml_tokens_unchanged() -> None:
    pipeline_owned = [
        "-i",
        "state.pdb",
        "-q",
        "-1",
        "--parm",
        "real.parm7",
        "--out-dir",
        "result",
        "--config",
        "effective.yaml",
    ]
    argv = pipeline_owned + build_path_child_argv(
        set(),
        **_path_child_kwargs(),
    )
    assert argv == [*pipeline_owned, "--mep-mode", "dmf"]


@pytest.mark.parametrize(
    ("parameter", "expected"),
    [
        ("convert_files", ["--no-convert-files"]),
        ("thresh", ["--thresh", "gau_tight"]),
    ],
)
def test_scan_child_forwards_each_explicit_field_once(
    parameter: str,
    expected: list[str],
) -> None:
    argv = build_scan_child_argv(
        {parameter},
        convert_files=False,
        thresh="gau_tight",
    )
    assert argv == expected
    assert argv.count(expected[0]) == 1


def test_scan_defaults_leave_pipeline_owned_and_yaml_tokens_unchanged() -> None:
    pipeline_owned = [
        "-i",
        "state.pdb",
        "-q",
        "-1",
        "--parm",
        "real.parm7",
        "--out-dir",
        "result",
        "--config",
        "effective.yaml",
    ]
    argv = pipeline_owned + build_scan_child_argv(
        set(),
        convert_files=False,
        thresh="gau_tight",
    )
    assert argv == pipeline_owned


def _tsopt_override_kwargs() -> dict:
    return {
        "tsopt_max_cycles": None,
        "dump": False,
        "dump_override_requested": False,
        "tsopt_out_dir": None,
        "hessian_calc_mode": None,
        "opt_mode_post_norm": "hess",
        "opt_mode_post_set": False,
        "opt_mode_set": False,
        "tsopt_opt_mode_default": "hess",
        "convert_files": True,
        "convert_files_explicit": False,
        "thresh_post_forward": None,
        "flatten_explicit": False,
        "flatten": False,
        "skip_final_freq": False,
        "skip_final_freq_explicit": False,
    }


def _freq_override_kwargs() -> dict:
    return {
        "freq_max_write": None,
        "freq_amplitude_ang": None,
        "freq_n_frames": None,
        "freq_sort": None,
        "freq_temperature": None,
        "freq_pressure": None,
        "dump_override_requested": False,
        "dump": False,
        "require_thermo_artifact": False,
        "hessian_calc_mode": None,
        "convert_files": True,
        "convert_files_explicit": False,
    }


def _dft_override_kwargs() -> dict:
    return {
        "dft_max_cycle": None,
        "dft_conv_tol": None,
        "dft_grid_level": None,
        "dft_engine": None,
        "dft_func_basis_forward": None,
        "convert_files": True,
        "convert_files_explicit": False,
    }


def test_all_post_stage_overrides_do_not_reemit_parent_defaults() -> None:
    assert build_tsopt_overrides(**_tsopt_override_kwargs()) == {}
    assert build_freq_overrides(**_freq_override_kwargs()) == {}
    assert build_dft_overrides(**_dft_override_kwargs()) == {}


@pytest.mark.parametrize(
    ("opt_mode_norm", "opt_mode_set", "post_norm", "post_set", "expected"),
    [
        ("grad", False, "hess", False, "hess"),
        ("grad", True, "hess", False, "grad"),
        ("hess", True, "hess", False, "hess"),
        ("grad", True, "hess", True, "hess"),
        ("hess", True, "grad", True, "grad"),
    ],
)
def test_post_optimizer_mode_precedence(
    opt_mode_norm: str,
    opt_mode_set: bool,
    post_norm: str,
    post_set: bool,
    expected: str,
) -> None:
    assert _resolve_post_optimizer_mode(
        opt_mode_norm=opt_mode_norm,
        opt_mode_set=opt_mode_set,
        opt_mode_post_norm=post_norm,
        opt_mode_post_set=post_set,
    ) == expected


@pytest.mark.parametrize(
    ("updates", "expected"),
    [
        ({"tsopt_max_cycles": 41}, {"max_cycles": 41}),
        ({"dump_override_requested": True}, {"dump": False}),
        ({"tsopt_out_dir": Path("ts")}, {"out_dir": Path("ts")}),
        ({"hessian_calc_mode": "Analytical"}, {"hessian_calc_mode": "Analytical"}),
        (
            {"opt_mode_post_norm": "grad", "opt_mode_post_set": True},
            {"opt_mode": "grad"},
        ),
        (
            {"opt_mode_set": True, "tsopt_opt_mode_default": "grad"},
            {"opt_mode": "grad"},
        ),
        (
            {"convert_files": False, "convert_files_explicit": True},
            {"convert_files": False},
        ),
        ({"thresh_post_forward": "gau_loose"}, {"thresh": "gau_loose"}),
        ({"flatten_explicit": True}, {"flatten": False}),
        ({"skip_final_freq_explicit": True}, {"skip_final_freq": False}),
    ],
)
def test_tsopt_override_builder_covers_each_forwarded_field(
    updates: dict,
    expected: dict,
) -> None:
    kwargs = _tsopt_override_kwargs()
    kwargs.update(updates)
    assert build_tsopt_overrides(**kwargs) == expected


@pytest.mark.parametrize(
    ("updates", "expected"),
    [
        ({"freq_max_write": 7}, {"max_write": 7}),
        ({"freq_amplitude_ang": 0.25}, {"amplitude_ang": 0.25}),
        ({"freq_n_frames": 11}, {"n_frames": 11}),
        ({"freq_sort": "ABS"}, {"sort": "abs"}),
        ({"freq_temperature": 310.0}, {"temperature": 310.0}),
        ({"freq_pressure": 0.9}, {"pressure": 0.9}),
        ({"dump_override_requested": True}, {"dump": False}),
        ({"require_thermo_artifact": True}, {"dump": True}),
        (
            {
                "dump_override_requested": True,
                "dump": False,
                "require_thermo_artifact": True,
            },
            {"dump": True},
        ),
        ({"hessian_calc_mode": "Analytical"}, {"hessian_calc_mode": "Analytical"}),
        (
            {"convert_files": False, "convert_files_explicit": True},
            {"convert_files": False},
        ),
    ],
)
def test_freq_override_builder_covers_each_forwarded_field(
    updates: dict,
    expected: dict,
) -> None:
    kwargs = _freq_override_kwargs()
    kwargs.update(updates)
    assert build_freq_overrides(**kwargs) == expected


def test_thermo_symmetry_provenance_copies_every_complete_valid_state() -> None:
    payload = build_thermo_symmetry_provenance(
        {
            "R": {
                "point_group": "C2",
                "point_group_source": "auto",
                "symmetry_number": 2,
                "symmetry_number_source": "auto",
            },
            "TS": {"symmetry_number": 3, "symmetry_number_source": "config"},
            "P": {"symmetry_number": 1},
            "other": {"symmetry_number": 9, "symmetry_number_source": "test"},
        }
    )

    assert payload == {
        "R": {
            "point_group": "C2",
            "point_group_source": "auto",
            "symmetry_number": 2,
            "symmetry_number_source": "auto",
        },
        "TS": {
            "symmetry_number": 3,
            "symmetry_number_source": "config",
        },
        "other": {
            "symmetry_number": 9,
            "symmetry_number_source": "test",
        },
    }


@pytest.mark.parametrize("invalid", [True, 0, -1, 2.0, "2", None])
def test_thermo_symmetry_provenance_rejects_invalid_values(invalid) -> None:
    assert build_thermo_symmetry_provenance(
        {
            "R": {
                "symmetry_number": invalid,
                "symmetry_number_source": "auto",
            }
        }
    ) == {}


def test_thermo_values_are_independent_of_endpoint_mode_counts() -> None:
    from mlmm.workflows.all import _thermo_correction_ha, _thermo_gibbs_ha

    payload = {
        "num_imag_freq": 3,
        "sum_EE_and_thermal_free_energy_ha": -11.0,
        "thermal_correction_free_energy_ha": 0.2,
    }
    assert _thermo_gibbs_ha(payload) == -11.0
    assert _thermo_correction_ha(payload) == 0.2


def test_all_segment_energy_series_requires_every_reactive_segment() -> None:
    one = [(-10.0, -9.0, -11.0)]
    two = [*one, (-11.0, -10.0, -12.0)]
    assert not has_complete_segment_energy_series(one, expected_segments=2)
    assert has_complete_segment_energy_series(two, expected_segments=2)
    assert not has_complete_segment_energy_series(
        [(-10.0, -9.0)], expected_segments=1
    )


@pytest.mark.parametrize(
    ("updates", "expected"),
    [
        ({"dft_max_cycle": 55}, {"max_cycle": 55}),
        ({"dft_conv_tol": 1e-8}, {"conv_tol": 1e-8}),
        ({"dft_grid_level": 5}, {"grid_level": 5}),
        ({"dft_engine": "cpu"}, {"engine": "cpu"}),
        (
            {"dft_func_basis_forward": "pbe0/def2-svp"},
            {"func_basis": "pbe0/def2-svp"},
        ),
        (
            {"convert_files": False, "convert_files_explicit": True},
            {"convert_files": False},
        ),
    ],
)
def test_dft_override_builder_covers_each_forwarded_field(
    updates: dict,
    expected: dict,
) -> None:
    kwargs = _dft_override_kwargs()
    kwargs.update(updates)
    assert build_dft_overrides(**kwargs) == expected


def test_all_dft_child_relays_success_stderr_without_forwarding_mlip_backend(
    tmp_path: Path, monkeypatch
) -> None:
    import subprocess
    from types import SimpleNamespace
    from mlmm.workflows import all as all_workflow

    commands = []
    emitted = []

    def _run(cmd, **kwargs):
        commands.append(cmd)
        return SimpleNamespace(returncode=0, stdout="", stderr="fallback warning")

    monkeypatch.setattr(subprocess, "run", _run)
    monkeypatch.setattr(
        all_workflow,
        "_echo",
        lambda message, err=False, **_kw: emitted.append((message, err)),
    )

    all_workflow._run_dft_for_state(
        tmp_path / "state.pdb",
        0,
        1,
        tmp_path / "system.parm7",
        tmp_path / "model.pdb",
        False,
        tmp_path / "dft",
        None,
        overrides={"lowmem": False, "scf_stepwise_grid": True, "nprocs": 8, "memory": "64GB"},
    )

    assert "--backend" not in commands[0]
    assert "--no-lowmem" in commands[0]
    assert "--scf-stepwise-grid" in commands[0]
    assert commands[0][commands[0].index("--dft-nprocs") + 1] == "8"
    assert commands[0][commands[0].index("--dft-mem") + 1] == "64GB"
    assert emitted.count(("fallback warning", True)) == 1
    assert not any("exited with code" in message for message, _ in emitted)


def test_yaml_post_values_are_not_reemitted_as_default_cli_tokens() -> None:
    yaml_cfg = {
        "opt": {"thresh": "gau_tight"},
        "dft": {"func_basis": "pbe0/def2-svp"},
    }
    thresh_forward = resolve_post_thresh_forwarding(
        set(),
        thresh_post="baker",
        yaml_cfg=yaml_cfg,
    )
    func_basis_forward, effective_method = resolve_dft_func_basis_forwarding(
        set(),
        dft_func_basis=None,
        yaml_cfg=yaml_cfg,
    )

    tsopt_kwargs = _tsopt_override_kwargs()
    tsopt_kwargs["thresh_post_forward"] = thresh_forward
    dft_kwargs = _dft_override_kwargs()
    dft_kwargs["dft_func_basis_forward"] = func_basis_forward
    assert "thresh" not in build_tsopt_overrides(**tsopt_kwargs)
    assert "func_basis" not in build_dft_overrides(**dft_kwargs)
    assert effective_method == "pbe0/def2-svp"


def test_explicit_post_values_override_yaml_once() -> None:
    yaml_cfg = {
        "opt": {"thresh": "gau_tight"},
        "dft": {"func_basis": "pbe0/def2-svp"},
    }
    thresh_forward = resolve_post_thresh_forwarding(
        {"thresh_post"},
        thresh_post="baker",
        yaml_cfg=yaml_cfg,
    )
    func_basis_forward, effective_method = resolve_dft_func_basis_forwarding(
        {"dft_func_basis"},
        dft_func_basis="wb97x/def2-tzvp",
        yaml_cfg=yaml_cfg,
    )

    tsopt_kwargs = _tsopt_override_kwargs()
    tsopt_kwargs["thresh_post_forward"] = thresh_forward
    dft_kwargs = _dft_override_kwargs()
    dft_kwargs["dft_func_basis_forward"] = func_basis_forward
    assert build_tsopt_overrides(**tsopt_kwargs) == {"thresh": "baker"}
    assert build_dft_overrides(**dft_kwargs) == {
        "func_basis": "wb97x/def2-tzvp"
    }
    assert effective_method == "wb97x/def2-tzvp"


def test_post_threshold_default_is_forwarded_only_without_yaml_value() -> None:
    assert resolve_post_thresh_forwarding(
        set(),
        thresh_post="baker",
        yaml_cfg={},
    ) == "baker"


def test_all_effective_yaml_canonicalizes_alias_only_calculator(tmp_path: Path) -> None:
    from mlmm.cli.decorators import load_merged_yaml_cfg

    source = tmp_path / "alias.yaml"
    source.write_text(
        yaml.safe_dump(
            {
                "mlmm": {
                    "backend": "orb",
                    "orb_model": "alias-model",
                    "embedcharge": True,
                }
            }
        ),
        encoding="utf-8",
    )

    payload, _ = load_merged_yaml_cfg(source)
    assert "mlmm" not in payload
    assert payload["calc"]["backend"] == "orb"
    assert yaml.safe_load(source.read_text(encoding="utf-8"))["mlmm"]["backend"] == "orb"


def test_all_effective_yaml_rejects_conflicting_calculator_sections(
    tmp_path: Path,
) -> None:
    from mlmm.cli.decorators import load_merged_yaml_cfg

    source = tmp_path / "both.yaml"
    source.write_text(
        yaml.safe_dump(
            {
                "calc": {"backend": "mace", "mace_model": "canonical-model"},
                "mlmm": {"backend": "orb", "orb_model": "legacy-model"},
            }
        ),
        encoding="utf-8",
    )

    with pytest.raises(click.BadParameter, match="Conflicting YAML values"):
        load_merged_yaml_cfg(source)


def test_all_injection_preserves_alias_only_calculator_values(tmp_path: Path) -> None:
    from mlmm.workflows.all import _inject_coord_type_into_args_yaml

    source = tmp_path / "alias.yaml"
    source.write_text(
        yaml.safe_dump(
            {
                "mlmm": {
                    "backend": "orb",
                    "orb_model": "alias-model",
                    "embedcharge": True,
                }
            }
        ),
        encoding="utf-8",
    )

    with pytest.warns(UserWarning, match="does not use UMA worker parallelism"):
        effective = _inject_coord_type_into_args_yaml(
            source,
            None,
            precision="fp64",
            workers=3,
            workers_per_node=2,
            backend_model="explicit-model",
        )
    assert effective is not None
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    assert payload["calc"]["backend"] == "orb"
    assert payload["calc"]["orb_model"] == "explicit-model"
    assert payload["calc"]["embedcharge"] is True
    assert payload["calc"]["orb_precision"] == "float64"
    assert "workers" not in payload["calc"]
    assert "workers_per_node" not in payload["calc"]


@pytest.mark.parametrize(
    ("backend", "precision_key", "precision_value", "model_key"),
    [
        ("orb", "orb_precision", "float32-highest", "orb_model"),
        ("mace", "mace_dtype", "float32", "mace_model"),
    ],
)
def test_all_injection_routes_cli_values_to_explicit_backend(
    backend: str,
    precision_key: str,
    precision_value: str,
    model_key: str,
) -> None:
    """CLI provenance and the child calculator config describe the same run."""
    from mlmm.workflows.all import (
        _inject_coord_type_into_args_yaml,
        _resolve_calculator_template,
        _resolve_mlip_provenance,
    )

    effective = _inject_coord_type_into_args_yaml(
        None,
        None,
        backend=backend,
        precision="fp32",
        backend_model=f"{backend}-custom",
    )
    assert effective is not None
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    calc = payload["calc"]
    assert calc["backend"] == backend
    assert calc[precision_key] == precision_value
    assert calc[model_key] == f"{backend}-custom"
    assert "uma_precision" not in calc
    assert "uma_model" not in calc

    template = _resolve_calculator_template(
        effective,
        backend=None,
        embedcharge=False,
        embedcharge_explicit=False,
        embedcharge_cutoff=None,
        link_atom_method=None,
        mm_backend=None,
        use_cmap=None,
    ).materialize()
    provenance = _resolve_mlip_provenance(
        backend=None,
        backend_model=None,
        calc_file=None,
        calc_factory=None,
        precision=None,
        merged_yaml_cfg=payload,
    )
    assert template["backend"] == provenance[0] == backend
    assert template[model_key] == provenance[1] == f"{backend}-custom"
    assert provenance[2] == "fp32"


def test_all_injection_enforces_aimnet_precision_contract() -> None:
    from mlmm.workflows.all import _inject_coord_type_into_args_yaml

    with pytest.raises(ValueError, match="fp64 is not supported by backend 'aimnet2'"):
        _inject_coord_type_into_args_yaml(
            None, None, backend="aimnet2", precision="fp64",
        )

    effective = _inject_coord_type_into_args_yaml(
        None,
        None,
        backend="aimnet2",
        precision="fp32",
        backend_model="aimnet-custom",
    )
    assert effective is not None
    calc = yaml.safe_load(effective.read_text(encoding="utf-8"))["calc"]
    assert calc == {
        "backend": "aimnet2",
        "aimnet2_model": "aimnet-custom",
    }


def test_all_injection_translates_yaml_only_generic_backend_aliases(
    tmp_path: Path,
) -> None:
    from mlmm.workflows.all import (
        _inject_coord_type_into_args_yaml,
        _resolve_calculator_template,
        _resolve_mlip_provenance,
    )

    source = tmp_path / "generic-orb.yaml"
    source.write_text(yaml.safe_dump({
        "calc": {
            "backend": "orb",
            "precision": "fp32",
            "backend_model": "orb-custom",
        }
    }))
    effective = _inject_coord_type_into_args_yaml(source, None)
    assert effective is not None and effective != source
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    assert payload["calc"] == {
        "backend": "orb",
        "orb_precision": "float32-highest",
        "orb_model": "orb-custom",
    }
    template = _resolve_calculator_template(
        effective,
        backend=None,
        embedcharge=False,
        embedcharge_explicit=False,
        embedcharge_cutoff=None,
        link_atom_method=None,
        mm_backend=None,
        use_cmap=None,
    ).materialize()
    provenance = _resolve_mlip_provenance(
        backend=None,
        backend_model=None,
        calc_file=None,
        calc_factory=None,
        precision=None,
        merged_yaml_cfg=payload,
    )
    assert template["orb_model"] == provenance[1] == "orb-custom"
    assert template["orb_precision"] == "float32-highest"
    assert provenance == ("orb", "orb-custom", "fp32")


def test_all_injection_translates_yaml_only_custom_calculator(
    tmp_path: Path,
) -> None:
    from mlmm.workflows.all import (
        _inject_coord_type_into_args_yaml,
        _resolve_calculator_template,
        _resolve_mlip_provenance,
    )

    source = tmp_path / "custom.yaml"
    source.write_text(yaml.safe_dump({
        "calc": {
            "backend": "orb",
            "calc_file": "custom_calc.py",
            "calc_factory": "build_calc",
        }
    }))
    effective = _inject_coord_type_into_args_yaml(source, None)
    assert effective is not None and effective != source
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    assert payload["calc"]["backend"] == "custom"
    assert payload["calc"]["calc_file"] == "custom_calc.py"
    assert payload["calc"]["calc_factory"] == "build_calc"
    template = _resolve_calculator_template(
        effective,
        backend=None,
        embedcharge=False,
        embedcharge_explicit=False,
        embedcharge_cutoff=None,
        link_atom_method=None,
        mm_backend=None,
        use_cmap=None,
    ).materialize()
    provenance = _resolve_mlip_provenance(
        backend=None,
        backend_model=None,
        calc_file=None,
        calc_factory=None,
        precision=None,
        merged_yaml_cfg=payload,
    )
    assert template["backend"] == provenance[0] == "custom"
    assert template["calc_file"] == "custom_calc.py"
    assert provenance[1] == "custom_calc.py:build_calc"


def test_all_calc_file_injection_preserves_alias_only_calculator_values(
    tmp_path: Path,
) -> None:
    from mlmm.workflows.all import _inject_coord_type_into_args_yaml

    source = tmp_path / "alias.yaml"
    source.write_text(
        yaml.safe_dump(
            {
                "mlmm": {
                    "backend": "orb",
                    "embedcharge": True,
                    "embedcharge_cutoff": 8.5,
                }
            }
        ),
        encoding="utf-8",
    )

    effective = _inject_coord_type_into_args_yaml(
        source,
        None,
        calc_file="custom_calc.py",
        calc_factory="make_calculator",
    )
    assert effective is not None
    payload = yaml.safe_load(effective.read_text(encoding="utf-8"))
    assert payload["calc"]["backend"] == "custom"
    assert payload["calc"]["calc_file"] == "custom_calc.py"
    assert payload["calc"]["calc_factory"] == "make_calculator"
    assert payload["calc"]["embedcharge"] is True
    assert payload["calc"]["embedcharge_cutoff"] == 8.5


def test_build_energy_level_dict_zero_referenced_kcal() -> None:
    # AU2KCALPERMOL is approximately 627.5095
    d = build_energy_level_dict(
        labels=["R", "TS", "P"],
        energies_au=[-100.0, -99.5, -100.2],
        ref_energy=-100.0,
        au_to_kcal=627.5095,
        diagram_path="/tmp/diag.png",
        structures={"R": "r.pdb", "TS": "ts.pdb", "P": "p.pdb"},
    )
    assert d["labels"] == ["R", "TS", "P"]
    assert d["energies_au"] == [-100.0, -99.5, -100.2]
    # 0, 0.5*627.5, -0.2*627.5
    assert d["energies_kcal"][0] == 0.0
    assert abs(d["energies_kcal"][1] - 313.75475) < 1e-3
    assert abs(d["energies_kcal"][2] - (-125.5019)) < 1e-3
    assert d["barrier_kcal"] == d["energies_kcal"][1]
    assert d["delta_kcal"] == d["energies_kcal"][-1]
    assert d["diagram"] == "/tmp/diag.png"
    assert d["structures"] == {"R": "r.pdb", "TS": "ts.pdb", "P": "p.pdb"}


def test_build_energy_level_dict_does_not_mutate_inputs() -> None:
    labels = ["R", "TS", "P"]
    energies = [-1.0, -0.5, -1.1]
    structs = {"R": "r.pdb"}
    d = build_energy_level_dict(
        labels=labels,
        energies_au=energies,
        ref_energy=-1.0,
        au_to_kcal=627.5,
        diagram_path="/tmp/x.png",
        structures=structs,
    )
    # caller's containers must not be aliased
    d["labels"].append("EXTRA")
    d["structures"]["NEW"] = "n.pdb"
    assert labels == ["R", "TS", "P"]
    assert "NEW" not in structs


def test_promote_diag_for_root_returns_none_on_empty() -> None:
    assert promote_diag_for_root(None, "stem", Path(".")) is None
    assert promote_diag_for_root({}, "stem", Path(".")) is None


def test_promote_diag_for_root_rewrites_name_and_image() -> None:
    original = {"name": "MEP", "image": "old.png", "x": [0, 1]}
    promoted = promote_diag_for_root(original, "energy_diagram_MLIP", Path("/tmp/out"))
    assert promoted is not None
    assert promoted["name"] == "energy_diagram_MLIP_all"
    assert promoted["image"] == "/tmp/out/energy_diagram_MLIP_all.png"
    # caller's dict must not be mutated
    assert original["name"] == "MEP"
    assert original["image"] == "old.png"
    # other keys pass through
    assert promoted["x"] == [0, 1]


def test_copy_path_outputs_skips_missing_files(tmp_path: Path) -> None:
    src = tmp_path / "src"
    dst = tmp_path / "dst"
    src.mkdir()
    dst.mkdir()
    # No files present — best-effort no-op
    warnings: list[str] = []
    copy_path_outputs_to_root(src, dst, warn_fn=warnings.append)
    assert warnings == []
    assert list(dst.iterdir()) == []


def test_copy_path_outputs_copies_known_artefacts(tmp_path: Path) -> None:
    src = tmp_path / "src"
    dst = tmp_path / "dst"
    src.mkdir()
    dst.mkdir()
    (src / "mep_plot.png").write_text("dummy-png")
    (src / "mep_trj.pdb").write_text("dummy-pdb")
    (src / "mep_trj.cif").write_text("dummy-cif")
    (src / "summary.json").write_text("{}")
    (src / "summary.log").write_text("log")
    (src / "mep_trj.xyz").write_text("xyz")
    (src / "unrelated.tmp").write_text("ignore me")

    copy_path_outputs_to_root(src, dst)

    assert (dst / "mep_plot.png").read_text() == "dummy-png"
    assert (dst / "mep_trj.pdb").read_text() == "dummy-pdb"
    assert (dst / "mep_trj.cif").read_text() == "dummy-cif"
    assert (dst / "summary.log").read_text() == "log"
    # The root summary.json has one writer, all's _publish_root_summary.
    assert not (dst / "summary.json").exists()
    assert (dst / "mep_trj.xyz").read_text() == "xyz"
    assert not (dst / "unrelated.tmp").exists()


@pytest.mark.parametrize("path_optimizers", [[], ["lbfgs"]])
def test_build_pipeline_summary_payload_shape(path_optimizers) -> None:
    with tempfile.TemporaryDirectory() as d:
        out_dir = Path(d) / "out"
        path_dir = Path(d) / "path"
        out_dir.mkdir()
        path_dir.mkdir()
        summary = {
            "n_images": 5,
            "n_segments": 1,
            "freeze_atoms": [0, 3],
            "segments": [{"kind": "seg", "bond_changes": "A->B"}],
            "energy_diagrams": [{"name": "MEP", "x": [0, 1]}],
            "status": "partial",
            "status_reasons": ["legacy incomplete"],
            "execution_status": "completed",
            "scientific_status": "failed",
            "scientific_status_reasons": ["endpoint optimization failed"],
            "path_optimizers": path_optimizers,
        }
        payload = build_pipeline_summary_payload(
            out_dir=out_dir,
            path_dir=path_dir,
            summary=summary,
            refine_path=True,
            pipeline_mode_label="Scan",
            thresh="gau_loose",
            thresh_post="gau",
            flatten=False,
            do_tsopt=True,
            do_thermo=False,
            do_dft=False,
            opt_mode_norm="hess",
            opt_mode_post="GRAD",
            path_opt_mode="grad",
            preopt=True,
            post_opt_mode="HESS",
            ts_opt_mode="HESS",
            endpoint_opt_mode="GRAD",
            mep_mode="dmf",
            dmf_backend="cpu",
            dmf_correlated=True,
            command_str="mlmm all -i foo.pdb",
            q_int=-1,
            spin=1,
            post_segment_logs=[{"seg": 1, "status": "ok"}],
        )
    assert payload["pipeline_mode"] == "path-search"
    assert payload["pipeline_mode_label"] == "Scan"
    assert payload["path_module_dir"] == str(path_dir)
    assert payload["refine_path"] is True
    assert payload["opt_mode"] == "hess"
    assert payload["opt_mode_post"] == "grad"
    assert payload["path_opt_mode"] == "grad"
    assert payload["path_optimizers"] == path_optimizers
    assert payload["post_opt_mode"] == "hess"
    assert payload["ts_opt_mode"] == "hess"
    assert payload["endpoint_opt_mode"] == "grad"
    assert payload["mep_mode"] == "dmf"
    assert payload["dmf_backend"] == "cpu"
    assert payload["dmf_correlated"] is True
    assert payload["charge"] == -1
    assert payload["spin"] == 1
    assert payload["freeze_atoms"] == [0, 3]
    assert payload["mlip_backend"] == "uma"
    assert payload["mlip_model"] is None
    assert payload["mlip_precision"] is None
    assert "status" not in payload
    assert "status_reasons" not in payload
    assert payload["execution_status"] == "completed"
    assert payload["scientific_status"] == "failed"
    assert payload["scientific_status_reasons"] == [
        "endpoint optimization failed"
    ]
    assert payload["mep"]["n_images"] == 5
    assert payload["mep"]["diagram"]["name"] == "MEP"
    assert payload["post_segments"] == [{"seg": 1, "status": "ok"}]
    assert payload["energy_diagrams"] == summary["energy_diagrams"]
def test_irc_endpoint_topology_tie_uses_rmsd_and_records_provenance(
    monkeypatch,
):
    from types import SimpleNamespace

    import numpy as np

    from mlmm.workflows import all as workflow

    left = SimpleNamespace(coords=np.array([10.0, 0.0, 0.0]))
    right = SimpleNamespace(coords=np.array([0.0, 0.0, 0.0]))
    mep_left = SimpleNamespace(coords=np.array([0.0, 0.0, 0.0]))
    mep_right = SimpleNamespace(coords=np.array([10.0, 0.0, 0.0]))
    monkeypatch.setattr(
        workflow._path_search,
        "_has_bond_change",
        lambda *_args, **_kwargs: (False, ""),
    )

    (
        oriented_left,
        oriented_right,
        _left_tag,
        _right_tag,
        reversed_irc,
        assignment,
    ) = workflow._orient_irc_endpoint_geometries(
        left,
        right,
        mep_left,
        mep_right,
    )

    assert (oriented_left, oriented_right) == (right, left)
    assert reversed_irc is True
    assert assignment["method"] == "rmsd_topology_tie"
    assert assignment["rmsd_swapped"] < assignment["rmsd_direct"]
    assert assignment["connectivity_validated"] is True


def test_irc_endpoint_bond_check_error_is_recorded_as_the_reason(monkeypatch):
    """A failed bond-change check stays an error, not a topology mismatch."""
    from types import SimpleNamespace

    import numpy as np

    from mlmm.workflows import all as workflow

    left = SimpleNamespace(coords=np.array([10.0, 0.0, 0.0]))
    right = SimpleNamespace(coords=np.array([0.0, 0.0, 0.0]))
    mep_left = SimpleNamespace(coords=np.array([0.0, 0.0, 0.0]))
    mep_right = SimpleNamespace(coords=np.array([10.0, 0.0, 0.0]))

    def _raise(*_args, **_kwargs):
        raise RuntimeError("bond graph unavailable")

    monkeypatch.setattr(workflow._path_search, "_has_bond_change", _raise)

    (
        oriented_left,
        oriented_right,
        _left_tag,
        _right_tag,
        reversed_irc,
        assignment,
    ) = workflow._orient_irc_endpoint_geometries(left, right, mep_left, mep_right)

    # The RMSD fallback still orients the pair; only the reason changes.
    assert (oriented_left, oriented_right) == (right, left)
    assert reversed_irc is True
    assert assignment["method"] == "rmsd_topology_unmatched"
    assert assignment["connectivity_validated"] is False
    assert assignment["reason"] == "bond_change_check_failed:bond graph unavailable"


def test_optimized_endpoint_validation_requires_assigned_direct_pair(
    monkeypatch,
) -> None:
    from mlmm.workflows import all as workflow

    monkeypatch.setattr(
        workflow,
        "_orient_irc_endpoint_geometries",
        lambda left, right, mep_left, mep_right, **kwargs: (
            left, right, "forward", "backward", False,
            {"match_matrix": {
                "left_to_mep_left": True,
                "left_to_mep_right": False,
                "right_to_mep_left": False,
                "right_to_mep_right": True,
            }},
        ),
    )
    result = workflow._validate_optimized_endpoint_pair(
        object(), object(), object(), object()
    )
    assert result["source"] == "optimized_endpoints"
    assert result["connectivity_validated"] is True


def test_optimized_endpoint_validation_keeps_a_failed_bond_change_check(
    monkeypatch,
) -> None:
    """A failed bond-change check after endpoint optimization is not a topology mismatch."""
    from types import SimpleNamespace

    import numpy as np

    from mlmm.workflows import all as workflow

    def _raise(*_args, **_kwargs):
        raise RuntimeError("bond graph unavailable")

    monkeypatch.setattr(workflow._path_search, "_has_bond_change", _raise)
    geometries = [SimpleNamespace(coords=np.array([x, 0.0, 0.0])) for x in (0.0, 10.0, 0.0, 10.0)]

    result = workflow._validate_optimized_endpoint_pair(*geometries)

    assert result["connectivity_validated"] is False
    assert result["reason"] == "bond_change_check_failed:bond graph unavailable"


def test_strict_higher_order_is_not_reclassified_by_resolved_count():
    from mlmm.workflows.all import _tsopt_continuation_decision

    payload = dict(optimization_status="converged", hessian_status="completed",
                   n_imaginary_modes=1, n_negative_modes=2, saddle_validation="higher_order",
                   reaction_mode_index=0, reaction_mode_frequency_cm=-100.)
    result = _tsopt_continuation_decision(payload, skip_final_freq=False)
    assert result["continue_irc"] is True  # existing diagnostic IRC policy
    assert result["reason"] == "higher_order_saddle"
    assert result["n_negative_modes"] == 2
    payload.pop("n_negative_modes")
    payload["saddle_validation"] = "first_order"  # legacy resolved-only claim
    assert _tsopt_continuation_decision(payload, skip_final_freq=False)["reason"] == "first_order_saddle"


def test_all_rejects_no_convert_files_with_post_processing(tmp_path: Path) -> None:
    from click.testing import CliRunner

    from mlmm.workflows.all import cli

    args = []
    for name in ("r.pdb", "p.pdb"):
        path = tmp_path / name
        path.write_text("END\n", encoding="utf-8")
        args.extend(["-i", str(path)])
    result = CliRunner().invoke(cli, [*args, "--tsopt", "--no-convert-files"])

    assert result.exit_code == 2, result.output
    assert "--no-convert-files cannot be combined with --tsopt, --thermo, or --dft" in result.output
