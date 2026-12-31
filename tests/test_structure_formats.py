"""Tests for mmCIF and PDB-size-limit-safe structure I/O."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from _repo_files import require_repo_files


def _write_minimal_cif(path: Path) -> None:
    path.write_text(
        """data_input
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 1 C C1 . SAM LONG_CHAIN 1 . ? 0.0 1.0 2.0 1.00 12.0 . 10001 SAM LONG_CHAIN C1 1
HETATM 2 O O1 . SAM LONG_CHAIN 1 . ? 1.0 1.0 2.0 1.00 13.0 . 10001 SAM LONG_CHAIN O1 1
#
""",
        encoding="utf-8",
    )


def test_cif_is_normalized_and_output_restores_auth_ids(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.core.utils import (
        convert_xyz_to_pdb,
        load_pdb_atom_metadata,
        prepare_input_structure,
    )

    source = tmp_path / "large-id.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "optimized.xyz"
    xyz.write_text("2\nframe\nC 3.0 4.0 5.0\nO 6.0 7.0 8.0\n", encoding="utf-8")
    out_pdb = tmp_path / "optimized.pdb"

    prepared = prepare_input_structure(source)
    try:
        assert prepared.is_cif
        assert prepared.source_path.suffix == ".pdb"
        metadata = load_pdb_atom_metadata(prepared.source_path)
        assert metadata[0]["chain"] == "LONG_CHAIN"
        assert metadata[0]["resseq"] == 10001

        convert_xyz_to_pdb(xyz, prepared.source_path, out_pdb)
        out_cif = out_pdb.with_suffix(".cif")
        assert out_cif.exists()
        data = MMCIF2Dict(str(out_cif))
        assert data["_atom_site.auth_asym_id"] == ["LONG_CHAIN", "LONG_CHAIN"]
        assert data["_atom_site.auth_seq_id"] == ["10001", "10001"]
        assert np.allclose([float(value) for value in data["_atom_site.Cartn_x"]], [3.0, 6.0])
    finally:
        prepared.cleanup()


def test_pdb_output_rejects_coordinate_field_overflow(tmp_path: Path) -> None:
    from mlmm.core.utils import convert_xyz_to_pdb

    ref = tmp_path / "ref.pdb"
    ref.write_text(
        "ATOM      1  C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    xyz = tmp_path / "far.xyz"
    xyz.write_text("1\nframe\nC 10000.0 0.0 0.0\n", encoding="utf-8")

    with pytest.raises(ValueError, match="fixed-column PDB range"):
        convert_xyz_to_pdb(xyz, ref, tmp_path / "out.pdb")


def test_pdb_output_rejects_when_no_xyz_frame_matches_topology(tmp_path: Path) -> None:
    from mlmm.core.utils import convert_xyz_to_pdb

    ref = tmp_path / "ref.pdb"
    ref.write_text(
        "ATOM      1  C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    xyz = tmp_path / "wrong-count.xyz"
    xyz.write_text("2\nframe\nC 0 0 0\nH 1 0 0\n", encoding="utf-8")

    with pytest.raises(ValueError, match="Atom count mismatch"):
        convert_xyz_to_pdb(xyz, ref, tmp_path / "out.pdb")


def test_all_materializes_xyz_coordinates_on_reference_topology(
    tmp_path: Path,
) -> None:
    from mlmm.core.utils import (
        apply_ref_pdb_override,
        load_pdb_atom_metadata,
        prepare_input_structure,
    )
    from mlmm.workflows.all import _materialize_all_coordinate_inputs

    ref = tmp_path / "ref.pdb"
    ref.write_text(
        "HETATM    1  C1  LIG A   7       0.000   0.000   0.000  1.00 10.00           C\n"
        "HETATM    2  O1  LIG A   7       1.000   0.000   0.000  1.00 20.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    xyz = tmp_path / "endpoint.xyz"
    xyz.write_text(
        "2\nendpoint\nC 3.125 4.250 5.375\nO 6.500 7.625 8.750\n",
        encoding="utf-8",
    )
    prepared = prepare_input_structure(xyz)
    try:
        apply_ref_pdb_override(prepared, ref)
        (materialized,) = _materialize_all_coordinate_inputs(
            [prepared],
            tmp_path / "work",
        )

        metadata = load_pdb_atom_metadata(materialized)
        atom_lines = [
            line
            for line in materialized.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        ]
        assert metadata[0]["chain"] == "A"
        assert metadata[0]["resname"] == "LIG"
        assert [float(atom_lines[0][30:38]), float(atom_lines[1][30:38])] == [
            3.125,
            6.5,
        ]
        assert [float(atom_lines[0][60:66]), float(atom_lines[1][60:66])] == [
            10.0,
            20.0,
        ]
    finally:
        prepared.cleanup()


def test_all_coordinate_materialization_preserves_colliding_reference(
    tmp_path: Path,
) -> None:
    import click

    from mlmm.core.utils import apply_ref_pdb_override, prepare_input_structure
    from mlmm.workflows.all import _materialize_all_coordinate_inputs

    work_dir = tmp_path / "work"
    ref = work_dir / "coordinate_inputs" / "endpoint_01.pdb"
    ref.parent.mkdir(parents=True)
    original = (
        "HETATM    1  C1  LIG A   7       0.000   0.000   0.000  1.00 10.00           C\n"
        "END\n"
    )
    ref.write_text(original, encoding="utf-8")
    xyz = tmp_path / "endpoint.xyz"
    xyz.write_text("1\nendpoint\nC 3.125 4.250 5.375\n", encoding="utf-8")
    prepared = prepare_input_structure(xyz)
    try:
        apply_ref_pdb_override(prepared, ref)
        with pytest.raises(click.BadParameter, match="managed all-workflow"):
            _materialize_all_coordinate_inputs([prepared], work_dir)
        assert ref.read_text(encoding="utf-8") == original
    finally:
        prepared.cleanup()


def test_all_coordinate_materialization_preserves_other_endpoint_input(
    tmp_path: Path,
) -> None:
    import click

    from mlmm.core.utils import apply_ref_pdb_override, prepare_input_structure
    from mlmm.workflows.all import _materialize_all_coordinate_inputs

    work_dir = tmp_path / "work"
    first_input = work_dir / "coordinate_inputs" / "endpoint_02.pdb"
    first_input.parent.mkdir(parents=True)
    original = (
        "HETATM    1  C1  LIG A   7       0.000   0.000   0.000  1.00 10.00           C\n"
        "END\n"
    )
    first_input.write_text(original, encoding="utf-8")
    ref = tmp_path / "ref.pdb"
    ref.write_text(original, encoding="utf-8")
    xyz = tmp_path / "endpoint.xyz"
    xyz.write_text("1\nendpoint\nC 3.125 4.250 5.375\n", encoding="utf-8")
    prepared = [
        prepare_input_structure(first_input),
        prepare_input_structure(xyz),
    ]
    try:
        apply_ref_pdb_override(prepared[1], ref)
        with pytest.raises(click.BadParameter, match="managed all-workflow"):
            _materialize_all_coordinate_inputs(prepared, work_dir)
        assert first_input.read_text(encoding="utf-8") == original
    finally:
        for item in prepared:
            item.cleanup()


@pytest.mark.parametrize(
    ("bad_frame", "message"),
    [
        pytest.param(
            "1\nbad count\nC 2 0 0\n",
            "Atom count mismatch",
            id="late-count",
        ),
        pytest.param(
            "2\nbad order\nO 2 0 0\nC 3 0 0\n",
            "Ordered elements differ",
            id="late-order",
        ),
        pytest.param(
            "2\nbad width\nC 10000 0 0\nO 3 0 0\n",
            "fixed-column PDB range",
            id="late-width",
        ),
        pytest.param(
            "2\nbad nan\nC nan 0 0\nO 3 0 0\n",
            "non-finite",
            id="late-nan",
        ),
        pytest.param(
            "2\nbad positive infinity\nC inf 0 0\nO 3 0 0\n",
            "non-finite",
            id="late-positive-inf",
        ),
        pytest.param(
            "2\nbad negative infinity\nC -inf 0 0\nO 3 0 0\n",
            "non-finite",
            id="late-negative-inf",
        ),
    ],
)
def test_xyz_overlay_prevalidates_every_frame_before_mutating_destinations(
    tmp_path: Path,
    bad_frame: str,
    message: str,
) -> None:
    from dataclasses import replace

    from mlmm.core.utils import convert_xyz_to_pdb, prepare_input_structure
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "topology.cif"
    _write_minimal_cif(source)
    prepared = prepare_input_structure(source)
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text(
        "2\nvalid\nC 0 0 0\nO 1 0 0\n" + bad_frame,
        encoding="utf-8",
    )
    out_pdb = tmp_path / "result.pdb"
    out_cif = tmp_path / "result.cif"
    pdb_before = b"existing pdb generation\n"
    cif_before = b"existing cif generation\n"
    out_pdb.write_bytes(pdb_before)
    out_cif.write_bytes(cif_before)
    assert prepared.structure_template is not None
    previous_template = replace(
        prepared.structure_template,
        reason="pre-existing output generation",
    )
    register_coordinate_template(out_pdb, previous_template)

    try:
        with pytest.raises(ValueError, match=message):
            convert_xyz_to_pdb(xyz, prepared.source_path, out_pdb)

        assert out_pdb.read_bytes() == pdb_before
        assert out_cif.read_bytes() == cif_before
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_template_free_generation_removes_prior_cif_companion(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import register_output_template_and_write_cif

    out_pdb = tmp_path / "current.pdb"
    out_pdb.write_text("END\n", encoding="utf-8")
    old_companion = out_pdb.with_suffix(".cif")
    old_companion.write_text("data_stale\n", encoding="utf-8")

    assert register_output_template_and_write_cif(out_pdb, None) is None
    assert not old_companion.exists()


def test_xyz_overlay_rejects_swapped_coordinate_template_before_mutation(
    tmp_path: Path,
) -> None:
    from dataclasses import replace

    from mlmm.core.utils import convert_xyz_to_pdb, prepare_input_structure
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "topology.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "frame.xyz"
    xyz.write_text("2\nframe\nC 2 0 0\nO 3 0 0\n", encoding="utf-8")
    prepared = prepare_input_structure(source)
    out_pdb = tmp_path / "existing.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old-pdb\n")
    out_cif.write_bytes(b"old-cif\n")
    try:
        assert prepared.structure_template is not None
        swapped_template = replace(
            prepared.structure_template,
            records=tuple(reversed(prepared.structure_template.records)),
            reason="same-count swapped template",
        )
        previous_template = replace(
            prepared.structure_template,
            reason="pre-existing output generation",
        )
        register_coordinate_template(prepared.source_path, swapped_template)
        register_coordinate_template(out_pdb, previous_template)

        with pytest.raises(
            ValueError,
            match="retained coordinate template.*atom 1",
        ):
            convert_xyz_to_pdb(xyz, prepared.source_path, out_pdb)

        assert out_pdb.read_bytes() == b"old-pdb\n"
        assert out_cif.read_bytes() == b"old-cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_xyz_overlay_valid_trajectory_emits_every_model(tmp_path: Path) -> None:
    from mlmm.core.utils import convert_xyz_to_pdb

    ref = tmp_path / "ref.pdb"
    ref.write_text(
        "ATOM      1  C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text(
        "1\nfirst\nC 1 0 0\n1\nsecond\nC 2 0 0\n",
        encoding="utf-8",
    )
    out = tmp_path / "trajectory.pdb"

    convert_xyz_to_pdb(xyz, ref, out)

    content = out.read_text(encoding="utf-8")
    assert content.count("MODEL") == 2
    assert content.count("ENDMDL") == 2
    assert "   1.000" in content
    assert "   2.000" in content


def test_xyz_overlay_companion_publish_failure_preserves_primary_and_registry(
    tmp_path: Path,
    monkeypatch,
) -> None:
    from mlmm.core import result_commit
    from mlmm.core.utils import convert_xyz_to_pdb, prepare_input_structure
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "topology.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "frame.xyz"
    xyz.write_text("2\nframe\nC 2 0 0\nO 3 0 0\n", encoding="utf-8")
    out_pdb = tmp_path / "existing.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old-pdb\n")
    out_cif.write_bytes(b"old-cif\n")

    prepared = prepare_input_structure(source)
    try:
        assert prepared.structure_template is not None
        previous_template = prepared.structure_template
        register_coordinate_template(out_pdb, previous_template)
        real_replace = result_commit._replace_exact

        def fail_companion(staged: Path, destination: Path) -> None:
            if destination == out_cif:
                raise OSError("injected companion publication failure")
            real_replace(staged, destination)

        monkeypatch.setattr(result_commit, "_replace_exact", fail_companion)
        with pytest.raises(
            result_commit.ResultCommitError,
            match="companion publication failure",
        ):
            convert_xyz_to_pdb(xyz, prepared.source_path, out_pdb)

        assert out_pdb.read_bytes() == b"old-pdb\n"
        assert out_cif.read_bytes() == b"old-cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_xyz_overlay_primary_publish_failure_rolls_back_companion_and_registry(
    tmp_path: Path,
    monkeypatch,
) -> None:
    from mlmm.core import result_commit
    from mlmm.core.utils import convert_xyz_to_pdb, prepare_input_structure
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "topology.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "frame.xyz"
    xyz.write_text("2\nframe\nC 2 0 0\nO 3 0 0\n", encoding="utf-8")
    out_pdb = tmp_path / "existing.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old-pdb\n")
    out_cif.write_bytes(b"old-cif\n")

    prepared = prepare_input_structure(source)
    try:
        assert prepared.structure_template is not None
        previous_template = prepared.structure_template
        register_coordinate_template(out_pdb, previous_template)
        real_replace = result_commit._replace_exact
        failed = False

        def fail_primary_once(staged: Path, destination: Path) -> None:
            nonlocal failed
            if destination == out_pdb and not failed:
                failed = True
                raise OSError("injected primary publication failure")
            real_replace(staged, destination)

        monkeypatch.setattr(result_commit, "_replace_exact", fail_primary_once)
        with pytest.raises(
            result_commit.ResultCommitError,
            match="primary publication failure",
        ):
            convert_xyz_to_pdb(xyz, prepared.source_path, out_pdb)

        assert out_pdb.read_bytes() == b"old-pdb\n"
        assert out_cif.read_bytes() == b"old-cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_pdb_with_more_than_ten_thousand_residues_uses_safe_bridge(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.core.utils import load_pdb_atom_metadata, prepare_input_structure
    from mlmm.io.structure_formats import write_pdb_as_mmcif
    from pysisyphus.io.pdb import parse_pdb

    source = tmp_path / "ten-thousand.pdb"
    lines = []
    for index in range(10_001):
        chain = "A"
        resseq = index + 1
        serial = index + 1
        lines.append(
            f"ATOM  {serial:5d}  CA  GLY {chain}{resseq:4d}    "
            f"{float(index % 10):8.3f}{0.0:8.3f}{0.0:8.3f}"
            f"{1.0:6.2f}{0.0:6.2f}           C\n"
        )
    lines.append("END\n")
    source.write_text("".join(lines), encoding="utf-8")

    prepared = prepare_input_structure(source)
    try:
        assert prepared.source_path != source
        assert prepared.structure_template is not None
        assert prepared.structure_template.natoms == 10_001
        atoms, _coords, fragments, _atom_map = parse_pdb(str(prepared.source_path))
        assert len(atoms) == 10_001
        assert len(fragments) == 10_001
        metadata = load_pdb_atom_metadata(prepared.source_path)
        assert metadata[0]["chain"] == "A"
        assert metadata[-1]["chain"] == "A"
        assert metadata[-1]["resseq"] == 10_001
        out_cif = tmp_path / "large-output.cif"
        write_pdb_as_mmcif(
            prepared.source_path, prepared.structure_template, out_cif
        )
        data = MMCIF2Dict(str(out_cif))
        assert data["_atom_site.auth_asym_id"][-1] == "A"
        assert data["_atom_site.auth_seq_id"][-1] == "10001"
    finally:
        prepared.cleanup()


def test_bundled_pdb_parser_distinguishes_two_letter_atoms_from_hydrogens(
    tmp_path: Path,
) -> None:
    from pysisyphus.io.pdb import parse_pdb

    records = [
        ("HG  ", "HG"),
        ("HE  ", "HE"),
        (" HG ", "H"),
        (" HE ", "H"),
        (" CA ", "C"),
        (" CD ", "C"),
        (" CE ", "C"),
        (" NE ", "N"),
        (" PA ", "P"),
        (" PB ", "P"),
        (" SG ", "S"),
        (" OG ", "O"),
        ("CA  ", "C"),
        (" CL1", "CL"),
        (" BR1", ""),
        (" CL2", "C"),
        (" NH1", "NH"),
        ("ZN  ", "N"),
    ]
    lines = []
    for serial, (name, element) in enumerate(records, start=1):
        lines.append(
            f"HETATM{serial:5d} {name:4s} RES A{serial:4d}    "
            f"{float(serial):8.3f}{0.0:8.3f}{0.0:8.3f}"
            f"{1.0:6.2f}{0.0:6.2f}          {element:>2s}\n"
        )
    path = tmp_path / "elements.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")

    atoms, *_ = parse_pdb(str(path))
    assert atoms == [
        "Hg",
        "He",
        "H",
        "H",
        "C",
        "C",
        "C",
        "N",
        "P",
        "P",
        "S",
        "O",
        "C",
        "Cl",
        "Br",
        "C",
        "N",
        "Zn",
    ]


def test_chain_qualified_atom_selector_disambiguates_repeated_ids() -> None:
    from mlmm.core.utils import resolve_atom_spec_index

    metadata = [
        {"chain": "A", "resname": "SAM", "resseq": 12, "name": "C1"},
        {"chain": "B", "resname": "SAM", "resseq": 12, "name": "C1"},
    ]
    assert resolve_atom_spec_index("B:SAM:12:C1", metadata) == 1


def test_chain_qualified_atom_selector_keeps_duplicate_field_roles_distinct() -> None:
    from mlmm.core.utils import resolve_atom_spec_index

    metadata = [
        {"chain": "A", "resname": "SAM", "resseq": 12, "name": "A"},
        {"chain": "B", "resname": "SAM", "resseq": 12, "name": "A"},
    ]
    assert resolve_atom_spec_index("A:SAM:12:A", metadata) == 0


def test_chain_qualified_atom_selector_accepts_insertion_code() -> None:
    from mlmm.core.utils import resolve_atom_spec_index

    metadata = [
        {"chain": "A", "resname": "SAM", "resseq": 12, "icode": "A", "name": "C1"},
        {"chain": "A", "resname": "SAM", "resseq": 12, "icode": "B", "name": "C1"},
    ]
    assert resolve_atom_spec_index("A:SAM:12B:C1", metadata) == 1


def test_chain_qualified_atom_selector_keeps_chain_case_distinct() -> None:
    from mlmm.core.utils import resolve_atom_spec_index

    metadata = [
        {"chain": "A", "resname": "SAM", "resseq": 12, "name": "C1"},
        {"chain": "a", "resname": "SAM", "resseq": 12, "name": "C1"},
    ]
    assert resolve_atom_spec_index("a:SAM:12:C1", metadata) == 1


def test_atom_label_includes_chain_for_repeated_residues() -> None:
    from mlmm.core.utils import atom_label_from_meta

    metadata = [
        {"chain": "LONG_CHAIN", "resname": "SAM", "resseq": 10001, "name": "C1"}
    ]
    assert atom_label_from_meta(metadata, 0) == "LONG_CHAIN:SAM:10001:C1"


def test_atom_label_includes_insertion_code() -> None:
    from mlmm.core.utils import atom_label_from_meta

    metadata = [
        {"chain": "A", "resname": "SAM", "resseq": 12, "icode": "B", "name": "C1"}
    ]
    assert atom_label_from_meta(metadata, 0) == "A:SAM:12B:C1"


def test_hybrid36_upper_and_lower_ranges_are_decoded() -> None:
    from mlmm.io.structure_formats import _hy36decode

    assert _hy36decode(4, "A000") == 10_000
    assert _hy36decode(4, "ZZZZ") == 1_223_055
    assert _hy36decode(4, "a000") == 1_223_056
    assert _hy36decode(5, "A0000") == 100_000


def test_internal_atom_serial_wraps_without_six_digit_pdb_field() -> None:
    from mlmm.io.structure_formats import _internal_atom_serial

    assert _internal_atom_serial(0) == 1
    assert _internal_atom_serial(99_998) == 99_999
    assert _internal_atom_serial(99_999) == 1


def test_decimal_overflow_pdb_fields_are_normalized(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "overflow.pdb"
    source.write_text(
        f"ATOM  {100000:5d}  CA  GLY A{100000:4d}    "
        f"{1.25:8.3f}{2.5:8.3f}{3.75:8.3f}{1.0:6.2f}{4.0:6.2f}           C1+\nEND\n",
        encoding="utf-8",
    )

    records, nonstandard = read_pdb_atom_sites(source)
    assert nonstandard
    assert len(records) == 1
    assert records[0].chain_id == "A"
    assert records[0].resseq == "100000"
    assert records[0].formal_charge == "1"
    assert np.allclose([records[0].x, records[0].y, records[0].z], [1.25, 2.5, 3.75])


@pytest.mark.parametrize("coordinate", ["nan", "inf", "-inf"])
def test_pdb_reader_rejects_nonfinite_coordinates(
    tmp_path: Path, coordinate: str
) -> None:
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "nonfinite.pdb"
    source.write_text(
        "ATOM      1  C   MOL A   1    "
        f"{coordinate:>8}{0.0:8.3f}{0.0:8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}           C\nEND\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="Non-finite coordinates"):
        read_pdb_atom_sites(source)


@pytest.mark.parametrize("bfactor", [1000.0, -100.0, np.nan, np.inf])
def test_internal_pdb_rejects_bfactor_field_overflow(
    tmp_path: Path, bfactor: float
) -> None:
    from dataclasses import replace

    from mlmm.io.structure_formats import (
        read_mmcif_atom_sites,
        write_internal_pdb,
    )

    source = tmp_path / "source.cif"
    _write_minimal_cif(source)
    records = read_mmcif_atom_sites(source)
    records[0] = replace(records[0], bfactor=bfactor)

    with pytest.raises(ValueError, match="six-column PDB range"):
        write_internal_pdb(records, tmp_path / "internal.pdb")


def test_duplicate_atom_names_without_altloc_are_preserved(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import (
        pdb_requires_normalization,
        read_pdb_atom_sites,
    )

    source = tmp_path / "small-molecule.pdb"
    source.write_text(
        "ATOM      1  C   MOL     1       0.000   0.000   0.000                       C\n"
        "ATOM      2  H   MOL     1       1.000   0.000   0.000                       H\n"
        "ATOM      3  H   MOL     1      -1.000   0.000   0.000                       H\n"
        "END\n",
        encoding="utf-8",
    )

    records, nonstandard = read_pdb_atom_sites(source)
    assert [record.atom_name for record in records] == ["C", "H", "H"]
    assert not nonstandard
    assert not pdb_requires_normalization(source)


def test_failed_internal_pdb_write_removes_temporary_bridge(
    tmp_path: Path, monkeypatch
) -> None:
    from mlmm.io import structure_formats

    source = tmp_path / "out-of-range.cif"
    _write_minimal_cif(source)
    source.write_text(
        source.read_text(encoding="utf-8").replace("0.0 1.0 2.0", "10000.0 1.0 2.0"),
        encoding="utf-8",
    )
    bridge_dir = tmp_path / "bridge"

    def controlled_mkdtemp(*, prefix):
        assert prefix == "mlmm_structure_"
        bridge_dir.mkdir()
        return str(bridge_dir)

    monkeypatch.setattr(structure_formats.tempfile, "mkdtemp", controlled_mkdtemp)
    with np.testing.assert_raises_regex(ValueError, "fixed-column PDB range"):
        structure_formats.normalize_structure_to_pdb(source)
    assert not bridge_dir.exists()


def test_ref_cif_atom_count_error_cleans_temporary_bridge(
    tmp_path: Path, monkeypatch
) -> None:
    from click import ClickException
    from mlmm.core import utils

    xyz = tmp_path / "one.xyz"
    xyz.write_text("1\nframe\nC 0 0 0\n", encoding="utf-8")
    ref = tmp_path / "two.cif"
    _write_minimal_cif(ref)
    bridge_dirs = []
    normalize = utils.normalize_structure_to_pdb

    def record_bridge(path):
        result = normalize(path)
        bridge_dirs.append(result[2])
        return result

    monkeypatch.setattr(utils, "normalize_structure_to_pdb", record_bridge)
    prepared = utils.prepare_input_structure(xyz)
    try:
        with pytest.raises(ClickException, match="atom count"):
            utils.apply_ref_pdb_override(prepared, ref)
    finally:
        prepared.cleanup()

    assert bridge_dirs
    assert all(not path.exists() for path in bridge_dirs)


def test_ref_pdb_override_rejects_element_order_mismatch(tmp_path: Path) -> None:
    from click import BadParameter
    from mlmm.core import utils

    xyz = tmp_path / "input.xyz"
    xyz.write_text(
        "2\ninput\nC 0 0 0\nH 1 0 0\n",
        encoding="utf-8",
    )
    ref = tmp_path / "reference.pdb"
    ref.write_text(
        "HETATM    1  H1  MOL A   1       0.000   0.000   0.000"
        "  1.00  0.00           H\n"
        "HETATM    2  C1  MOL A   1       1.000   0.000   0.000"
        "  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    prepared = utils.prepare_input_structure(xyz)
    try:
        with pytest.raises(BadParameter, match="atom-order element mismatch"):
            utils.apply_ref_pdb_override(prepared, ref)
    finally:
        prepared.cleanup()


def test_dft_dry_run_uses_one_reference_overlaid_preparation_with_explicit_charge(
    tmp_path: Path,
    monkeypatch,
) -> None:
    from types import MethodType, SimpleNamespace

    from ase import Atoms
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli
    from mlmm.workflows import dft

    xyz = tmp_path / "input.xyz"
    xyz.write_text("1\ninput\nC 1.0 2.0 3.0\n", encoding="utf-8")
    ref = tmp_path / "reference.pdb"
    ref.write_text(
        "HETATM    7  C1  SAM A   8       1.000   2.000   3.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    parm = tmp_path / "dummy.parm7"
    parm.write_text("dry-run placeholder\n", encoding="utf-8")

    real_prepare = dft.prepare_input_structure
    prepared_objects = []
    cleanup_calls = []
    workspace_calls = []
    workspace_cleanup_calls = []

    def recording_prepare(path):
        prepared = real_prepare(path)
        prepared_objects.append(prepared)
        original_cleanup = prepared.cleanup

        def recording_cleanup(self):
            cleanup_calls.append(self)
            original_cleanup()

        prepared.cleanup = MethodType(recording_cleanup, prepared)
        return prepared

    monkeypatch.setattr(dft, "prepare_input_structure", recording_prepare)

    def fake_workspace(**kwargs):
        workspace_calls.append(kwargs)
        return SimpleNamespace(
            atoms_model_lh=Atoms("C"),
            cleanup=lambda: workspace_cleanup_calls.append(True),
        )

    monkeypatch.setattr(dft, "_prepare_ml_region_workspace", fake_workspace)

    result = CliRunner().invoke(
        root_cli,
        [
            "dft",
            "-i",
            str(xyz),
            "--ref-pdb",
            str(ref),
            "--parm",
            str(parm),
            "-q",
            "-1",
            "-m",
            "2",
            "--model-indices",
            "1",
            "--dry-run",
            "--out-dir",
            str(tmp_path / "out"),
        ],
    )

    assert result.exit_code == 0, result.output
    assert result.output.rstrip().splitlines()[-1] == (
        "[Dry run] --dry-run completed. Input command is valid."
    )
    assert len(prepared_objects) == 1
    assert cleanup_calls == prepared_objects
    assert len(workspace_calls) == 1
    assert workspace_calls[0]["input_pdb"].resolve() == ref.resolve()
    assert workspace_calls[0]["coordinate_path"].resolve() == xyz.resolve()
    assert workspace_cleanup_calls == [True]


def test_dft_dry_run_rejects_malformed_amber_topology(tmp_path: Path) -> None:
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli

    pdb = tmp_path / "input.pdb"
    pdb.write_text(
        "HETATM    1  C1  MOL A   1       1.000   2.000   3.000"
        "  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    parm = tmp_path / "invalid.parm7"
    parm.write_text("not an Amber topology\n", encoding="utf-8")

    result = CliRunner().invoke(
        root_cli,
        [
            "dft",
            "-i",
            str(pdb),
            "--parm",
            str(parm),
            "-q",
            "0",
            "-m",
            "1",
            "--model-indices",
            "1",
            "--dry-run",
            "--out-dir",
            str(tmp_path / "out"),
        ],
    )

    assert result.exit_code != 0
    assert "is not a valid Amber parm7 file" in result.output
    assert "[Dry run] --dry-run completed." not in result.output


def test_dft_workspace_keeps_xyz_coordinates_with_pdb_topology(
    tmp_path: Path,
) -> None:
    require_repo_files("hessian_ff/tests/data")
    from ase import Atoms
    from ase.io import write as ase_write
    from mlmm.io.pdb_indexing import parse_pdb_ordinal_atoms
    from mlmm.workflows.dft import _prepare_ml_region_workspace

    repo = Path(__file__).resolve().parents[1]
    input_pdb = repo / "hessian_ff/tests/data/small/p_complex_layered.pdb"
    parm7 = repo / "hessian_ff/tests/data/small/p_complex.parm7"
    records = parse_pdb_ordinal_atoms(input_pdb)
    atoms = Atoms(
        symbols=[record.elem for record in records],
        positions=[record.coord for record in records],
    )
    positions = atoms.get_positions()
    positions[0] += np.array([0.00037, -0.00041, 0.00029])
    atoms.set_positions(positions)
    xyz = tmp_path / "precise.xyz"
    ase_write(str(xyz), atoms, format="xyz")

    workspace = _prepare_ml_region_workspace(
        input_pdb=input_pdb,
        coordinate_path=xyz,
        real_parm7=parm7,
        model_pdb=input_pdb,
        link_mlmm=None,
        calc_kwargs={"model_charge": 0, "model_mult": 2},
    )
    try:
        np.testing.assert_allclose(
            workspace.atoms_real.get_positions(),
            atoms.get_positions(),
            atol=1.0e-8,
        )
        np.testing.assert_allclose(
            workspace.atoms_model.get_positions(),
            atoms.get_positions(),
            atol=1.0e-8,
        )
    finally:
        workspace.cleanup()


def test_pdb_to_cif_preserves_output_occupancy_and_bfactor(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.io.structure_formats import (
        AtomSiteRecord,
        CoordinateTemplate,
        write_pdb_as_mmcif,
    )

    pdb = tmp_path / "marked.pdb"
    pdb.write_text(
        "HETATM    1  C1  SAM A   1       1.000   2.000   3.000  0.50 99.00           C\nEND\n",
        encoding="utf-8",
    )
    record = AtomSiteRecord(
        group_pdb="HETATM",
        element="C",
        atom_name="C1",
        altloc="",
        resname="SAM",
        chain_id="LONG_CHAIN",
        resseq="10001",
        icode="",
        occupancy=1.0,
        bfactor=12.0,
    )
    template = CoordinateTemplate((record,), pdb, "mmcif", "test")
    out = tmp_path / "marked.cif"
    write_pdb_as_mmcif(pdb, template, out)

    data = MMCIF2Dict(str(out))
    assert data["_atom_site.occupancy"] == ["0.50"]
    assert data["_atom_site.B_iso_or_equiv"] == ["99.00"]


def test_multimodel_pdb_is_written_as_multimodel_cif(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.io.structure_formats import (
        AtomSiteRecord,
        CoordinateTemplate,
        write_pdb_as_mmcif,
    )

    pdb = tmp_path / "trajectory.pdb"
    pdb.write_text(
        "MODEL        1\n"
        "HETATM    1  C1  SAM A   1       1.000   2.000   3.000  1.00 10.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "HETATM    1  C1  SAM A   1       4.000   5.000   6.000  1.00 20.00           C\n"
        "ENDMDL\nEND\n",
        encoding="utf-8",
    )
    record = AtomSiteRecord(
        group_pdb="HETATM",
        element="C",
        atom_name="C1",
        altloc="",
        resname="SAM",
        chain_id="LONG_CHAIN",
        resseq="10001",
        icode="",
        occupancy=1.0,
        bfactor=0.0,
    )
    template = CoordinateTemplate((record,), pdb, "mmcif", "test")
    out = tmp_path / "trajectory.cif"
    write_pdb_as_mmcif(pdb, template, out)

    data = MMCIF2Dict(str(out))
    assert data["_atom_site.pdbx_PDB_model_num"] == ["1", "2"]
    assert data["_atom_site.Cartn_x"] == ["1.000000", "4.000000"]
    assert data["_atom_site.B_iso_or_equiv"] == ["10.00", "20.00"]


def test_define_layer_model_pdb_rejects_ambiguous_occurrence(tmp_path: Path) -> None:
    from mlmm.workflows.define_layer import (
        _get_ml_indices_from_model_pdb,
        _parse_pdb_atoms,
    )

    atom = (
        "HETATM    1  C1  SAM A   1       1.000   2.000   3.000"
        "  1.00 10.00           C\n"
    )
    full = tmp_path / "full.pdb"
    model = tmp_path / "model.pdb"
    full.write_text(atom + atom.replace(" 1.000", " 4.000", 1) + "END\n")
    model.write_text(atom + "END\n")

    with pytest.raises(ValueError, match="matches 2 input atoms"):
        _get_ml_indices_from_model_pdb(_parse_pdb_atoms(full), model, full)


def test_define_layer_blank_chain_rejects_cross_chain_ambiguity(tmp_path: Path) -> None:
    from mlmm.workflows.define_layer import (
        _get_ml_indices_from_model_pdb,
        _parse_pdb_atoms,
    )

    atom_a = (
        "HETATM    1  C1  SAM A   1       1.000   2.000   3.000"
        "  1.00 10.00           C\n"
    )
    atom_b = atom_a.replace("SAM A", "SAM B").replace("    1", "    2", 1)
    full = tmp_path / "full.pdb"
    model = tmp_path / "model.pdb"
    full.write_text(atom_a + atom_b + "END\n")
    model.write_text(atom_a.replace("SAM A", "SAM  ") + "END\n")

    with pytest.raises(ValueError, match="Blank-chain.*ambiguous"):
        _get_ml_indices_from_model_pdb(_parse_pdb_atoms(full), model, full)


def test_define_layer_multimodel_warns_and_writes_only_first_model(
    tmp_path: Path, capsys
) -> None:
    from mlmm.workflows.define_layer import _define_layers_pdb

    source = tmp_path / "trajectory.pdb"
    source.write_text(
        "MODEL        1\n"
        "HETATM    1  C1  SAM A   1       1.000   2.000   3.000  1.00 10.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "HETATM    1  C1  SAM A   1       4.000   5.000   6.000  1.00 20.00           C\n"
        "ENDMDL\nEND\n",
        encoding="utf-8",
    )
    output = tmp_path / "layered.pdb"

    _define_layers_pdb(source, output, model_indices=[0])

    captured = capsys.readouterr()
    text = output.read_text(encoding="utf-8")
    assert "using first model and ignoring the rest" in captured.err
    assert text.count("MODEL") == 1
    assert "   1.000" in text
    assert "   4.000" not in text


def test_cif_altloc_selection_is_coherent_per_residue(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import read_mmcif_atom_sites

    source = tmp_path / "altloc.cif"
    source.write_text(
        """data_alt
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 1 ? 0 0 0 1.0 0 1 ALA A CA 1
ATOM 2 C CB A ALA A 1 1 ? 1 0 0 0.9 0 1 ALA A CB 1
ATOM 3 C CG A ALA A 1 1 ? 2 0 0 0.1 0 1 ALA A CG 1
ATOM 4 C CB B ALA A 1 1 ? 3 0 0 0.2 0 1 ALA A CB 1
ATOM 5 C CD B ALA A 1 1 ? 4 0 0 0.8 0 1 ALA A CD 1
#
""",
        encoding="utf-8",
    )

    records = read_mmcif_atom_sites(source)
    assert [record.atom_name for record in records] == ["CA", "CB", "CG"]
    assert all(record.altloc == "" for record in records)


def test_cif_altloc_parsed_zero_beats_missing_occupancy(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import read_mmcif_atom_sites

    source = tmp_path / "missing-occupancy-altloc.cif"
    source.write_text(
        """data_alt
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA A ALA A 1 1 ? 1 0 0 0.0 0 1 ALA A CA 1
ATOM 2 C CA B ALA A 1 1 ? 2 0 0 ? 0 1 ALA A CA 1
#
""",
        encoding="utf-8",
    )

    records = read_mmcif_atom_sites(source)

    assert len(records) == 1
    assert records[0].x == pytest.approx(1.0)
    assert records[0].occupancy == pytest.approx(0.0)
    assert records[0].occupancy_known


def test_altloc_selection_preserves_repeated_blank_atom_names(tmp_path: Path) -> None:
    from mlmm.io.structure_formats import read_mmcif_atom_sites

    source = tmp_path / "blank-duplicates.cif"
    source.write_text(
        """data_alt
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 1 H H . MOL A 1 1 ? 0 0 0 1.0 0 1 MOL A H 1
HETATM 2 H H . MOL A 1 1 ? 1 0 0 1.0 0 1 MOL A H 1
HETATM 3 C C1 A MOL A 1 1 ? 2 0 0 0.8 0 1 MOL A C1 1
HETATM 4 C C1 B MOL A 1 1 ? 3 0 0 0.2 0 1 MOL A C1 1
#
""",
        encoding="utf-8",
    )

    records = read_mmcif_atom_sites(source)
    assert [record.atom_name for record in records] == ["H", "H", "C1"]


def test_cif_duplicate_atom_names_survive_internal_pdb_and_structure_load(
    tmp_path: Path,
) -> None:
    from mlmm.core.utils import prepare_input_structure
    from mlmm.workflows.extract import load_structure

    source = tmp_path / "duplicate-names.cif"
    source.write_text(
        """data_duplicate
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 1 H H . MOL A 1 1 ? 0 0 0 1.0 0 1 MOL A H 1
HETATM 2 H H . MOL A 1 1 ? 1 0 0 1.0 0 1 MOL A H 1
HETATM 3 C C1 . MOL A 1 1 ? 2 0 0 1.0 0 1 MOL A C1 1
#
""",
        encoding="utf-8",
    )

    prepared = prepare_input_structure(source)
    try:
        structure = load_structure(str(prepared.source_path), "duplicate")
    finally:
        prepared.cleanup()

    atoms = list(structure.get_atoms())
    assert len(atoms) == 3
    assert len({atom.get_name() for atom in atoms}) == 3
    assert [atom.xtra["mlmm_atom_site"].atom_name for atom in atoms] == ["H", "H", "C1"]


def test_all_segment_copy_emits_registered_cif_companion(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.io.structure_formats import (
        AtomSiteRecord,
        CoordinateTemplate,
        register_coordinate_template,
        unregister_coordinate_template,
    )
    from mlmm.workflows.all import _copy_structures_to_seg_dir

    xyz = tmp_path / "reactant.xyz"
    xyz.write_text("1\nreactant\nC 1 2 3\n", encoding="utf-8")
    pdb = tmp_path / "reactant.pdb"
    pdb.write_text(
        "HETATM    1  C1  MOL A   1       1.000   2.000   3.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    record = AtomSiteRecord(
        group_pdb="HETATM",
        element="C",
        atom_name="C1",
        altloc="",
        resname="MOL",
        chain_id="LONG_CHAIN",
        resseq="10001",
        icode="",
        occupancy=1.0,
        bfactor=0.0,
        x=1.0,
        y=2.0,
        z=3.0,
    )
    template = CoordinateTemplate((record,), tmp_path / "input.cif", "mmcif", "test")
    register_coordinate_template(pdb, template)
    try:
        seg_dir = _copy_structures_to_seg_dir(
            {"R": xyz}, tmp_path / "out", 1, ".cif"
        )
        out_pdb = seg_dir / "seg_01_reactant.pdb"
        out_cif = seg_dir / "seg_01_reactant.cif"
        assert out_pdb.exists()
        assert out_cif.exists()
        data = MMCIF2Dict(str(out_cif))
        assert data["_atom_site.auth_asym_id"] == ["LONG_CHAIN"]
        assert data["_atom_site.auth_seq_id"] == ["10001"]
    finally:
        unregister_coordinate_template(pdb)
        unregister_coordinate_template(tmp_path / "out" / "segments" / "seg_01" / "seg_01_reactant.pdb")


@pytest.mark.parametrize(
    ("inputs", "args"),
    [
        pytest.param(("x.cif",), "extract -i x.cif -c SAM -o x.pdb", id="single"),
        pytest.param(("a.cif", "b.cif"), "extract -i a.cif b.cif -c SAM -o out.pdb b.pdb", id="multi"),
        pytest.param(("x.cif", "lig.cif"), "extract -i x.cif -c lig.cif -o lig.pdb", id="center"),
        pytest.param(("x.cif",), "define-layer -i x.cif --model-indices 1 -o x.pdb", id="layer-input"),
        pytest.param(
            ("x.cif", "model.cif"),
            "define-layer -i x.cif --model-pdb model.cif -o model.pdb",
            id="layer-model",
        ),
    ],
)
def test_cif_companion_cannot_overwrite_cli_input(tmp_path, monkeypatch, inputs, args):
    from click.testing import CliRunner
    from mlmm.cli import cli

    monkeypatch.chdir(tmp_path)
    for name in inputs:
        _write_minimal_cif(tmp_path / name)
    originals = {name: (tmp_path / name).read_bytes() for name in inputs}

    result = CliRunner().invoke(cli, args.split())

    assert result.exit_code == 2, result.output
    assert "physically aliases" in result.output
    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == originals


def test_extract_cif_accepts_chain_resname_and_emits_cif(tmp_path: Path) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.cif"
    _write_minimal_cif(source)
    out_pdb = tmp_path / "new" / "nested" / "model.pdb"
    result = extract_api(
        complex_pdb=[str(source)],
        center="LONG_CHAIN:SAM",
        output=[str(out_pdb)],
        radius=0.1,
        include_h2o=False,
        add_linkh=False,
    )

    out_cif = out_pdb.with_suffix(".cif")
    assert out_pdb.exists()
    assert out_cif.exists()
    assert str(out_cif) in result["outputs"]
    data = MMCIF2Dict(str(out_cif))
    assert data["_atom_site.auth_asym_id"] == ["LONG_CHAIN", "LONG_CHAIN"]
    assert data["_atom_site.auth_seq_id"] == ["10001", "10001"]


def test_extract_multi_input_creates_nested_output_directories(tmp_path: Path) -> None:
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.cif"
    _write_minimal_cif(source)
    first = tmp_path / "per_file" / "a" / "model_a.pdb"
    second = tmp_path / "per_file" / "b" / "model_b.pdb"
    extract_api(
        complex_pdb=[str(source), str(source)],
        center="LONG_CHAIN:SAM",
        output=[str(first), str(second)],
        radius=0.1,
        include_h2o=False,
        add_linkh=False,
    )
    assert first.exists()
    assert second.exists()

    combined = tmp_path / "combined" / "nested" / "models.pdb"
    extract_api(
        complex_pdb=[str(source), str(source)],
        center="LONG_CHAIN:SAM",
        output=[str(combined)],
        radius=0.1,
        include_h2o=False,
        add_linkh=False,
    )
    assert combined.exists()
    assert combined.read_text().count("MODEL") == 2


def test_define_layer_matches_cif_author_identifiers_and_emits_cif(
    tmp_path: Path,
) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.workflows.define_layer import define_layers

    full = tmp_path / "full.cif"
    model = tmp_path / "model.cif"
    _write_minimal_cif(full)
    model.write_text(
        full.read_text(encoding="utf-8").replace(
            "HETATM 2 O O1 . SAM LONG_CHAIN 1 . ? 1.0 1.0 2.0 1.00 13.0 . 10001 SAM LONG_CHAIN O1 1\n",
            "",
        ),
        encoding="utf-8",
    )
    out = tmp_path / "layered.pdb"

    layers = define_layers(full, out, model_pdb=model)

    assert layers["ml_indices"] == [0]
    data = MMCIF2Dict(str(out.with_suffix(".cif")))
    assert data["_atom_site.auth_asym_id"] == ["LONG_CHAIN", "LONG_CHAIN"]
    assert data["_atom_site.auth_seq_id"] == ["10001", "10001"]
    assert data["_atom_site.B_iso_or_equiv"] == ["0.00", "10.00"]


def test_define_layer_model_pdb_wins_over_model_indices(tmp_path: Path) -> None:
    from mlmm.workflows.define_layer import define_layers

    full = tmp_path / "full.cif"
    model = tmp_path / "model.cif"
    _write_minimal_cif(full)
    model.write_text(
        full.read_text(encoding="utf-8").replace(
            "HETATM 2 O O1 . SAM LONG_CHAIN 1 . ? 1.0 1.0 2.0 1.00 13.0 . 10001 SAM LONG_CHAIN O1 1\n",
            "",
        ),
        encoding="utf-8",
    )

    layers = define_layers(full, tmp_path / "layered.pdb", model_pdb=model, model_indices=[1])

    assert layers["ml_indices"] == [0]


def test_define_layer_accepts_extracted_internal_model_pdb(tmp_path: Path) -> None:
    from mlmm.core.utils import prepare_input_structure
    from mlmm.workflows.define_layer import define_layers

    full = tmp_path / "full.cif"
    _write_minimal_cif(full)
    prepared = prepare_input_structure(full)
    try:
        first_atom = next(
            line
            for line in prepared.source_path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        model = tmp_path / "extracted-model.pdb"
        model.write_text(first_atom + "\nEND\n", encoding="utf-8")
        layers = define_layers(full, tmp_path / "layered.pdb", model_pdb=model)
    finally:
        prepared.cleanup()

    assert layers["ml_indices"] == [0]


def test_define_layer_rejects_partial_model_identity_match(tmp_path: Path) -> None:
    from mlmm.workflows.define_layer import define_layers

    full = tmp_path / "full.pdb"
    full.write_text(
        "HETATM    1  C1  SAM A   7       0.000   1.000   2.000  1.00 12.00           C\n"
        "HETATM    2  O1  SAM A   7       1.000   1.000   2.000  1.00 13.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    model = tmp_path / "model.pdb"
    model.write_text(
        "HETATM    1  C1  SAM A   7       0.000   1.000   2.000  1.00 12.00           C\n"
        "HETATM    2  N1  SAM A   7       1.000   1.000   2.000  1.00 13.00           N\n"
        "END\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="absent from the full input"):
        define_layers(full, tmp_path / "layered.pdb", model_pdb=model)


@pytest.mark.parametrize("normalized_side", ["input", "model"])
def test_define_layer_matches_author_ids_when_only_one_side_is_normalized(
    tmp_path: Path, normalized_side: str,
) -> None:
    from mlmm.workflows.define_layer import define_layers

    cif = tmp_path / "author.cif"
    _write_minimal_cif(cif)
    cif.write_text(
        cif.read_text(encoding="utf-8")
        .replace("LONG_CHAIN", "A")
        .replace("10001", "7"),
        encoding="utf-8",
    )
    pdb = tmp_path / "author.pdb"
    pdb.write_text(
        "HETATM    1  C1  SAM A   7       0.000   1.000   2.000  1.00 12.00           C\n"
        "HETATM    2  O1  SAM A   7       1.000   1.000   2.000  1.00 13.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    if normalized_side == "input":
        full, model = cif, pdb
    else:
        full, model = pdb, cif

    layers = define_layers(
        full, tmp_path / f"{normalized_side}.pdb", model_pdb=model
    )

    assert layers["ml_indices"] == [0, 1]


def test_define_layer_cli_reports_actual_pdb_for_plain_input_cif_request(
    tmp_path: Path,
) -> None:
    from click.testing import CliRunner

    from mlmm.cli import cli as root_cli

    full = tmp_path / "full.pdb"
    full.write_text(
        "HETATM    1  C1  SAM A   7       0.000   1.000   2.000  1.00 12.00           C\n"
        "HETATM    2  O1  SAM A   7       1.000   1.000   2.000  1.00 13.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    requested = tmp_path / "layered.cif"

    result = CliRunner().invoke(
        root_cli,
        [
            "define-layer", "-i", str(full), "--model-indices", "1",
            "-o", str(requested),
        ],
    )

    assert result.exit_code == 0, result.output
    assert requested.with_suffix(".pdb").exists()
    assert not requested.exists()
    assert f"Wrote '{requested.with_suffix('.pdb')}'" in result.output
    assert f"Wrote '{requested}'" not in result.output


def test_parm_topology_order_validator_rejects_count_and_element_mismatch() -> None:
    from types import SimpleNamespace

    from mlmm.backends.mlmm_calc import validate_parmed_atom_order

    def structure(*atomic_numbers, names=None):
        atom_names = names or [f"A{i}" for i in range(len(atomic_numbers))]
        return SimpleNamespace(
            atoms=[
                SimpleNamespace(
                    atomic_number=value,
                    name=atom_names[i],
                    residue=SimpleNamespace(name="LIG", idx=0),
                )
                for i, value in enumerate(atomic_numbers)
            ]
        )

    with pytest.raises(ValueError, match="Atom-count mismatch"):
        validate_parmed_atom_order(structure(6), structure(6, 1))
    with pytest.raises(ValueError, match="Atom-order mismatch.*atom 2"):
        validate_parmed_atom_order(structure(6, 8), structure(6, 7))
    with pytest.raises(ValueError, match="Atom-order mismatch.*atom 1"):
        validate_parmed_atom_order(
            structure(6, 6, names=["C1", "C2"]),
            structure(6, 6, names=["C2", "C1"]),
        )
    validate_parmed_atom_order(
        structure(1, 1, names=["1HH1", "2HH1"]),
        structure(1, 1, names=["HH11", "HH12"]),
    )
    with pytest.raises(ValueError, match="Atom-order mismatch.*atom 1"):
        validate_parmed_atom_order(
            structure(6, names=["1C"]),
            structure(6, names=["C1"]),
        )
    validate_parmed_atom_order(structure(6, 0), structure(6, 1))


def test_atom_order_validator_accepts_leap_names_without_an_element_column(
    tmp_path: Path,
) -> None:
    pmd = pytest.importorskip("parmed")
    from mlmm.backends.mlmm_calc import validate_parmed_atom_order

    records = [
        ("Cl- ", "Cl-", "CL"),
        ("Na+ ", "Na+", "NA"),
        (" CL1", "LIG", "CL"),
        (" BR1", "LIG", "BR"),
        (" SE ", "MSE", "SE"),
    ]

    def write(name: str, elements) -> Path:
        path = tmp_path / name
        path.write_text(
            "".join(
                f"ATOM  {i:5d} {atom} {res:>3s}  {i:4d}    {3.0 * i:8.3f}{0.0:8.3f}{0.0:8.3f}"
                f"{1.0:6.2f}{0.0:6.2f}          {element:>2s}\n"
                for i, ((atom, res, _), element) in enumerate(zip(records, elements), start=1)
            )
            + "END\n",
            encoding="utf-8",
        )
        return path

    topology = pmd.load_file(str(write("topology.pdb", [r[2] for r in records])))
    leap = write("leap.pdb", [""] * len(records))
    validate_parmed_atom_order(pmd.load_file(str(leap)), topology, input_pdb=leap)
    # An element that the file states is not replaced by the atom name.
    stated = write("stated.pdb", ["CL", "NA", "C", "BR", "SE"])
    with pytest.raises(ValueError, match="atom 3 .*input has C, topology has Cl"):
        validate_parmed_atom_order(pmd.load_file(str(stated)), topology, input_pdb=stated)


def test_dft_workspace_validates_topology_before_coordinate_assignment(
    tmp_path: Path,
    monkeypatch,
) -> None:
    require_repo_files("hessian_ff/tests/data")
    from mlmm.backends import mlmm_calc
    from mlmm.workflows import dft

    repo = Path(__file__).resolve().parents[1]
    input_pdb = repo / "hessian_ff/tests/data/small/p_complex_layered.pdb"
    parm7 = repo / "hessian_ff/tests/data/small/p_complex.parm7"

    def reject(*args, **kwargs):
        raise ValueError("identity sentinel")

    monkeypatch.setattr(mlmm_calc, "validate_parmed_atom_order", reject)
    with pytest.raises(ValueError, match="identity sentinel"):
        dft._prepare_ml_region_workspace(
            input_pdb=input_pdb,
            real_parm7=parm7,
            model_pdb=input_pdb,
            link_mlmm=None,
        )


def test_annotated_conversion_emits_one_final_cif(tmp_path: Path, monkeypatch) -> None:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from mlmm.core import result_commit
    from mlmm.core import utils as core_utils
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        unregister_coordinate_template,
    )

    source = tmp_path / "input.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text(
        "2\nframe\nC 3.12345 4.0 5.0\nO 6.54321 7.0 8.0\n",
        encoding="utf-8",
    )
    prepared = core_utils.prepare_input_structure(source)
    try:
        atom_line = next(
            line
            for line in prepared.source_path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        model = tmp_path / "model.pdb"
        model.write_text(atom_line + "\nEND\n", encoding="utf-8")
        out_pdb = tmp_path / "annotated.pdb"

        published = []
        real_replace = result_commit._replace_exact

        def record_replace(staged: Path, destination: Path) -> None:
            published.append(destination)
            real_replace(staged, destination)

        monkeypatch.setattr(result_commit, "_replace_exact", record_replace)
        core_utils.convert_and_annotate_xyz_to_pdb(
            xyz,
            prepared.source_path,
            out_pdb,
            model,
            freeze_indices_0based=[1],
        )

        assert published == [out_pdb.with_suffix(".cif"), out_pdb]
        data = MMCIF2Dict(str(out_pdb.with_suffix(".cif")))
        assert data["_atom_site.B_iso_or_equiv"] == ["0.00", "20.00"]
        assert np.allclose(
            [float(value) for value in data["_atom_site.Cartn_x"]],
            [3.12345, 6.54321],
        )
        assert coordinate_template_for(out_pdb) is prepared.structure_template
    finally:
        unregister_coordinate_template(tmp_path / "annotated.pdb")
        prepared.cleanup()


def test_annotated_conversion_rejects_swapped_template_before_mutation(
    tmp_path: Path,
) -> None:
    from dataclasses import replace

    from mlmm.core import utils as core_utils
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "input.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text("2\nframe\nC 3 4 5\nO 6 7 8\n", encoding="utf-8")
    prepared = core_utils.prepare_input_structure(source)
    out_pdb = tmp_path / "annotated.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old annotated pdb\n")
    out_cif.write_bytes(b"old annotated cif\n")
    try:
        atom_line = next(
            line
            for line in prepared.source_path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        model = tmp_path / "model.pdb"
        model.write_text(atom_line + "\nEND\n", encoding="utf-8")
        assert prepared.structure_template is not None
        swapped_template = replace(
            prepared.structure_template,
            records=tuple(reversed(prepared.structure_template.records)),
            reason="same-count swapped template",
        )
        previous_template = replace(
            prepared.structure_template,
            reason="pre-existing annotated output generation",
        )
        register_coordinate_template(prepared.source_path, swapped_template)
        register_coordinate_template(out_pdb, previous_template)

        with pytest.raises(
            ValueError,
            match="retained coordinate template.*atom 1",
        ):
            core_utils.convert_and_annotate_xyz_to_pdb(
                xyz,
                prepared.source_path,
                out_pdb,
                model,
                freeze_indices_0based=[1],
            )

        assert out_pdb.read_bytes() == b"old annotated pdb\n"
        assert out_cif.read_bytes() == b"old annotated cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_annotated_conversion_companion_failure_preserves_public_generation(
    tmp_path: Path,
    monkeypatch,
) -> None:
    from mlmm.core import result_commit
    from mlmm.core import utils as core_utils
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "input.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text("2\nframe\nC 3 4 5\nO 6 7 8\n", encoding="utf-8")
    prepared = core_utils.prepare_input_structure(source)
    out_pdb = tmp_path / "annotated.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old annotated pdb\n")
    out_cif.write_bytes(b"old annotated cif\n")
    try:
        atom_line = next(
            line
            for line in prepared.source_path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        model = tmp_path / "model.pdb"
        model.write_text(atom_line + "\nEND\n", encoding="utf-8")
        assert prepared.structure_template is not None
        previous_template = prepared.structure_template
        register_coordinate_template(out_pdb, previous_template)
        real_replace = result_commit._replace_exact

        def fail_companion(staged: Path, destination: Path) -> None:
            if destination == out_cif:
                raise OSError("injected annotated companion failure")
            real_replace(staged, destination)

        monkeypatch.setattr(result_commit, "_replace_exact", fail_companion)
        with pytest.raises(
            result_commit.ResultCommitError,
            match="annotated companion failure",
        ):
            core_utils.convert_and_annotate_xyz_to_pdb(
                xyz,
                prepared.source_path,
                out_pdb,
                model,
                freeze_indices_0based=[1],
            )

        assert out_pdb.read_bytes() == b"old annotated pdb\n"
        assert out_cif.read_bytes() == b"old annotated cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_annotated_conversion_primary_failure_rolls_back_public_generation(
    tmp_path: Path,
    monkeypatch,
) -> None:
    from mlmm.core import result_commit
    from mlmm.core import utils as core_utils
    from mlmm.io.structure_formats import (
        coordinate_template_for,
        register_coordinate_template,
        unregister_coordinate_template,
    )

    source = tmp_path / "input.cif"
    _write_minimal_cif(source)
    xyz = tmp_path / "trajectory.xyz"
    xyz.write_text("2\nframe\nC 3 4 5\nO 6 7 8\n", encoding="utf-8")
    prepared = core_utils.prepare_input_structure(source)
    out_pdb = tmp_path / "annotated.pdb"
    out_cif = out_pdb.with_suffix(".cif")
    out_pdb.write_bytes(b"old annotated pdb\n")
    out_cif.write_bytes(b"old annotated cif\n")
    try:
        atom_line = next(
            line
            for line in prepared.source_path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        model = tmp_path / "model.pdb"
        model.write_text(atom_line + "\nEND\n", encoding="utf-8")
        assert prepared.structure_template is not None
        previous_template = prepared.structure_template
        register_coordinate_template(out_pdb, previous_template)
        real_replace = result_commit._replace_exact
        failed = False

        def fail_primary_once(staged: Path, destination: Path) -> None:
            nonlocal failed
            if destination == out_pdb and not failed:
                failed = True
                raise OSError("injected annotated primary failure")
            real_replace(staged, destination)

        monkeypatch.setattr(result_commit, "_replace_exact", fail_primary_once)
        with pytest.raises(
            result_commit.ResultCommitError,
            match="annotated primary failure",
        ):
            core_utils.convert_and_annotate_xyz_to_pdb(
                xyz,
                prepared.source_path,
                out_pdb,
                model,
                freeze_indices_0based=[1],
            )

        assert out_pdb.read_bytes() == b"old annotated pdb\n"
        assert out_cif.read_bytes() == b"old annotated cif\n"
        assert coordinate_template_for(out_pdb) is previous_template
    finally:
        unregister_coordinate_template(out_pdb)
        prepared.cleanup()


def test_mep_trajectory_cif_companion_is_copied_to_root(tmp_path: Path) -> None:
    from mlmm.core.utils import convert_xyz_to_pdb, prepare_input_structure
    from mlmm.workflows._all_helpers import copy_path_outputs_to_root

    source = tmp_path / "input.cif"
    _write_minimal_cif(source)
    out_dir = tmp_path / "out"
    path_dir = out_dir / "_work" / "path_opt"
    path_dir.mkdir(parents=True)
    xyz = path_dir / "mep_trj.xyz"
    xyz.write_text(
        "2\nf1\nC 0.0 1.0 2.0\nO 1.0 1.0 2.0\n2\nf2\nC 0.1 1.0 2.0\nO 1.1 1.0 2.0\n",
        encoding="utf-8",
    )
    prepared = prepare_input_structure(source)
    try:
        convert_xyz_to_pdb(xyz, prepared.source_path, path_dir / "mep_trj.pdb")
        copy_path_outputs_to_root(path_dir, out_dir, image_names=set())
        assert (out_dir / "mep_trj.cif").exists()
    finally:
        prepared.cleanup()


def test_blank_element_columns_follow_fixed_column_atom_names(tmp_path: Path) -> None:
    from mlmm.core.utils import load_pdb_atom_metadata
    from mlmm.io.pdb_indexing import parse_pdb_ordinal_atoms
    from mlmm.io.structure_formats import read_pdb_atom_sites
    from mlmm.workflows.mm_parm import copy_pdb_with_element_fields

    rows = [(" NA ", "HEM"), (" N1A", "NAD"), (" O1G", "ATP"), ("1HW ", "HOH")]
    lines = [
        f"HETATM{i:>5} {name} {res} A{i:>4}    {float(i):8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}{'':14}\n"
        for i, (name, res) in enumerate(rows, 1)
    ]
    source = tmp_path / "blank_elements.pdb"
    source.write_text("".join(lines) + "END\n", encoding="utf-8")

    records, _ = read_pdb_atom_sites(source)
    assert [record.element for record in records] == ["N", "N", "O", "H"]
    assert [atom["element"] for atom in load_pdb_atom_metadata(source)] == ["N", "N", "O", "H"]
    assert [atom.elem for atom in parse_pdb_ordinal_atoms(source)] == ["N", "N", "O", "H"]
    filled = tmp_path / "filled.pdb"
    assert copy_pdb_with_element_fields(source, filled) == (4, 0)
    written = [line[76:78] for line in filled.read_text(encoding="utf-8").splitlines()[:4]]
    assert written == [" N", " N", " O", " H"]


def test_pdb_atoms_do_not_use_ase_element_guesses(tmp_path: Path) -> None:
    from mlmm.backends.mlmm_calc import read
    from mlmm.core.utils import (
        _ordered_elements_in_file,
        apply_ref_pdb_override,
        prepare_input_structure,
    )
    from mlmm.io.structure_formats import read_structure_atoms

    rows = [(" CA ", "GLY"), (" HG ", "CYS"), (" EPW", "HOH")]
    lines = [
        f"ATOM  {i:>5} {name} {res} A{i:>4}    {float(i):8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}{'':14}\n"
        for i, (name, res) in enumerate(rows, 1)
    ]
    source = tmp_path / "blank_elements.pdb"
    source.write_text("".join(lines) + "END\n", encoding="utf-8")

    # ASE's reader would give Ca and Hg here.
    assert read_structure_atoms(source).get_chemical_symbols() == ["C", "H", "X"]
    assert read(str(source)).get_chemical_symbols() == ["C", "H", "X"]
    assert _ordered_elements_in_file(source) == ["C", "H", "X"]

    rows = rows[:2]
    lines = [
        f"ATOM  {i:>5} {name} {res} A{i:>4}    {float(i):8.3f}{0.0:8.3f}{0.0:8.3f}"
        f"{1.0:6.2f}{0.0:6.2f}{'':14}\n"
        for i, (name, res) in enumerate(rows, 1)
    ]
    source = tmp_path / "ref.pdb"
    source.write_text("".join(lines) + "END\n", encoding="utf-8")
    geom = tmp_path / "geom.xyz"
    geom.write_text("2\n\nC 1.0 0.0 0.0\nH 2.0 0.0 0.0\n", encoding="utf-8")
    prepared = prepare_input_structure(geom)
    try:
        assert apply_ref_pdb_override(prepared, source) is not None
    finally:
        prepared.cleanup()


def test_multimodel_pdb_keeps_the_input_identifiers(tmp_path: Path) -> None:
    from mlmm.core.utils import prepare_input_structure

    source = tmp_path / "ensemble.pdb"
    source.write_text(
        "MODEL        1\n"
        "ATOM      1  C   MOL B 103       0.000   0.000   0.000  1.00  0.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "ATOM      1  C   MOL B 103       9.000   0.000   0.000  1.00  0.00           C\n"
        "ENDMDL\nEND\n",
        encoding="utf-8",
    )

    prepared = prepare_input_structure(source)
    geometry_dir = prepared.geom_path.parent
    try:
        assert prepared.structure_template is None
        assert prepared.original_path == source.resolve()
        atoms = [
            line
            for line in prepared.geom_path.read_text(encoding="utf-8").splitlines()
            if line.startswith("ATOM")
        ]
        assert atoms == [
            "ATOM      1  C   MOL B 103       0.000   0.000   0.000  1.00  0.00           C"
        ]
    finally:
        prepared.cleanup()
    assert not geometry_dir.exists()


def _audit_pdb_atom(serial, name, resname, chain, number, xyz, element, *, altloc=" ", occupancy=1.0, record="HETATM"):
    coords = "".join(f"{value:8.3f}" for value in xyz)
    return (f"{record:6}{serial:5} {name:4}{altloc}{resname:>3} {chain}{number:4}    "
            f"{coords}{occupancy:6.2f}{0:6.2f}          {element:>2}\n")


def _audit_cif(path, rows):
    path.write_text(
        "data_audit\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "_atom_site.B_iso_or_equiv\n" + "\n".join(" ".join(map(str, row)) for row in rows) + "\n",
        encoding="utf-8",
    )


@pytest.mark.parametrize("input_count", [2])
def test_extract_wrapped_water_residue_number(tmp_path, input_count):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "snapshot.pdb"
    lines = [_audit_pdb_atom(1, " O1 ", "LIG", "A", 200, (30, 30, 30), "O")]
    for number, x, y in [(1, 30, 32.4), (0, 60, 60), (1, 90, 90)]:
        for name, element, dx, dy in [(" OW ", "O", 0, 0), (" HW1", "H", 0, .95), (" HW2", "H", .9, -.3)]:
            lines.append(_audit_pdb_atom(len(lines) + 1, name, "SOL", "W", number,
                                         (x + dx, y + dy, 30), element, record="ATOM"))
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    models = [tmp_path / f"model-{i}.pdb" for i in range(input_count)]
    extract_api([str(src)] * input_count, "LIG", [str(path) for path in models])
    for model in models:
        waters = [line for line in model.read_text().splitlines()
                  if line.startswith("ATOM  ") and line[17:20] == "SOL"]
        assert [float(line[30:38]) for line in waters] == [30.0, 30.0, 30.9]


def test_extract_peptide_at_internal_chain_boundary(tmp_path):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "many_residues.cif"
    waters = [("HETATM", "O", "O", "HOH", "WATERS", number, 100, 100, 100, 0)
              for number in range(1, 9999)]
    peptide = [
        ("ATOM", "N", "N", "ASP", "PROTEIN", 3, -2.5, 0, 0, 0),
        ("ATOM", "C", "CA", "ASP", "PROTEIN", 3, -1.5, 0, 0, 0),
        ("ATOM", "C", "C", "ASP", "PROTEIN", 3, 0, 0, 0, 0),
        ("ATOM", "O", "O", "ASP", "PROTEIN", 3, 0, -1.2, 0, 0),
        ("ATOM", "N", "N", "PRO", "PROTEIN", 4, 1.35, 0, 0, 0),
        ("ATOM", "C", "CA", "PRO", "PROTEIN", 4, 2.8, 0, 0, 0),
        ("ATOM", "C", "C", "PRO", "PROTEIN", 4, 4.2, 0, 0, 0),
        ("ATOM", "O", "O", "PRO", "PROTEIN", 4, 4.2, 1.2, 0, 0),
        ("ATOM", "C", "CB", "PRO", "PROTEIN", 4, 2.8, 1.5, 0, 0),
    ]
    ligand = [("HETATM", "C", "C1", "LIG", "LIGAND", 1, 2.8, 2.6, 0, 0)]
    _audit_cif(src, waters + peptide + ligand)
    model = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(model)], radius=1.2, ligand_charge="PRO:0")
    atoms = {(line[17:20], line[12:16].strip()) for line in model.read_text().splitlines()
             if line.startswith("ATOM  ")}
    assert {("ASP", "C"), ("PRO", "N")} <= atoms


@pytest.mark.parametrize("protein_record", ["ATOM", "HETATM"])
def test_extract_altloc_water_sharing_protein_residue_number(tmp_path, protein_record):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "altloc.pdb"
    src.write_text("".join([
        _audit_pdb_atom(1, " CA ", "ALA", "A", 2, (10, 0, 0), "C", altloc="A", occupancy=.8, record=protein_record),
        _audit_pdb_atom(2, " CA ", "ALA", "A", 2, (11, 0, 0), "C", altloc="B", occupancy=.2, record=protein_record),
        _audit_pdb_atom(3, " O  ", "HOH", "A", 2, (0, 0, 2), "O", altloc="B"),
        _audit_pdb_atom(4, " O1 ", "LIG", "A", 3, (0, 0, 0), "O"),
    ]) + "END\n", encoding="utf-8")
    model = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(model)])
    assert [line[17:27] for line in model.read_text().splitlines() if line[17:20] == "HOH"] == ["HOH A   2 "]


def test_extract_infers_blank_elements_from_ligand_atom_names(tmp_path):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "no_elements.pdb"
    rows = [("CAA1", "", "C"), ("NB1A", "", "N"), ("HG1 ", "", "H"),
            ("CL12", "", "CL"), ("CA  ", "CA", "CA"), ("HG2 ", "HG", "HG")]
    src.write_text("".join(
        _audit_pdb_atom(index, name, "LIG", "A", 1, (index, 0, 0), element)
        for index, (name, element, _) in enumerate(rows, 1)
    ) + "END\n", encoding="utf-8")
    model = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(model)])
    assert {line[12:16].strip(): line[76:78].strip() for line in model.read_text().splitlines()
            if line.startswith("HETATM")} == {name.strip(): expected for name, _, expected in rows}


@pytest.mark.parametrize("line,resname,resseq", [
    ("ATOM      2  CA  ALA A-1000       1.000   2.000   3.000  1.00  0.00           C\n", "ALA", "-1000"),
    ("HETATM100000 O   HOH A   1       1.000   2.000   3.000  1.00  0.00           O\n", "HOH", "1"),
])
def test_extract_reads_pdb_decimal_overflow(tmp_path, line, resname, resseq):
    from mlmm.io.structure_formats import residue_auth_identity
    from mlmm.workflows.extract import load_structure

    src = tmp_path / "overflow.pdb"
    src.write_text(line + "END\n", encoding="utf-8")
    residue, = load_structure(str(src), "overflow").get_residues()
    assert residue_auth_identity(residue) == ("A", resseq, "", resname)
    atom, = residue.get_atoms()
    assert tuple(atom.coord) == (1.0, 2.0, 3.0)


def test_extract_cif_without_auth_seq_keeps_ligand_and_water_whole(tmp_path):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "no_auth_seq.cif"
    _audit_cif(src, [
        ("HETATM", "C", "C1", "SAM", "LIGAND", ".", 0, 0, 0, 0),
        ("HETATM", "O", "O1", "SAM", "LIGAND", ".", 1.4, 0, 0, 0),
        ("HETATM", "N", "N1", "SAM", "LIGAND", ".", 2.4, 1, 0, 0),
        ("HETATM", "O", "O", "HOH", "WATER", ".", 2.4, 3, 0, 0),
        ("HETATM", "H", "H1", "HOH", "WATER", ".", 2.4, 3.9, 0, 0),
        ("HETATM", "H", "H2", "HOH", "WATER", ".", 3.3, 3, 0, 0),
    ])
    model = tmp_path / "model.pdb"
    result = extract_api([str(src)], "SAM", [str(model)], ligand_charge="SAM:1")
    assert result["charge_summary"]["ligand_total_charge"] == 1
    waters = [(line[12:16].strip(), line[21:27]) for line in model.read_text().splitlines()
              if line.startswith("HETATM") and line[17:20] == "HOH"]
    assert [name for name, _ in waters] == ["O", "H1", "H2"]
    assert len({residue_id for _, residue_id in waters}) == 1


def test_extract_cif_reports_input_boundary_identifiers(tmp_path, capsys):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "boundary.cif"
    _audit_cif(src, [
        ("HETATM", "N", "N1234", "ONE", "AUTH", 500, 0, 0, 0, 0),
        ("HETATM", "C", "C2", "TWO", "AUTH", 501, 1.45, 0, 0, 0),
    ])
    result = extract_api([str(src)], "AUTH:ONE:500", [str(tmp_path / "model.pdb")], radius=0)
    assert result["uncapped_boundaries"] == [
        {"kept": "AUTH:ONE:500:N1234", "removed": "AUTH:TWO:501:C2", "distance": 1.45},
    ]
    captured = capsys.readouterr()
    assert "AUTH:ONE:500:N1234--AUTH:TWO:501:C2" in captured.out + captured.err



def test_extract_cif_reports_input_terminal_number(tmp_path):
    from mlmm.workflows.extract import extract_api

    src = tmp_path / "terminus.cif"
    _audit_cif(src, [
        ("ATOM", element, name, "ALA", "PROTEIN", 500, *xyz, 0)
        for name, element, xyz in [
            ("N", "N", (0, 0, 0)), ("H1", "H", (-1, 0, 0)),
            ("H2", "H", (0, 1, 0)), ("H3", "H", (0, 0, 1)),
            ("CA", "C", (1.5, 0, 0)), ("HA", "H", (1.5, 0, -1.0)),
            ("C", "C", (3, 0, 0)), ("O", "O", (3, 1.2, 0)),
            ("CB", "C", (1.5, -1.5, 0)), ("HB1", "H", (0.6, -2.0, 0)),
            ("HB2", "H", (2.4, -2.0, 0)), ("HB3", "H", (1.5, -2.0, 0.9)),
        ]
    ])
    result = extract_api([str(src)], "PROTEIN:ALA:500", [str(tmp_path / "model.pdb")])
    assert result["charge_summary"]["terminal_corrections"] == [("ALA", 500, 1)]


@pytest.mark.parametrize(("residue", "center", "options", "atoms", "charge"), [
    ("A1AAA", "LIG", {"modified_residue": "A1AAA:-1", "exclude_backbone": True}, {"CB"}, -1.0),
    ("ALA01", "LIG", {"exclude_backbone": True}, {"N", "CA", "C", "O", "CB"}, 0.0),
    ("HOH01", "LIG", {"include_h2o": False}, {"N", "CA", "C", "O", "CB"}, 0.0),
])
def test_extract_uses_full_mmcif_name_for_residue_class(tmp_path, residue, center, options, atoms, charge):
    from mlmm.io.structure_formats import read_mmcif_atom_sites
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.cif"
    _write_minimal_cif(source)
    records = [
        f"HETATM {i} {element} {name} . {residue} A 1 20 ? {x} {y} 0 1 0 . 20 {residue} A {name} 1\n"
        for i, (element, name, x, y) in enumerate([
            ("N", "N", 0, 0), ("C", "CA", 1.4, 0), ("C", "C", 2.9, 0),
            ("O", "O", 4.0, 0), ("C", "CB", 1.4, 1.4),
        ], 1)
    ]
    records.append("HETATM 6 C C1 . LIG A 1 21 ? 1.4 3.8 0 1 0 . 21 LIG A C1 1\n")
    source.write_text(source.read_text().split("HETATM", 1)[0] + "".join(records) + "#\n")
    output = tmp_path / "model.pdb"
    summary = extract_api([str(source)], center, [str(output)], **options)["charge_summary"]
    kept = read_mmcif_atom_sites(output.with_suffix(".cif"))
    assert {record.atom_name for record in kept if record.resname == residue} == atoms
    assert summary["protein_charge"] == charge


def test_structure_formats_classifies_mixed_case_magnesium_by_full_name(tmp_path):
    from mlmm.io.structure_formats import standard_resname
    from mlmm.workflows.extract import load_structure

    source = tmp_path / "ion.cif"
    _write_minimal_cif(source)
    source.write_text(source.read_text().split("HETATM", 1)[0] +
                      "HETATM 1 Mg MG . Mg A 1 1 ? 0 0 0 1 0 . 1 Mg A MG 1\n#\n")
    atom = next(load_structure(str(source), "ion").get_atoms())
    assert standard_resname(atom.get_parent()) == "MG"


@pytest.mark.parametrize("cif_first", [False, True])
def test_extract_matches_repeated_residues_in_pdb_and_mmcif(tmp_path, cif_first):
    from mlmm.workflows.extract import extract_api

    rows = [
        ("HETATM", "C1", "LIG", 1, 0.0, ""),
        ("ATOM", "CB", "ASP", 2, 2.0, "ONE"),
        ("ATOM", "CB", "ALA", 9999, 70.0, ""),
        ("ATOM", "CB", "ASP", 2, 80.0, "TWO"),
    ]
    pdb = tmp_path / "with_segid.pdb"
    cif = tmp_path / "without_segid.cif"
    pdb.write_text("".join(
        f"{group:<6}{i:5d} {atom:4s} {name:3s} A{number:4d}    "
        f"{x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00      {segid:4s} C\n"
        for i, (group, atom, name, number, x, segid) in enumerate(rows, 1)
    ) + "END\n")
    _write_minimal_cif(cif)
    header = cif.read_text().split("HETATM", 1)[0]
    cif.write_text(header + "".join(
        f"{group} {i} C {atom} . {name} A 1 {number} ? {x} 0 0 1 0 . "
        f"{number} {name} A {atom} 1\n"
        for i, (group, atom, name, number, x, _) in enumerate(rows, 1)
    ) + "#\n")
    inputs = [cif, pdb] if cif_first else [pdb, cif]
    outputs = [tmp_path / f"model{i}.pdb" for i in range(2)]
    summary = extract_api([str(path) for path in inputs], "LIG",
                          [str(path) for path in outputs],
                          ligand_charge="ASP:-1")["charge_summary"]
    assert summary["protein_charge"] == -1.0
    for path in outputs:
        assert [float(line[30:38]) for line in path.read_text().splitlines()
                if line.startswith("ATOM") and line[17:20] == "ASP"] == [2.0]


@pytest.mark.parametrize("charge_args", [("-q", "0"), ("-l", "ALA:0")])
@pytest.mark.parametrize("multimodel", [False, True])
def test_opt_keeps_prepared_reference_until_dry_run_finishes(
    tmp_path: Path, charge_args, multimodel: bool
) -> None:
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli

    xyz = tmp_path / "geom.xyz"
    xyz.write_text("2\ngeometry\nN 0 0 0\nC 1.458 0 0\n", encoding="utf-8")
    reference = tmp_path / "reference.pdb"
    first = (
        "ATOM      1  N  AALA A   2       0.000   0.000   0.000  0.60  0.00           N\n"
        "ATOM      2  N  BALA A   2       0.100   0.000   0.000  0.40  0.00           N\n"
        "ATOM      3  CA  ALA A   2       1.458   0.000   0.000  1.00  0.00           C\n"
    )
    contents = first
    if multimodel:
        lines = first.splitlines(keepends=True)
        model = lines[0].replace("N  AALA", "N   ALA") + lines[2]
        contents = f"MODEL        1\n{model}ENDMDL\nMODEL        2\n{model}ENDMDL\n"
    reference.write_text(contents + "END\n", encoding="utf-8")
    parm = tmp_path / "placeholder.parm7"
    parm.write_text("dry-run placeholder\n", encoding="utf-8")
    extra = ["--parm7", str(parm)]
    result = CliRunner().invoke(
        root_cli,
        ["opt", "-i", str(xyz), "--ref-pdb", str(reference), *charge_args,
         *extra, "-m", "2", "--dry-run", "-o", str(tmp_path / "out")],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    assert "[Dry run] --dry-run completed." in result.output


def test_shifted_atom_serials_are_not_altlocs(tmp_path: Path) -> None:
    from mlmm.core.utils import prepare_input_structure
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "shifted_serials.pdb"
    names = ["CA", "CG1", "CG2", "OXT"]
    source.write_text("".join(
        _audit_pdb_atom(serial, f"{name:>4}", "VAL", "A", 1, (0, 0, 0), "C", record="ATOM")
        for serial, name in enumerate(names, 100000)
    ) + "END\n", encoding="utf-8")
    with prepare_input_structure(source) as prepared:
        records, _ = read_pdb_atom_sites(prepared.geom_path)
    assert [record.atom_name for record in records] == names


@pytest.mark.parametrize("layout", ["shifted", "insertion", "water"])
def test_altloc_on_overflowing_residue_numbers(tmp_path: Path, layout: str) -> None:
    from mlmm.core.utils import prepare_input_structure
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "shifted_residue.pdb"
    if layout == "water":
        lines = (
            "HETATM    1  O  AHOH W100000       0.000   0.000   0.000  0.40 10.00           O\n"
            "HETATM    2  O  BHOH W100000       0.300   0.000   0.000  0.60 10.00           O\n"
            "HETATM    3  O   HOH W100001       5.000   0.000   0.000  1.00 10.00           O\n"
            "HETATM    4  O   HOH W100002       9.000   0.000   0.000  1.00 10.00           O\n"
        )
        expected = [(0.3, 0.6), (5.0, 1.0), (9.0, 1.0)]
    else:
        lines = (
            "ATOM      1  CA ASER A10000       1.000   2.000   3.000  0.30 10.00           C\n"
            "ATOM      2  CA BSER A10000       1.500   2.000   3.000  0.70 10.00           C\n"
        )
        expected = [(1.5, 0.7)]
        if layout == "insertion":
            lines = lines.replace("A10000 ", "A10000A") + (
                "ATOM      3  CA  SER A10000B     5.000   2.000   3.000  1.00 10.00           C\n"
            )
            lines = lines.replace("A10000A      ", "A10000A     ")
            expected.append((5.0, 1.0))
    source.write_text(lines + "END\n", encoding="utf-8")

    with prepare_input_structure(source) as prepared:
        records, _ = read_pdb_atom_sites(prepared.geom_path)
    assert [(record.x, record.occupancy) for record in records] == expected


@pytest.mark.parametrize("layout", ["residue", "padding"])
def test_altloc_replaces_blank_copy_with_different_record_fields(
    tmp_path: Path, layout: str
) -> None:
    from mlmm.io.pdb_fix import clean_pdb_file

    source = tmp_path / "alternate.pdb"
    if layout == "residue":
        lines = [
            _audit_pdb_atom(1, " N  ", "CYS", "A", 10, (0, 0, 0), "N", record="ATOM"),
            _audit_pdb_atom(2, " CA ", "CYS", "A", 10, (1, 0, 0), "C", record="ATOM"),
            _audit_pdb_atom(3, " CB ", "CYS", "A", 10, (2, 0, 0), "C", altloc="A", occupancy=.4, record="ATOM"),
            _audit_pdb_atom(4, " N  ", "CSO", "A", 10, (0, 0, 1), "N", altloc="B", occupancy=.6),
            _audit_pdb_atom(5, " CA ", "CSO", "A", 10, (1, 0, 1), "C", altloc="B", occupancy=.6),
            _audit_pdb_atom(6, " CB ", "CSO", "A", 10, (2, 0, 1), "C", altloc="B", occupancy=.6),
        ]
        expected = [4, 5, 6]
    else:
        lines = [
            _audit_pdb_atom(1, "C1  ", "LIG", "A", 10, (0, 0, 0), "C"),
            _audit_pdb_atom(2, " C1 ", "LIG", "A", 10, (1, 0, 0), "C", altloc="A"),
        ]
        expected = [2]
    source.write_text("".join(lines) + "END\n", encoding="utf-8")
    output = tmp_path / "fixed.pdb"
    clean_pdb_file(source, output)
    assert [int(line[6:11]) for line in output.read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))] == expected


def test_fix_altloc_preserves_non_utf8_header_and_extract_reads_it(tmp_path: Path) -> None:
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli
    from mlmm.workflows.extract import load_structure

    source = tmp_path / "latin1.pdb"
    output = tmp_path / "fixed.pdb"
    header = b"REMARK   1 SOURCE: \xc5NGSTROM\r\n"
    atom = _audit_pdb_atom(1, " CA ", "ALA", "A", 2, (0, 0, 0), "C", altloc="A", record="ATOM")
    source.write_bytes(header + atom.encode("ascii") + b"END\n")

    result = CliRunner().invoke(root_cli, ["fix-altloc", "-i", str(source), "-o", str(output)])
    assert result.exit_code == 0, (result.output, result.exception)
    assert output.read_bytes().startswith(header)
    assert [atom.name for atom in load_structure(str(source), "input").get_atoms()] == ["CA"]


@pytest.mark.parametrize("layout", ["labelled", "shared"])
def test_altloc_keeps_ordered_occurrences_of_repeated_ligand_atom_names(
    tmp_path: Path, layout: str
) -> None:
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "repeated.pdb"
    output = tmp_path / "fixed.pdb"
    labels = "AABB" if layout == "labelled" else "     AB"
    expected = [1, 2] if layout == "labelled" else [1, 2, 3, 4, 5, 6]
    source.write_text("".join(
        _audit_pdb_atom(serial, " C  ", "LIG", "A", 200, (serial, 0, 0), "C",
                        altloc=label, occupancy=.4 if label == "B" else .6)
        for serial, label in enumerate(labels, 1)
    ) + "END\n", encoding="utf-8")
    clean_pdb_file(source, output)
    text_records = [int(line[6:11]) for line in output.read_text().splitlines()
                    if line.startswith("HETATM")]
    typed_records, _ = read_pdb_atom_sites(source)
    assert text_records == expected
    assert [record.x for record in typed_records] == expected


@pytest.mark.parametrize("case", ["bare_model", "cleanup"])
def test_fix_altloc_handles_bare_model_and_cleans_up_failed_normalization(
    tmp_path: Path, monkeypatch, case: str
) -> None:
    from mlmm.core import utils
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_pdb_atom_sites

    source = tmp_path / "models.pdb"
    first = _audit_pdb_atom(1, " CA ", "SER", "A", 1, (0, 0, 0), "C",
                           altloc="A", occupancy=.4, record="ATOM")
    if case == "bare_model":
        second = first.replace(" 0.000", " 1.000", 1).replace("  0.40", "  0.80")
        source.write_text(f"MODEL\n{first}ENDMDL\nMODEL\n{second}ENDMDL\nEND\n", encoding="utf-8")
        output = tmp_path / "fixed.pdb"
        clean_pdb_file(source, output)
        records, _ = read_pdb_atom_sites(output)
        assert [record.x for record in records] == [0.0]
    else:
        source.write_text(first + "END\n", encoding="utf-8")
        monkeypatch.setattr(utils.tempfile, "tempdir", str(tmp_path))
        monkeypatch.setattr(utils, "pdb_requires_normalization", lambda *args, **kwargs: True)

        def fail(*args, **kwargs):
            raise ValueError("normalization failed")

        monkeypatch.setattr(utils, "normalize_structure_to_pdb", fail)
        with pytest.raises(ValueError, match="normalization failed"):
            utils.prepare_input_structure(source)
        assert list(tmp_path.iterdir()) == [source]


@pytest.mark.parametrize(("multimodel", "altloc"), [(False, True), (True, True), (True, False)])
def test_prepared_pdb_reports_original_source_and_first_model_count(
    tmp_path: Path, caplog, multimodel: bool, altloc: bool
) -> None:
    from mlmm.core.utils import prepare_input_structure

    def atom(serial, name, x, label=" "):
        return _audit_pdb_atom(serial, name, "LIG", "A", 1, (x, 0, 0), "C",
                               altloc=label, occupancy=.4 if label == "B" else .6)

    # Repeated blank atom names require normalization even after altLoc resolution.
    model = atom(1, " C  ", 0) + atom(2, " C  ", 1)
    if altloc:
        model += atom(3, " C1 ", 2, "A") + atom(4, " C1 ", 3, "B")
    source = tmp_path / "input.pdb"
    contents = f"MODEL        1\n{model}ENDMDL\nMODEL        2\n{model}ENDMDL\n" if multimodel else model
    source.write_text(contents + "END\n", encoding="utf-8")

    with prepare_input_structure(source, preserve_duplicate_names=True) as prepared:
        assert prepared.display_path == source
        assert prepared.structure_template.source_path == source
        with prepare_input_structure(prepared.geom_path) as child:
            assert child.display_path == source
    if altloc:
        messages = [rec.getMessage() for rec in caplog.records if "removed" in rec.getMessage()]
        assert len(messages) == 1
        assert str(source) in messages[0] and "removed 1 atom record(s)" in messages[0]
    if multimodel:
        messages = [rec.getMessage() for rec in caplog.records if "coordinate models" in rec.getMessage()]
        assert len(messages) == 1 and str(source) in messages[0]


@pytest.mark.parametrize("labelled_backbone", [True, False])
@pytest.mark.parametrize("winner", ["A", "B"])
def test_altloc_shared_backbone_uses_selected_residue_name(
    tmp_path: Path, labelled_backbone: bool, winner: str
) -> None:
    from mlmm.core.utils import prepare_input_structure
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_pdb_atom_sites

    backbone = ["N", "CA", "C", "O"]
    names_a = ["CB", "OG"]
    names_b = ["CB", "OG1", "CG2"]
    if labelled_backbone:
        names_b = backbone + names_b
    rows = [
        *((name, "SER", " ", 1.0) for name in backbone),
        *((name, "SER", "A", 0.8 if winner == "A" else 0.2) for name in names_a),
        *((name, "THR", "B", 0.8 if winner == "B" else 0.2) for name in names_b),
    ]
    source = tmp_path / "alternate_residue.pdb"
    source.write_text("".join(
        _audit_pdb_atom(index, name, residue, "A", 106, (index, 0, 0), name[0],
                        altloc=label, occupancy=occupancy, record="ATOM")
        for index, (name, residue, label, occupancy) in enumerate(rows, 1)
    ) + "END\n", encoding="utf-8")
    output = tmp_path / "fixed.pdb"
    clean_pdb_file(source, output)
    clean, _ = read_pdb_atom_sites(output)
    typed, _ = read_pdb_atom_sites(source)
    with prepare_input_structure(source) as prepared:
        resolved, _ = read_pdb_atom_sites(prepared.geom_path)

    expected_name = "SER" if winner == "A" else "THR"
    expected_atoms = backbone + (names_a if winner == "A" else ["CB", "OG1", "CG2"])
    for records in (clean, typed, resolved):
        assert [record.atom_name for record in records] == expected_atoms
        assert {record.resname for record in records} == {expected_name}
        assert {record.label_comp_id for record in records} == {expected_name}


def test_multi_extract_repeats_proline_neighbor_selection_across_inputs(
    tmp_path: Path, monkeypatch
) -> None:
    from mlmm.workflows import extract

    inputs = []
    # ALA 2 bonds to PRO 3 only in model 2. PRO 3 bonds to the initially
    # selected PRO 4 only in model 1. Both residues must enter the union.
    for index, (n3, n4) in enumerate([(2.0, 5.5), (1.5, 6.0)], 1):
        path = tmp_path / f"model{index}.pdb"
        rows = [
            ("C", "ALA", 2, 0.0, "ATOM"),
            ("N", "PRO", 3, n3, "ATOM"),
            ("C", "PRO", 3, 4.0, "ATOM"),
            ("N", "PRO", 4, n4, "ATOM"),
            ("CB", "PRO", 4, 8.0, "ATOM"),
            ("C1", "LIG", 10, 8.25, "HETATM"),
        ]
        path.write_text("".join(
            _audit_pdb_atom(serial, name, resname, "A", residue_id, (x, 0, 0), name[0],
                            record=record)
            for serial, (name, resname, residue_id, x, record) in enumerate(rows, 1)
        ) + "END\n", encoding="utf-8")
        inputs.append(str(path))

    seen = []
    mark_atoms_to_skip = extract.mark_atoms_to_skip

    def observe_selection(structure, selected_ids, *args, **kwargs):
        seen.append({fid[3][1] for fid in selected_ids})
        return mark_atoms_to_skip(structure, selected_ids, *args, **kwargs)

    monkeypatch.setattr(extract, "mark_atoms_to_skip", observe_selection)
    # The different peptide cuts are still incompatible. Check the selection
    # that reaches the topology check in both models.
    with pytest.raises(RuntimeError, match="Removed atoms differ"):
        extract.extract_api(inputs, "LIG", [str(tmp_path / "out.pdb")], radius=0.5)
    assert seen == [{2, 3, 4, 10}, {2, 3, 4, 10}]


@pytest.mark.parametrize("layout", ["pdb_mixed", "pdb_hetero", "mmcif_mixed"])
def test_residue_type_altloc_selects_one_residue(tmp_path, layout):
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_mmcif_atom_sites, read_pdb_atom_sites

    if layout == "mmcif_mixed":
        source = tmp_path / "variants.cif"
        fields = (
            "group_PDB type_symbol label_atom_id label_comp_id label_asym_id "
            "label_seq_id label_alt_id auth_asym_id auth_seq_id Cartn_x Cartn_y Cartn_z occupancy"
        )
        source.write_text(
            "data_variants\nloop_\n" + "".join(f"_atom_site.{field}\n" for field in fields.split())
            + "ATOM N N CYS X 1 . A 69 0 0 0 1\n"
            + "ATOM C CA CYS X 1 A A 69 1 0 0 0.3\n"
            + "HETATM C CA CSO Y . B A 69 2 0 0 0.7\n"
        )
        records = read_mmcif_atom_sites(source)
        assert {(r.group_pdb, r.resname, r.atom_name) for r in records} == {
            ("HETATM", "CSO", "N"), ("HETATM", "CSO", "CA"),
        }
        return

    source = tmp_path / "variants.pdb"
    if layout == "pdb_mixed":
        lines = [
            _audit_pdb_atom(1, " N  ", "CYS", "A", 69, (0, 0, 0), "N", record="ATOM"),
            _audit_pdb_atom(2, " CA ", "CYS", "A", 69, (1, 0, 0), "C", altloc="A", occupancy=.3, record="ATOM"),
            _audit_pdb_atom(3, " CA ", "CSO", "A", 69, (2, 0, 0), "C", altloc="B", occupancy=.7),
        ]
        expected = {("HETATM", "CSO", "N"), ("HETATM", "CSO", "CA")}
    else:
        lines = [
            _audit_pdb_atom(1, " C1 ", "DNC", "A", 302, (0, 0, 0), "C", altloc="A", occupancy=.7),
            _audit_pdb_atom(2, " C2 ", "CAT", "A", 302, (1, 0, 0), "C", altloc="B", occupancy=.3),
        ]
        expected = {("HETATM", "DNC", "C1")}
    source.write_text("".join(lines) + "END\n")

    cleaned = tmp_path / "cleaned.pdb"
    clean_pdb_file(source, cleaned)
    assert {
        (line[:6].strip(), line[17:20], line[12:16].strip())
        for line in cleaned.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))
    } == expected
    records, *_ = read_pdb_atom_sites(source)
    assert {(r.group_pdb, r.resname, r.atom_name) for r in records} == expected


@pytest.mark.parametrize("record", ["ATOM", "HETATM"])
def test_extract_ace_methyl_hydrogens_are_neutral(tmp_path, record):
    from mlmm.workflows.charge_prep import infer_present_terminal_cap_ids
    from mlmm.workflows.extract import extract_api, load_structure, mark_atoms_to_skip

    source = tmp_path / "acetyl.pdb"
    source.write_text("".join(
        _audit_pdb_atom(i, name, "ACE", "A", 1, xyz, element, record=record)
        for i, (name, xyz, element) in enumerate([
            (" C  ", (0, 0, 0), "C"), (" O  ", (0, 1.2, 0), "O"),
            (" CH3", (-1.5, 0, 0), "C"), (" H1 ", (-2, 0, 1), "H"),
            (" H2 ", (-2, 1, 0), "H"), (" H3 ", (-2, -1, 0), "H"),
        ], 1)
    ) + "END\n")
    output = tmp_path / "model.pdb"
    summary = extract_api([str(source)], "ACE", [str(output)], radius=0)["charge_summary"]
    assert summary["total_charge"] == 0

    structure = load_structure(str(source), "ace")
    ids = {residue.get_full_id() for residue in structure.get_residues()}
    assert infer_present_terminal_cap_ids(structure, ids) == (set(), set())
    skip = mark_atoms_to_skip(structure, ids, set(), False)
    assert not (skip.get(next(iter(ids)), set()) & {"H1", "H2", "H3"})


@pytest.mark.parametrize("selected", ["MET,NME", "NME"])
def test_extract_nme_methyl_survives_segment_end(tmp_path, selected):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "amide.pdb"
    source.write_text("".join([
        _audit_pdb_atom(1, " CA ", "MET", "A", 1, (-1.45, 0, 0), "C", record="ATOM"),
        _audit_pdb_atom(2, " C  ", "MET", "A", 1, (0, 0, 0), "C", record="ATOM"),
        _audit_pdb_atom(3, " O  ", "MET", "A", 1, (0, -1.2, 0), "O", record="ATOM"),
        _audit_pdb_atom(4, " N  ", "NME", "A", 2, (1.33, 0, 0), "N"),
        _audit_pdb_atom(5, " C  ", "NME", "A", 2, (2.8, 0, 0), "C"),
        _audit_pdb_atom(6, " O  ", "LIG", "B", 1, (10, 0, 0), "O"),
    ]) + "END\n")
    output = tmp_path / "model.pdb"
    extract_api([str(source)], "LIG", [str(output)], radius=0, selected_resn=selected, add_linkh=True, ligand_charge="NME:0")
    assert any(
        line[17:20] == "NME" and line[12:16].strip() == "C"
        for line in output.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))
    )


def test_extract_writes_wrapped_water_insertion_code(tmp_path):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "snapshot.pdb"
    source.write_text("".join([
        _audit_pdb_atom(1, " O1 ", "LIG", "A", 200, (0, 0, 0), "O"),
        _audit_pdb_atom(2, " OW ", "SOL", "W", 1, (2, 0, 0), "O", record="ATOM"),
        _audit_pdb_atom(3, " OW ", "SOL", "W", 0, (50, 0, 0), "O", record="ATOM"),
        _audit_pdb_atom(4, " OW ", "SOL", "W", 1, (0, 2, 0), "O", record="ATOM"),
    ]) + "END\n")
    output = tmp_path / "model.pdb"
    extract_api([str(source)], "LIG", [str(output)])
    waters = [line for line in output.read_text().splitlines()
              if line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "SOL"]
    assert [line[21:27] for line in waters] == ["W   1 ", "W   1A"]


def test_altloc_keeps_calcium_at_same_position_as_protein(tmp_path):
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_pdb_atom_sites
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "calcium.pdb"
    source.write_text("".join([
        _audit_pdb_atom(1, " N  ", "GLU", " ", 5, (0, 0, 0), "N", record="ATOM"),
        _audit_pdb_atom(2, " CA ", "GLU", " ", 5, (1.4, 0, 0), "C", record="ATOM"),
        _audit_pdb_atom(3, " C  ", "GLU", " ", 5, (2, 1.4, 0), "C", record="ATOM"),
        _audit_pdb_atom(4, " CB ", "GLU", " ", 5, (2, -1, 0), "C", altloc="A", occupancy=.6, record="ATOM"),
        _audit_pdb_atom(5, " CB ", "GLU", " ", 5, (2, -1, .3), "C", altloc="B", occupancy=.4, record="ATOM"),
        _audit_pdb_atom(6, "CA  ", "CA", " ", 5, (4, -1, 0), "Ca"),
        _audit_pdb_atom(7, " C1 ", "LIG", " ", 1, (5, -1, 0), "C"),
    ]) + "END\n")
    cleaned = tmp_path / "fixed.pdb"
    clean_pdb_file(source, cleaned)
    for path in (source, cleaned):
        records, _ = read_pdb_atom_sites(path)
        assert [(r.group_pdb, r.resname, r.element) for r in records if r.element == "Ca"] == [
            ("HETATM", "CA", "Ca"),
        ]
    summary = extract_api([str(source)], "LIG", [str(tmp_path / "model.pdb")], radius=8, ligand_charge="GLU:-1")["charge_summary"]
    assert (summary["ion_total_charge"], summary["total_charge"]) == (2, 1)


def test_typed_altloc_coheres_interleaved_residue_variants(tmp_path):
    from mlmm.io.pdb_fix import clean_pdb_file
    from mlmm.io.structure_formats import read_mmcif_atom_sites, read_pdb_atom_sites

    rows = [
        ("ATOM", "N", "N", "CYS", ".", 1),
        ("ATOM", "C", "CA", "CYS", ".", 1),
        ("ATOM", "C", "C", "CYS", ".", 1),
        ("ATOM", "C", "CB", "CYS", "A", .6),
        ("HETATM", "C", "CB", "CSO", "B", .4),
        ("ATOM", "S", "SG", "CYS", "A", .6),
        ("HETATM", "S", "SG", "CSO", "B", .4),
        ("HETATM", "O", "OD", "CSO", "B", .4),
    ]
    pdb = tmp_path / "interleaved.pdb"
    pdb.write_text("".join(
        _audit_pdb_atom(i, f" {name:<3}", rn, "A", 10, (i, 0, 0), element,
                        altloc=" " if label == "." else label, occupancy=occ, record=group)
        for i, (group, element, name, rn, label, occ) in enumerate(rows, 1)
    ) + "END\n")
    cif = tmp_path / "interleaved.cif"
    fields = ("group_PDB type_symbol label_atom_id label_comp_id label_asym_id label_seq_id "
              "label_alt_id auth_asym_id auth_seq_id Cartn_x Cartn_y Cartn_z occupancy")
    cif.write_text(
        "data_interleaved\nloop_\n" + "".join(f"_atom_site.{field}\n" for field in fields.split())
        + "".join(f"{group} {element} {name} {rn} A 1 {label} A 10 {i} 0 0 {occ}\n"
                  for i, (group, element, name, rn, label, occ) in enumerate(rows, 1))
    )
    cleaned = tmp_path / "fixed.pdb"
    clean_pdb_file(pdb, cleaned)
    expected = [("CYS", name, x) for name, x in zip(("N", "CA", "C", "CB", "SG"), (1, 2, 3, 4, 6))]
    for records in (read_pdb_atom_sites(cleaned)[0], read_pdb_atom_sites(pdb)[0], read_mmcif_atom_sites(cif)):
        assert [(r.resname, r.atom_name, r.x) for r in records] == expected


def test_fix_altloc_rejects_shifted_columns_before_writing(tmp_path):
    from click.testing import CliRunner
    from mlmm.cli import cli as root_cli

    source = tmp_path / "shifted.pdb"
    original = "".join(
        _audit_pdb_atom(serial, f" {name:<3}", "VAL", "A", 1, (i, 0, 0), name[0], record="ATOM")
        for i, (serial, name) in enumerate(zip(range(99998, 100003), ("N", "CA", "CB", "CG1", "CG2")))
    ) + "END\n"
    source.write_text(original)
    output = tmp_path / "fixed.pdb"
    result = CliRunner().invoke(root_cli, ["fix-altloc", "-i", str(source), "-o", str(output)])
    assert result.exit_code == 2, (result.output, result.exception)
    assert "PDB with shifted columns" in result.output
    assert not output.exists()
    assert source.read_text() == original


@pytest.mark.parametrize("layout", ["plain", "altloc", "multimodel"])
def test_prepare_pdb_replaces_invalid_utf8_without_changing_coordinates(tmp_path, layout):
    from mlmm.core.utils import prepare_input_structure

    source = tmp_path / "latin.pdb"
    atom = _audit_pdb_atom(1, " CA ", "ALA", "A", 3, (1.25, 2.5, 3.75), "C", record="ATOM")
    header = b"REMARK   1 SOURCE: \xc5NGSTROM\r\n"
    if layout == "altloc":
        coordinates = atom[:16] + "A" + atom[17:]
    elif layout == "multimodel":
        coordinates = f"MODEL        1\n{atom}ENDMDL\nMODEL        2\n{atom}ENDMDL\n"
    else:
        coordinates = atom
    original = header + coordinates.encode("ascii") + b"END\n"
    source.write_bytes(original)
    with prepare_input_structure(source) as prepared:
        assert prepared.display_path == source
        assert prepared.geom_path == prepared.source_path
        copy = prepared.source_path
        assert copy != source
        result = copy.read_bytes().decode("utf-8")
        assert "\ufffdNGSTROM" in result
        assert [line + "\n" for line in result.splitlines() if line.startswith("ATOM  ")] == [atom]
    assert source.read_bytes() == original
    assert not copy.exists()


def _waters_with_one_number(tmp_path, layout):
    """A ligand O at the origin and three waters numbered 1: 2 Å, 50 Å and 90 Å away."""
    distances = (2.0, 50.0, 90.0)
    if layout == "mmcif":
        source = tmp_path / "waters.cif"
        _audit_cif(source, [("HETATM", "O", "O1", "LIG", "L", 1, 0, 0, 0, 0)] + [
            ("HETATM", name[0], name, "HOH", "W", 1, distance, y, 0, 0)
            for distance in distances for name, y in (("O", 0), ("H1", .9), ("H2", -.9))])
        return source
    atoms = {"O only": [["O"]] * 3, "O H1 H2": [["O", "H1", "H2"]] * 3, "mixed": [["O", "H1", "H2"], ["O"], ["O", "H1", "H2"]]}
    rows = [_audit_pdb_atom(1, " O1 ", "LIG", "A", 200, (0, 0, 0), "O")]
    for distance, names in zip(distances, atoms[layout]):
        for name, y in zip(names, (0, .9, -.9)):
            rows.append(_audit_pdb_atom(len(rows) + 1, f" {name:<3}", "HOH", "W", 1, (distance, y, 0), name[0]))
        rows.append("TER\n")
    source = tmp_path / "waters.pdb"
    source.write_text("".join(rows) + "END\n")
    return source


@pytest.mark.parametrize("options", [{"radius": 2.6}, {"selection": "rule"}], ids=["radius", "rule"])
@pytest.mark.parametrize("layout", ["O only", "O H1 H2", "mixed", "mmcif"])
@pytest.mark.parametrize("input_count", [1, 2])
def test_extract_keeps_waters_with_one_number_apart(tmp_path, layout, options, input_count):
    from mlmm.workflows.extract import extract_api

    source = _waters_with_one_number(tmp_path, layout)
    outputs = [tmp_path / f"model{i}.pdb" for i in range(input_count)]
    extract_api([str(source)] * input_count, "LIG", [str(output) for output in outputs], **options)
    for output in outputs:
        waters = [(line[12:16].strip(), float(line[30:38])) for line in output.read_text().splitlines()
                  if line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "HOH"]
        names = ["O"] if layout == "O only" else ["O", "H1", "H2"]
        assert waters == [(name, 2.0) for name in names]


def test_waters_with_one_number_keep_the_atom_order_of_the_file(tmp_path):
    from mlmm.core.utils import prepare_input_structure

    # Chain A appears again after chain B.
    source = tmp_path / "chains.pdb"
    source.write_text("".join([
        _audit_pdb_atom(1, " N  ", "ALA", "A", 1, (1, 0, 0), "N", record="ATOM"),
        _audit_pdb_atom(2, " N  ", "GLY", "B", 1, (2, 0, 0), "N", record="ATOM"),
        *(_audit_pdb_atom(i, " O  ", "HOH", "A", 101, (i, 0, 0), "O") for i in (3, 4, 5)),
    ]) + "END\n")
    prepared = prepare_input_structure(source)
    try:
        assert [float(line[30:38]) for line in prepared.geom_path.read_text().splitlines()
                if line.startswith(("ATOM  ", "HETATM"))] == [1.0, 2.0, 3.0, 4.0, 5.0]
    finally:
        prepared.cleanup()


@pytest.mark.parametrize("suffix", ["pdb", "cif"])
def test_hydrogens_of_a_ligand_listed_after_other_residues_stay_in_the_model(tmp_path, suffix):
    from mlmm.workflows.extract import extract_api

    rows = [("C1", "LIG", 200, 0.0, 0.0), ("O1", "LIG", 200, 1.4, 0.0), ("O", "HOH", 301, 3.6, 0.0),
            ("O", "HOH", 302, 60.0, 0.0), ("H1", "LIG", 200, -0.6, 0.9), ("H2", "LIG", 200, -0.6, -0.9),
            ("H1", "HOH", 301, 4.2, 0.7), ("H1", "HOH", 302, 60.6, 0.7)]
    source = tmp_path / f"in.{suffix}"
    if suffix == "cif":
        _audit_cif(source, [("HETATM", name[0], name, resname, "A", number, x, y, 0, 0)
                            for name, resname, number, x, y in rows])
    else:
        source.write_text("".join(
            _audit_pdb_atom(i, f" {name:<3}", resname, "A", number, (x, y, 0), name[0])
            for i, (name, resname, number, x, y) in enumerate(rows, start=1)) + "END\n")
    output = tmp_path / "model.pdb"
    summary = extract_api([str(source)], "LIG", [str(output)], radius=3.0, ligand_charge="LIG:-3")["charge_summary"]
    model = [(line[17:20], line[12:16].strip()) for line in output.read_text().splitlines()
             if line.startswith(("ATOM  ", "HETATM"))]
    assert model == [("LIG", "C1"), ("LIG", "O1"), ("LIG", "H1"), ("LIG", "H2"), ("HOH", "O"), ("HOH", "H1")]
    assert summary["total_charge"] == -3


def test_charge_counts_a_ligand_with_hydrogens_after_other_residues_once(tmp_path):
    from mlmm.core.utils import prepare_input_structure
    from mlmm.workflows.all import _derive_charge_from_ligand_charge_when_extract_skipped

    source = tmp_path / "in.cif"
    _audit_cif(source, [("HETATM", name[0], name, resname, "A", number, x, 0, 0, 0) for name, resname, number, x in (
        ("C1", "LIG", 200, 0.0), ("O", "HOH", 301, 5.0), ("H1", "LIG", 200, 1.0))])
    prepared = prepare_input_structure(source)
    try:
        assert _derive_charge_from_ligand_charge_when_extract_skipped(prepared.source_path, "LIG:-3") == -3
    finally:
        prepared.cleanup()
