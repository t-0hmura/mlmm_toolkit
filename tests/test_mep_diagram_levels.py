"""The MEP diagram takes every level from the frames of the stitched path.

R and P are the first and last frames, so the intervals before the first and
after the last bond change count. An intermediate is the last frame of its
segment, which can carry the tag of the next segment after stitching: a GSM
bridge reuses the end images of its neighbours, a DMF bridge makes new ones.
"""

from types import SimpleNamespace

import numpy as np
import pytest
from pysisyphus.constants import AU2KCALPERMOL

from mlmm.domain.mep_profile import mep_barrier_kcal
from mlmm.workflows import path_search


def image(x):
    return SimpleNamespace(coords3d=np.array([[x, 0.0, 0.0]]))


def hartree(kcal):
    return -100.0 + kcal / AU2KCALPERMOL


def piece(tag, kind, xs, kcal, hei=None):
    images = [image(x) for x in xs]
    energies = [hartree(e) for e in kcal]
    if tag is None:
        return images, energies, None
    path_search._tag_images(images, mep_seg_tag=tag, mep_seg_kind=kind)
    report = path_search.SegmentReport(
        tag=tag,
        barrier_kcal=mep_barrier_kcal(energies) if kind == "seg" else None,
        delta_kcal=(energies[-1] - energies[0]) * AU2KCALPERMOL,
        summary="Bond formed" if kind == "seg" else "(no covalent changes detected)",
        kind=kind,
        peak_image=images[hei if hei is not None else 0],
        end_image=images[-1],
    )
    return images, energies, report


@pytest.mark.parametrize("shared_ends", [True, False], ids=["gsm_bridge", "dmf_bridge"])
def test_mep_diagram_levels_are_path_frames(tmp_path, monkeypatch, shared_ends):
    # Raw pieces (endpoint HEI) carry frames but no segment report.
    pieces = [
        piece(None, None, [0.0, 0.1, 0.2], [0.0, 1.0, 2.0]),
        piece("seg_001_refine", "seg", [1.0, 1.1, 1.2, 1.3, 1.4],
              [1.0, 5.0, 16.0, 2.0, -3.0], hei=2),
        piece("seg_002_refine", "seg", [2.0, 2.1, 2.2, 2.3, 2.4],
              [-4.0, 0.0, 10.0, -1.0, -6.0], hei=2),
        piece(None, None, [2.4, 2.5], [-6.0, -7.0]),
    ]
    energy_at = {
        float(im.coords3d[0, 0]): e
        for images, energies, _ in pieces for im, e in zip(images, energies)
    }
    middle = {1.0: 3.0, 2.0: -2.0}

    def bridge(tail, head, *_args, **_kwargs):
        x0, x1 = float(tail.coords3d[0, 0]), float(head.coords3d[0, 0])
        ends = (tail, head) if shared_ends else (image(x0), image(x1))
        return SimpleNamespace(
            images=[ends[0], image((x0 + x1) / 2), ends[1]],
            energies=[energy_at[x0], hartree(middle[x1]), energy_at[x1]],
            hei_idx=1, is_converged=True,
        )

    monkeypatch.setattr(path_search, "_maybe_bridge_segments", bridge)
    reports = [report for _, _, report in pieces if report is not None]
    images, energies = path_search._stitch_paths(
        [(imgs, es) for imgs, es, _ in pieces],
        stitch_rmsd_thresh=1e-6, bridge_rmsd_thresh=0.05,
        shared_calc=None, gs_cfg={}, stopt_cfg={}, out_dir=tmp_path,
        tag="pair_00", ref_pdb_path=None, segments_out=reports,
    )
    # Number the segments and tag the frames as path_search.cli does.
    for index, report in enumerate(reports, 1):
        report.seg_index = index
    index_of = {report.tag: report.seg_index for report in reports}
    for im in images:
        if getattr(im, "mep_seg_tag", None) in index_of:
            im.mep_seg_index = index_of[im.mep_seg_tag]
    assert [report.kind for report in reports] == ["bridge", "seg", "bridge", "seg"]

    payload, _ = path_search._build_mep_diagram_data(
        path_search.CombinedPath(images=images, energies=energies, segments=reports)
    )

    assert payload["labels"] == ["R", "TS2", "IM2_1", "IM2_2", "TS4", "P"]
    assert payload["energies_kcal"] == pytest.approx([0.0, 16.0, -3.0, -4.0, 10.0, -7.0])
    assert payload["energies_au"][0] == energies[0]
    assert payload["energies_au"][-1] == energies[-1]
    by_label = dict(zip(payload["labels"], payload["energies_kcal"]))
    assert by_label["TS4"] - by_label["IM2_2"] == pytest.approx(reports[3].barrier_kcal)
