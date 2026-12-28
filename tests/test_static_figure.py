"""Static figures are drawn without a browser and appear only when complete."""

from __future__ import annotations

import sys

import numpy as np
import pytest

from mlmm.core.utils import build_energy_diagram
from mlmm.io import trj2fig
from mlmm.io.static_figure import figure_text, new_figure, write_figure
from mlmm.workflows import all as workflow
from mlmm.workflows.scan2d import _contour_figure

SIGNATURES = {".png": b"\x89PNG", ".jpg": b"\xff\xd8", ".pdf": b"%PDF", ".svg": b"<?xml"}


@pytest.fixture(autouse=True)
def _no_subprocess(monkeypatch):
    import subprocess

    import matplotlib.font_manager  # noqa: F401  (lists the fonts with fc-list the first time)

    def forbidden(*args, **kwargs):
        pytest.fail("A figure started another process")

    monkeypatch.setattr(subprocess, "Popen", forbidden)


@pytest.mark.parametrize("extension", sorted(SIGNATURES))
def test_every_format_is_written_without_a_browser(tmp_path, extension):
    out = tmp_path / f"figure{extension}"
    figure = build_energy_diagram([0.0, 12.5, -4.3], ["R", "TS1", "P"], "ΔE (kcal/mol)", baseline=True, title="(MEP)")
    assert write_figure(figure, out) == out
    assert out.read_bytes().startswith(SIGNATURES[extension])
    assert [path.name for path in tmp_path.iterdir()] == [out.name]


def test_png_has_twice_the_pixels_of_the_figure(tmp_path):
    from PIL import Image

    out = write_figure(new_figure(700, 500)[0], tmp_path / "figure.png")
    assert Image.open(out).size == (1400, 1000)


def test_a_failed_write_leaves_neither_the_old_nor_a_partial_image(tmp_path):
    class Broken:
        def savefig(self, path, **kwargs):
            path.write_bytes(b"partial")
            raise RuntimeError("drawing failed")

    out = tmp_path / "figure.png"
    out.write_bytes(b"old")
    with pytest.raises(RuntimeError, match="drawing failed"):
        write_figure(Broken(), out)
    assert list(tmp_path.iterdir()) == []


def test_energy_diagram_draws_each_state_at_its_energy():
    energies, labels = [0.0, 37.2, 3.9, -28.3], ["R", "TS1", "IM1_1", "P"]
    axes = build_energy_diagram(energies, labels, "ΔG (kcal/mol)").axes[0]
    states = [line for line in axes.lines if line.get_linestyle() == "-"]
    assert [list(line.get_ydata()) for line in states] == [[e, e] for e in energies]
    assert [text.get_text() for text in axes.get_xticklabels()] == labels
    assert axes.get_ylabel() == "ΔG (kcal/mol)"
    low, high = axes.get_ylim()
    assert low < min(energies) and high > max(energies)


def test_crowded_state_labels_are_turned():
    few = build_energy_diagram([0, 1, 2], ["R", "TS1", "P"]).axes[0]
    many = build_energy_diagram(list(range(16)), [f"IM{i}_1" for i in range(16)]).axes[0]
    assert {text.get_rotation() for text in few.get_xticklabels()} == {0.0}
    assert {text.get_rotation() for text in many.get_xticklabels()} == {45.0}


def test_text_is_literal_except_for_simple_tags():
    assert figure_text("d1 (C1,C8) (Å) $5_a") == r"d1 (C1,C8) (Å) \$5_a"
    assert figure_text("Δ<i>G</i><sup>‡</sup>") == r"Δ$\mathit{G}$$^{\mathrm{‡}}$"
    assert figure_text("TS<br>1<br/>a") == "TS\n1\na"


def test_every_ascii_symbol_can_be_drawn_inside_a_tag():
    figure = new_figure(200, 100)[0]
    figure.text(0.1, 0.5, figure_text(r"x<sub>R&P 50% #1 {a}_b^c ~ $ \ ;</sub>"))
    figure.canvas.draw()


@pytest.mark.parametrize("values", [[1.0], [0.0, 2.0], [0.0, 3.0, 1.0, -20.0], [0.0, float("nan"), 1.0]])
def test_profile_passes_through_every_frame_without_overshoot(values, tmp_path):
    figure = trj2fig.build_figure(values, "ΔE (kcal/mol)", reverse_x=len(values) == 4)
    axes = figure.axes[0]
    np.testing.assert_array_equal(axes.lines[-1].get_ydata(), values)
    curve = np.asarray(axes.lines[0].get_ydata(), dtype=float)
    assert np.nanmax(curve) == pytest.approx(np.nanmax(values)) and np.nanmin(curve) == pytest.approx(np.nanmin(values))
    left, right = axes.get_xlim()
    assert bool(left > right) is (len(values) == 4)
    write_figure(figure, tmp_path / "profile.png")


def test_html_profile_stays_interactive(tmp_path):
    trj2fig.save_outputs(
        [tmp_path / "profile.html"], lambda kind: trj2fig.build_html_figure([0.0, 1.0], "ΔE", False),
        [0.0, 1.0], [0.0, 1.0], "kcal", True,
    )
    assert "plotly" in (tmp_path / "profile.html").read_text(encoding="utf-8").lower()
    assert "kaleido" not in sys.modules


def test_contour_map_keeps_levels_and_energy_range(tmp_path):
    x, y = np.linspace(1.4, 3.2, 50), np.linspace(1.0, 2.4, 50)
    energies = np.add.outer(5 * y, 10 * x)
    figure = _contour_figure(x, y, energies, 19.0, 44.0, np.arange(15, 46, 5), "d1 (1,2) (Å)", "d2 (3,4) (Å)")
    axes = figure.axes[0]
    contour = [item for item in axes.collections if hasattr(item, "levels")][0]
    assert list(contour.levels) == [20, 25, 30, 35, 40]
    assert axes.collections[0].get_clim() == (19.0, 44.0)
    assert (axes.get_xlabel(), axes.get_ylabel()) == ("d1 (1,2) (Å)", "d2 (3,4) (Å)")
    write_figure(figure, tmp_path / "map.png")


def test_segment_structures_carry_the_segment_number(tmp_path):
    source = tmp_path / "structures"
    source.mkdir()
    states = {}
    for key, name in (("R", "reactant"), ("TS", "ts"), ("P", "product")):
        states[key] = source / f"{name}.xyz"
        states[key].write_text("1\n\nH 0 0 0\n")
        states[key].with_suffix(".pdb").write_text("END\n")
    for index in (1, 2):
        workflow._copy_structures_to_seg_dir(states, tmp_path / "out", index, ".pdb")
    written = sorted(str(path.relative_to(tmp_path / "out")) for path in (tmp_path / "out").rglob("*.pdb"))
    assert written == [
        f"segments/seg_{index:02d}/seg_{index:02d}_{role}.pdb"
        for index in (1, 2) for role in ("product", "reactant", "ts")
    ]


def test_summary_warns_about_a_ts_of_another_mode_or_step():
    from mlmm.io.summary import format_ts_check_warnings

    good = {"index": 1, "ts_imag": {"nu_imag_max_cm": -476.8}, "tsopt": {"reaction_mode_overlap": 0.95},
            "endpoint_opt": {"connectivity_validated": True}}
    weak = {"index": 2, "ts_imag": {"nu_imag_max_cm": -8.6}, "tsopt": {"reaction_mode_overlap": 0.0},
            "endpoint_opt": {"connectivity_validated": False}}
    assert format_ts_check_warnings([good]) == []
    assert format_ts_check_warnings(None) == []
    (line,) = format_ts_check_warnings([good, weak])
    assert line.startswith("WARNING: Segment 2: weak imaginary mode (-8.6 cm^-1, overlap with the MEP direction 0.00)")
    assert "endpoints do not have the bonds" in line


def test_bond_changes_are_listed_one_per_line():
    from mlmm.io.summary import _format_bond_changes

    expected = ["  Bond formed (1):", "    - C1-O2 : 2.9 Å --> 1.4 Å"]
    assert _format_bond_changes([{"Bond formed (1)": ["C1-O2 : 2.9 Å --> 1.4 Å"]}], indent=2) == expected
    assert _format_bond_changes("Bond formed (1):\n  - C1-O2 : 2.9 Å --> 1.4 Å", indent=2) == expected
    assert _format_bond_changes([], indent=2) == ["  (no covalent changes detected)"]


def test_contour_map_ticks_lie_above_the_colors():
    grid = np.linspace(0.0, 1.0, 5)
    axes = _contour_figure(grid, grid, np.add.outer(grid, grid), 0.0, 2.0, [1.0], "d1", "d2").axes[0]
    assert axes.get_axisbelow() is False
