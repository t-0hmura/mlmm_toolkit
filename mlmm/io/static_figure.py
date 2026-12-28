"""Static figures (PNG, JPEG, SVG, PDF) drawn with matplotlib, without a display or a browser."""

from __future__ import annotations

import re
import uuid
from pathlib import Path
from typing import Any, Tuple

INK = "#1C1C1C"
GRID_COLOR = "lightgrey"
AXIS_WIDTH = 3
TICK_LENGTH = 5
FONT_SIZE = 18
AXIS_TITLE_SIZE = 20

_PIXELS_PER_INCH = 100

_TAG = re.compile(r"<(sub|sup|i|b)>(.*?)</\1>", re.IGNORECASE | re.DOTALL)
_MATH = {"sub": r"_{\mathrm{%s}}", "sup": r"^{\mathrm{%s}}", "i": r"\mathit{%s}", "b": r"\mathbf{%s}"}


def points(pixels: float) -> float:
    """Convert a size in pixels of the figure to points, the unit matplotlib uses."""
    return pixels * 72.0 / _PIXELS_PER_INCH


def figure_text(label: str) -> str:
    """Return ``label`` for matplotlib: ``<sub>``, ``<sup>``, ``<i>``, ``<b>`` and ``<br>`` are drawn, the rest
    is literal."""
    label = re.sub(r"<br\s*/?>", "\n", str(label), flags=re.IGNORECASE)

    def literal(text: str) -> str:
        return text.replace("$", r"\$")

    parts, end = [], 0
    for match in _TAG.finditer(str(label)):
        # mathtext has no escape for these two characters.
        body = re.sub(r"([{}$_^%])", r"\\\1", match[2].replace("\\", "\0")).replace(" ", r"\ ")
        body = body.replace("\0", r"{\backslash}").replace("#", r"\text{#}")
        parts += [literal(label[end:match.start()]), "$" + _MATH[match[1].lower()] % body + "$"]
        end = match.end()
    return "".join(parts) + literal(str(label)[end:])


def new_figure(width: int = 700, height: int = 500) -> Tuple[Any, Any]:
    """Return a figure of ``width`` x ``height`` pixels and its axes, in the common style."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(
        figsize=(width / _PIXELS_PER_INCH, height / _PIXELS_PER_INCH),
        dpi=_PIXELS_PER_INCH,
        facecolor="white",
        layout="constrained",
    )
    FigureCanvasAgg(figure)
    figure.get_layout_engine().set(w_pad=0.12, h_pad=0.12)
    axes = figure.add_subplot()
    axes.set_facecolor("white")
    axes.set_axisbelow(True)
    for spine in axes.spines.values():
        spine.set(linewidth=points(AXIS_WIDTH), color=INK)
    axes.tick_params(
        direction="in",
        width=points(AXIS_WIDTH),
        length=points(TICK_LENGTH + AXIS_WIDTH),
        color=INK,
        labelcolor=INK,
        labelsize=points(FONT_SIZE),
        pad=points(8),
    )
    return figure, axes


def write_figure(figure: Any, output_path: str | Path, *, scale: float = 2) -> Path | None:
    """Write ``figure`` in the format of the file extension and return the path, or None with ``--no-plot``.

    ``scale`` multiplies the pixel size of PNG and JPEG images. The file appears
    only after it is complete, and an older file is removed first.
    """
    from mlmm.core.plotting import plot_enabled

    if not plot_enabled():
        return None
    destination = Path(output_path).expanduser().resolve()
    image_format = destination.suffix.lstrip(".").lower()
    if not image_format:
        raise ValueError("An image file needs a filename extension.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.unlink(missing_ok=True)
    temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
    try:
        figure.savefig(temporary, format=image_format, dpi=_PIXELS_PER_INCH * scale)
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return destination
