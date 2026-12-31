"""
Minimal energy-diagram utility from numeric inputs.

Examples:
    mlmm energy-diagram -i 0 -i 12.5 -i 4.3 -o energy.png
    mlmm energy-diagram -i "[-205.1, -190.4, -198.7]" --label-x R TS P
"""

from __future__ import annotations

from mlmm.cli.completion import completion_guard

import ast
import math
import sys
import time
from pathlib import Path
from typing import List, Optional, Sequence

import click

from mlmm.core.utils import build_energy_diagram, ensure_dir
from mlmm.io.static_figure import write_figure

_IMG_EXTS = {".png", ".jpg", ".jpeg", ".svg", ".pdf"}

# Flags that terminate a variadic value run when recovering -i / --label-x from
# sys.argv (single source of truth for both recovery helpers below).
_ALL_FLAGS = (
    "-i",
    "--input",
    "-o",
    "--output",
    "--label-x",
    "--label-y",
    "-h",
    "--help",
    "--help-advanced",
    # Bool-toggle pair must appear here so variadic recovery does not absorb
    # `--out-json`/`--no-out-json` as a numeric token after `-i ...`.
    "--out-json",
    "--no-out-json",
)


def _normalize_image_path(path: Path) -> Path:
    p = Path(path)
    if p.suffix:
        ext = p.suffix.lower()
        if ext not in _IMG_EXTS:
            raise click.BadParameter(
                f"Unsupported output extension '{p.suffix}'. "
                f"Supported: {', '.join(sorted(_IMG_EXTS))}"
            )
        return p
    return p.with_suffix(".png")


def _collect_flag_values(
    argv: Sequence[str],
    names: Sequence[str],
    stop_flags: Sequence[str],
) -> List[str]:
    vals: List[str] = []
    names_set = set(names)
    long_names = tuple(name for name in names_set if name.startswith("--"))
    short_names = tuple(
        name for name in names_set if name.startswith("-") and not name.startswith("--")
    )
    stop_set = set(stop_flags)
    i = 0
    while i < len(argv):
        tok = argv[i]
        matched = tok in names_set
        inline: Optional[str] = None
        if not matched:
            for name in long_names:
                if tok.startswith(name + "="):
                    matched = True
                    inline = tok.split("=", 1)[1]
                    break
        if not matched:
            for name in short_names:
                if tok.startswith(name) and tok != name:
                    matched = True
                    inline = tok[len(name):]
                    break
        if not matched:
            i += 1
            continue
        if inline is not None:
            vals.append(inline)
        i += 1
        while i < len(argv):
            candidate = argv[i]
            if candidate in stop_set:
                break
            if candidate.startswith("-"):
                try:
                    float(candidate)
                except ValueError:
                    break
            vals.append(candidate)
            i += 1
    return vals


def _collect_inputs(
    default_values: Sequence[str], argv: Optional[Sequence[str]] = None
) -> List[str]:
    argv = list(sys.argv[1:] if argv is None else argv)
    raw = _collect_flag_values(argv, ("-i", "--input"), _ALL_FLAGS)
    if raw:
        return raw
    return list(default_values)


def _collect_label_x(
    default_values: Sequence[str], argv: Optional[Sequence[str]] = None
) -> List[str]:
    argv = list(sys.argv[1:] if argv is None else argv)
    raw = _collect_flag_values(argv, ("--label-x",), _ALL_FLAGS)
    if raw:
        return raw
    return list(default_values)


def _flatten_numeric_token(token: str) -> List[float]:
    txt = str(token).strip()
    if not txt:
        return []

    try:
        obj = ast.literal_eval(txt)
    except Exception:
        obj = txt

    def _to_float(x) -> float:
        try:
            value = float(x)
        except (TypeError, ValueError, OverflowError) as exc:
            raise click.BadParameter(
                f"Invalid numeric value in -i/--input: {x!r}"
            ) from exc
        if not math.isfinite(value):
            raise click.BadParameter(
                f"Expected a finite energy in -i/--input, got {x!r}."
            )
        return value

    if isinstance(obj, (int, float)):
        return [_to_float(obj)]

    if isinstance(obj, (list, tuple)):
        out: List[float] = []
        for x in obj:
            out.append(_to_float(x))
        return out

    # Support comma-separated plain text like "0, 12.5, 4.3".
    if "," in txt:
        out: List[float] = []
        for part in txt.split(","):
            part = part.strip()
            if part:
                out.append(_to_float(part))
        return out

    return [_to_float(txt)]


def _parse_numeric_inputs(tokens: Sequence[str]) -> List[float]:
    vals: List[float] = []
    for tok in tokens:
        vals.extend(_flatten_numeric_token(tok))
    if len(vals) < 2:
        raise click.BadParameter(
            "Provide at least two numeric values with -i/--input."
        )
    return vals


def _flatten_label_token(token: str) -> List[str]:
    txt = str(token).strip()
    if not txt:
        return []

    try:
        obj = ast.literal_eval(txt)
    except Exception:
        obj = txt

    if isinstance(obj, (list, tuple)):
        return [str(x) for x in obj]
    if isinstance(obj, str) and "," in obj:
        return [x.strip() for x in obj.split(",") if x.strip()]
    return [str(obj)]


def _parse_label_x(tokens: Sequence[str]) -> List[str]:
    labels: List[str] = []
    for tok in tokens:
        labels.extend(_flatten_label_token(tok))
    return [str(x) for x in labels if str(x).strip()]


@click.command(
    name="energy-diagram",
    help="Plot an energy diagram from numeric inputs only.",
    context_settings={
        "help_option_names": ["-h", "--help"],
        "ignore_unknown_options": True,
        "allow_extra_args": True,
    },
)
@click.option(
    "-i",
    "--input",
    "input_values",
    type=str,
    multiple=True,
    required=True,
    help=(
        "Energy values. Repeat -i per value "
        "(-i 0 -i 12.5 -i 4.3) or pass one list-like string "
        "(-i \"[0, 12.5, 4.3]\")."
    ),
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path, dir_okay=False),
    default=Path("energy_diagram.png"),
    show_default=True,
    help="Output image path.",
)
@click.option(
    "--label-x",
    "label_x",
    type=str,
    multiple=True,
    default=(),
    help=(
        "State labels on x-axis. Give one label per --label-x "
        "(--label-x R --label-x TS --label-x P), or a single list-like "
        "string (--label-x \"['R','TS','P']\")."
    ),
)
@click.option(
    "--label-y",
    "label_y",
    type=str,
    default="ΔE (kcal/mol)",
    show_default=True,
    help="Y-axis label; values are plotted unchanged, so units must match.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json next to the output image.",
)
@click.pass_context
def cli(
    ctx: click.Context,
    input_values: Sequence[str],
    output_path: Path,
    label_x: Sequence[str],
    label_y: str,
    out_json: bool,
) -> None:
    time_start = time.perf_counter()
    from mlmm.core.utils import current_cli_args, reject_option_like_extra_args

    argv = current_cli_args(ctx)
    claimed = _collect_flag_values(argv, ("-i", "--input"), _ALL_FLAGS)
    claimed += _collect_flag_values(argv, ("--label-x",), _ALL_FLAGS)
    reject_option_like_extra_args(
        ctx.args,
        allowed_values=claimed,
        consumed_values=[*input_values, *label_x],
    )

    input_tokens = _collect_inputs(input_values, argv)
    energies = _parse_numeric_inputs(input_tokens)

    label_tokens = _collect_label_x(label_x, argv)
    labels = _parse_label_x(label_tokens)
    if labels:
        if len(labels) != len(energies):
            raise click.BadParameter(
                f"--label-x count ({len(labels)}) must match value count ({len(energies)})."
            )
        labels_use = labels
    else:
        labels_use = [f"S{i + 1}" for i in range(len(energies))]

    out_img = _normalize_image_path(Path(output_path).resolve())
    ensure_dir(out_img.parent)

    fig = build_energy_diagram(
        energies=energies,
        labels=labels_use,
        ylabel=label_y,
        baseline=True,
        showgrid=False,
    )
    write_figure(fig, out_img)
    click.echo(f"[energy-diagram] Saved -> {out_img}")

    if out_json:
        from mlmm.core.utils import write_result_json

        result_data = {
            "status": "ok",
            "n_points": len(energies),
            "files": {out_img.name: str(out_img)},
        }
        write_result_json(
            out_img.parent,
            result_data,
            command="energy-diagram",
            backup_existing_summary=True,
        )
    from mlmm.core.output import emit
    from mlmm.core.utils import format_elapsed

    emit(
        format_elapsed("[time] Elapsed Time for Energy Diagram", time_start),
        narrative=True,
    )


cli.callback = completion_guard(cli.callback)
