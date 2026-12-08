"""Whether UMA and ORB run their model through torch.compile (``--compile``).

Compilation is off unless ``--compile`` or ``calc.compile_model: true`` asks for it.
The analytical Hessian and single-worker UMA tf32 use their uncompiled paths.
"""

from __future__ import annotations

import logging
import os
import shutil
import warnings
from typing import Any, Literal, Mapping, MutableMapping, Optional

import click

from mlmm.core.prerequisites import (
    KIND_C_COMPILER,
    KIND_CXX_COMPILER,
    MissingPrerequisiteError,
)

COMPILE_BACKENDS = ("uma", "orb")


class _DynamoProfilerNotice(logging.Filter):
    """Drop torch.compile's once-per-process notice that profiler ranges are ignored."""

    def filter(self, record: logging.LogRecord) -> bool:
        return not str(record.msg).startswith("Profiler record function")


# Two notices that torch itself prints while compiling, about torch internals
# rather than this run: FAIR-Chem's record_function ranges are ignored inside
# the compiled graph, and inductor still calls the deprecated
# torch._prims_common.check. Both are noise in run logs.
logging.getLogger("torch._dynamo.variables.ctx_manager").addFilter(_DynamoProfilerNotice())
warnings.filterwarnings(
    "ignore", message=r"`torch\._prims_common\.check` is deprecated", category=FutureWarning
)

CompileRequest = bool | Literal["auto"] | None

_BACKEND_ERROR = "--compile applies to the uma and orb backends"
_ANALYTICAL_NOTE = "[compile] --compile is ignored for the analytical Hessian."
_analytical_noted = False
_NITRO_NOTE = (
    "[compile] --compile is ignored with --precision tf32 on UMA "
    "(UMA Nitro does not use torch.compile)."
)
_nitro_noted = False


def _on_cuda(device: Any) -> bool:
    text = "auto" if device is None else str(device).strip().lower()
    if text == "auto":
        import torch

        return bool(torch.cuda.is_available())
    return text.startswith("cuda")


def find_compiler(device: Any) -> Optional[str]:
    """Path of the compiler torch.compile needs on ``device``, or ``None``.

    On CUDA, Triton builds the kernels with a C compiler ($CC, then cc, gcc,
    clang); on a CPU, Inductor builds them with a C++ compiler ($CXX, then c++,
    g++, clang++).
    """
    if _on_cuda(device):
        variable, names = "CC", ("cc", "gcc", "clang")
    else:
        variable, names = "CXX", ("c++", "g++", "clang++")
    chosen = os.environ.get(variable, "").strip()
    for name in ((chosen,) if chosen else ()) + names:
        path = shutil.which(name)
        if path:
            return path
    return None


def resolve_compile(
    requested: CompileRequest,
    *,
    backend: str,
    device: Any,
    analytical_hessian: bool,
    uma_tf32_single_worker: bool = False,
) -> bool:
    """Whether one calculator compiles its model, given the resolved request."""
    global _analytical_noted, _nitro_noted
    if not requested:
        return False
    if str(backend).strip().lower() not in COMPILE_BACKENDS:
        raise click.UsageError(_BACKEND_ERROR)
    if analytical_hessian:
        if requested is True and not _analytical_noted:
            _analytical_noted = True
            click.echo(_ANALYTICAL_NOTE, err=True)
        return False
    if uma_tf32_single_worker:
        if requested is True and not _nitro_noted:
            _nitro_noted = True
            click.echo(_NITRO_NOTE, err=True)
        return False
    cuda = _on_cuda(device)
    if find_compiler("cuda" if cuda else "cpu") is None:
        if requested == "auto" and not cuda:
            click.echo("[compile] No C++ compiler found. Continuing without torch.compile.", err=True)
            return False
        raise MissingPrerequisiteError(KIND_C_COMPILER if cuda else KIND_CXX_COMPILER)
    return True


def apply_compile_option(
    calc_cfg: MutableMapping[str, Any], cli_value: Optional[bool], *, auto: bool = False
) -> None:
    """Resolve ``calc.compile_model`` from ``--compile/--no-compile`` and the config.

    Call once the backend is known. A CLI value and a config value that are
    both given and differ are a usage error; a single given value wins.
    With neither given, an unset request resolves to False; ``auto=True`` keeps
    an internal "auto" request for supported backends instead.
    """
    config_value = calc_cfg.get("compile_model")
    if config_value is not None and not isinstance(config_value, bool):
        raise click.BadParameter(
            f"calc.compile_model must be true or false, got {config_value!r}."
        )
    if cli_value is not None and config_value is not None and bool(cli_value) != config_value:
        flag = "--compile" if cli_value else "--no-compile"
        raise click.UsageError(
            f"{flag} and calc.compile_model: {str(config_value).lower()} conflict."
        )
    value = cli_value if cli_value is not None else config_value
    supported = str(calc_cfg.get("backend") or "uma").strip().lower() in COMPILE_BACKENDS
    if value is True and not supported:
        raise click.UsageError(_BACKEND_ERROR)
    if value is None:
        value = "auto" if auto and supported else False
    calc_cfg["compile_model"] = value


def runs_compiled(calc_cfg: Mapping[str, Any]) -> bool:
    """Report compilation after applying the calculator's mode and exceptions."""
    backend = str(calc_cfg.get("backend") or "uma").strip().lower()
    if backend not in COMPILE_BACKENDS:
        return False
    if str(calc_cfg.get("hessian_calc_mode") or "").strip().lower() == "analytical":
        return False
    if (
        backend == "uma"
        and str(calc_cfg.get("uma_precision") or "").strip().lower() == "tf32"
        and int(calc_cfg.get("workers") or 1) == 1
    ):
        return False
    requested = calc_cfg.get("compile_model")
    if requested == "auto":
        return find_compiler(calc_cfg.get("ml_device")) is not None
    return requested is True


__all__ = [
    "COMPILE_BACKENDS",
    "CompileRequest",
    "apply_compile_option",
    "find_compiler",
    "resolve_compile",
    "runs_compiled",
]
