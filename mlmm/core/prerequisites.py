"""Guidance for system prerequisites that pip and conda do not install.

UMA on a GPU, and UMA and ORB with ``--compile``, compile code at run time for speed (a C
compiler on a GPU, a C++ compiler on a CPU). When one is missing, torch or Triton stops with an
error that does not say what to install. This module recognizes those errors and returns
one fixed message: what is missing, how to install it, and the docs page. It only
describes the failure; it never retries, falls back, or changes an exit status.
"""

from __future__ import annotations

import re
from typing import Iterator, Optional

import click

KIND_C_COMPILER = "c-compiler"
KIND_CXX_COMPILER = "cxx-compiler"
KIND_CUDA = "cuda-toolkit"

DOCS_URL = "https://t-0hmura.github.io/mlmm_toolkit/installation.html#system-prerequisites"

# Messages of the third-party errors: Triton (GPU) and Inductor (CPU).
_PATTERNS = (
    (KIND_C_COMPILER, re.compile(r"Failed to find C compiler")),
    (KIND_CXX_COMPILER, re.compile(r"No working C\+\+ compiler found|InvalidCxxCompiler")),
    # Triton builds its launcher with gcc and sends gcc's stderr (for example a missing cuda.h) to the
    # terminal, so the exception names only the failed command and its source file.
    (KIND_CUDA, re.compile(r"cuda\.h: No such file or directory|Cannot find ptxas|ptxas.*(?:not found|No such file or directory)"
                           r"|CalledProcessError: Command '\[.*?(?:cuda_utils|__triton_launcher)\.c'", re.IGNORECASE)),
)

_ORIGINAL_ERROR_MAX = 300

_MESSAGES = {
    KIND_C_COMPILER: (
        "Missing system prerequisite: C compiler (gcc).\n"
        "  UMA on a GPU, and ORB with --compile, compile code at run time for speed through PyTorch (Triton), and no C compiler was found.\n"
        "  Load gcc and CUDA from the system (for example, with module load), or install both with conda and reactivate the environment:\n"
        "    conda install -c conda-forge cuda-nvcc\n"
        "  Then run the command again."
    ),
    KIND_CXX_COMPILER: (
        "Missing system prerequisite: C++ compiler (g++).\n"
        "  With --compile, UMA and ORB compile CPU kernels at run time for speed through PyTorch (Inductor), and no C++ compiler was found.\n"
        "  Load g++ from the system (for example, with module load), or install it with conda and reactivate the environment:\n"
        "    conda install -c conda-forge cuda-nvcc\n"
        "  Then run the command again."
    ),
    KIND_CUDA: (
        "Missing system prerequisite: CUDA build tools.\n"
        "  CUDA kernel compilation needs CUDA headers and ptxas.\n"
        "  Load gcc and CUDA from the system (for example, with module load), or install both with conda and reactivate the environment:\n"
        "    conda install -c conda-forge cuda-nvcc\n"
        "  Then run the command again."
    ),
}


_BRIEF = {
    KIND_C_COMPILER: "Load gcc and CUDA (for example, with module load) or install cuda-nvcc with conda",
    KIND_CXX_COMPILER: "Load g++ (for example, with module load) or install cuda-nvcc with conda",
    KIND_CUDA: "Load gcc and CUDA (for example, with module load) or install cuda-nvcc with conda",
}


class MissingPrerequisiteError(RuntimeError):
    """A system prerequisite is missing. Its text is the one-line form, because commands such as ``all``
    print a skipped figure's error inline; the command that stops on it prints :func:`guidance`."""

    def __init__(self, kind: str, original: str = "") -> None:
        self.kind = kind
        self.original = original
        super().__init__(brief(kind, original))

    def __reduce__(self):
        return (type(self), (self.kind, self.original))


def _one_line(text: str) -> str:
    text = " ".join(text.split())
    return text if len(text) <= _ORIGINAL_ERROR_MAX else text[: _ORIGINAL_ERROR_MAX - 3] + "..."


def guidance(kind: str, original: str = "") -> str:
    """The fixed message for ``kind``, then the docs page and the original error line."""
    lines = [_MESSAGES[kind], f"  Details: {DOCS_URL}"]
    if original.strip():
        lines.append(f"  Original error: {_one_line(original)}")
    return "\n".join(lines)


def brief(kind: str, original: str = "") -> str:
    """The message of ``kind`` on one line: what is missing, the docs page, and the original error."""
    text = f"{_MESSAGES[kind].split(chr(10), 1)[0]} {_BRIEF[kind]}: {DOCS_URL}"
    return f"{text} ({_one_line(original)})" if original.strip() else text


def _chain(exc: BaseException) -> Iterator[BaseException]:
    seen = set()
    while exc is not None and id(exc) not in seen:
        seen.add(id(exc))
        yield exc
        following = exc.__cause__
        if following is None and not exc.__suppress_context__:
            following = exc.__context__
        exc = following


def prerequisite_message(exc: BaseException) -> Optional[str]:
    """The guidance for a known missing-prerequisite failure, or ``None`` for any other error
    (and for one whose guidance an inner handler has already printed). The original error line
    quotes the innermost matching error, which is the one torch or Triton raised."""
    found = None
    for err in _chain(exc):
        if getattr(err, "prerequisite_reported", False):
            return None
        if isinstance(err, MissingPrerequisiteError):
            return guidance(err.kind, err.original)
        text = f"{type(err).__name__}: {err}"
        for kind, pattern in _PATTERNS:
            if pattern.search(text):
                found = guidance(kind, text.splitlines()[0])
                break
    return found


def exit_if_missing_prerequisite(exc: BaseException) -> None:
    """Print the guidance and exit with status 1 for a known missing prerequisite; else return."""
    message = prerequisite_message(exc)
    if message is None:
        return
    click.echo(message, err=True)
    stop = SystemExit(1)
    stop.prerequisite_reported = True  # a handler that wraps this exit must not print the guidance again
    raise stop
