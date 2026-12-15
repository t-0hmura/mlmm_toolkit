"""MLIP weights read from shared directories named by ``MLMM_MODEL_DIR``.

``MLMM_MODEL_DIR`` lists one or more directories, separated by ``os.pathsep``.
For a model of backend ``<backend>`` (``uma``, ``orb``, ``mace`` or ``aimnet2``)
each directory is searched for ``<dir>/<backend>/<file>`` and then
``<dir>/<file>``, where ``<file>`` is the file name the backend's package
downloads (the last part of its download URL). The first file found is loaded
in place of the download; when none is found, the package downloads as before.
"""

from __future__ import annotations

import os
import warnings
from pathlib import Path, PurePosixPath
from types import MappingProxyType
from typing import Mapping, Optional
from urllib.parse import urlparse

MODEL_DIR_ENV = "MLMM_MODEL_DIR"

# The two tables below hold upstream file names, because mace-torch and aimnet
# have no public lookup from a model name to its file. When upstream renames a
# file, refresh the table from mace/calculators/foundations_models.py or
# aimnet/calculators/model_registry.yaml; until then the model is downloaded.

# Upstream file names for the MACE models mlmm names, keyed by
# (factory, model argument).
MACE_WEIGHT_FILES: Mapping[tuple[str, str], str] = MappingProxyType(
    {
        ("mace_omol", "extra_large"): "MACE-omol-0-extra-large-1024.model",
        ("mace_polar", "polar-1-s"): "MACE-POLAR-1-S.model",
        ("mace_polar", "polar-1-m"): "MACE-POLAR-1-M.model",
        ("mace_polar", "polar-1-l"): "MACE-POLAR-1-L.model",
        ("mace_off", "small"): "MACE-OFF23_small.model",
        ("mace_off", "medium"): "MACE-OFF23_medium.model",
        ("mace_off", "large"): "MACE-OFF23_large.model",
    }
)

# Upstream file names of the AIMNet2 models mlmm documents (ensemble member 0,
# which AIMNet2Calculator loads by default), keyed by model name.
AIMNET2_WEIGHT_FILES: Mapping[str, str] = MappingProxyType(
    {
        "aimnet2": "aimnet2_wb97m_d3_0.pt",
        "aimnet2-2025": "aimnet2_2025_b973c_d3_0.pt",
        "aimnet2-nse": "aimnet2nse_wb97m_0.pt",
        "aimnet2-pd": "aimnet2-pd_0.pt",
    }
)


def model_dir_roots() -> tuple[Path, ...]:
    """The existing directories listed in ``MLMM_MODEL_DIR``, in order.

    Empty entries are skipped. An entry that is not a directory is skipped
    with a warning, so a mistyped path does not silently fall back to a
    download.
    """
    roots = []
    for entry in os.environ.get(MODEL_DIR_ENV, "").split(os.pathsep):
        entry = entry.strip()
        if not entry:
            continue
        root = Path(entry).expanduser().absolute()
        if root.is_dir():
            roots.append(root)
        else:
            warnings.warn(
                f"{MODEL_DIR_ENV} lists {entry!r}, which is not a directory; it is skipped.",
                UserWarning,
                stacklevel=2,
            )
    return tuple(roots)


def find_local_weights(backend: str, filename: Optional[str]) -> Optional[Path]:
    """The first ``<dir>/<backend>/<file>`` or ``<dir>/<file>`` that is a file.

    Only the base name of ``filename`` is used. Returns None when
    ``MLMM_MODEL_DIR`` is unset or names no such file.
    """
    if not filename:
        return None
    name = PurePosixPath(filename).name
    if name != filename:
        return None
    for root in model_dir_roots():
        for candidate in (root / backend / name, root / name):
            if candidate.is_file():
                return candidate
    return None


def weights_file_from_url(url: object) -> Optional[str]:
    """The file name at the end of a download URL, without query or fragment."""
    if not isinstance(url, str) or not url:
        return None
    return PurePosixPath(urlparse(url).path).name or None


def use_local_weights(backend: str, filename: Optional[str]) -> Optional[Path]:
    """:func:`find_local_weights`, saying on the console which source is used.

    With ``MLMM_MODEL_DIR`` set, a file it does not hold is reported too, so
    a download on an offline node is not a surprise.
    """
    from mlmm.core.output import emit

    path = find_local_weights(backend, filename)
    if path is not None:
        emit(f"[backend] Using local weights: {path}", narrative=True, raw_path=True)
    elif filename and os.environ.get(MODEL_DIR_ENV, "").strip():
        emit(
            f"[backend] {filename} is not in {MODEL_DIR_ENV}; "
            "the backend loads its own download.",
            narrative=True,
        )
    return path
