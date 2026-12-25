"""Hide a dependency log message below ``-v 3``.

FAIR-Chem logs ``Running (<commit>) with inference settings: ...`` on the root
logger each time a UMA predict unit initializes. It is kept at ``-v 3``; no other
record is dropped.
"""

from __future__ import annotations

import logging
import re
import sys

_FAIRCHEM_SETTINGS_RE = re.compile(r"^Running \(.*\) with inference settings: ")


def cli_verbose_level() -> int:
    """Return the CLI ``-v`` level, or 0 when it was never set in this process.

    The level lives in ``mlmm.core.utils``, which imports torch. It is read
    from ``sys.modules`` so that a process which never imports it does not
    pay for that import.
    """
    utils = sys.modules.get("mlmm.core.utils")
    return utils.verbose_level() if utils is not None else 0


class FairchemInferenceSettingsFilter(logging.Filter):
    """Drop FAIR-Chem's inference-settings record below ``-v 3``."""

    def filter(self, record: logging.LogRecord) -> bool:
        if cli_verbose_level() >= 3:
            return True
        return not (
            record.name == "root"
            and _FAIRCHEM_SETTINGS_RE.match(record.getMessage())
        )


_FAIRCHEM_FILTER = FairchemInferenceSettingsFilter()


def install_fairchem_log_filter() -> None:
    """Attach the FAIR-Chem filter to the root logger. Idempotent."""
    root = logging.getLogger()
    if _FAIRCHEM_FILTER not in root.filters:
        root.addFilter(_FAIRCHEM_FILTER)
