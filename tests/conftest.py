"""Shared fixtures for mlmm tests."""

import sys

import pytest

REQUIRES_PY312 = pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="mlmm requires Python >= 3.12",
)


@pytest.fixture(autouse=True)
def _no_shared_model_dir(monkeypatch):
    """Keep a site-wide ``MLMM_MODEL_DIR`` from routing stubbed backends to real files."""
    monkeypatch.delenv("MLMM_MODEL_DIR", raising=False)


@pytest.fixture(autouse=True)
def _reset_allow_charge_mult_mismatch():
    """Reset the process-global ``--allow-charge-mult-mismatch`` toggle before each test.

    The flag is applied as a process-global side effect via an eager CLI callback (like
    ``--deterministic``). The bool-compat CLI tests invoke many commands with that option's
    negative/value forms, which fires the callback and leaves the global set; without this reset
    it would leak into later tests (e.g. ``validate_charge_spin``)."""
    from mlmm.core.utils import set_allow_charge_mult_mismatch

    set_allow_charge_mult_mismatch(False)
    yield


@pytest.fixture(autouse=True)
def _reset_output_state(monkeypatch):
    """Undo what one CLI test leaves for the next: ``--convert-files`` and the base of shown paths."""
    from mlmm.core import utils

    utils.set_convert_file_enabled(True)
    monkeypatch.setattr(utils, "_base_dir", None)
    yield
    utils.set_convert_file_enabled(True)
