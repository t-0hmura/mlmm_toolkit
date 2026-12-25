"""The dependency log filters drop only their messages, below -v 3."""

from __future__ import annotations

import logging
import sys

import pytest

from mlmm.core import log_filters, utils

_FAIRCHEM_MSG = (
    "Running (unknown commit) with inference settings: "
    "InferenceSettings(tf32=False, activation_checkpointing=False, merge_mole=True)"
)


def _record(name: str, msg: str, level: int = logging.WARNING) -> logging.LogRecord:
    return logging.LogRecord(name, level, __file__, 1, msg, None, None)


@pytest.mark.parametrize("level", [0, 1, 2])
def test_filter_drops_exactly_its_message_by_default(monkeypatch, level):
    monkeypatch.setattr(utils, "_VERBOSE_LEVEL", level)
    fairchem = log_filters.FairchemInferenceSettingsFilter()

    assert not fairchem.filter(_record("root", _FAIRCHEM_MSG))
    assert not fairchem.filter(
        _record("root", "Running (3f2a9c1) with inference settings: InferenceSettings()")
    )
    # Anything else passes.
    assert fairchem.filter(_record("root", "Running the model"))
    assert fairchem.filter(_record("fairchem.core", _FAIRCHEM_MSG))
    assert fairchem.filter(_record("root", "x " + _FAIRCHEM_MSG))


def test_level_reads_zero_without_mlmm_core_utils(monkeypatch):
    monkeypatch.setattr(utils, "_VERBOSE_LEVEL", 3)
    assert log_filters.cli_verbose_level() == 3
    monkeypatch.delitem(sys.modules, "mlmm.core.utils")
    assert log_filters.cli_verbose_level() == 0
    assert not log_filters.FairchemInferenceSettingsFilter().filter(_record("root", _FAIRCHEM_MSG))


def test_filter_keeps_its_message_at_level_three(monkeypatch):
    monkeypatch.setattr(utils, "_VERBOSE_LEVEL", 3)
    assert log_filters.FairchemInferenceSettingsFilter().filter(_record("root", _FAIRCHEM_MSG))


@pytest.fixture
def root():
    logger = logging.getLogger()
    had = log_filters._FAIRCHEM_FILTER in logger.filters
    log_filters.install_fairchem_log_filter()
    log_filters.install_fairchem_log_filter()
    yield logger
    if not had:
        logger.removeFilter(log_filters._FAIRCHEM_FILTER)


def test_install_is_idempotent(root):
    assert root.filters.count(log_filters._FAIRCHEM_FILTER) == 1


@pytest.mark.parametrize("level", [2, 3])
def test_installed_filter_on_the_root_logger(root, monkeypatch, caplog, level):
    monkeypatch.setattr(utils, "_VERBOSE_LEVEL", level)

    caplog.set_level(logging.WARNING)
    # FAIR-Chem calls logging.warning() on the root logger.
    logging.warning(_FAIRCHEM_MSG)
    logging.warning("unrelated root warning")

    messages = [r.getMessage() for r in caplog.records]
    assert "unrelated root warning" in messages
    assert (_FAIRCHEM_MSG in messages) is (level >= 3)


def test_cli_start_installs_the_filter(root):
    from click.testing import CliRunner

    from mlmm.cli import cli

    root.removeFilter(log_filters._FAIRCHEM_FILTER)
    result = CliRunner().invoke(cli, ["opt", "--help"])

    assert result.exit_code == 0, result.output
    assert log_filters._FAIRCHEM_FILTER in root.filters
