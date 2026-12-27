"""Microiteration cycle-count and vacuous-partition contracts.

The selected restart owns the serialized microiteration outcome, ordinary
optimization reports executed rather than zero-based cycle counts, and a
partition with no micro-active MM atoms records a zero-cycle micro success
without constructing an all-frozen optimizer.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12), reason="mlmm requires Python >= 3.12"
)

from mlmm.workflows._microiteration import (
    MicroiterationOutcome,
    OptimizerOutcome,
    build_aggregate,
    build_partition,
    macro_progress_due,
)


# ---------------------------------------------------------------------------
# Restart selection re-anchors the microiteration block
# ---------------------------------------------------------------------------


def _converged_micro_outcome(macro_cycles: int, micro_cycles: int) -> MicroiterationOutcome:
    macro = OptimizerOutcome(
        status="converged", executed=True, converged=True, cycles=macro_cycles
    )
    micro = OptimizerOutcome(
        status="converged", executed=True, converged=True, cycles=micro_cycles
    )
    agg = build_aggregate(macro, [micro], max_cycles=100)
    return MicroiterationOutcome(
        aggregate=agg,
        macro=macro,
        micro_attempts=(micro,),
        macro_cycles=macro_cycles,
        micro_cycles=micro_cycles,
    )


def _notconverged_micro_outcome() -> MicroiterationOutcome:
    macro = OptimizerOutcome(
        status="not_converged", executed=True, converged=False, cycles=10
    )
    agg = build_aggregate(macro, [], max_cycles=10)
    return MicroiterationOutcome(
        aggregate=agg, macro=macro, micro_attempts=(), macro_cycles=10, micro_cycles=0
    )


def test_restart_carry_serializes_selected_run_outcome():
    from mlmm.workflows.tsopt import _restart_microiteration_carry

    restart = _converged_micro_outcome(macro_cycles=4, micro_cycles=3)
    outcome = {"outcome": restart, "micro_cycles": 3}
    obj, micro_cycles = _restart_microiteration_carry(outcome)
    assert obj["aggregate"]["status"] == "converged"
    assert obj["micro_cycles"] == 3
    assert micro_cycles == 3


def test_restart_carry_ordinary_path_carries_nothing():
    from mlmm.workflows.tsopt import _restart_microiteration_carry

    # An ordinary (non-microiter) restart's outcome has no MicroiterationOutcome.
    assert _restart_microiteration_carry({"outcome": None}) == (None, None)
    assert _restart_microiteration_carry({}) == (None, None)


def test_selected_converged_restart_overrides_initial_notconverged_leaf():
    """An initial microiteration that did not converge,
    then a converging restart, must serialize the SELECTED (converged) run's
    aggregate status -- never the superseded initial not_converged leaf."""
    from mlmm.workflows.tsopt import _restart_microiteration_carry

    initial_obj = _notconverged_micro_outcome().to_result_object()
    assert initial_obj["aggregate"]["status"] == "not_converged"

    restart_outcome = {"outcome": _converged_micro_outcome(4, 1), "micro_cycles": 1}
    selected_obj, selected_micro = _restart_microiteration_carry(restart_outcome)

    # The carried block describes the converged restart, not the initial leaf.
    assert selected_obj["aggregate"]["status"] == "converged"
    assert selected_obj["aggregate"]["status"] != initial_obj["aggregate"]["status"]
    assert selected_micro == 1


# ---------------------------------------------------------------------------
# Ordinary-opt n_opt_cycles is the executed count (cur_cycle + 1)
# ---------------------------------------------------------------------------


def test_ordinary_opt_cycle_count_is_executed_not_zero_based():
    """A 1-cycle converged opt executed ONE cycle. The ordinary-opt JSON
    ``n_opt_cycles`` now uses ``optimizer_cycle_count`` (== console log ==
    tsopt), never the raw zero-based ``cur_cycle`` (which reported 0)."""
    from mlmm.core.utils import optimizer_cycle_count

    class _Opt:
        cur_cycle = 0

    class _Opt5:
        cur_cycle = 5

    assert optimizer_cycle_count(_Opt()) == 1
    assert optimizer_cycle_count(_Opt5()) == 6


def test_manual_macro_progress_uses_optimizer_print_every_cadence():
    """The opt/tsopt microiteration tables match Optimizer.run cadence."""

    assert [cycle for cycle in range(22) if macro_progress_due(cycle, 10)] == [
        0,
        10,
        20,
    ]
    assert [cycle for cycle in range(202) if macro_progress_due(cycle, 100)] == [
        0,
        100,
        200,
    ]
    with pytest.raises(ValueError, match="at least 1"):
        macro_progress_due(0, 0)


# ---------------------------------------------------------------------------
# A zero-micro-active partition uses the vacuous micro, not an
# all-frozen LBFGS (bound end-to-end in BOTH drivers)
# ---------------------------------------------------------------------------


class _FakeCore:
    _ml_backend = object()


class _FakeCalc:
    def __init__(self, *args, **kwargs):
        self.core = _FakeCore()
        self.freeze_atoms = []


class _FakeConvInfo:
    def get_convergence(self):
        # >= number of table columns so the marks list is long enough.
        return [False] * 8


class _FakeMacroOptimizer:
    """A macro optimizer that never converges (so the in-loop micro step is
    reached), with just enough surface for the microiteration driver loop."""

    def __init__(self, geom, **kwargs):
        self.geom = geom
        self.coords = []
        self.cart_coords = []
        self.steps = []
        self.cur_cycle = 0
        self.stop_requested = False
        self.is_stalled = False
        self.is_converged = False
        self.stop_reason = ""
        self.energies = [-1.0]
        self.max_forces = [0.1]
        self.rms_forces = [0.05]
        self.max_steps = [0.01]
        self.rms_steps = [0.005]

    def prepare_opt(self):
        return None

    def optimize(self):
        return np.zeros_like(self.geom.coords)

    def repropose_after_relaxation(self):
        self.steps.pop()
        return self.optimize()

    def check_convergence(self):
        return False, _FakeConvInfo()

    def convergence_marks(self, conv_info):
        return [False] * 5


class _FakeGeom:
    def __init__(self, n_atoms=2):
        self.atoms = tuple("H" for _ in range(n_atoms))
        self.atomic_numbers = [1] * n_atoms
        self._coords = np.zeros(3 * n_atoms, dtype=float)
        self.freeze_atoms = []
        self.cart_hessian = None
        self.within_partial_hessian = None
        self.energy = -1.0
        self._calc = None

    @property
    def coords(self):
        return self._coords

    @coords.setter
    def coords(self, value):
        self._coords = np.asarray(value, dtype=float)

    @property
    def cart_coords(self):
        return self._coords

    @cart_coords.setter
    def cart_coords(self, value):
        self._coords = np.asarray(value, dtype=float)

    def set_calculator(self, calc):
        self._calc = calc
        if hasattr(calc, "freeze_atoms"):
            calc.freeze_atoms = list(self.freeze_atoms)

    def as_xyz(self):
        return ""


def _no_micro_active_partition():
    """macro-active {0}, micro-active {} (atom 1 user-frozen)."""
    part = build_partition(
        2, ml=[0], link_parents=[], hess_mm=[], movable_mm=[], frozen_mm=[],
        original_freeze=[1],
    )
    assert part.has_macro_active is True
    assert part.has_micro_active is False
    return part


def _micro_active_partition():
    """macro-active {0}, micro-active {1}."""
    part = build_partition(
        2,
        ml=[0],
        link_parents=[],
        hess_mm=[1],
        movable_mm=[1],
        frozen_mm=[],
        original_freeze=[],
    )
    assert part.has_macro_active is True
    assert part.has_micro_active is True
    return part


def _install_common_fakes(monkeypatch, driver_mod, tripwire, *, stub_cache=True):
    import torch

    monkeypatch.setattr(driver_mod, "mlmm", lambda *a, **k: _FakeCalc())
    monkeypatch.setattr(driver_mod, "mlmm_mm_only", lambda *a, **k: _FakeCalc())
    monkeypatch.setattr(driver_mod, "LBFGS", tripwire)

    import mlmm.io.hessian_cache as _hc

    if stub_cache:
        monkeypatch.setattr(_hc, "load_matching", lambda *a, **k: None)
        monkeypatch.setattr(_hc, "identity_from_context", lambda *a, **k: {})

    import mlmm.workflows.freq as _freq

    monkeypatch.setattr(
        _freq, "_calc_full_hessian_torch",
        lambda *a, **k: (torch.zeros((3, 3), dtype=torch.float64), None),
    )


def test_opt_zero_micro_active_uses_vacuous_micro_not_all_frozen_lbfgs(tmp_path, monkeypatch):
    import mlmm.workflows.opt as opt_mod

    def _lbfgs_tripwire(*args, **kwargs):
        raise AssertionError(
            "no LBFGS may be built when the partition has no micro-active DOF"
        )

    _install_common_fakes(monkeypatch, opt_mod, _lbfgs_tripwire)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)

    geom = _FakeGeom(n_atoms=2)
    part = _no_micro_active_partition()

    outcome = opt_mod._run_microiter_opt(
        geom,
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 1},
        microiter_cfg={},
        out_dir_path=tmp_path,
        partition=part,
        dump=False,
    )

    assert outcome["micro_cycles"] == 0
    mi = outcome["outcome"]
    assert len(mi.micro_attempts) >= 1
    for micro in mi.micro_attempts:
        assert micro.status == "converged"
        assert micro.cycles == 0
        assert micro.stalled is False
        assert micro.stop_reason is None
    assert mi.to_result_object()["micro_cycles"] == 0


def test_opt_initial_hessian_is_resolved_after_initial_mm_relaxation(
    tmp_path, monkeypatch
) -> None:
    import torch
    import mlmm.workflows.opt as opt_mod
    import mlmm.workflows.freq as freq_mod

    class _MovingMicro:
        cur_cycle = 0
        is_converged = True
        is_stalled = False
        stop_reason = None
        calls = 0

        def __init__(self, geom, **_kwargs):
            self.geom = geom

        def run(self):
            type(self).calls += 1
            self.geom.coords = np.full_like(
                self.geom.coords, 7.0 if type(self).calls == 1 else 9.0
            )

    _install_common_fakes(monkeypatch, opt_mod, _MovingMicro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)
    hessian_coords = []
    hessian_freeze_masks = []

    def _capture_hessian(geom, *_args, **kwargs):
        hessian_coords.append(np.asarray(geom.coords, dtype=float).copy())
        hessian_freeze_masks.append(
            (
                tuple(geom.freeze_atoms),
                tuple(kwargs["calculator"].freeze_atoms),
            )
        )
        return torch.zeros((3, 3), dtype=torch.float64), None

    monkeypatch.setattr(freq_mod, "_calc_full_hessian_torch", _capture_hessian)

    partition = _micro_active_partition()
    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 1},
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=partition,
        dump=False,
    )

    assert len(hessian_coords) == 1
    np.testing.assert_allclose(hessian_coords[0], 7.0)
    assert hessian_freeze_masks == [
        (partition.macro_freeze_atoms, partition.macro_freeze_atoms)
    ]


@pytest.mark.parametrize(
    ("mismatch", "reason"),
    [
        (None, None),
        ("macro_coords", "macro coordinates differ"),
        ("system", "evaluator or potential settings differ"),
        ("atom_order", "atom composition or order differs"),
        ("potential", "evaluator or potential settings differ"),
        ("layout", "Hessian layout does not cover the ordered macro DOFs"),
    ],
)
def test_opt_irc_hessian_seed_after_mm_relaxation(
    tmp_path, monkeypatch, capsys, mismatch, reason
) -> None:
    import torch

    from mlmm.io import hessian_cache
    from mlmm.workflows import freq, opt

    geom = _FakeGeom(n_atoms=3)
    geom.atoms = ("C", "O", "H")
    geom.atomic_numbers = [6, 8, 1]
    calc_cfg = {
        "backend": "uma", "uma_precision": "fp64",
        "real_parm7": "same.parm7", "use_cmap": True,
    }
    partition = build_partition(
        3, ml=[0], link_parents=[2], hess_mm=[1],
        movable_mm=[1, 2], frozen_mm=[], original_freeze=[],
    )
    macro_dofs = [0, 1, 2, 6, 7, 8]
    events = []

    class MovingMM:
        cur_cycle = 0
        is_converged = True

        def __init__(self, geometry, **kwargs):
            self.geom = geometry

        def run(self):
            assert self.geom.freeze_atoms == list(partition.micro_freeze_atoms)
            self.geom.coords[3:6] = 0.25
            if mismatch == "macro_coords":
                self.geom.coords[0] = 0.1
            events.append("relax")

    class ObservedRFO(_FakeMacroOptimizer):
        def prepare_opt(self):
            events.append("rfo")
            torch.testing.assert_close(
                self.geom.cart_hessian,
                fresh if mismatch else irc_hessian[macro_dofs][:, macro_dofs],
            )

        def check_convergence(self):
            return True, _FakeConvInfo()

    def compute_fresh(geometry, *_args, **_kwargs):
        events.append("fresh")
        np.testing.assert_array_equal(geometry.cart_coords[3:6], 0.25)
        return fresh, None

    monkeypatch.setenv(hessian_cache.RUN_ID_ENV, "opt-irc-endpoint-test")
    _install_common_fakes(monkeypatch, opt, MovingMM, stub_cache=False)
    monkeypatch.setattr(opt, "RFOptimizer", ObservedRFO)
    monkeypatch.setattr(freq, "_calc_full_hessian_torch", compute_fresh)
    irc_hessian = torch.diag(torch.arange(1.0, 10.0, dtype=torch.float64))
    fresh = 10.0 * torch.eye(len(macro_dofs), dtype=torch.float64)
    identity = hessian_cache.identity_from_context(geom, calc_cfg, role="irc_left")
    if mismatch == "system":
        identity["evaluator"]["potential"]["real_parm7"] = str(tmp_path / "other.parm7")
    elif mismatch == "atom_order":
        identity["system"]["atoms"] = [1, 8, 6]
    elif mismatch == "potential":
        identity["evaluator"]["potential"]["use_cmap"] = False

    active_dofs = list(range(9))
    if mismatch == "layout":
        active_dofs[-1] = active_dofs[0]
    try:
        hessian_cache.store("irc_endpoint", irc_hessian, active_dofs, identity=identity)
        opt._run_microiter_opt(
            geom, _FakeCalc(), calc_cfg, {}, {}, {"max_cycles": 1}, {}, tmp_path,
            partition=partition,
        )
    finally:
        hessian_cache.discard("irc_endpoint")

    output = capsys.readouterr().out
    # The last "relax" is the full-criteria MM relaxation that precedes the
    # macro convergence recheck (D869).
    if reason is None:
        assert events == ["relax", "rfo", "relax"]
        assert output.count("Reusing IRC endpoint Hessian") == 1
        assert "Rejected IRC endpoint Hessian" not in output
    else:
        assert events == ["relax", "fresh", "rfo", "relax"]
        assert output.count(f"Rejected IRC endpoint Hessian for RFO seeding: {reason}.") == 1
        assert "Reusing IRC endpoint Hessian" not in output


def test_opt_initial_micro_failure_skips_hessian_and_macro(
    tmp_path, monkeypatch
) -> None:
    import mlmm.workflows.opt as opt_mod
    import mlmm.workflows.freq as freq_mod

    class _NonconvergedMicro:
        cur_cycle = 0
        is_converged = False
        is_stalled = False
        stop_reason = "maximum cycles reached"

        def __init__(self, _geom, **_kwargs):
            pass

        def run(self):
            return None

    _install_common_fakes(monkeypatch, opt_mod, _NonconvergedMicro)
    monkeypatch.setattr(
        freq_mod,
        "_calc_full_hessian_torch",
        lambda *a, **k: (_ for _ in ()).throw(
            AssertionError("Hessian must not run after initial micro failure")
        ),
    )
    monkeypatch.setattr(
        opt_mod,
        "RFOptimizer",
        lambda *a, **k: (_ for _ in ()).throw(
            AssertionError("macro optimizer must not be constructed")
        ),
    )

    outcome = opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 1},
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=_micro_active_partition(),
        dump=False,
    )

    assert outcome["cycles"] == 0
    assert outcome["optimizer"] is None
    assert outcome["outcome"].macro.executed is False


def test_tsopt_zero_micro_active_uses_vacuous_micro_not_all_frozen_lbfgs(tmp_path, monkeypatch):
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    def _lbfgs_tripwire(*args, **kwargs):
        raise AssertionError(
            "no LBFGS may be built when the partition has no micro-active DOF"
        )

    _install_common_fakes(monkeypatch, tsopt_mod, _lbfgs_tripwire)
    monkeypatch.setattr(
        tsopt_mod, "_calc_full_hessian_torch",
        lambda *a, **k: __import__("torch").zeros((3, 3), dtype=__import__("torch").float64),
    )
    part = _no_micro_active_partition()
    monkeypatch.setattr(tsopt_mod, "resolve_partition_from_core", lambda *a, **k: part)
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsirfo", _FakeMacroOptimizer)

    geom = _FakeGeom(n_atoms=2)

    outcome = tsopt_mod._run_microiter_tsopt(
        geom,
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 1, "dump": False},
        {},
        tmp_path,
        dump=False,
        thresh=None,
        mode="rsirfo",
        reference_mode=None,
    )

    assert outcome["micro_cycles"] == 0
    mi = outcome["outcome"]
    assert len(mi.micro_attempts) >= 1
    for micro in mi.micro_attempts:
        assert micro.status == "converged"
        assert micro.cycles == 0
        assert micro.stalled is False
        assert micro.stop_reason is None
    assert mi.to_result_object()["micro_cycles"] == 0


def _cached_hessian_entry():
    import torch

    return {"hessian": torch.eye(6, dtype=torch.float64), "active_dofs": None}


def test_opt_macro_step_reuses_the_irc_endpoint_hessian_at_the_detail_tier(tmp_path, monkeypatch):
    import mlmm.io.hessian_cache as _hc
    import mlmm.workflows.opt as opt_mod

    def _lbfgs_tripwire(*args, **kwargs):
        raise AssertionError("no LBFGS may be built when the partition has no micro-active DOF")

    _install_common_fakes(monkeypatch, opt_mod, _lbfgs_tripwire)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)
    monkeypatch.setattr(_hc, "load_matching", lambda *a, **k: _cached_hessian_entry())
    messages = []
    monkeypatch.setattr(opt_mod, "emit", lambda text="", **tags: messages.append((text, tags)))

    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 1},
        microiter_cfg={},
        out_dir_path=tmp_path,
        partition=_no_micro_active_partition(),
        dump=False,
    )

    reuse = [tags for text, tags in messages if "Reusing IRC endpoint Hessian for RFO macro" in text]
    assert reuse == [{"detail": True}]


def test_tsopt_macro_step_reuses_the_cached_ts_hessian_at_the_detail_tier(tmp_path, monkeypatch):
    import mlmm.io.hessian_cache as _hc
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    def _lbfgs_tripwire(*args, **kwargs):
        raise AssertionError("no LBFGS may be built when the partition has no micro-active DOF")

    _install_common_fakes(monkeypatch, tsopt_mod, _lbfgs_tripwire)
    part = _no_micro_active_partition()
    monkeypatch.setattr(tsopt_mod, "resolve_partition_from_core", lambda *a, **k: part)
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsirfo", _FakeMacroOptimizer)
    monkeypatch.setattr(_hc, "load_matching", lambda *a, **k: _cached_hessian_entry())
    messages = []
    monkeypatch.setattr(tsopt_mod, "emit", lambda text="", **tags: messages.append((text, tags)))

    tsopt_mod._run_microiter_tsopt(
        _FakeGeom(n_atoms=2),
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 1, "dump": False},
        {},
        tmp_path,
        dump=False,
        thresh=None,
        mode="rsirfo",
        reference_mode=None,
    )

    reuse = [tags for text, tags in messages if "Hessian for the macro TS step." in text]
    assert reuse == [{"detail": True}]


def _micro_writing_only_with_dump(converged: bool):
    """An MM micro optimizer that, like pysisyphus, writes its trajectory only with dump=True."""

    class _Micro:
        cur_cycle = 0
        is_converged = converged
        is_stalled = False
        stop_reason = None if converged else "maximum cycles reached"
        dumps: list = []

        def __init__(self, _geom, **kwargs):
            self.out_dir = Path(kwargs["out_dir"])
            type(self).dumps.append(kwargs.get("dump"))

        def run(self):
            if type(self).dumps[-1]:
                (self.out_dir / "optimization_trj.xyz").write_text(
                    "2\nmicro\nH 0 0 0\nH 0 0 1\n", encoding="utf-8"
                )

    return _Micro


class _NamedFrameGeom(_FakeGeom):
    """Returns a labelled frame from ``as_xyz`` so the trajectory files can be read back."""

    def __init__(self, n_atoms=2):
        super().__init__(n_atoms)
        self.frames = 0

    def as_xyz(self):
        self.frames += 1
        return f"2\nmacro {self.frames}\nH 0 0 0\nH 0 0 1"


def test_tsopt_dump_writes_no_micro_frames_when_macro_never_runs(tmp_path, monkeypatch):
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    micro = _micro_writing_only_with_dump(converged=False)
    _install_common_fakes(monkeypatch, tsopt_mod, micro)
    monkeypatch.setattr(
        tsopt_mod,
        "_calc_full_hessian_torch",
        lambda *a, **k: (_ for _ in ()).throw(
            AssertionError("Hessian must not run after initial micro failure")
        ),
    )
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: _micro_active_partition(),
    )
    monkeypatch.setitem(
        tsopt_mod.TSOPT_CLASS_MAP,
        "rsirfo",
        lambda *a, **k: (_ for _ in ()).throw(
            AssertionError("macro optimizer must not be constructed")
        ),
    )

    outcome = tsopt_mod._run_microiter_tsopt(
        _FakeGeom(n_atoms=2),
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 1, "dump": True},
        {"micro_max_cycles": 1},
        tmp_path,
        dump=True,
        thresh=None,
        mode="rsirfo",
        reference_mode=None,
    )

    assert outcome["cycles"] == 0
    assert outcome["optimizer"] is None
    assert outcome["outcome"].macro.executed is False
    assert micro.dumps and not any(micro.dumps)
    assert not (tmp_path / "optimization_trj.xyz").exists()
    assert not (tmp_path / "optimization_all_trj.xyz").exists()


def test_tsopt_dump_trajectories_hold_one_oniom_frame_per_macro_step(tmp_path, monkeypatch):
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    micro = _micro_writing_only_with_dump(converged=True)
    _install_common_fakes(monkeypatch, tsopt_mod, micro)
    monkeypatch.setattr(
        tsopt_mod,
        "_calc_full_hessian_torch",
        lambda *a, **k: __import__("torch").zeros(
            (3, 3), dtype=__import__("torch").float64
        ),
    )
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: _micro_active_partition(),
    )
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsirfo", _FakeMacroOptimizer)

    tsopt_mod._run_microiter_tsopt(
        _NamedFrameGeom(n_atoms=2),
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 3, "dump": True},
        {"micro_max_cycles": 1},
        tmp_path,
        dump=True,
        thresh=None,
        mode="rsirfo",
        reference_mode=None,
    )

    trj = (tmp_path / "optimization_trj.xyz").read_text(encoding="utf-8")
    assert not any(micro.dumps)
    assert "micro" not in trj
    assert trj.count("\nmacro ") >= 2
    assert (tmp_path / "optimization_all_trj.xyz").read_text(encoding="utf-8") == trj


@pytest.mark.parametrize("verify_outcome", ["converged", "continue", "macro_stop", "micro_stop"])
def test_tsopt_microiteration_flushes_verify_hessian_once(
    tmp_path, monkeypatch, capsys, verify_outcome
):
    import torch
    import mlmm.workflows.tsopt as tsopt_mod
    from pysisyphus.tsoptimizers.TSHessianOptimizer import TSHessianOptimizer

    verify_line = "[hessian] Completed FiniteDifference Hessian: 1.00 s"

    class VerifyingMacro(_FakeMacroOptimizer):
        _refresh_and_verify_exact_saddle_model = (
            TSHessianOptimizer._refresh_and_verify_exact_saddle_model
        )

        def __init__(self, geom, **kwargs):
            super().__init__(geom, **kwargs)
            self._deferred_cycle_output = []

        def _refresh_exact_saddle_model(self, gradient):
            print(verify_line)
            return gradient, np.eye(3), np.array([-1.0, 1.0, 1.0]), np.eye(3)

        def _verify_exact_vibrational_structure(self, eigvals, eigvecs):
            return True, eigvecs[:, 0], True

        def check_convergence(self):
            if self.cur_cycle == 1 and not getattr(self, "_printed_verify", False):
                self._printed_verify = True
                self._refresh_and_verify_exact_saddle_model(np.zeros(3))
                if verify_outcome == "macro_stop":
                    self.stop_requested = True
                    self.stop_reason = "test macro stop"
            converged = self.cur_cycle == 2 or (
                self.cur_cycle == 1 and verify_outcome == "converged"
            )
            return converged, _FakeConvInfo()

    class Micro(_micro_writing_only_with_dump(converged=True)):
        def run(self):
            if verify_outcome == "micro_stop" and len(self.dumps) == 3:
                self.is_converged = False
                self.stop_reason = "maximum cycles reached"

    _install_common_fakes(monkeypatch, tsopt_mod, Micro)
    monkeypatch.setattr(tsopt_mod, "_calc_full_hessian_torch", lambda *a: torch.eye(3))
    monkeypatch.setattr(
        tsopt_mod, "resolve_partition_from_core", lambda *a: _micro_active_partition()
    )
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsprfo", VerifyingMacro)

    outcome = tsopt_mod._run_microiter_tsopt(
        _FakeGeom(), {}, {}, {}, {"max_cycles": 3, "print_every": 10},
        {"micro_max_cycles": 1}, tmp_path,
    )

    printed_row = verify_outcome in {"converged", "continue"}
    assert outcome["converged"] is printed_row
    lines = capsys.readouterr().out.splitlines()
    assert lines.count(verify_line) == 1
    if printed_row:
        assert lines[lines.index(verify_line) - 1].split()[0] == "1"
    assert outcome["optimizer"]._deferred_cycle_output == []


def test_opt_dump_trajectories_hold_one_oniom_frame_per_macro_step(tmp_path, monkeypatch):
    import mlmm.workflows.opt as opt_mod

    micro = _micro_writing_only_with_dump(converged=True)
    _install_common_fakes(monkeypatch, opt_mod, micro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)

    opt_mod._run_microiter_opt(
        _NamedFrameGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 3},
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=_micro_active_partition(),
        dump=True,
    )

    trj = (tmp_path / "optimization_trj.xyz").read_text(encoding="utf-8")
    assert not any(micro.dumps)
    assert "micro" not in trj
    assert trj.count("\nmacro ") >= 2
    assert (tmp_path / "optimization_all_trj.xyz").read_text(encoding="utf-8") == trj


@pytest.mark.parametrize(("dump", "moves", "expected_frames"), [
    (True, True, 2), (True, False, 1), (False, True, 0),
])
def test_opt_cycle_limit_dumps_final_macro_and_mm_geometry(
    tmp_path, monkeypatch, dump, moves, expected_frames,
):
    import mlmm.workflows.opt as opt_mod

    class GeometryWithTrajectory(_FakeGeom):
        def as_xyz(self):
            return f"2\nONIOM\nH {self.coords[0]} 0 0\nH {self.coords[3]} 0 0"

    class Macro(_FakeMacroOptimizer):
        def optimize(self):
            step = np.zeros_like(self.geom.coords)
            if moves:
                step[0] = 0.25
            return step

    class Micro(_micro_writing_only_with_dump(converged=True)):
        def __init__(self, geom, **kwargs):
            super().__init__(geom, **kwargs)
            self.geom = geom

        def run(self):
            super().run()
            if moves:
                self.geom.coords[3] = 2 * self.geom.coords[0]

    _install_common_fakes(monkeypatch, opt_mod, Micro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", Macro)
    geom = GeometryWithTrajectory()
    outcome = opt_mod._run_microiter_opt(
        geom, _FakeCalc(), {}, {}, {}, {"max_cycles": 1}, {"micro_max_cycles": 1},
        tmp_path, partition=_micro_active_partition(), dump=dump,
    )

    assert outcome["converged"] is False
    np.testing.assert_array_equal(geom.cart_coords[[0, 3]], [0.25, 0.5] if moves else [0., 0.])
    for name in ("optimization_trj.xyz", "optimization_all_trj.xyz"):
        path = tmp_path / name
        if dump:
            trajectory = path.read_text(encoding="utf-8")
            assert trajectory.splitlines().count("2") == expected_frames
            assert trajectory.endswith(geom.as_xyz() + "\n")
        else:
            assert not path.exists()


def test_tsopt_initial_hessian_is_resolved_after_initial_mm_relaxation(
    tmp_path, monkeypatch
) -> None:
    import torch
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    class _MovingMicro:
        cur_cycle = 0
        is_converged = True
        is_stalled = False
        stop_reason = None
        calls = 0

        def __init__(self, geom, **_kwargs):
            self.geom = geom

        def run(self):
            type(self).calls += 1
            self.geom.coords = np.full_like(
                self.geom.coords, 7.0 if type(self).calls == 1 else 9.0
            )

    _install_common_fakes(monkeypatch, tsopt_mod, _MovingMicro)
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: _micro_active_partition(),
    )
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsirfo", _FakeMacroOptimizer)
    hessian_coords = []

    def _capture_hessian(geom, *_args, **_kwargs):
        hessian_coords.append(np.asarray(geom.coords, dtype=float).copy())
        return torch.zeros((3, 3), dtype=torch.float64)

    monkeypatch.setattr(tsopt_mod, "_calc_full_hessian_torch", _capture_hessian)

    tsopt_mod._run_microiter_tsopt(
        _FakeGeom(n_atoms=2),
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 1, "dump": False},
        {"micro_max_cycles": 1},
        tmp_path,
        dump=False,
        mode="rsirfo",
    )

    assert len(hessian_coords) == 1
    np.testing.assert_allclose(hessian_coords[0], 7.0)


def test_tsopt_reports_post_macro_micro_nonconvergence_before_release(
    tmp_path, monkeypatch
) -> None:
    """The MM optimizer remains available while its stop is described."""
    import torch
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    class _SecondMicroDoesNotConverge:
        calls = 0
        cur_cycle = 0
        is_stalled = False
        stop_reason = "maximum cycles reached"
        max_forces = [4.2e-4]
        max_steps = [1.1e-3]

        def __init__(self, _geom, **_kwargs):
            type(self).calls += 1
            self.is_converged = type(self).calls == 1

        def run(self):
            return None

    _install_common_fakes(monkeypatch, tsopt_mod, _SecondMicroDoesNotConverge)
    monkeypatch.setattr(
        tsopt_mod,
        "_calc_full_hessian_torch",
        lambda *a, **k: torch.zeros((3, 3), dtype=torch.float64),
    )
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: _micro_active_partition(),
    )
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsprfo", _FakeMacroOptimizer)

    outcome = tsopt_mod._run_microiter_tsopt(
        _FakeGeom(n_atoms=2),
        {},
        dict(RSIRFO_KW),
        {},
        {"max_cycles": 2, "dump": False},
        {"micro_max_cycles": 1},
        tmp_path,
        dump=False,
        mode="rsprfo",
    )

    assert outcome["converged"] is False
    assert outcome["cycles"] == 1
    assert outcome["outcome"].micro_attempts[-1].status == "not_converged"


def test_tsopt_exception_restores_entry_calculator_and_freeze_mask(
    tmp_path,
    monkeypatch,
) -> None:
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    class _ConvergedMicro:
        cur_cycle = 0
        is_converged = True
        is_stalled = False
        stop_reason = None

        def __init__(self, geom, **_kwargs):
            self.geom = geom

        def run(self):
            return None

    _install_common_fakes(monkeypatch, tsopt_mod, _ConvergedMicro)
    partition = _micro_active_partition()
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: partition,
    )

    def fail_hessian(*args, **kwargs):
        raise RuntimeError("hessian sentinel")

    monkeypatch.setattr(tsopt_mod, "_calc_full_hessian_torch", fail_hessian)
    geometry = _FakeGeom(n_atoms=2)
    entry_calculator = object()
    geometry.calculator = entry_calculator
    geometry._calc = entry_calculator

    with pytest.raises(RuntimeError, match="hessian sentinel"):
        tsopt_mod._run_microiter_tsopt(
            geometry,
            {},
            dict(RSIRFO_KW),
            {},
            {"max_cycles": 1, "dump": False},
            {"micro_max_cycles": 1},
            tmp_path,
            dump=False,
            mode="rsirfo",
        )

    assert geometry.freeze_atoms == list(partition.original_freeze)
    assert geometry._calc is entry_calculator


# ---------------------------------------------------------------------------
# The MM micro relaxation never inherits the energy-plateau stop
# ---------------------------------------------------------------------------


class _CapturingMicro:
    """Records the kwargs the driver hands to the micro LBFGS."""

    captured: List[Dict[str, Any]] = []

    cur_cycle = 0
    is_converged = True
    is_stalled = False
    stop_reason = None

    def __init__(self, _geom, **kwargs):
        type(self).captured.append(dict(kwargs))

    def run(self):
        return None


_PLATEAU_ON = {
    "energy_plateau": True,
    "energy_plateau_thresh": 1.0e-4,
    "energy_plateau_window": 50,
}


def test_opt_micro_never_inherits_the_energy_plateau_stop(tmp_path, monkeypatch):
    """A flat MM energy above the force threshold is a stalled micro, not MM
    equilibrium: stopping there ends the macro/micro alternation with the
    environment unrelaxed. `micro_max_cycles` is the only micro bound, so the
    driver must strip the plateau stop even when every incoming config sets it.
    """
    import mlmm.workflows.opt as opt_mod

    _CapturingMicro.captured = []
    _install_common_fakes(monkeypatch, opt_mod, _CapturingMicro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)

    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg=dict(_PLATEAU_ON),
        opt_cfg={"max_cycles": 1, **_PLATEAU_ON},
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=_micro_active_partition(),
        dump=False,
    )

    assert _CapturingMicro.captured, "the micro LBFGS was never constructed"
    for kwargs in _CapturingMicro.captured:
        assert kwargs["energy_plateau"] is False


def test_tsopt_micro_never_inherits_the_energy_plateau_stop(tmp_path, monkeypatch):
    """Same contract on the TS driver: a plateau stop in the micro ended the
    whole macro search early and left extra imaginary modes behind.
    """
    import torch
    import mlmm.workflows.tsopt as tsopt_mod
    from mlmm.core.defaults import RSIRFO_KW

    _CapturingMicro.captured = []
    _install_common_fakes(monkeypatch, tsopt_mod, _CapturingMicro)
    monkeypatch.setattr(
        tsopt_mod,
        "_calc_full_hessian_torch",
        lambda *a, **k: torch.zeros((3, 3), dtype=torch.float64),
    )
    monkeypatch.setattr(
        tsopt_mod,
        "resolve_partition_from_core",
        lambda *a, **k: _micro_active_partition(),
    )
    monkeypatch.setitem(tsopt_mod.TSOPT_CLASS_MAP, "rsirfo", _FakeMacroOptimizer)

    tsopt_mod._run_microiter_tsopt(
        _FakeGeom(n_atoms=2),
        {},
        {**RSIRFO_KW, **_PLATEAU_ON},
        dict(_PLATEAU_ON),
        {"max_cycles": 1, "dump": False, **_PLATEAU_ON},
        {"micro_max_cycles": 1},
        tmp_path,
        dump=False,
        thresh=None,
        mode="rsirfo",
        reference_mode=None,
    )

    assert _CapturingMicro.captured, "the micro LBFGS was never constructed"
    for kwargs in _CapturingMicro.captured:
        assert kwargs["energy_plateau"] is False


def test_opt_micro_macro_takes_the_shared_plateau_setting(tmp_path, monkeypatch):
    """The macro step IS the run's optimizer, so an opted-in plateau stop must
    reach it even though the micro step is exempt."""
    import mlmm.workflows.opt as opt_mod

    captured: List[Dict[str, Any]] = []

    class _CapturingMacro(_FakeMacroOptimizer):
        def __init__(self, geom, **kwargs):
            captured.append(dict(kwargs))
            super().__init__(geom, **kwargs)

    _CapturingMicro.captured = []
    _install_common_fakes(monkeypatch, opt_mod, _CapturingMicro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _CapturingMacro)

    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg={},
        lbfgs_cfg={},
        opt_cfg={"max_cycles": 1, **_PLATEAU_ON, "energy_plateau_window": 11},
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=_micro_active_partition(),
        dump=False,
    )

    assert captured, "the macro RFO was never constructed"
    assert captured[0]["energy_plateau"] is True
    assert captured[0]["energy_plateau_window"] == 11


_SHARED_OPT_PROBE = {
    "print_every": 7,
    "min_step_norm": 1.0e-7,
    "assert_min_step": False,
    "rms_force": 1.23e-4,
    "rms_force_only": True,
    "max_force_only": True,
    "force_only": True,
    "converge_to_geom_rms_thresh": 0.11,
    "overachieve_factor": 2.0,
    "check_eigval_structure": True,
    "line_search": False,
    "energy_plateau": True,
    "energy_plateau_thresh": 9.0e-4,
    "energy_plateau_window": 11,
}


class _CapturingMacro(_FakeMacroOptimizer):
    captured: List[Dict[str, Any]] = []

    def __init__(self, geom, **kwargs):
        type(self).captured.append(dict(kwargs))
        super().__init__(geom, **kwargs)


def _run_microiter_macro(tmp_path, monkeypatch, opt_cfg):
    import mlmm.workflows.opt as opt_mod

    _CapturingMacro.captured = []
    _CapturingMicro.captured = []
    _install_common_fakes(monkeypatch, opt_mod, _CapturingMicro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _CapturingMacro)

    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2),
        _FakeCalc(),
        calc_cfg={},
        rfo_cfg=dict(opt_mod.RFO_KW),
        lbfgs_cfg={},
        opt_cfg=opt_cfg,
        microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path,
        partition=_micro_active_partition(),
        dump=False,
    )
    assert _CapturingMacro.captured, "the macro RFO was never constructed"
    return _CapturingMacro.captured[0]


def test_microiter_macro_honours_the_whole_shared_opt_block(tmp_path, monkeypatch):
    """`--microiter` is a way to run the same optimization, not a different
    contract: every shared `opt` setting an ordinary run honours must reach the
    macro step too. Forwarding a hand-picked subset let YAML convergence
    criteria (rms_force_only, overachieve_factor, ...) go silently ignored.
    """
    from mlmm.core.defaults import OPT_BASE_KW

    kwargs = _run_microiter_macro(
        tmp_path,
        monkeypatch,
        {**OPT_BASE_KW, "max_cycles": 1, **_SHARED_OPT_PROBE},
    )

    ignored = sorted(k for k, v in _SHARED_OPT_PROBE.items() if kwargs.get(k) != v)
    assert ignored == [], f"shared opt keys not forwarded to the macro step: {ignored}"


def test_microiter_macro_preserves_numerical_defaults(tmp_path, monkeypatch):
    """Numerical defaults are unchanged; the workflow owns flatten policy."""
    import mlmm.workflows.opt as opt_mod
    from mlmm.core.defaults import OPT_BASE_KW

    kwargs = _run_microiter_macro(
        tmp_path, monkeypatch, {**OPT_BASE_KW, "max_cycles": 1}
    )

    expected = dict(opt_mod.RFO_KW)
    expected.update(
        {
            "max_cycles": 1,
            "out_dir": kwargs["out_dir"],
            "dump": False,
            "thresh": OPT_BASE_KW["thresh"],
            "flatten_enabled": False,
        }
    )
    assert kwargs == expected


def test_micro_bound_is_a_backstop_not_a_schedule():
    """The MM relaxation is held to the macro preset, so the cycle bound must
    not be what ends it. Measured on the release-smoke ML/MM TS lane under
    `baker`: 791 relaxations, median 56 cycles, three transients at
    16815/13167/10624. A 10000 bound turned those three into `not_converged`,
    and the fail-closed handling aborted the search after 45 of 791 macro steps.
    """
    from mlmm.core.defaults import MICROITER_KW

    # Aligned with the macro step: a looser micro would let the macro report a
    # stationary point while the environment still carries force and drift.
    assert MICROITER_KW["micro_thresh"] is None
    # Finite backstop with headroom over the measured worst case (16815).
    assert MICROITER_KW["micro_max_cycles"] == 100000


def test_ts_macro_honours_the_shared_opt_block(tmp_path):
    """The shared `opt` block is shared: a setting the user changed there reaches
    the TS optimizer too. Only changed values are passed, so an untouched
    configuration is byte-identical to the pre-merge construction."""
    from mlmm.core.defaults import OPT_BASE_KW, RSIRFO_KW
    from mlmm.workflows.tsopt import _build_rsirfo_kwargs

    probe = {
        "rms_force": 1.23e-4,
        "rms_force_only": True,
        "max_force_only": True,
        "force_only": True,
        "overachieve_factor": 2.0,
        "min_step_norm": 1.0e-7,
        "assert_min_step": False,
        "converge_to_geom_rms_thresh": 0.11,
        "check_eigval_structure": True,
        "line_search": False,
    }
    kwargs = _build_rsirfo_kwargs(
        dict(RSIRFO_KW), max_cycles=7, out_dir=tmp_path,
        opt_cfg={**OPT_BASE_KW, **probe},
    )
    ignored = sorted(k for k, v in probe.items() if kwargs.get(k) != v)
    assert ignored == [], f"shared opt keys not forwarded to the TS macro: {ignored}"

    # Default-identity control: an untouched `opt` block changes nothing.
    with_opt = _build_rsirfo_kwargs(
        dict(RSIRFO_KW), max_cycles=7, out_dir=tmp_path, opt_cfg=dict(OPT_BASE_KW)
    )
    without = _build_rsirfo_kwargs(dict(RSIRFO_KW), max_cycles=7, out_dir=tmp_path)
    assert with_opt == without


def test_micro_stop_description_names_the_bound_the_user_can_raise():
    """The micro runs with its stdout redirected, so `status=not_converged` was
    all the caller could report. The description must distinguish running out of
    cycles from stalling, and name the setting that bounds it."""
    from mlmm.workflows._microiteration import OptimizerOutcome, describe_micro_stop

    class _Opt:
        max_forces = [4.2e-4]
        max_steps = [1.1e-3]

    capped = OptimizerOutcome(
        status="not_converged", executed=True, converged=False,
        cycles=10000, max_cycles=10000,
    )
    text = describe_micro_stop(capped, _Opt())
    assert "10000/10000 cycles" in text
    assert "micro_max_cycles" in text
    assert "max|F|=4.200e-04" in text and "max|step|=1.100e-03" in text

    short = OptimizerOutcome(
        status="not_converged", executed=True, converged=False,
        cycles=12, max_cycles=10000,
    )
    assert "micro_max_cycles" not in describe_micro_stop(short)
    assert "12/10000 cycles" in describe_micro_stop(short)


@pytest.mark.parametrize("flatten_enabled", [False, True])
def test_macro_flatten_policy_wins_after_shared_opt_merge(
    tmp_path, monkeypatch, flatten_enabled
):
    import mlmm.workflows.opt as opt_mod

    def no_micro(*args, **kwargs):
        raise AssertionError("this control has no micro-active atoms")

    _install_common_fakes(monkeypatch, opt_mod, no_micro)
    captured = []

    class CapturingMacro(_FakeMacroOptimizer):
        def __init__(self, geometry, **kwargs):
            captured.append(kwargs)
            super().__init__(geometry, **kwargs)

    monkeypatch.setattr(opt_mod, "RFOptimizer", CapturingMacro)
    opt_mod._run_microiter_opt(
        _FakeGeom(n_atoms=2), _FakeCalc(), calc_cfg={},
        rfo_cfg={"flatten_enabled": not flatten_enabled}, lbfgs_cfg={},
        opt_cfg={"max_cycles": 1, "flatten_enabled": not flatten_enabled},
        microiter_cfg={}, out_dir_path=tmp_path,
        partition=_no_micro_active_partition(), dump=False,
        flatten_enabled=flatten_enabled,
    )
    assert len(captured) == 1
    assert captured[0]["flatten_enabled"] is flatten_enabled


def test_late_micro_nonconvergence_retains_diagnostic_and_state(tmp_path, monkeypatch, capsys):
    import mlmm.workflows.opt as opt_mod

    class InitialSuccessThenExhaustedMicro:
        calls = 0
        cur_cycle = 0
        is_stalled = False

        def __init__(self, geometry, **kwargs):
            self.is_converged = False
            self.stop_reason = ""
            self.max_forces = [1e-2]
            self.max_steps = [1e-2]

        def run(self):
            type(self).calls += 1
            self.is_converged = type(self).calls == 1
            self.stop_reason = "" if self.is_converged else "maximum cycles reached"

    _install_common_fakes(monkeypatch, opt_mod, InitialSuccessThenExhaustedMicro)
    monkeypatch.setattr(opt_mod, "RFOptimizer", _FakeMacroOptimizer)
    geometry = _FakeGeom(n_atoms=2)
    base_calc = _FakeCalc()
    partition = _micro_active_partition()
    outcome = opt_mod._run_microiter_opt(
        geometry, base_calc, calc_cfg={}, rfo_cfg={}, lbfgs_cfg={},
        opt_cfg={"max_cycles": 1}, microiter_cfg={"micro_max_cycles": 1},
        out_dir_path=tmp_path, partition=partition, dump=False,
    )
    assert InitialSuccessThenExhaustedMicro.calls == 2
    assert outcome["converged"] is False
    assert outcome["cycles"] == 1
    attempts = outcome["outcome"].micro_attempts
    assert len(attempts) == 2
    assert attempts[0].converged is True
    assert attempts[1].converged is False
    assert attempts[1].stop_reason == "maximum cycles reached"
    assert outcome["outcome"].aggregate.converged is False
    assert geometry.freeze_atoms == list(partition.original_freeze)
    assert geometry._calc is base_calc
    assert "max|F|=1.000e-02" in capsys.readouterr().out


@pytest.mark.parametrize("driver", ["opt", "tsopt"])
def test_microiteration_rows_mark_only_the_criteria_the_preset_checks(
    tmp_path, monkeypatch, driver
):
    """The macro rows take their marks from the optimizer's checked-criteria mask."""
    import importlib

    from pysisyphus.TablePrinter import TablePrinter

    module = importlib.import_module(f"mlmm.workflows.{driver}")
    rows: list = []

    class RecordingTable(TablePrinter):
        def print_row(self, args, marks=None, **kwargs):
            rows.append(list(marks))
            return super().print_row(args, marks=marks, **kwargs)

    class CheckedMacro(_FakeMacroOptimizer):
        def convergence_marks(self, conv_info):
            # energy, max(|force|), rms(force), max(|step|), rms(step)
            return [False, True, False, False, False]

    micro = _micro_writing_only_with_dump(converged=True)
    _install_common_fakes(monkeypatch, module, micro)
    monkeypatch.setattr(module, "TablePrinter", RecordingTable)
    if driver == "opt":
        monkeypatch.setattr(module, "RFOptimizer", CheckedMacro)
        module._run_microiter_opt(
            _FakeGeom(n_atoms=2), _FakeCalc(), calc_cfg={}, rfo_cfg={}, lbfgs_cfg={},
            opt_cfg={"max_cycles": 2}, microiter_cfg={"micro_max_cycles": 1},
            out_dir_path=tmp_path, partition=_micro_active_partition(), dump=False,
        )
    else:
        from mlmm.core.defaults import RSIRFO_KW

        monkeypatch.setattr(
            module, "_calc_full_hessian_torch",
            lambda *a, **k: __import__("torch").zeros((3, 3), dtype=__import__("torch").float64),
        )
        monkeypatch.setattr(
            module, "resolve_partition_from_core", lambda *a, **k: _micro_active_partition()
        )
        monkeypatch.setitem(module.TSOPT_CLASS_MAP, "rsirfo", CheckedMacro)
        module._run_microiter_tsopt(
            _FakeGeom(n_atoms=2), {}, dict(RSIRFO_KW), {}, {"max_cycles": 2},
            {"micro_max_cycles": 1}, tmp_path, dump=False, thresh=None, mode="rsirfo",
            reference_mode=None,
        )

    # cycle, Δ(energy), max(|force|), rms(force), max(|step|), rms(step), micro, s/cycle
    assert rows
    assert all(marks == [False, False, True, False, False, False, False, False] for marks in rows)


@pytest.mark.parametrize(
    "driver, plateau_candidate",
    [("opt", False), ("tsopt", False), ("tsopt", True)],
    ids=["endpoint", "ts-baker", "ts-plateau"],
)
@pytest.mark.parametrize("recheck_passes", [True, False])
def test_micro_relaxes_with_all_criteria_then_rechecks_final_relaxation(
    tmp_path, monkeypatch, driver, plateau_candidate, recheck_passes,
):
    import torch
    from pysisyphus.Geometry import Geometry
    from pysisyphus.optimizers.LBFGS import LBFGS
    from mlmm.workflows import freq, opt, tsopt

    driver_mod = opt if driver == "opt" else tsopt
    attempts = []
    rechecked = []

    class Calc(_FakeCalc):
        def get_forces(self, atoms, coords):
            return {"energy": 0.0, "forces": np.zeros_like(coords)}

        get_energy = get_forces

    class Micro(LBFGS):
        # Use the real L-BFGS run loop with a deterministic proposal sequence
        # exposing distinct force, step, and Baker energy stopping cycles.
        def optimize(self):
            samples = (
                (1.0e-5, 4.0e-4, 1.0e-2),
                (2.0e-5, 1.0e-4, 1.0e-2),
                (2.0e-5, 1.0e-4, 1.0e-4),
            )
            energy, force, step = samples[self.cur_cycle]
            self.energies.append(energy)
            self.forces.append(np.array([0., 0., 0., force, 0., 0.]))
            return np.array([0., 0., 0., step, 0., 0.])

        def run(self):
            super().run()
            attempts.append((self.force_only, self.cur_cycle + 1))

    class Macro(_FakeMacroOptimizer):
        has_rechecked = False
        energy_plateau = plateau_candidate

        def energy_plateau_candidate(self, conv_info):
            return 0.0 if self.cur_cycle == 0 else None

        def check_convergence(self):
            if self.has_rechecked:
                if plateau_candidate:
                    assert not self.defer_terminal_saddle_validation
                    self.is_stalled = self.stop_requested = recheck_passes
                    self.stopped_on_energy_plateau = recheck_passes
                    return False, _FakeConvInfo()
                return recheck_passes, _FakeConvInfo()
            return self.cur_cycle == 0 and not plateau_candidate, _FakeConvInfo()

        def optimize(self):
            self.has_rechecked = False
            return np.array([0.02, 0., 0., 0., 0., 0.])

        def repropose_after_relaxation(self):
            step = super().repropose_after_relaxation()
            self.has_rechecked = True
            rechecked.append(self.geom.cart_coords.copy())
            return step

    geom = Geometry(["H", "H"], np.array([0., 0., 0., 2., 0., 0.]), coord_type="cart")
    partition = _micro_active_partition()
    _install_common_fakes(monkeypatch, driver_mod, Micro)
    monkeypatch.setattr(driver_mod, "mlmm", Calc)
    monkeypatch.setattr(driver_mod, "mlmm_mm_only", Calc)
    monkeypatch.setattr(
        freq, "_calc_full_hessian_torch", lambda *a, **k: (torch.eye(6), None),
    )
    opt_cfg = {"max_cycles": 2, "thresh": "baker"}
    micro_cfg = {"micro_max_cycles": 3}
    if driver == "opt":
        monkeypatch.setattr(opt, "RFOptimizer", Macro)
        result = opt._run_microiter_opt(
            geom, Calc(), {}, {}, {}, opt_cfg, micro_cfg, tmp_path,
            partition=partition, dump=False,
        )
    else:
        monkeypatch.setattr(tsopt, "_calc_full_hessian_torch", lambda *a: torch.eye(6))
        monkeypatch.setattr(tsopt, "resolve_partition_from_core", lambda *a: partition)
        monkeypatch.setitem(tsopt.TSOPT_CLASS_MAP, "rsprfo", Macro)
        result = tsopt._run_microiter_tsopt(
            geom, {}, {}, {}, opt_cfg, micro_cfg, tmp_path,
        )

    assert len(rechecked) == 1
    assert rechecked[0][3] == pytest.approx(2.04)
    assert result["converged"] is (recheck_passes and not plateau_candidate)
    assert result["is_stalled"] is (recheck_passes and plateau_candidate)
    assert result["cycles"] == (1 if recheck_passes else 2)
    expected = [(False, 3), (False, 3)]
    if not recheck_passes:
        expected += [(False, 3), (False, 3)]
    assert attempts == expected
    assert result["micro_cycles"] == sum(count for _, count in expected)
    assert [leaf.cycles for leaf in result["outcome"].micro_attempts] == [
        count for _, count in expected
    ]


@pytest.mark.parametrize("driver", ["opt", "tsopt"])
def test_terminal_candidate_reuses_identical_zero_step_mm_relaxation(
    tmp_path, monkeypatch, driver,
):
    import torch
    from pysisyphus.Geometry import Geometry
    from pysisyphus.optimizers.LBFGS import LBFGS
    from mlmm.workflows import freq, opt, tsopt

    driver_mod = opt if driver == "opt" else tsopt
    points = []

    class Calc(_FakeCalc):
        def get_forces(self, atoms, coords):
            return {"energy": 0.0, "forces": np.zeros_like(coords)}

        get_energy = get_forces

    class MM(Calc):
        def get_forces(self, atoms, coords):
            points.append(coords.copy())
            return super().get_forces(atoms, coords)

    class Macro(_FakeMacroOptimizer):
        def check_convergence(self):
            return True, _FakeConvInfo()

        def optimize(self):
            return np.zeros(6)

        def repropose_after_relaxation(self):
            assert not getattr(self, "defer_terminal_saddle_validation", False)
            return np.zeros(6)

    coords = np.array([0., 0., 0., 2., 0., 0.])
    geom = Geometry(["H", "H"], coords.copy(), coord_type="cart")
    partition = _micro_active_partition()
    _install_common_fakes(monkeypatch, driver_mod, LBFGS)
    monkeypatch.setattr(driver_mod, "mlmm", Calc)
    monkeypatch.setattr(driver_mod, "mlmm_mm_only", MM)
    monkeypatch.setattr(
        freq, "_calc_full_hessian_torch", lambda *a, **k: (torch.eye(6), None),
    )
    opt_cfg = {"max_cycles": 2, "thresh": "gau"}
    micro_cfg = {"micro_max_cycles": 3, "micro_thresh": "gau"}
    if driver == "opt":
        monkeypatch.setattr(opt, "RFOptimizer", Macro)
        result = opt._run_microiter_opt(
            geom, Calc(), {}, {}, {}, opt_cfg, micro_cfg, tmp_path,
            partition=partition, dump=False,
        )
    else:
        monkeypatch.setattr(tsopt, "_calc_full_hessian_torch", lambda *a: torch.eye(6))
        monkeypatch.setattr(tsopt, "resolve_partition_from_core", lambda *a: partition)
        monkeypatch.setitem(tsopt.TSOPT_CLASS_MAP, "rsprfo", Macro)
        result = tsopt._run_microiter_tsopt(geom, {}, {}, {}, opt_cfg, micro_cfg, tmp_path)

    assert result["converged"] is True
    assert result["cycles"] == 1
    np.testing.assert_array_equal(geom.cart_coords, coords)
    for point in points:
        np.testing.assert_array_equal(point, coords)
    assert len(points) == result["micro_cycles"] == 1
