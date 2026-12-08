"""Opt-in counters for the EulerPC predictor and corrector.

Set ``PYSIS_IRC_PROFILE=1`` to print one ``[irc-prof]`` line per IRC step
with, for the predictor (``pred``) and the corrector (``corr``), the
microsteps, the Hessian-vector products (``passes``), the integrations done
by the opt-in Krylov path (``krylov``) and those it handed back to the exact
loop (``fallbacks``), the wall time, and the
synchronized time of the host-to-device copy (``h2d``), the product (``mv``)
and the device-to-host copy (``d2h``) of the exact loops. Unset, every hook
is a no-op and nothing is synchronized.
"""

import os
import time

import torch

ENABLED = os.environ.get("PYSIS_IRC_PROFILE", "").strip().lower() not in (
    "",
    "0",
    "false",
    "no",
)

_PARTS = ("pred", "corr")
_TIMERS = ("h2d", "mv", "d2h", "wall")


def _zero():
    stats = {}
    for part in _PARTS:
        stats[part] = dict.fromkeys(("microsteps", "passes", "krylov", "fallbacks"), 0)
        stats[part].update(dict.fromkeys(_TIMERS, 0.0))
    stats["corr"]["levels"] = 0
    return stats


STATS = _zero()


def _sync(device):
    if device is not None and getattr(device, "type", None) == "cuda":
        torch.cuda.synchronize(device)


class timed:
    """Synchronized timer around one piece of a microstep."""

    __slots__ = ("part", "key", "device", "passes", "t0")

    def __init__(self, part, key, device, passes=0):
        self.part = part
        self.key = key
        self.device = device
        self.passes = passes

    def __enter__(self):
        if ENABLED:
            _sync(self.device)
            self.t0 = time.perf_counter()
        return self

    def __exit__(self, *exc):
        if ENABLED:
            _sync(self.device)
            STATS[self.part][self.key] += time.perf_counter() - self.t0
            STATS[self.part]["passes"] += self.passes
        return False


def count(part, key, n=1):
    if ENABLED:
        STATS[part][key] += n


def add_wall(part, seconds):
    if ENABLED:
        STATS[part]["wall"] += seconds


def report(cycle, direction):
    """Print and reset the counters of one IRC step."""
    global STATS
    if not ENABLED:
        return
    fields = [f"direction={direction}", f"cycle={cycle}"]
    for part in _PARTS:
        for key, value in STATS[part].items():
            if isinstance(value, float):
                fields.append(f"{part}_{key}_s={value:.4f}")
            else:
                fields.append(f"{part}_{key}={value}")
    print("[irc-prof] " + " ".join(fields), flush=True)
    STATS = _zero()
