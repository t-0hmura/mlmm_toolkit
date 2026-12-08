"""Shared calculator evaluation helpers."""

from __future__ import annotations

import math
from typing import Any, Dict, Optional

import torch

from mlmm.backends.mlmm_calc import mlmm


def calc_energy(
    geom,
    calc_kwargs: Optional[Dict[str, Any]],
    calc: Optional[Any] = None,
) -> float:
    """Compute the ONIOM energy (Hartree) for ``geom``.

    Parameters
    ----------
    geom:
        Pysisyphus ``Geometry`` instance carrying ``atoms`` and Cartesian
        ``cart_coords``.
    calc_kwargs:
        Keyword arguments for constructing a fresh
        :class:`mlmm.backends.mlmm_calc.mlmm`
        when ``calc`` is ``None``. ``out_hess_torch`` is forced to ``False``
        so the temporary calculator does not allocate Hessian tensors for
        an energy-only call.
    calc:
        Pre-built calculator to reuse. When provided the helper does not
        construct or release a calculator, so the caller is responsible for
        teardown.
    """
    owns_calc = calc is None
    if owns_calc:
        kw = dict(calc_kwargs or {})
        kw["out_hess_torch"] = False
        calc = mlmm(**kw)
    try:
        result = calc.get_energy(geom.atoms, geom.cart_coords)
        if "energy" not in result:
            raise KeyError("Calculator result is missing 'energy'.")
        energy = float(result["energy"])
        if not math.isfinite(energy):
            raise ValueError("Calculator energy must be finite.")
    finally:
        if owns_calc:
            del calc
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    return energy


# High-level backends whose energy depends only on the coordinates passed in.
_STATELESS_HIGH_LEVEL = frozenset({"uma", "orb", "mace", "aimnet2"})


def energy_calc_is_stateless(calc: Any) -> bool:
    """Whether successive energies on ``calc`` equal those of fresh calculators.

    True only for a pure MLIP high-level backend without point-charge
    embedding or teardown. DFT, custom and embedded evaluators can carry an
    SCF guess or work-directory state from one call to the next.
    """
    core = getattr(calc, "core", None)
    if getattr(core, "backend_name", None) not in _STATELESS_HIGH_LEVEL:
        return False
    shareable = getattr(core, "_can_cache_ml_high", None)
    return bool(callable(shareable) and shareable())


def shared_energy_calculator(
    calc_kwargs: Optional[Dict[str, Any]],
    factory: Any = None,
) -> Optional[Any]:
    """Build one energy-only calculator for repeated probes, if reuse is exact.

    Returns ``None`` when the configuration may keep state between calls; the
    caller then evaluates each energy on a fresh calculator, as
    :func:`calc_energy` does without ``calc``.
    """
    kw = dict(calc_kwargs or {})
    backend = str(kw.get("backend") or "").strip().lower()
    if backend not in _STATELESS_HIGH_LEVEL or kw.get("embedcharge"):
        return None
    kw["out_hess_torch"] = False
    calc = (factory or mlmm)(**kw)
    if energy_calc_is_stateless(calc):
        return calc
    del calc
    return None
