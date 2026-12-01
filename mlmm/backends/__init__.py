"""L4 Infra — MLIP backend adapters + ML/MM ONIOM coupling.

Modules:
- ``mlmm_calc`` — ``MLMMCore`` (ML/MM ONIOM coupling) + per-backend adapters
  (``_UMABackend`` / ``_OrbBackend`` / ``_MACEBackend`` / ``_AIMNet2Backend``),
  the ``_create_ml_backend`` factory, ``MLMMASECalculator`` (ASE), and ``mlmm``
  (pysisyphus Calculator).
- ``xtb_embedcharge_correction`` — optional xTB point-charge
  correction for ML/MM environmental effects.

User-facing API (factory pattern, per-backend kwargs, unified
``--precision tf32|fp32|fp64`` option, add-a-backend recipe) — see
``docs/backends.md``.
"""
from __future__ import annotations

import warnings
from typing import Any, Dict, Optional

# Backend-specific value domain for the unified ``--precision`` CLI flag.
# Routes the user-facing `tf32` / `fp32` / `fp64` choice to each backend's
# native kwarg via `_create_ml_backend`. `fp32` is IEEE FP32 on every backend;
# `tf32` (TF32 matmul, FP32 storage) is opt-in and exists only where the
# backend has a TF32 mode. ORB binding (`orb_precision`) follows orb_models
# matmul-precision strings ('float32-high' = TF32, 'float32-highest' = IEEE
# FP32); MACE uses numpy-dtype strings and has no TF32 mode; AIMNet2 has no
# precision knob: fp32 is a no-op, tf32 and fp64 are rejected.
_PRECISION_DISPATCH: Dict[str, Dict[str, tuple]] = {
    "tf32": {
        "uma":  ("uma_precision", "tf32"),
        "orb":  ("orb_precision", "float32-high"),
    },
    "fp32": {
        "uma":  ("uma_precision", "fp32"),
        "orb":  ("orb_precision", "float32-highest"),
        "mace": ("mace_dtype", "float32"),
    },
    "fp64": {
        "uma":  ("uma_precision", "fp64"),
        "orb":  ("orb_precision", "float64"),
        "mace": ("mace_dtype", "float64"),
    },
}

# Backend-specific model-variant kwarg for the unified ``--backend-model`` flag.
# Routes one CLI value to the active backend's model kwarg; the backend's
# built-in default model is kept when unset. Mirrors ``_PRECISION_DISPATCH``.
_BACKEND_MODEL_KEY: Dict[str, str] = {
    "uma": "uma_model",
    "orb": "orb_model",
    "mace": "mace_model",
    "aimnet2": "aimnet2_model",
}


def fp64_rerun_available(backend: Any, precision: Any) -> bool:
    """Whether a run below fp64 can be repeated in fp64 (UMA, ORB and MACE)."""
    return (
        str(backend or "").lower() in _PRECISION_DISPATCH["fp64"]
        and str(precision or "").lower() in ("tf32", "fp32")
    )


def normalize_calculator_methods(calc_cfg: Dict[str, Any]) -> None:
    """Canonicalize strict calculator method enums in a resolved config.

    This lightweight orchestration boundary lets YAML/dry-run paths report the
    same errors as direct ``MLMMCore`` construction. The constructor repeats
    the validation because it is also a public API.
    """

    from mlmm.backends.methods import (
        normalize_hessian_calc_mode,
        normalize_link_atom_method,
        normalize_mm_hessian_mode,
    )

    if "hessian_calc_mode" in calc_cfg:
        calc_cfg["hessian_calc_mode"] = normalize_hessian_calc_mode(
            calc_cfg.get("hessian_calc_mode")
        )
    if "link_atom_method" in calc_cfg:
        calc_cfg["link_atom_method"] = normalize_link_atom_method(
            calc_cfg.get("link_atom_method")
        )
    # An unset mode stays None: MLMMCore resolves it from mm_fd and the final
    # mm_backend, which a CLI option may still change after this point.
    if calc_cfg.get("mm_hessian_mode") is not None:
        calc_cfg["mm_hessian_mode"] = normalize_mm_hessian_mode(
            calc_cfg.get("mm_hessian_mode"),
            mm_fd=calc_cfg.get("mm_fd"),
            mm_backend=calc_cfg.get("mm_backend"),
        )


def apply_backend_model_to_calc_cfg(calc_cfg: Dict[str, Any], backend_model: Optional[str] = None) -> None:
    """Route the unified ``--backend-model`` CLI value into the active backend's
    model kwarg (``uma_model`` / ``orb_model`` / ``mace_model`` /
    ``aimnet2_model``). Mutates ``calc_cfg`` in place; a no-op when unset, so each
    backend keeps its built-in default model.

    Also consumes (pops) any raw ``backend_model`` token already in ``calc_cfg``
    (e.g. propagated through a ``--config`` YAML), since it is not a Calculator
    kwarg and would otherwise leak to ``Calculator(**calc_cfg)``. That token is
    used when no explicit argument is passed, so a YAML-set value is honoured.
    """
    raw = calc_cfg.pop("backend_model", None)
    val = backend_model if backend_model is not None else raw
    if val is None or str(val).strip() == "":
        return  # keep the backend default model
    backend = str(calc_cfg.get("backend") or "uma").strip().lower()
    key = _BACKEND_MODEL_KEY.get(backend)
    if key is None:
        return
    calc_cfg[key] = str(val).strip()


def apply_calc_file_to_calc_cfg(
    calc_cfg: Dict[str, Any],
    calc_file: Optional[str] = None,
    calc_factory: Optional[str] = None,
) -> None:
    """Route the ``--calc-file`` CLI value into the ``custom`` ML backend.

    When a calc-file is given, switch the ML-region backend to ``custom``
    (loading an arbitrary ASE Calculator from the user Python file) and store the
    file path and factory name. Mutates ``calc_cfg`` in place; a no-op when no
    calc-file is set, so the normal ``--backend`` selection is untouched.

    Also consumes (pops) any raw ``calc_file`` / ``calc_factory`` already in
    ``calc_cfg`` (e.g. propagated through a ``--config`` YAML); an explicit CLI
    argument takes precedence over the YAML token.
    """
    raw_file = calc_cfg.pop("calc_file", None)
    raw_factory = calc_cfg.pop("calc_factory", None)
    chosen = calc_file if calc_file is not None else raw_file
    if chosen is None or str(chosen).strip() == "":
        return  # no calc-file: keep the --backend selection
    calc_cfg["backend"] = "custom"
    calc_cfg["calc_file"] = str(chosen)
    factory = calc_factory if calc_factory is not None else raw_factory
    if factory is not None and str(factory).strip() != "":
        calc_cfg["calc_factory"] = str(factory).strip()
    # A user ASE Calculator has no MLIP model variant: drop the inherited
    # per-backend model defaults so run headers don't mislabel it (e.g. as
    # 'uma-s-1p2p1'). The MLMMCore signature keeps its own defaults for the keys.
    for _k in (
        "uma_model",
        "orb_model",
        "mace_model",
        "aimnet2_model",
        "model",
        "uma_precision",
        "orb_precision",
        "mace_dtype",
    ):
        calc_cfg.pop(_k, None)


def apply_workers_to_calc_cfg(
    calc_cfg: Dict[str, Any],
    workers: Optional[int] = None,
    workers_per_node: Optional[int] = None,
) -> None:
    """Route ``--workers`` / ``--workers-per-node`` CLI values into ``calc_cfg``.

    Mutates ``calc_cfg`` in place. These settings apply only to UMA; explicit
    non-default values are reported and discarded for other backends.
    When ``workers > 1`` the parallel predictor exposes no autograd model.
    Because ``Analytical`` is an explicit numerical-method request, reject this
    combination instead of silently changing it to finite differences.
    """
    if workers is not None:
        calc_cfg["workers"] = int(workers)
    if workers_per_node is not None:
        calc_cfg["workers_per_node"] = int(workers_per_node)
    normalize_calculator_methods(calc_cfg)
    backend = str(calc_cfg.get("backend", "uma")).strip().lower()
    if backend != "uma":
        unsupported = {
            key: int(calc_cfg[key])
            for key in ("workers", "workers_per_node")
            if key in calc_cfg and int(calc_cfg[key] or 1) != 1
        }
        if unsupported:
            rendered = ", ".join(
                f"{key}={value}" for key, value in unsupported.items()
            )
            warnings.warn(
                f"Backend {backend!r} does not use UMA worker parallelism; "
                f"ignoring {rendered}.",
                UserWarning,
                stacklevel=2,
            )
        calc_cfg.pop("workers", None)
        calc_cfg.pop("workers_per_node", None)
        return
    if int(calc_cfg.get("workers", 1) or 1) > 1:
        mode = calc_cfg.get("hessian_calc_mode")
        if mode == "Analytical":
            raise ValueError(
                "Analytical Hessian cannot be combined with workers>1: the "
                "parallel predictor exposes no autograd model. Use workers=1 "
                "or select hessian_calc_mode='FiniteDifference'."
            )


def apply_precision_to_calc_cfg(calc_cfg: Dict[str, Any], precision: Optional[str] = None) -> None:
    """Route the unified ``--precision`` CLI value into backend-specific kwargs.

    Mutates ``calc_cfg`` in place; for aimnet2 fp32 is a no-op and fp64
    is rejected (its model inputs are cast to float32 upstream); tf32 is
    rejected on backends without a TF32 mode (MACE, AIMNet2).
    Raises ``ValueError`` for invalid values.

    Also consumes (pops) any raw ``precision`` token already sitting in
    ``calc_cfg`` — e.g. one propagated through a ``--config`` YAML. The raw
    token is NOT a Calculator kwarg, so leaving it in would leak to
    ``Calculator(**calc_cfg)`` as an unexpected keyword. It is popped here and
    used as the value when no explicit ``precision`` argument is passed, so a
    YAML-propagated precision is still honoured (no silent fp32 fallback).
    """
    raw = calc_cfg.pop("precision", None)
    val = str((precision if precision is not None else raw) or "").lower()
    if not val:
        return  # no precision requested via arg or config → keep backend defaults
    if val not in _PRECISION_DISPATCH:
        raise ValueError(
            f"--precision must be 'tf32', 'fp32' or 'fp64', got {precision if precision is not None else raw!r}"
        )
    backend = str(calc_cfg.get("backend") or "uma").strip().lower()
    if backend == "custom":
        raise ValueError(
            "--precision is not supported with --calc-file because an "
            "arbitrary ASE Calculator has no common precision control."
        )
    mapping = _PRECISION_DISPATCH[val]
    if backend not in mapping:
        # A backend without this precision cannot honour it, and silently
        # running another precision would lie about the numerics of the run.
        # AIMNet2: upstream `aimnet` casts model inputs to float32
        # (`aimnet/calculators/calculator.py keys_in: torch.float`), so fp64 is
        # not real; MACE and AIMNet2 have no TF32 mode. Reject loudly; fp32
        # stays a no-op on AIMNet2 so users can swap `--backend` without
        # changing scripts.
        if val == "fp64":
            raise ValueError(
                f"--precision fp64 is not supported by backend {backend!r}: "
                f"its model inputs are cast to float32 upstream, so the run "
                f"would not actually be fp64."
            )
        if val == "tf32":
            raise ValueError(
                f"--precision tf32 is not supported by backend {backend!r}: "
                f"it has no TF32 mode. Use --precision "
                f"{'fp32 or fp64' if backend in _PRECISION_DISPATCH['fp64'] else 'fp32'}."
            )
        return
    kw_name, kw_val = mapping[backend]
    calc_cfg[kw_name] = kw_val
    if val == "fp64":
        # fp64 model precision implies a fp64 Hessian. Leaving ``H_double``
        # off while the forward pass is fp64 is internally inconsistent: the
        # optimizer / eigen linear algebra would discard exactly the precision
        # the user paid for. ``H_double`` is not a CLI flag (always True by
        # default), so the only way to reach the mismatch is a hand-edited
        # config. Warn that the deliberate inconsistency is being overridden,
        # then force fp64 on so the run stays self-consistent.
        if calc_cfg.get("H_double", True) is False:
            warnings.warn(
                "--precision fp64 forces a fp64 Hessian: overriding the "
                "H_double=False set in the config. A fp32 Hessian under fp64 "
                "model precision is internally inconsistent (the optimizer and "
                "eigen linear algebra would discard the fp64 precision). Use "
                "--precision fp32 if a fp32 Hessian is intended.",
                stacklevel=2,
            )
        calc_cfg["H_double"] = True
