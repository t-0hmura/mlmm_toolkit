"""GPU batching for central-difference ML Hessians."""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence

import click
import numpy as np
import torch

from mlmm.backends._determinism import is_deterministic_active


ForceBatch = Callable[[list[np.ndarray]], torch.Tensor]
_MEMORY_FRACTION = 0.8


def batching_allowed(device: torch.device) -> bool:
    """Batch displacement predictions on CUDA."""
    return torch.device(device).type == "cuda"


def deterministic_batch_budget(device: torch.device) -> int | None:
    """Capture the budget before allocating the finite-difference Hessian."""
    if not batching_allowed(device) or not is_deterministic_active():
        return None
    total = torch.cuda.get_device_properties(device).total_memory
    reserved = torch.cuda.memory_reserved(device)
    return max(0, int(_MEMORY_FRACTION * total) - reserved)


def _try_without_oom(
    evaluate: ForceBatch, geometries: list[np.ndarray], device: torch.device
) -> torch.Tensor | None:
    try:
        return evaluate(geometries)
    except RuntimeError as exc:
        message = str(exc).lower()
        if not isinstance(exc, torch.cuda.OutOfMemoryError) and not (
            "cuda" in message and "out of memory" in message
        ):
            raise
    # Release cached blocks after the traceback and its GPU tensors are gone.
    with torch.cuda.device(device):
        torch.cuda.empty_cache()
    return None


def batched_fd_columns(
    positions: np.ndarray,
    active_dofs: Sequence[int],
    step: float,
    device: torch.device,
    dtype: torch.dtype,
    predict: ForceBatch,
    *,
    deterministic_budget: int | None = None,
    fixed_batch: bool = False,
) -> Iterator[tuple[int, int, torch.Tensor]]:
    """Yield chunks of Hessian columns, with forces along the last dimension.

    Size complete (+, -) pairs with a single prediction as the memory probe.
    Use the supplied deterministic budget or read the free memory in regular
    mode. After an OOM, halve the number of pairs and retry at the same
    position. The caller handles any remaining columns serially.

    ``fixed_batch`` is for a torch.compile'd predictor, which compiles again
    for each new number of structures. Every batch then holds the same number
    of pairs, a power of two unless one batch takes all pairs, and the last
    batch is filled up with repeats of its final pair, whose columns are
    dropped.
    """
    if not active_dofs or not batching_allowed(device):
        return
    if deterministic_budget is None:
        deterministic_budget = deterministic_batch_budget(device)

    def displaced(dof: int, delta: float) -> np.ndarray:
        xyz = positions.copy()
        xyz.flat[dof] += delta
        return xyz

    with torch.cuda.device(device):
        torch.cuda.empty_cache()
        initial = torch.cuda.memory_allocated(device)
        torch.cuda.reset_peak_memory_stats(device)
        probe = _try_without_oom(predict, [displaced(active_dofs[0], step)], device)
        if probe is None:
            return
        del probe
        peak = max(1, torch.cuda.max_memory_allocated(device) - initial)
        torch.cuda.empty_cache()
        if deterministic_budget is None:
            free, _ = torch.cuda.mem_get_info(device)
            budget = int(_MEMORY_FRACTION * free)
        else:
            budget = deterministic_budget
    pair_count = min(len(active_dofs), budget // (2 * peak))
    if fixed_batch and 0 < pair_count < len(active_dofs):
        # A power of two keeps the size stable when the free memory varies a
        # little between Hessians, and halving after an OOM keeps it one.
        pair_count = 1 << (pair_count.bit_length() - 1)

    def difference(geometries: list[np.ndarray]) -> torch.Tensor:
        forces = predict(geometries).reshape(len(geometries), -1).to(dtype=dtype)
        return -(forces[0::2] - forces[1::2]) / (2.0 * step)

    start = 0
    while start < len(active_dofs) and pair_count:
        end = min(start + pair_count, len(active_dofs))
        dofs = active_dofs[start:end]
        if fixed_batch:
            dofs = list(dofs) + [dofs[-1]] * (pair_count - (end - start))
        geometries = [
            displaced(dof, delta)
            for dof in dofs
            for delta in (step, -step)
        ]
        columns = _try_without_oom(difference, geometries, device)
        if columns is None:
            pair_count = pair_count // 2 if fixed_batch else (end - start) // 2
            if deterministic_budget is not None:
                new_size = max(1, 2 * pair_count)
                click.echo(
                    f"[hessian] WARNING: CUDA out of memory reduced the batch size "
                    f"from {len(geometries)} to {new_size} structures with --deterministic. "
                    "Hessian column batches may differ between runs.",
                    err=True,
                )
            continue
        if fixed_batch:
            columns = columns[: end - start]
        yield start, end, columns
        del columns
        start = end
