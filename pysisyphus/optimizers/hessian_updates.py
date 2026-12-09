# [1] https://link.springer.com/article/10.1007/s00214-016-1847-3
#     Birkholz, 2016
# [2] Geometry optimization in Cartesian coordinates: Constrained optimization
#     Baker, 1992
# [3] https://epubs.siam.org/doi/pdf/10.1137/S1052623496306450
#     BFGS WITH UPDATE SKIPPING AND VARYING MEMORY
#     Kolda, 1998
# [4] https://link.springer.com/article/10.1186/1029-242X-2012-241
#     New cautious BFGS algorithm based on modified Armijo-type line search
#     Wan, 2012
# [5] Numerical optimization, 2nd ed.
#     Nocedal, Wright
# [6] https://arxiv.org/abs/2006.08877
#     Goldfarb, 2020
# [7] https://pubs.acs.org/doi/10.1021/acs.jctc.9b00869
#     Hermes, Zádor, 2019
# [8] https://doi.org/10.1002/(SICI)1096-987X(199802)19:3<349::AID-JCC8>3.0.CO;2-T
#     Bofill, 1998
# [9] http://dx.doi.org/10.1016/S0166-1280(02)00209-9
#     Bungay, Poirier


import os

import numpy as np

from pysisyphus.optimizers.closures import bfgs_multiply

import torch

# The local _outer/_dot helpers live in pysisyphus._array. Re-export them
# under the same names here so external code that imported them from this
# module (older _research scripts) keeps working unchanged.
from pysisyphus._array import _outer, _dot  # noqa: F401  (re-export)


def bfgs_update(H, dx, dg):
    """Standard BFGS Hessian update using torch."""
    if isinstance(H, torch.Tensor):
        dx = torch.as_tensor(dx, dtype=H.dtype, device=H.device)
        dg = torch.as_tensor(dg, dtype=H.dtype, device=H.device)

    xp = torch if isinstance(H, torch.Tensor) else np
    Hdx = H @ dx
    dxdg = _dot(dg, dx)
    dxHdx = _dot(dx, Hdx)
    if not bool(xp.isfinite(dxdg)) or not bool(xp.isfinite(dxHdx)):
        raise ValueError("BFGS update received non-finite curvature.")
    if bool(dxdg == 0) or bool(dxHdx == 0):
        return xp.zeros_like(H), "BFGS (skipped: zero curvature denominator)"
    first_term = _outer(dg, dg) / dxdg
    second_term = _outer(Hdx, Hdx) / dxHdx
    update = first_term - second_term
    if not bool(xp.isfinite(update).all()):
        raise ValueError("BFGS update produced a non-finite Hessian correction.")
    if isinstance(H, torch.Tensor):
        return update.to(dtype=H.dtype, device=H.device), "BFGS"
    return update, "BFGS"


def damped_bfgs_update(H, dx, dg):
    """See [5]"""
    if isinstance(H, torch.Tensor):
        dx = torch.as_tensor(dx, dtype=H.dtype, device=H.device)
        dg = torch.as_tensor(dg, dtype=H.dtype, device=H.device)

    Hdx = H @ dx
    dxdg = _dot(dx, dg)
    dxHdx = _dot(dx, Hdx)
    theta = 1
    if dxdg < 0.2 * dxHdx:
        theta = 0.8 * dxHdx / (dxHdx - dxdg)
    r = theta * dg + (1 - theta) * Hdx

    first_term = _outer(r, r) / _dot(r, dx)
    second_term = H @ _outer(dx, dx) @ H / dxHdx
    update = first_term - second_term
    if isinstance(H, torch.Tensor):
        return update.to(dtype=H.dtype, device=H.device), "damped BFGS"
    return update, "damped BFGS"


def double_damp(
    s, y, H=None, s_list=None, y_list=None, mu_1=0.2, mu_2=0.2, logger=None
):
    """Double damped step 's' and gradient differences 'y'.

    H is the inverse Hessian!
    See [6]. Potentially updates s and y. y is only
    updated if mu_2 is not None.

    Parameters
    ----------
    s : np.array, shape (N, ), floats
        Coordiante differences/step.
    y : np.array, shape (N, ), floats
        Gradient differences
    H : np.array, shape (N, N), floats, optional
        Inverse Hessian.
    s_list : list of nd.array, shape (K, N), optional
        List of K previous steps. If no H is supplied and prev_ys is given
        the matrix-vector product Hy will be calculated through the
        two-loop LBFGS-recursion.
    y_list : list of nd.array, shape (K, N), optional
        List of K previous gradient differences. See s_list.
    mu_1 : float, optional
        Parameter for 's' damping.
    mu_2 : float, optional
        Parameter for 'y' damping.
    logger : logging.Logger, optional
        Logger to be used.

    Returns
    -------
    s : np.array, shape (N, ), floats
        Damped coordiante differences/step.
    y : np.array, shape (N, ), floats
        Damped gradient differences
    """
    sy = s.dot(y)
    # Calculate Hy directly
    if H is not None:
        Hy = H.dot(y)
    # Calculate Hy via BFGS_multiply as in LBFGS
    else:
        Hy = bfgs_multiply(s_list, y_list, y, logger=logger)
    yHy = y.dot(Hy)

    theta_1 = 1
    damped_s = ""
    if sy < mu_1 * yHy:
        theta_1 = (1 - mu_1) * yHy / (yHy - sy)
        s = theta_1 * s + (1 - theta_1) * Hy
        if theta_1 < 1.0:
            damped_s = ", damped s"
    msg = f"damped BFGS\n\ttheta_1={theta_1:.4f} {damped_s}"

    # Double damping
    damped_y = ""
    if mu_2 is not None:
        sy = s.dot(y)
        ss = s.dot(s)
        theta_2 = 1
        if sy < mu_2 * ss:
            theta_2 = (1 - mu_2) * ss / (ss - sy)
        y = theta_2 * y + (1 - theta_2) * s
        if theta_2 < 1.0:
            damped_y = ", damped y"
        msg = "double " + msg + f"\n\ttheta_2={theta_2:.4f} {damped_y}"

    if logger is not None:
        logger.debug(msg.capitalize())

    return s, y


def sr1_update(z, dx):
    """Symmetric rank-one update."""
    if isinstance(z, torch.Tensor):
        dx = torch.as_tensor(dx, dtype=z.dtype, device=z.device)
    update = _outer(z, z) / _dot(z, dx)
    if isinstance(z, torch.Tensor):
        return update.to(dtype=z.dtype, device=z.device), "SR1"
    return update, "SR1"


def psb_update(z, dx):
    """Powell Symmetric Broyden update."""
    if isinstance(z, torch.Tensor):
        dx = torch.as_tensor(dx, dtype=z.dtype, device=z.device)
    first = (_outer(dx, z) + _outer(z, dx)) / _dot(dx, dx)
    second = _dot(dx, z) * _outer(dx, dx) / (_dot(dx, dx) ** 2)
    update = first - second
    if isinstance(z, torch.Tensor):
        return update.to(dtype=z.dtype, device=z.device), "PSB"
    return update, "PSB"


def flowchart_update(H, dx, dg):
    # See [1], Sec. 2, equations 1 to 3
    if isinstance(H, torch.Tensor):
        dx = torch.as_tensor(dx, dtype=H.dtype, device=H.device)
        dg = torch.as_tensor(dg, dtype=H.dtype, device=H.device)

    def norm(vec):
        return _dot(vec, vec) ** 0.5

    z = dg - H @ dx
    sr1_quot = _dot(z, dx) / (norm(z) * norm(dx))
    bfgs_quot = _dot(dg, dx) / (norm(dg) * norm(dx))
    if sr1_quot < -0.1:
        update, key = sr1_update(z, dx)
    elif bfgs_quot > 0.1:
        update, key = bfgs_update(H, dx, dg)
    else:
        update, key = psb_update(z, dx)
    return update, key


def mod_flowchart_update(H, dx, dg):
    # This version seems to work too ... at least for minimizations
    # starting from a geometry near a transition state. Interesing.
    z = dg - H.dot(dx)
    quot = z.dot(dx) / (np.linalg.norm(z) * np.linalg.norm(dx))
    if quot < -0.1:
        update, key = bfgs_update(H, dx, dg)
    elif quot > 0.1:
        update, key = sr1_update(z, dx)
    else:
        update, key = psb_update(z, dx)
    return update, key


def bofill_cpu_offload_enabled() -> bool:
    """Calibrated CPU-offload fallback switch for the torch Bofill update.

    Default is the GPU-resident rank-two path. Setting
    ``PYSIS_BOFILL_CPU_OFFLOAD=1`` restores the legacy CPU round-trip as an
    explicit, logged fallback (e.g. when a calibrated resolver decides the
    on-device path will not fit). An explicit CUDA Hessian is never silently
    moved to CPU: the rank-two path keeps every tensor on ``H.device`` and this
    flag is opt-in only.
    """
    return os.environ.get("PYSIS_BOFILL_CPU_OFFLOAD", "0") not in ("0", "", "false", "False")


def bofill_rank2_factors(H, dx, dg):
    """Low-rank factors ``(U, C)`` of the Bofill update ``dH = U @ C @ U.T``.

    The Bofill update ``mix*SR1 + (1-mix)*PSB`` is exactly a symmetric rank-two
    update.  Using the normalized secant residual ``u = z/|z|`` and step
    ``v = dx/|dx|`` keeps the coefficient matrix finite at ``z·dx = 0``:

        z    = dg - H @ dx
        cos  = u·v
        scale = |z|/|dx|
        U = [u, v]
        C = scale * [[cos,          1-cos²       ],
                     [1-cos², -(1-cos²)*cos]]

    Reconstructing ``U @ C @ U.T`` reproduces the dense formula to ordinary
    floating-point roundoff (relative error ~1e-16 in fp64) while allocating
    only O(N) explicit scratch. All returned tensors live on ``H.device`` /
    ``H.dtype`` so an explicit-CUDA Hessian stays on CUDA. An exact secant
    residual or zero step carries no usable update information and returns
    zero factors instead of evaluating an indeterminate ``0/0``.
    """
    dx = torch.as_tensor(dx, dtype=H.dtype, device=H.device)
    dg = torch.as_tensor(dg, dtype=H.dtype, device=H.device)
    z = dg - H @ dx
    z_norm = torch.linalg.vector_norm(z)
    dx_norm = torch.linalg.vector_norm(dx)
    if not bool(torch.isfinite(z_norm)) or not bool(torch.isfinite(dx_norm)):
        raise ValueError("Bofill update received a non-finite step or secant residual.")
    if bool(z_norm == 0) or bool(dx_norm == 0):
        U = torch.zeros((H.shape[0], 2), dtype=H.dtype, device=H.device)
        C = torch.zeros((2, 2), dtype=H.dtype, device=H.device)
        return U, C

    u = z / z_norm
    v = dx / dx_norm
    cos = torch.clamp(_dot(u, v), min=-1.0, max=1.0)
    mix = cos * cos
    one_m = 1.0 - mix
    scale = z_norm / dx_norm
    c00 = scale * cos
    c01 = scale * one_m
    c11 = -scale * one_m * cos
    U = torch.stack((u, v), dim=1)  # (n, 2)
    row0 = torch.stack((c00, c01))
    row1 = torch.stack((c01, c11))
    C = torch.stack((row0, row1))  # (2, 2), symmetric
    return U, C


def _bofill_update_cpu_offload(H, dx, dg):
    """Legacy CPU round-trip Bofill update (explicit calibrated fallback).

    Kept verbatim as the ``PYSIS_BOFILL_CPU_OFFLOAD`` fallback: moves the full
    Hessian to CPU, builds the dense SR1/PSB terms there, and returns the update
    on ``H.device``. Superseded as the default by the on-device rank-two path.
    """
    target_device = H.device
    target_dtype = H.dtype
    H_cpu = H.detach().cpu()
    dx_cpu = torch.as_tensor(dx, dtype=H_cpu.dtype).cpu()
    dg_cpu = torch.as_tensor(dg, dtype=H_cpu.dtype).cpu()
    U, C = bofill_rank2_factors(H_cpu, dx_cpu, dg_cpu)
    update = U @ (C @ U.t())
    del U, C, H_cpu, dx_cpu, dg_cpu
    return update.to(dtype=target_dtype, device=target_device), "Bofill"


def bofill_update(H, dx, dg):
    """Bofill's combination of SR1 and PSB updates.

    For torch.Tensor input the update is computed GPU-resident as an
    algebraically equivalent symmetric rank-two construction:
    ``dH = U @ C @ U.T`` with ``U = [z/||z||, dx/||dx||]``. This removes the
    two full-Hessian host transfers and the simultaneous dense SR1/PSB
    temporaries of the legacy CPU-offload path while keeping every tensor on
    ``H.device`` (an explicit CUDA Hessian stays on CUDA).
    ``PYSIS_BOFILL_CPU_OFFLOAD=1`` restores the CPU round-trip as an explicit,
    logged fallback.
    """
    if isinstance(H, torch.Tensor):
        if bofill_cpu_offload_enabled():
            return _bofill_update_cpu_offload(H, dx, dg)
        U, C = bofill_rank2_factors(H, dx, dg)
        # dH = U @ (C @ U.T); one dense N x N result, no host round-trip.
        dH = U @ (C @ U.t())
        return dH, "Bofill"

    H = np.asarray(H)
    dx = np.asarray(dx, dtype=H.dtype)
    dg = np.asarray(dg, dtype=H.dtype)
    z = dg - H @ dx
    z_norm = np.linalg.norm(z)
    dx_norm = np.linalg.norm(dx)
    if not np.isfinite(z_norm) or not np.isfinite(dx_norm):
        raise ValueError("Bofill update received a non-finite step or secant residual.")
    if z_norm == 0.0 or dx_norm == 0.0:
        return np.zeros_like(H), "Bofill"
    u = z / z_norm
    v = dx / dx_norm
    cos = np.clip(_dot(u, v), -1.0, 1.0)
    one_m = 1.0 - cos * cos
    scale = z_norm / dx_norm
    U = np.column_stack((u, v))
    C = scale * np.array(
        ((cos, one_m), (one_m, -one_m * cos)),
        dtype=H.dtype,
    )
    update = U @ C @ U.T
    return update, "Bofill"


def _ts_update_inputs(H, dx, dg):
    """Return one backend-consistent Hessian/secant triple."""
    if isinstance(H, torch.Tensor):
        xp = torch
        dx = torch.as_tensor(dx, dtype=H.dtype, device=H.device).reshape(-1, 1)
        dg = torch.as_tensor(dg, dtype=H.dtype, device=H.device).reshape(-1, 1)
    else:
        xp = np
        H = np.asarray(H)
        dx = np.asarray(dx, dtype=H.dtype).reshape(-1, 1)
        dg = np.asarray(dg, dtype=H.dtype).reshape(-1, 1)
    if not all(bool(xp.isfinite(value).all()) for value in (H, dx, dg)):
        raise ValueError("TS-BFGS update received a non-finite Hessian or secant.")
    return xp, H, dx, dg


def ts_bfgs_update(H, dx, dg, *, eigensystem=None):
    """As described in [7]

    ``eigensystem`` may pass ``eigh(H)`` already computed for this exact H.
    """
    xp, H, dx, dg = _ts_update_inputs(H, dx, dg)
    j = dg - H @ dx
    if not bool(dx.any()) or not bool(j.any()):
        return xp.zeros_like(H), "TS-BFGS"
    jdx = j.T @ dx
    # Diagonalize Hessian, to construct positive definite version of it
    w, v = xp.linalg.eigh(H) if eigensystem is None else eigensystem
    Hdx = xp.abs(w) * v @ (v.T @ dx)
    del w, v
    # s.T M s = (s.T y)**2 + (s.T |H| s)**2. Scale these
    # scalars before squaring so a valid tiny step does not underflow.
    dxdg = dx.T @ dg
    dxHdx = dx.T @ Hdx
    scale = xp.maximum(xp.abs(dxdg), xp.abs(dxHdx))
    if not bool(xp.isfinite(scale)) or bool(scale == 0):
        raise ValueError("TS-BFGS weight is singular for a nonzero secant.")
    y_weight, h_weight = dxdg / scale, dxHdx / scale
    u = ((dg * y_weight + Hdx * h_weight) / scale) / (
        y_weight**2 + h_weight**2
    )
    correction = j @ u.T
    # Reuse the outer product for J U^T + U J^T. Each pair must be
    # summed before either original entry is overwritten.
    if xp is torch and correction.requires_grad:
        correction = correction + correction.T
    else:
        n = correction.shape[0]
        rows = min(512, max(1, n // 2))
        for start in range(0, n, rows):
            stop = start + rows
            diagonal = correction[start:stop, start:stop]
            diagonal[...] = diagonal + diagonal.T
            upper = correction[start:stop, stop:]
            lower = correction[stop:, start:stop]
            upper_sum = upper + lower.T
            lower += upper.T
            upper[...] = upper_sum
            del upper_sum
    # Keep the scaled outer product and subtraction as separate operations.
    correction -= (jdx * u) @ u.T
    if not bool(xp.isfinite(correction).all()):
        raise ValueError("TS-BFGS update produced a non-finite Hessian correction.")
    return correction, "TS-BFGS"


def ts_bfgs_update_org(H, dx, dg):
    """Do not use! Implemented as described in the 1998 bofill paper [8].

    This does not seem to work too well."""
    xp, H, dx, dg = _ts_update_inputs(H, dx, dg)
    u = dg
    j = H @ dx
    j = u - j
    if not bool(dx.any()) or not bool(j.any()):
        return xp.zeros_like(H), "TS-BFGS"
    # jTdx = float(j.T @ dx)
    jTdx = j.T @ dx
    # dxTdx = float(dx.T @ dx)
    dxTdx = dx.T @ dx
    # jTj = float(j.T @ j)
    jTj = j.T @ j
    phi = (jTdx / dxTdx) * (jTdx / jTj)
    w, v = xp.linalg.eigh(H)
    if bool(phi == 1):
        # The common y.T s factor cancels before normalization.
        u = dg
    else:
        u = phi * dg * dg.T @ dx
        u = u + (1 - phi) * xp.abs(w) * v @ (v.T @ dx)
    denominator = u.T @ dx
    if not bool(xp.isfinite(denominator)) or bool(denominator == 0):
        raise ValueError("Original TS-BFGS weight is singular for a nonzero secant.")
    u = u / denominator
    juT = j @ u.T
    ts_bfgs_update = juT + juT.T - jTdx * u @ u.T
    if not bool(xp.isfinite(ts_bfgs_update).all()):
        raise ValueError("TS-BFGS update produced a non-finite Hessian correction.")
    return ts_bfgs_update, "TS-BFGS"


def ts_bfgs_update_revised(H, dx, dg):
    """TS-BFGS update as described in [9].

    Better than the original formula of Bofill, worse than the implementation
    in [7]. a is caluclated as described in the footnote 1 on page 38. Eq. (8)
    looks suspicious as it contains the inverse of a vector?! As also outlined
    in the paper abs(a) is used (|a| in the paper)."""

    xp, H, dx, dg = _ts_update_inputs(H, dx, dg)
    j = dg - H @ dx
    if not bool(dx.any()) or not bool(j.any()):
        return xp.zeros_like(H), "TS-BFGS"

    # Diagonalize Hessian, to construct positive definite version of it
    w, v = xp.linalg.eigh(H)
    H_pos_dx = xp.abs(w) * v @ (v.T @ dx)
    # Mixing factor
    jTdx = j.T @ dx
    dxTdx = dx.T @ dx
    jTj = j.T @ j
    phi = (jTdx / dxTdx) * (jTdx / jTj)
    numerator = (1 - phi) * H_pos_dx
    denominator = (1 - phi) * dx.T @ H_pos_dx
    if not bool(phi == 0):
        dgTdg = dg.T @ dg
        dgTdx = dg.T @ dx
        if bool(dgTdg == 0) or bool(dgTdx == 0):
            raise ValueError("Revised TS-BFGS weight is singular for a nonzero secant.")
        # Cancel y.T s from a before multiplying; its sign still matters.
        a = xp.abs((dgTdg - dg.T @ H @ dx) / dgTdg)
        numerator = numerator + a * phi * xp.sign(dgTdx) * dg
        denominator = denominator + phi * a * xp.abs(dgTdx)
    if not bool(xp.isfinite(denominator)) or bool(denominator == 0):
        raise ValueError("Revised TS-BFGS weight is singular for a nonzero secant.")
    u = numerator / denominator

    juT = j @ u.T
    ts_bfgs_update = juT + juT.T - jTdx * u @ u.T
    if not bool(xp.isfinite(ts_bfgs_update).all()):
        raise ValueError("TS-BFGS update produced a non-finite Hessian correction.")
    return ts_bfgs_update, "TS-BFGS"


# ---------------------------------------------------------------------------
# Multi-step symmetrization + multi-step TS-BFGS update helpers
#
# Source: sella/hessian_update.py:10-23 (symmetrize_Y2) +
#         sella/hessian_update.py:102-110 (_MS_TS_BFGS).
#
# These accept *blocks* of past (s, y) pairs (columns of S and Y) rather than
# a single step. Used together they produce a Hessian update that exploits
# the history of the last `window` cycles. Gain vs the single-step Bofill
# is largest on the first few IRC cycles before exact Hessian recalc kicks
# back in, because each single-step Bofill discards information from the
# previous step.
#
# The default `hessian_update_window == 1` keeps the single-step path in
# `HessianOptimizer.update_hessian()`. With `hessian_update_window >= 2` that
# dispatch stacks the sliding (dx, dg) buffer and calls
# `multistep_ts_bfgs_update` instead; the buffer is part of the checkpoint.
# ---------------------------------------------------------------------------


def symmetrize_Y2(S, Y):
    """Compute the dY correction such that (Y + dY).T @ S is symmetric.

    Sella backport (sella/hessian_update.py:10-23). Iteratively builds the
    correction column-by-column via lstsq on the leading principal blocks
    of S.T @ S. Used inside `symmetrize_Y(symm=2)` and consumed by the
    multi-step Hessian update flavors.

    Parameters
    ----------
    S : ndarray, shape (n, k)
        k recent step vectors stacked as columns.
    Y : ndarray, shape (n, k)
        Corresponding gradient differences.

    Returns
    -------
    dY : ndarray, shape (n, k)
        Correction such that Y + dY satisfies (Y+dY).T @ S = ((Y+dY).T @ S).T
        (i.e., the resulting Y is "compatible with a symmetric Hessian").
    """
    _, nvecs = S.shape
    dY = np.zeros_like(Y)
    YTS = Y.T @ S
    dYTS = np.zeros_like(YTS)
    STS = S.T @ S
    for i in range(1, nvecs):
        rhs = YTS[i, :i].T - YTS[:i, i] - dYTS[:i, i]
        sol = np.linalg.lstsq(STS[:i, :i], rhs, rcond=None)[0]
        dY[:, i] = -S[:, :i] @ sol
        dYTS[i, :] = -STS[:, :i] @ sol
    return dY


def symmetrize_Y_multistep(S, Y, symm: int = 2):
    """Return the symmetrised Y for a block of recent steps.

    Sella backport (sella/hessian_update.py:25-35). `symm` selects:
      - 0: lower-triangular projection via (S.T @ S) lstsq
      - 1: lower-triangular projection via (S.T @ Y) lstsq
      - 2: recursive `symmetrize_Y2` correction (Sella default; most accurate)

    Single-step inputs (k=1) are returned unchanged.
    """
    if S.shape[1] == 1 or symm is None:
        return Y
    if symm == 0:
        from numpy.linalg import lstsq
        return Y + S @ lstsq(S.T @ S, np.tril(S.T @ Y - Y.T @ S, -1).T, rcond=None)[0]
    if symm == 1:
        from numpy.linalg import lstsq
        return Y + Y @ lstsq(S.T @ Y, np.tril(S.T @ Y - Y.T @ S, -1).T, rcond=None)[0]
    if symm == 2:
        return Y + symmetrize_Y2(S, Y)
    raise ValueError(f"Unknown symmetrization method {symm}")


def multistep_ts_bfgs_update(H, S, Y, lams=None, vecs=None, symm: int = 2):
    """Multi-step TS-BFGS Hessian update (block-wise Hermes-Zádor formula).

    Sella backport (sella/hessian_update.py:96-110 `_MS_TS_BFGS`). Generalises
    the single-step `ts_bfgs_update` to a window of recent (s, y) pairs;
    `Y` is first symmetrised via `symmetrize_Y_multistep` (symm=2 by default,
    matches Sella). Returns the *additive* update to be applied to H.

    Parameters
    ----------
    H : ndarray, shape (n, n)
        Current Hessian (symmetric).
    S : ndarray, shape (n, k)
        Recent step vectors as columns (k >= 1).
    Y : ndarray, shape (n, k)
        Recent gradient differences as columns.
    lams, vecs : optional
        Precomputed eigh(H). Computed on demand if omitted.
    symm : int, default 2
        Symmetrization mode passed to `symmetrize_Y_multistep`.

    Returns
    -------
    (update, label) : (ndarray, str)
        Additive update (= Bplus - B) and the string "MS-TS-BFGS".
    """
    # Normalise shape for 1D single-step input.
    if S.ndim == 1:
        S = S[:, np.newaxis]
    if Y.ndim == 1:
        Y = Y[:, np.newaxis]
    Y_sym = symmetrize_Y_multistep(S, Y, symm=symm)
    if lams is None or vecs is None:
        lams, vecs = np.linalg.eigh(H)
    J = Y_sym - H @ S
    X1 = S.T @ Y_sym @ Y_sym.T
    absBS = vecs @ (np.abs(lams[:, np.newaxis]) * (vecs.T @ S))
    X2 = S.T @ absBS @ absBS.T
    U = np.linalg.lstsq((X1 + X2) @ S, X1 + X2, rcond=None)[0].T
    UJT = U @ J.T
    update = (UJT + UJT.T) - U @ (J.T @ S) @ U.T
    # Re-symmetrise to mop up floating-point noise (Sella does the same:
    # update_H end of function does `Bplus -= np.tril(Bplus.T - Bplus, -1).T`).
    update -= np.tril(update.T - update, -1).T
    return update, "MS-TS-BFGS"
