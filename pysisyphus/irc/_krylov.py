"""Krylov approximations of the EulerPC predictor and mBS corrector (opt-in).

Both integrations only ever apply the Hessian to vectors built from a few
starting vectors, so they stay (up to truncation) in a Krylov space:

* Predictor: g_{i+1} = g_0 + H s_{i+1} and s_{i+1} = s_i - h g_i / |g_i| lie in
  K_m(H, g_0). After m Lanczos products the Euler loop of the host predictor
  runs unchanged on the projected m x m matrix, with the step length
  ||D Q sigma|| (D = diag(1/sqrt(mass))) kept as sigma^T (Q^T D^2 Q) sigma.
  Components outside the Hessian's active dofs move along their initial
  gradient only, as in the host loop, and are carried as one coordinate.
* Corrector: the DWI path stays in init + span(Q) for a block Krylov basis Q
  of the snapshots' dense matrices started from [c2 - c1, init - c1, g1, g2]
  and the low-rank updates of tracked snapshots. The host mBS integration
  then runs unchanged on a DWI of the projected points, gradients and
  matrices.

The basis grows until the result changes by at most ``PYSIS_IRC_KRYLOV_TOL``
(default 1e-8) relative to the largest coordinate change of the step; if it
does not, or anything fails, the exact loop runs instead. Each product
is one matrix-vector product per column (on consumer GPUs a float64 product
with a few columns is slower than the same number of matrix-vector
products).

Both are on by default (D975); ``PYSIS_IRC_KRYLOV=0`` runs the exact loops.
"""

import os

import numpy as np
import torch

from pysisyphus.irc import _irc_profile as _prof

_PRED_FIRST, _PRED_STEP, _PRED_MAX = 16, 8, 256
_CORR_FIRST, _CORR_STEP, _CORR_MAX = 6, 3, 60
_DROP = 1e-10


def enabled():
    value = os.environ.get("PYSIS_IRC_KRYLOV", "1").strip().lower()
    return value not in ("0", "off", "false", "no")


def tolerance():
    return float(os.environ.get("PYSIS_IRC_KRYLOV_TOL", "1e-8"))


def _host(x):
    if isinstance(x, torch.Tensor):
        return x.detach().to(device="cpu", dtype=torch.float64).numpy()
    return np.asarray(x, dtype=np.float64)


def _apply(op, X, part):
    """``op @ X`` for a host block X, one matrix-vector product per column."""
    _prof.count(part, "passes", X.shape[1])
    if isinstance(op, torch.Tensor):
        Xt = torch.as_tensor(X, dtype=op.dtype, device=op.device)
        Y = torch.empty_like(Xt)
        for j in range(X.shape[1]):
            Y[:, j] = op @ Xt[:, j]
        return Y.cpu().numpy().astype(np.float64, copy=False)
    return np.asarray(op @ X, dtype=np.float64)


class _Basis:
    """Orthonormal host basis grown by applying the operators to its newest block."""

    def __init__(self, operators, start, part):
        self.ops = operators
        self.part = part
        n = start.shape[0]
        self.Q = np.zeros((n, 0))
        self.images = [np.zeros((n, 0)) for _ in operators]
        self.pending = start
        self.exhausted = False

    @property
    def size(self):
        return self.Q.shape[1]

    def grow(self, columns=None):
        """Add the next block (at most ``columns`` of it); False once invariant."""
        if self.exhausted:
            return False
        W = self.pending
        scale = max(np.max(np.linalg.norm(W, axis=0)), np.finfo(float).tiny)
        for _ in range(2):
            W = W - self.Q @ (self.Q.T @ W)
        U, S, _ = np.linalg.svd(W, full_matrices=False)
        keep = S > _DROP * scale
        if columns is not None:
            keep &= np.arange(keep.size) < columns
        block = U[:, keep]
        if block.shape[1] == 0 or self.size + block.shape[1] > self.Q.shape[0]:
            self.exhausted = True
            return False
        images = [_apply(op, block, self.part) for op in self.ops]
        self.Q = np.hstack((self.Q, block))
        self.images = [np.hstack((old, new)) for old, new in zip(self.images, images)]
        self.pending = np.hstack(images)
        return True

    def projected(self, i):
        T = self.Q.T @ self.images[i]
        return 0.5 * (T + T.T)

    def weights(self, inv_m2):
        return self.Q.T @ (inv_m2[:, None] * self.Q)


class _Trial:
    """Collects the log lines and profile counts of one reduced integration."""

    def __init__(self, part):
        self.part = part
        self.lines = []
        self.counts = None

    def __enter__(self):
        if _prof.ENABLED:
            self.before = dict(_prof.STATS[self.part])
        return self

    def __exit__(self, *exc):
        if _prof.ENABLED:
            after = _prof.STATS[self.part]
            self.counts = {k: after[k] - self.before[k] for k in ("microsteps", "levels") if k in after}
            for key, value in self.before.items():
                if key in self.counts:
                    after[key] = value
        return False

    def replay(self, log):
        for line in self.lines:
            log(line)
        if self.counts:
            for key, value in self.counts.items():
                _prof.STATS[self.part][key] += value


def _change(new, old, init):
    scale = max(np.max(np.abs(new - init)), np.finfo(float).tiny)
    return np.max(np.abs(new - old)) / scale


def predictor(irc, init_mw_coords, mw_grad_full, euler_step_length):
    """Krylov predictor; ``(coords, exhausted, last)`` like the host loop, or None."""
    hessian = irc.mw_hessian
    if not isinstance(hessian, (torch.Tensor, np.ndarray)):
        return None
    act = np.asarray(irc._act_dofs)
    na = np.setdiff1d(np.arange(init_mw_coords.shape[0]), act)
    g0 = np.asarray(mw_grad_full[act], dtype=np.float64)
    norm0 = np.linalg.norm(g0)
    if not np.isfinite(norm0) or norm0 == 0.0:
        return None
    g_na = np.asarray(mw_grad_full[na], dtype=np.float64)
    norm_na = np.linalg.norm(g_na)
    if not np.isfinite(norm_na):
        return None
    w_na = float(np.sum((g_na / irc._m_sqrt[na]) ** 2) / norm_na**2) if norm_na > 0 else 0.0
    inv_m2 = 1.0 / irc._m_sqrt[act] ** 2
    basis = _Basis([hessian], g0[:, None], "pred")
    tol = tolerance()
    limit = min(len(act), _PRED_MAX)

    def evaluate():
        m = basis.size
        T = basis.projected(0)
        M = basis.weights(inv_m2)
        gamma0 = basis.Q.T @ g0
        extra = 1 if norm_na > 0 else 0
        grad = np.concatenate((gamma0, [norm_na] * extra))

        def length(y):
            sigma = y[:m]
            value = sigma @ M @ sigma
            if extra:
                value += y[m] ** 2 * w_na
            return np.sqrt(value)

        def taylor(step):
            full = step.copy()
            full[:m] = gamma0 + T @ step[:m]
            return full

        trial = _Trial("pred")
        with trial:
            y, exhausted, last = irc._euler_predictor(
                np.zeros(m + extra), grad, euler_step_length, length, taylor,
                log=trial.lines.append,
            )
        coords = init_mw_coords.copy()
        coords[act] += basis.Q @ y[:m]
        if extra:
            coords[na] += (y[m] / norm_na) * g_na
        return coords, exhausted, last, trial

    try:
        previous = None
        while True:
            target = _PRED_FIRST if previous is None else basis.size + _PRED_STEP
            while basis.size < min(target, limit) and basis.grow(1):
                pass
            result = evaluate()
            final = basis.exhausted or basis.size >= len(act)
            if final or (
                previous is not None
                and previous[1:3] == result[1:3]
                and _change(result[0], previous[0], init_mw_coords) <= tol
            ):
                change = 0.0 if previous is None else _change(result[0], previous[0], init_mw_coords)
                result[3].replay(irc.log)
                irc.log(
                    f"Krylov predictor: {basis.size} Hessian products, change {change:.1e}."
                )
                _prof.count("pred", "krylov")
                return result[:3]
            if basis.size >= limit:
                break
            previous = result
    except Exception as exc:  # fall back to the exact loop
        irc.log(f"Krylov predictor failed ({exc!r}); using the exact loop.")
        _prof.count("pred", "fallbacks")
        return None
    irc.log(f"Krylov predictor did not converge with {basis.size} products; using the exact loop.")
    _prof.count("pred", "fallbacks")
    return None


def _snapshot(hessian):
    """Dense operator and rank-2 updates (U, C) behind one DWI snapshot."""
    base = getattr(hessian, "base", None)
    updates = getattr(hessian, "updates", None)
    if isinstance(base, (torch.Tensor, np.ndarray)) and updates is not None:
        return base, [(_host(U), _host(C)) for U, C in updates]
    if isinstance(hessian, (torch.Tensor, np.ndarray)):
        return hessian, []
    return None


def corrector(irc, init_mw_coords, step_length, dwi):
    """Krylov mBS corrector; the corrected active coordinates, or None."""
    from pysisyphus.irc.DWI import DWI

    try:
        (c1, c2), (e1, e2) = dwi.coords, dwi.energies
        (g1, g2), (h1, h2) = dwi.gradients, dwi.hessians
        n_exp = dwi.n
    except (AttributeError, TypeError, ValueError):
        return None
    snapshots = [_snapshot(h1), _snapshot(h2)]
    if None in snapshots:
        return None
    ops = []
    for op, _ in snapshots:
        if not any(op is known for known in ops):
            ops.append(op)
    which = [next(i for i, known in enumerate(ops) if known is op) for op, _ in snapshots]
    init = np.asarray(init_mw_coords, dtype=np.float64)
    c1, c2, g1, g2 = (np.asarray(v, dtype=np.float64) for v in (c1, c2, g1, g2))
    columns = [c2 - c1, init - c1, g1, g2]
    for _, updates in snapshots:
        for U, _ in updates:
            columns.extend(U.T)
    basis = _Basis(ops, np.stack(columns, axis=1), "corr")
    inv_m2 = 1.0 / irc._m_sqrt[irc._act_dofs] ** 2
    n_dof = init.shape[0]
    tol = tolerance()

    def evaluate():
        Q = basis.Q
        T_ops = [basis.projected(i) for i in range(len(ops))]
        reduced = DWI(n=n_exp)
        for (_, updates), i, c, e, g in zip(snapshots, which, (c1, c2), (e1, e2), (g1, g2)):
            T = T_ops[i].copy()
            for U, C in updates:
                Uq = Q.T @ U
                T -= Uq @ C @ Uq.T
            reduced.update(Q.T @ (c - init), e, Q.T @ g, T)
        M = basis.weights(inv_m2)

        def length(z):
            return np.sqrt(z @ M @ z)

        trial = _Trial("corr")
        with trial:
            z, oscillation = irc._mbs(
                np.zeros(Q.shape[1]), step_length, reduced, length, trial.lines.append,
                n_dof=n_dof,
            )
        return init + Q @ z, oscillation, trial

    try:
        previous = None
        blocks = 0
        while True:
            target = _CORR_FIRST if previous is None else blocks + _CORR_STEP
            while blocks < min(target, _CORR_MAX) and basis.grow():
                blocks += 1
            result = evaluate()
            final = basis.exhausted
            if final or (
                previous is not None
                and previous[1] == result[1]
                and _change(result[0], previous[0], init) <= tol
            ):
                change = 0.0 if previous is None else _change(result[0], previous[0], init)
                result[2].replay(irc.log)
                if result[1]:
                    irc._warn_oscillation(result[1])
                irc.log(
                    f"Krylov corrector: {blocks} blocks, {basis.size} columns, "
                    f"change {change:.1e}."
                )
                _prof.count("corr", "krylov")
                return result[0]
            if blocks >= _CORR_MAX:
                break
            previous = result
    except Exception as exc:  # fall back to the exact loop
        irc.log(f"Krylov corrector failed ({exc!r}); using the exact loop.")
        _prof.count("corr", "fallbacks")
        return None
    irc.log(f"Krylov corrector did not converge with {blocks} blocks; using the exact loop.")
    _prof.count("corr", "fallbacks")
    return None
