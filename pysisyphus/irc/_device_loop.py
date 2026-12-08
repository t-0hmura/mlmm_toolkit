"""Device-resident Euler loops for the EulerPC predictor and mBS corrector.

The host loops evaluate one Hessian-vector product per microstep and copy the
result back to NumPy, so every microstep waits for the device. These loops
keep the coordinates and gradients on the Hessian's device and advance a
chunk of microsteps without synchronizing; only the per-microstep scalars that
decide where the integration stops (lengths, gradient norms, oscillation
norms) are read back once per chunk. The caller then replays the host loop's
decisions on those scalars, so the stopping point, logs and errors are the
host loop's. The arithmetic is the host loop's as well; only the order of
the floating-point reductions in norms and products differs, so results agree
to rounding.

In the corrector, two DWI snapshots that share one dense base Hessian (the
tracked snapshots of the mlmm IRC) are applied with one two-column product,
which reads the dense matrix once instead of twice.

Each device microstep launches a few dozen small kernels. Below
``AUTO_MIN_DOFS`` rows the product is shorter than those launches, and the
host loops stay faster.

``PYSIS_IRC_DEVICE_LOOP`` selects the loops: ``auto`` (default) on a float64
CUDA Hessian with at least ``AUTO_MIN_DOFS`` rows, ``1`` on any float64 torch
Hessian (also on the CPU, used by the tests), ``0`` never.
"""

import math
import os

import numpy as np
import torch

from pysisyphus.irc import _irc_profile as _prof

_FIRST_CHUNK = 32
_MAX_CHUNK = 256
AUTO_MIN_DOFS = 3000


def _mode():
    value = os.environ.get("PYSIS_IRC_DEVICE_LOOP", "auto").strip().lower()
    if value in ("0", "off", "false", "no"):
        return "off"
    if value in ("1", "on", "true", "yes"):
        return "on"
    return "auto"


def _dense_parts(hessian):
    """Dense tensors behind a Hessian or a tracked snapshot, else None."""
    if isinstance(hessian, torch.Tensor):
        return [hessian]
    base = getattr(hessian, "base", None)
    updates = getattr(hessian, "updates", None)
    if isinstance(base, torch.Tensor) and updates is not None:
        return [base] + [t for pair in updates for t in pair]
    return None


def device_for(*hessians):
    """Device on which the loops may run for these Hessians, else None."""
    mode = _mode()
    if mode == "off":
        return None
    tensors = []
    for hessian in hessians:
        parts = _dense_parts(hessian)
        if parts is None:
            return None
        tensors.extend(parts)
    device = tensors[0].device
    if any(t.device != device or t.dtype != torch.float64 for t in tensors):
        return None
    if mode == "on" and device.type in ("cuda", "cpu"):
        return device
    if device.type == "cuda" and tensors[0].shape[0] >= AUTO_MIN_DOFS:
        return device
    return None


def next_chunk(done, budget, length, target, rate):
    """Microsteps to run next: enough to reach ``target`` at ``rate``."""
    left = budget - done
    if rate is None or not rate > 0.0:
        return min(_FIRST_CHUNK, left)
    wanted = int(math.ceil(max(target - length, 0.0) / rate)) + 2
    return max(1, min(wanted, _MAX_CHUNK, left))


class PredictorLoop:
    """Euler integration on the second-order Taylor surface of the predictor."""

    def __init__(self, hessian, act_dofs, init_full, grad_full, grad_act, m_sqrt_full, step):
        device, dtype = hessian.device, hessian.dtype

        def tensor(array):
            return torch.as_tensor(np.asarray(array), dtype=dtype, device=device)

        self.hessian = hessian
        self.act = torch.as_tensor(np.asarray(act_dofs, dtype=np.int64), device=device)
        self.init = tensor(init_full)
        self.m_sqrt = tensor(m_sqrt_full)
        self.grad_act = tensor(grad_act)
        self.step = float(step)
        self.coords = self.init.clone()
        self.grad = tensor(grad_full).clone()
        self.first_grad = self.grad
        self.history = None
        self.offset = 0

    def gradient(self, coords):
        step = coords - self.init
        grad = step.clone()
        grad[self.act] = torch.addmv(self.grad_act, self.hessian, step[self.act])
        return grad

    def advance(self, n):
        """Run ``n`` microsteps; return the lengths and gradient norms before each."""
        history = torch.empty((n, self.coords.numel()), dtype=self.coords.dtype, device=self.coords.device)
        scalars = torch.empty((2, n), dtype=self.coords.dtype, device=self.coords.device)
        for j in range(n):
            history[j] = self.coords
            scalars[0, j] = torch.linalg.vector_norm((self.coords - self.init) / self.m_sqrt)
            grad_norm = torch.linalg.vector_norm(self.grad)
            scalars[1, j] = grad_norm
            self.coords = self.coords + (self.step * -self.grad) / grad_norm
            self.grad = self.gradient(self.coords)
        _prof.count("pred", "passes", n)
        _prof.count("pred", "chunks")
        self.history = history
        lengths, grad_norms = scalars.cpu().numpy()
        return lengths, grad_norms

    def state(self, j, first):
        """Coordinates and gradient before microstep ``j`` of the last chunk."""
        coords = self.history[j]
        grad = self.first_grad if first and j == 0 else self.gradient(coords)
        return coords.cpu().numpy(), grad.cpu().numpy()

    def coords_at(self, j):
        return self.history[j].cpu().numpy()

    def final_coords(self):
        return self.coords.cpu().numpy()


class CorrectorLoop:
    """Normalized steepest descent on the distance-weighted interpolation."""

    def __init__(self, dwi, init_act, m_sqrt_act, device):
        dtype = torch.float64

        def tensor(array):
            return torch.as_tensor(np.asarray(array), dtype=dtype, device=device)

        c1, c2 = dwi.coords
        e1, e2 = dwi.energies
        g1, g2 = dwi.gradients
        self.h1, self.h2 = dwi.hessians
        self.n = dwi.n
        self.c1, self.c2 = tensor(c1), tensor(c2)
        self.e1, self.e2 = float(e1), float(e2)
        self.g1, self.g2 = tensor(g1), tensor(g2)
        self.init = tensor(init_act)
        self.m_sqrt = tensor(m_sqrt_act)
        base1 = getattr(self.h1, "base", None)
        self.shared_base = base1 is not None and base1 is getattr(self.h2, "base", None)
        self.history = None

    def curvatures(self, dx1, dx2):
        if self.shared_base:
            both = self.h1.base @ torch.stack((dx1, dx2), dim=1)
            pairs = []
            for col, (history, dx) in enumerate(((self.h1, dx1), (self.h2, dx2))):
                curvature = both[:, col].contiguous()
                for U, C in history.updates:
                    curvature.addmv_(U, C @ (U.t() @ dx), alpha=-1)
                pairs.append(curvature)
            _prof.count("corr", "passes")
            return pairs
        _prof.count("corr", "passes", 2)
        return self.h1 @ dx1, self.h2 @ dx2

    def gradient(self, coords):
        """DWI gradient of the host ``DWI.interpolate(..., gradient=True)``."""
        dx1 = coords - self.c1
        dx2 = coords - self.c2
        dx1_norm = torch.linalg.vector_norm(dx1)
        dx2_norm = torch.linalg.vector_norm(dx2)
        dx1_norm_n = dx1_norm**self.n
        dx2_norm_n = dx2_norm**self.n
        denom = dx1_norm**self.n + dx2_norm**self.n
        w1 = dx2_norm_n / denom
        w2 = dx1_norm_n / denom

        curv1, curv2 = self.curvatures(dx1, dx2)
        t1 = self.e1 + dx1 @ self.g1 + 0.5 * (dx1 @ curv1)
        t2 = self.e2 + dx2 @ self.g2 + 0.5 * (dx2 @ curv2)
        t1_grad = self.g1 + curv1
        t2_grad = self.g2 + curv2

        n_2 = self.n // 2
        dx1_norm_n_grad = 2 * n_2 * dx1_norm**(2 * n_2 - 2) * dx1
        dx2_norm_n_grad = 2 * n_2 * dx2_norm**(2 * n_2 - 2) * dx2
        w1_grad = (dx2_norm_n_grad * dx1_norm_n - dx1_norm_n_grad * dx2_norm_n) / denom**2
        w2_grad = -w1_grad
        return w1_grad * t1 + w1 * t1_grad + w2_grad * t2 + w2 * t2_grad

    def start_level(self):
        self.coords = self.init.clone()
        self.length = torch.zeros((), dtype=self.init.dtype, device=self.init.device)
        self.previous = None

    def advance(self, n, step):
        """Run ``n`` microsteps of one level.

        Returns, per microstep, the length before it, the gradient norm and the
        oscillation norm after it (``inf`` when there is no earlier point).
        """
        coords_t = self.coords
        history = torch.empty((n, coords_t.numel()), dtype=coords_t.dtype, device=coords_t.device)
        scalars = torch.empty((3, n), dtype=coords_t.dtype, device=coords_t.device)
        for j in range(n):
            history[j] = self.coords
            scalars[0, j] = self.length
            gradient = self.gradient(self.coords)
            grad_norm = torch.linalg.vector_norm(gradient)
            scalars[1, j] = grad_norm
            start = self.coords
            self.coords = self.coords + (step * -gradient) / grad_norm
            self.length = torch.linalg.vector_norm((self.coords - self.init) / self.m_sqrt)
            if self.previous is None:
                scalars[2, j] = math.inf
            else:
                scalars[2, j] = torch.linalg.vector_norm(self.coords - self.previous)
            self.previous = start
        _prof.count("corr", "chunks")
        self.history = history
        lengths, grad_norms, osc_norms = scalars.cpu().numpy()
        return lengths, grad_norms, osc_norms

    def coords_at(self, j):
        return self.history[j].cpu().numpy()
