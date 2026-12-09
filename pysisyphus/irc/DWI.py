# [1] https://aip.scitation.org/doi/10.1063/1.1724823
#     Hratchian, 2004
# [2] https://aip.scitation.org/doi/pdf/10.1063/1.475419?class=pdf
#     Thompson, 1998

from collections import deque

import numpy as np

import torch

from pysisyphus.irc import _irc_profile as _prof


class _HessianHistory:
    """A snapshot represented by its current base minus subsequent updates."""

    def __init__(self, hessian):
        self.base = hessian
        self.updates = []

    def __matmul__(self, step):
        curvature = self.base @ step
        for U, C in self.updates:
            curvature.addmv_(U, C @ (U.t() @ step), alpha=-1)
        return curvature

    @property
    def dtype(self):
        return self.base.dtype

    @property
    def device(self):
        return self.base.device


def taylor(energy, gradient, hessian, step):
    """Taylor series expansion of the energy to second order."""
    if isinstance(hessian, torch.Tensor):
        step_t = torch.as_tensor(step, dtype=hessian.dtype, device=hessian.device)
        return energy + step @ gradient + 0.5 * (step_t @ hessian @ step_t).item()
    elif isinstance(hessian, _HessianHistory):
        step_t = torch.as_tensor(step, dtype=hessian.dtype, device=hessian.device)
        return energy + step @ gradient + 0.5 * (step_t @ (hessian @ step_t)).item()
    else:
        return energy + step @ gradient + 0.5 * step @ hessian @ step


def taylor_grad(gradient, hessian, step):
    """Gradient of a Taylor series expansion of the energy to second order."""
    if isinstance(hessian, (torch.Tensor, _HessianHistory)):
        step_t = torch.as_tensor(step, dtype=hessian.dtype, device=hessian.device)
        return gradient + (hessian @ step_t).cpu().numpy()
    else:
        return gradient + hessian @ step


def _taylor_energy_and_gradient(energy, gradient, hessian, step):
    """Evaluate both derivatives using one Hessian-vector product."""
    if isinstance(hessian, (torch.Tensor, _HessianHistory)):
        device = hessian.device
        with _prof.timed("corr", "h2d", device):
            step_t = torch.as_tensor(step, dtype=hessian.dtype, device=device)
        with _prof.timed("corr", "mv", device, passes=1):
            curvature = hessian @ step_t
            quadratic = step_t @ curvature
        with _prof.timed("corr", "d2h", device):
            quadratic = quadratic.item()
            curvature = curvature.cpu().numpy()
    else:
        curvature = hessian @ step
        quadratic = step @ curvature
    return energy + step @ gradient + 0.5 * quadratic, gradient + curvature


class DWI:

    def __init__(self, n=4, maxlen=2):
        """Distance weighted interpolation."""

        self.n = int(n)
        assert self.n > 0
        assert (self.n % 2) == 0
        self.maxlen = maxlen
        assert self.maxlen == 2, \
            "Right now only maxlen=2 is supported!"

        # Using FIFO deques for easy updating of the lists
        self.coords = deque(maxlen=self.maxlen)
        self.energies = deque(maxlen=self.maxlen)
        self.gradients = deque(maxlen=self.maxlen)
        self.hessians = deque(maxlen=self.maxlen)
    
    def update(
        self, coords, energy, gradient, hessian, *, copy_hessian=False, track_hessian=False
    ):
        # Evict the oldest dense Hessian before allocating its replacement.
        # ``deque(maxlen=...)`` would otherwise evaluate a caller-side clone
        # first and only then release the old matrix, increasing peak memory.
        if len(self.coords) == self.maxlen:
            self.coords.popleft()
            self.energies.popleft()
            self.gradients.popleft()
            self.hessians.popleft()
        if track_hessian:
            # EulerPC notifies us before replacing the base or after updating
            # it in place. NumPy uses independent host snapshots throughout.
            hessian = (
                _HessianHistory(hessian) if isinstance(hessian, torch.Tensor) else hessian.copy()
            )
        elif copy_hessian:
            if isinstance(hessian, torch.Tensor):
                hessian = hessian.detach().clone()
            else:
                hessian = hessian.copy()
        self.coords.append(coords)
        self.energies.append(energy)
        self.gradients.append(gradient)
        self.hessians.append(hessian)

        assert len(self.coords) == len(self.energies) \
               == len(self.gradients) == len(self.hessians)

    def track_rank2_update(self, hessian, U, C):
        """Keep each live snapshot valid across a Bofill update of its base."""
        for history in self.hessians:
            if isinstance(history, _HessianHistory) and history.base is hessian:
                history.updates.append((U, C))

    def freeze_hessian(self, hessian):
        """Preserve live snapshots before a dense update or base replacement."""
        snapshot = None
        for history in self.hessians:
            if isinstance(history, _HessianHistory) and history.base is hessian:
                if snapshot is None:
                    snapshot = hessian.detach().to(device="cpu", copy=True)
                history.base = snapshot
                history.updates = [(U.cpu(), C.cpu()) for U, C in history.updates]

    def interpolate(self, at_coords, gradient=False):
        """See [1] Eq. (25) - (29)"""
        c1, c2 = self.coords

        dx1 = at_coords - c1
        dx2 = at_coords - c2

        dx1_norm = np.linalg.norm(dx1)
        dx2_norm = np.linalg.norm(dx2)
        dx1_norm_n = dx1_norm**self.n
        dx2_norm_n = dx2_norm**self.n

        denom = dx1_norm**self.n + dx2_norm**self.n
        w1 = dx2_norm_n / denom
        w2 = dx1_norm_n / denom

        e1, e2 = self.energies
        g1, g2 = self.gradients
        h1, h2 = self.hessians

        if not gradient:
            return w1 * taylor(e1, g1, h1, dx1) + w2 * taylor(e2, g2, h2, dx2)

        t1, t1_grad = _taylor_energy_and_gradient(e1, g1, h1, dx1)
        t2, t2_grad = _taylor_energy_and_gradient(e2, g2, h2, dx2)
        E_dwi = w1 * t1 + w2 * t2

        # The gradient of dx2_norm_n w.r.t the coordinates is formulated with
        # **2n instead of **n, so the square root can be easily reduced.
        # sqrt(x)**2n = x**(1/2)**2n = x**n
        #
        # Thats why we do the following calculations with n/2.
        # of n.
        n_2 = self.n // 2
        dx1_norm_n_grad = 2 * n_2 * dx1_norm**(2*n_2-2) * dx1
        dx2_norm_n_grad = 2 * n_2 * dx2_norm**(2*n_2-2) * dx2
        w1_grad = (dx2_norm_n_grad*dx1_norm_n  - dx1_norm_n_grad*dx2_norm_n) / denom**2
        w2_grad = -w1_grad

        # E_dwi = w1(x)*T1(x) + w2(x)*T2(x)
        #
        # dE_DWI / dx = dw1(x)*T1(x) + w1(x)*dT1(x) + dw2(x)*T2(x) + w2*dT2(x)
        grad_dwi = w1_grad*t1 + w1*t1_grad + w2_grad*t2 + w2*t2_grad

        return E_dwi, grad_dwi

    def __repr__(self):
        return f"DWI(n={self.n}, maxlen={self.maxlen})"
