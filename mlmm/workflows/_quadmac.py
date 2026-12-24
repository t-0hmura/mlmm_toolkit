"""Quadratically coupled macro step (QuadMac) for ML/MM optimization.

After Vreven, Frisch, Kudin, Schlegel & Morokuma, Mol. Phys. 2006, 104, 701
(10.1080/00268970500417846):

* the macro step solves the RFO equations of all ML and movable MM coordinates
  (Eq. 19), so the ML-MM coupling enters at second order;
* only the high-level part of the ONIOM Hessian is updated, with the gradient of
  the high-level model alone (p. 708). MM relaxation moves no model atom, so it
  cannot leak into the secant pair;
* every MM contribution is analytical at the current geometry;
* the equations are solved by a Davidson iteration that uses the Hessian only in
  products with vectors (p. 706).

The Davidson subspace carries the restricted step of the wrapped optimizer. For a
minimization that is RFO, as in the paper; for a TS it is partitioned RFO, which
the paper does not cover. The lowest modes are converged together with the step,
so a negative curvature of the environment is followed downhill.
"""

from __future__ import annotations

import numpy as np
import torch

from pysisyphus._array import as_numpy
from pysisyphus.tsoptimizers.TSHessianOptimizer import TSHessianOptimizer

N_LOW = 6              # lowest modes converged besides the followed one
KEEP = 12              # Ritz vectors carried over to the next cycle
STEP_TOL = 1.0e-3      # residual of the step equations relative to |g|
MODE_TOL = 2.0e-5      # residual of the low modes (Hartree/bohr^2)
MAX_ITER = 150
MAX_DIM = 300
MIN_SHIFT = 1.0e-4     # smallest shift of the preconditioner (Hartree/bohr^2)
REBUILD_ITER = 10      # iterations that trigger a new preconditioner


def orthonormal(basis, vectors):
    """Orthonormalize ``vectors`` against ``basis`` and drop dependent ones."""
    x = vectors
    for _ in range(2):
        if basis is not None:
            x = x - basis @ (basis.T @ x)
        norms = torch.linalg.norm(x, dim=0)
        x = x[:, norms > 0]
        if x.shape[1] == 0:
            return x
        x = x / torch.linalg.norm(x, dim=0)
        q, r = torch.linalg.qr(x)
        x = q[:, torch.abs(torch.diagonal(r)) > 1.0e-8]
    return x


def shifted_inverse(hessian, modes, eigvals, shift):
    """fp32 inverse of the shifted, positive definite Hessian as a preconditioner.

    ``shift`` is that of the step equations. ``modes`` with negative ``eigvals``
    are mirrored, and the shift grows until the Cholesky factorization exists.
    """
    vectors = modes[:, eigvals < 0].to(torch.float32)
    mirror = 2.0 * eigvals[eigvals < 0].abs().to(torch.float32)
    while True:
        matrix = hessian.to(torch.float32, copy=True)
        matrix.addmm_(vectors * mirror, vectors.T)
        matrix.diagonal().add_(shift)
        factor, info = torch.linalg.cholesky_ex(matrix)
        del matrix
        if int(info) == 0:
            return torch.cholesky_inverse(factor)
        shift *= 4.0


def quadmac_optimizer_class(base, macro_positions, seed_coords=None):
    """Extend RS-P-RFO (TS) or RFOptimizer (minimum) with the coupled macro step.

    ``macro_positions`` are the ML and link-parent DOFs within the ordered
    active (ML + link parent + movable MM) DOFs. ``seed_coords`` are the
    coordinates of the first Hessian when the MM atoms have moved since then.
    """
    ml = np.asarray(macro_positions, dtype=int)
    saddle = issubclass(base, TSHessianOptimizer)

    class QuadMacOptimizer(base):
        def __init__(self, geometry, **kwargs):
            super().__init__(geometry, **kwargs)
            self._max_atom_requested = self.trust_norm == "max_atom"
            if saddle:
                # Selects the scalar restriction that asks _trust_step_norm below.
                self.trust_norm = "max_atom"
            self._modes = None
            self._mode_eigvals = None
            self._preconditioner = None
            self._mm_gradients = []
            self._seed_coords = seed_coords
            self.quadmac_stats = {"cycles": 0, "iterations": 0, "products": 0,
                                  "preconditioners": 0, "full": 0}

        def _active_dofs(self):
            active = self.active_dof_indices
            return np.arange(self.geometry.cart_coords.size) if active is None else np.asarray(active)

        # ---- Hessian: updated high level + analytical MM ----

        def _coupled_hessian(self, high):
            """MM Hessian at the current geometry plus the high-level block."""
            H = self.geometry.calculator.get_mm_oniom_hessian(self.geometry.cart_coords).to(high)
            index = torch.as_tensor(ml, device=H.device)
            H[index[:, None], index] += high
            # Travels with the matrix, so a rejected trial restores both.
            H.quadmac_high = high
            return H

        def _split_high(self, hessian):
            """Separate a fresh total Hessian into high level and MM, on its device."""
            coords, self._seed_coords = self._seed_coords, None
            seeded = coords is not None
            mm = self.geometry.calculator.get_mm_oniom_hessian(
                coords if seeded else self.geometry.cart_coords
            )
            if torch.is_tensor(hessian):
                mm = mm.to(hessian.device)
            index = torch.as_tensor(ml, device=mm.device)
            high = torch.as_tensor(hessian).to(mm)[index[:, None], index]
            high = high - mm[index[:, None], index]
            high = 0.5 * (high + high.T)
            if seeded:
                return self._coupled_hessian(high)
            mm[index[:, None], index] += high
            mm.quadmac_high = high
            return mm

        def _mm_gradient(self, cart_coords):
            for coords, gradient in self._mm_gradients:
                if np.array_equal(coords, cart_coords):
                    return gradient
            gradient = self.geometry.calculator.get_mm_oniom_gradient(cart_coords)
            self._mm_gradients = [*self._mm_gradients[-1:], (cart_coords.copy(), gradient)]
            return gradient

        def update_hessian(self):
            recalc_in = self.hessian_recalc_in
            due = recalc_in is not None and recalc_in <= 1
            if self.hessian_recalc_adapt and self.adapt_norm:
                norm = np.linalg.norm(self.forces[-1])
                due = due or norm <= self.adapt_norm / self.hessian_recalc_adapt
            if due:
                super().update_hessian()  # a fresh Hessian; split in _hessian_system
                return
            if recalc_in is not None:
                self.hessian_recalc_in = recalc_in - 1
            dofs = self._active_dofs()[ml]
            old, new = self.cart_coords[-2], self.cart_coords[-1]
            dx = new - old
            dg = (-self.forces[-1] - self._mm_gradient(new)) - (
                -self.forces[-2] - self._mm_gradient(old)
            )
            high = self.H.quadmac_high
            dx, dg = (torch.as_tensor(v[dofs]).to(high) for v in (dx, dg))
            change, key = self.hessian_update_func(high, dx, dg)
            self.log(f"Did {key} update of the high-level Hessian.")
            self.H = self._coupled_hessian(high + change)

        def _relaxed_geometry_system(self):
            # The recheck keeps the high-level model; the MM part follows the atoms.
            self.H = self._coupled_hessian(self.H.quadmac_high)
            return super()._relaxed_geometry_system()

        # ---- Step: restricted P-RFO in a Davidson subspace ----

        def _trust_step_norm(self, step, *, full=False):
            """L2 norm of the ML part; the MM part may move by the same rms."""
            if not saddle or self._max_atom_requested:
                return super()._trust_step_norm(step, full=full)
            flat = np.asarray(as_numpy(step), dtype=float).reshape(-1)
            active = self._active_dofs()
            if full or flat.size != active.size:
                flat = flat[active]
            ml2 = float(np.sum(flat[ml] ** 2))
            mm2 = float(np.sum(flat ** 2)) - ml2
            n_mm = flat.size - ml.size
            return float(np.sqrt(max(ml2, max(mm2, 0.0) * ml.size / max(n_mm, 1))))

        def _hessian_system(self, gradient_full):
            if getattr(self.H, "quadmac_high", None) is None:
                # A fresh Hessian (start, recalculation or exact check).
                self.H = self._split_high(self.H)
                return self._full_system(gradient_full)
            if (
                # The subspace can miss a mode that hardly couples to the gradient,
                # so the check that ends a run sees every mode.
                self._rechecking_relaxed_geometry
                # Fewer than three frozen atoms leave rigid motions free; only
                # the full diagonalization removes them.
                or self._rigid_projected_hessian(self.H) is not self.H
                # The first subspace holds only the lowest modes.
                or (saddle and max(self.roots) >= KEEP)
            ):
                return self._full_system(gradient_full)
            self.cur_H = None
            system = self._reduced_system(self.active_from_full(
                torch.from_numpy(np.asarray(gradient_full)).to(self.H)
            ))
            if system is None:
                self.log("Davidson iteration not converged; full diagonalization.")
                return self._full_system(gradient_full)
            self.cur_H = self.H
            return system

        def _full_system(self, gradient_full):
            self.quadmac_stats["full"] += 1
            system = super()._hessian_system(gradient_full)
            _, _, eigvals, eigvecs = system
            self._modes = eigvecs[:, :KEEP].clone()
            self._mode_eigvals = eigvals[:KEEP].clone()
            self._preconditioner = None
            return system

        def _follow(self, eigvals, eigvecs):
            """Index of the followed reaction mode; the selection itself is not kept."""
            names = ("roots", "ts_modes", "ts_mode_eigvals", "_physical_ts_mode")
            state = [getattr(self, name) for name in names]
            self.update_ts_mode(eigvals, eigvecs)
            root = int(self.roots[0])
            for name, value in zip(names, state):
                setattr(self, name, value)
            return root

        def _saddle_step(self, eigvals, eigvecs, projected, root):
            """Step coefficients and shifts of the restricted P-RFO equations."""
            rest = [i for i in range(eigvals.size) if i != root]
            step = self._max_atom_prfo_step(
                eigvals, eigvecs, projected, np.zeros_like(projected), [root], rest,
            )
            alpha = self._last_atomic_trust["alpha"]
            shifts = np.zeros_like(eigvals)
            for indices, kind in (([root], "max"), (rest, "min")):
                solution = self.solve_rfo_secular(
                    eigvals[indices], projected[indices], alpha, kind=kind,
                )
                if solution is None:
                    raise ZeroDivisionError("uncoupled RFO root")
                shifts[indices] = alpha * solution[1]
            return step, shifts, -float(shifts[rest[0]])

        def _minimum_step(self, eigvals, projected, gradient):
            """Step coefficients and shifts of the restricted RFO or Newton equations."""
            step_func, _ = self.get_step_func(eigvals, as_numpy(gradient))
            step = np.asarray(step_func(eigvals, np.eye(eigvals.size), projected))
            largest = int(np.argmax(np.abs(step)))
            shift = -projected[largest] / step[largest] - eigvals[largest]
            return step, np.full_like(eigvals, -shift), float(shift)

        def _reduced_system(self, gradient):
            H, stats = self.H, self.quadmac_stats
            norm = float(torch.linalg.norm(gradient))
            start = [self._modes]
            if saddle:
                start.append(torch.as_tensor(self.ts_modes).to(H).reshape(-1, H.shape[0]).T)
            if norm > 0.0:
                start.append(gradient[:, None] / norm)
            basis = orthonormal(None, torch.cat(start, 1))
            products = H @ basis
            rebuilt = False
            shift = MIN_SHIFT
            stats["cycles"] += 1
            for iteration in range(1, MAX_ITER + 1):
                small = as_numpy(basis.T @ products)
                eigvals, rotation = np.linalg.eigh(0.5 * (small + small.T))
                rotation = torch.as_tensor(rotation).to(H)
                ritz, h_ritz = basis @ rotation, products @ rotation
                theta = torch.as_tensor(eigvals).to(H)

                root = self._follow(theta, ritz) if saddle else 0
                wanted = sorted({*range(min(max(N_LOW, root + 2), eigvals.size)), root})
                residuals = h_ritz[:, wanted] - ritz[:, wanted] * theta[wanted]
                open_modes = torch.linalg.norm(residuals, dim=0) > MODE_TOL
                new = [residuals[:, open_modes]]
                if norm > 0.0:
                    projected = as_numpy(ritz.T @ gradient)
                    try:
                        if saddle:
                            step, shifts, shift = self._saddle_step(
                                eigvals, as_numpy(ritz), projected, root,
                            )
                        else:
                            step, shifts, shift = self._minimum_step(
                                eigvals, projected, gradient,
                            )
                    except (ZeroDivisionError, ValueError):
                        return None
                    residual = h_ritz @ torch.as_tensor(step).to(H) + gradient
                    residual -= ritz @ torch.as_tensor(shifts * step).to(H)
                    shift = max(MIN_SHIFT, shift)
                    if float(torch.linalg.norm(residual)) > STEP_TOL * norm:
                        new.append(residual[:, None])
                new = torch.cat(new, 1)
                if new.shape[1] == 0:
                    stats["iterations"] += iteration
                    self._modes = ritz[:, :KEEP].clone()
                    self._mode_eigvals = theta[:KEEP].clone()
                    theta, ritz = self.filter_small_eigvals(theta, ritz)
                    self.log(
                        f"Davidson iteration converged in {iteration} iterations "
                        f"with {basis.shape[1]} vectors."
                    )
                    return gradient, H, theta, ritz

                kept, kept_shift = self._preconditioner or (None, shift)
                if kept is None or (not rebuilt and (
                    iteration > REBUILD_ITER or not 1 / 3 < shift / kept_shift < 3
                )):
                    kept = self._preconditioner = None
                    kept = shifted_inverse(H, ritz[:, :KEEP], theta[:KEEP], shift)
                    self._preconditioner = (kept, shift)
                    stats["preconditioners"] += 1
                    rebuilt = True
                new = new / torch.linalg.norm(new, dim=0)
                new = (kept @ new.to(torch.float32)).to(H)
                new = orthonormal(basis, new / torch.linalg.norm(new, dim=0))
                if new.shape[1] == 0 or basis.shape[1] + new.shape[1] > MAX_DIM:
                    return None
                basis = torch.cat([basis, new], 1)
                products = torch.cat([products, H @ new], 1)
                stats["products"] += new.shape[1]
            return None

    return QuadMacOptimizer
