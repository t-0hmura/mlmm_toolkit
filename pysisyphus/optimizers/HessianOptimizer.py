from math import sqrt
from pathlib import Path
import weakref
from typing import Literal, Optional

import numpy as np
from scipy.optimize import root_scalar

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.Geometry import Geometry
from pysisyphus.helpers_pure import rms
# from pysisyphus.io.hessian import save_hessian
from pysisyphus.optimizers.guess_hessians import (
    get_guess_hessian,
    xtb_hessian,
    HessInit,
)
from pysisyphus.optimizers.hessian_updates import (
    bfgs_update,
    flowchart_update,
    damped_bfgs_update,
    bofill_update,
    bofill_cpu_offload_enabled,
    ts_bfgs_update,
    ts_bfgs_update_org,
    ts_bfgs_update_revised,
)
from pysisyphus.optimizers.Optimizer import Optimizer
from pysisyphus.optimizers.exceptions import OptimizationError

from pysisyphus.helpers import array2string
import torch

# Dispatch between torch and NumPy at sites where both APIs share the
# same name and semantics. It is used only at
# sites where the torch and numpy APIs share both the name and the semantics
# (`xp.linalg.eigh`, `xp.isfinite`, `xp.nan_to_num`, ...). Sites that use
# torch-specific ops (`index_select`, `matmul`, `.clone()`) keep their inline
# isinstance branches because the corresponding numpy code is structurally
# different, not just a different module.
from pysisyphus._array import get_xp, active_square, as_numpy, to_xp

def dummy_hessian_update(H, dx, dg):
    if isinstance(H, torch.Tensor):
        return torch.zeros_like(H), "no"
    return np.zeros_like(H), "no"


HESS_UPDATE_FUNCS = {
    "none": dummy_hessian_update,
    None: dummy_hessian_update,
    False: dummy_hessian_update,
    "bfgs": bfgs_update,
    "damped_bfgs": damped_bfgs_update,
    "flowchart": flowchart_update,
    "bofill": bofill_update,
    "ts_bfgs": ts_bfgs_update,
    "ts_bfgs_org": ts_bfgs_update_org,
    "ts_bfgs_rev": ts_bfgs_update_revised,
}
HessUpdate = Literal[
    "none",
    None,
    False,
    "bfgs",
    "damped_bfgs",
    "flowchart",
    "bofill",
    "ts_bfgs",
    "ts_bfgs_org",
    "ts_bfgs_rev",
]


def _keep_update_eigensystem(optimizer, H, eigvals, eigvecs):
    """Keep eigh(optimizer.H) for the next TS-BFGS update of this same matrix.

    The single-pair TS-BFGS update diagonalizes exactly this matrix again.
    Torch results wait on the host with unchanged strides: filtering may
    reuse the eigenvector storage, and the device need not hold them during
    the next gradient.
    """
    optimizer._update_eigensystem = None
    if (
        H is not optimizer.H
        or getattr(optimizer, "hessian_update_func", None) is not ts_bfgs_update
        or getattr(optimizer, "hessian_update_window", 1) >= 2
        or getattr(H, "requires_grad", False)
    ):
        return
    version = None
    if isinstance(H, torch.Tensor):
        version = H._version
        eigvals = eigvals.to("cpu", copy=True)
        eigvecs = eigvecs.to("cpu", copy=True)
    optimizer._update_eigensystem = (weakref.ref(H), version, eigvals, eigvecs)


def _take_update_eigensystem(optimizer, H):
    """Return the kept eigh(H) once, if H is the same unchanged matrix."""
    kept = getattr(optimizer, "_update_eigensystem", None)
    if kept is None:
        return None
    optimizer._update_eigensystem = None
    matrix, version, eigvals, eigvecs = kept
    if matrix() is not H or (version is not None and H._version != version):
        return None
    if isinstance(H, torch.Tensor):
        eigvals, eigvecs = eigvals.to(H.device), eigvecs.to(H.device)
    return eigvals, eigvecs


_SECULAR_EPS = np.finfo(np.float64).eps


def _lowest_secular_root(origin, weight, delta, weights, max_iter):
    """Return ``tau < 0`` such that ``origin + tau`` is the lowest RFO root.

    The root solves ``t + origin - weight/t - sum(weights/(t - delta)) = 0``
    with ``weight > 0`` at the lowest coupled pole and ``delta > 0`` for the
    others. The nearest pole stays exact and the remaining sum is replaced by
    its tangent (fixed-weight secular iteration, as in LAPACK dlaed4). That
    sum is concave below its poles, so the iterates decrease monotonically
    towards the root. Working with ``tau`` keeps the distance to the pole
    accurate when the root and the pole agree in all leading digits.
    Returns ``None`` if the iteration does not settle within ``max_iter``.
    """
    tau = 0.0
    for _ in range(max_iter):
        q = tau - delta
        terms = weights / q
        rest = float(terms.sum())
        if tau < 0.0:
            value = origin + tau - weight / tau - rest
            scale = abs(origin) + abs(tau) - weight / tau - rest
            if abs(value) <= 8.0 * _SECULAR_EPS * scale:
                return tau
        curvature = float((terms / q).sum())
        a = 1.0 + curvature
        b = origin - rest - curvature * tau
        root = sqrt(b * b + 4.0 * a * weight)
        new = -(b + root) / (2.0 * a) if b >= 0.0 else -2.0 * weight / (root - b)
        if not (np.isfinite(new) and new < 0.0):
            return None
        if tau < 0.0 and tau - new <= 2.0 * _SECULAR_EPS * -tau:
            return min(tau, new)
        tau = new
    return None


def _interior_secular_roots(poles, weights, max_iter, rows=512):
    """Return the roots between consecutive sorted, coupled poles.

    Each root is ``poles[origin] + tau`` with the nearer pole as origin. Both
    neighbouring poles keep their own rational term, fitted to the value and
    slope of the two partial sums (Gragg's fixed-weight scheme); bisection
    guards the bracket. Returns ``None`` if any root does not settle.
    """
    m = poles.size
    origins = np.empty(max(m - 1, 0), dtype=int)
    taus = np.empty(max(m - 1, 0))
    for start in range(0, m - 1, rows):
        j = np.arange(start, min(start + rows, m - 1))
        k = np.arange(j.size)
        half = (poles[j + 1] - poles[j]) / 2.0
        delta = poles[None, :] - poles[j, None]
        value = poles[j] + half - (weights / (half[:, None] - delta)).sum(axis=1)
        left = value >= 0.0
        origin = np.where(left, j, j + 1)
        delta = poles[None, :] - poles[origin, None]
        a, b = delta[k, j], delta[k, j + 1]
        lo = np.where(left, 0.0, -half)
        hi = np.where(left, half, 0.0)
        tau = np.where(left, half, -half)
        lower = np.arange(m)[None, :] <= j[:, None]
        done = np.zeros(j.size, dtype=bool)
        for _ in range(max_iter):
            q = tau[:, None] - delta
            terms = weights / q
            x = poles[origin] + tau
            value = x - terms.sum(axis=1)
            scale = np.abs(x) + np.abs(terms).sum(axis=1)
            done |= np.abs(value) <= 8.0 * _SECULAR_EPS * scale
            if done.all():
                break
            lo = np.where(value < 0.0, tau, lo)
            hi = np.where(value > 0.0, tau, hi)
            curvature = terms / q
            w_lo = (tau - a) ** 2 * np.where(lower, curvature, 0.0).sum(axis=1)
            w_hi = (tau - b) ** 2 * (np.where(lower, 0.0, curvature).sum(axis=1) + 1.0)
            c = value + w_lo / (tau - a) + w_hi / (tau - b)
            linear = -(c * (a + b) + w_lo + w_hi)
            constant = c * a * b + w_lo * b + w_hi * a
            root = np.sqrt(np.maximum(linear * linear - 4.0 * c * constant, 0.0))
            q2 = -0.5 * (linear + np.where(linear >= 0.0, root, -root))
            with np.errstate(divide="ignore", invalid="ignore"):
                first = np.where(c != 0.0, q2 / c, np.nan)
                second = np.where(q2 != 0.0, constant / q2, np.nan)
            inside_first = (first > lo) & (first < hi)
            inside_second = (second > lo) & (second < hi)
            new = np.where(
                inside_second, second,
                np.where(inside_first, first, (lo + hi) / 2.0),
            )
            settled = (np.abs(new - tau) <= 2.0 * _SECULAR_EPS * np.abs(tau)) | (
                hi - lo <= 2.0 * _SECULAR_EPS * np.maximum(np.abs(lo), np.abs(hi))
            )
            tau = np.where(done, tau, new)
            done |= settled
        else:
            if not done.all():
                return None
        origins[j], taus[j] = origin, tau
    return origins, taus


def _followed_secular_root(poles, weights, gradient, alpha, coupled, previous,
                           max_iter, rows=512):
    """Select the root whose back-mapped eigenvector overlaps most with ``previous``.

    Coupled poles give one root between each neighbouring pair and one beyond
    each end. An uncoupled pole is itself an eigenvalue with a unit
    eigenvector. Returns ``(mu, alpha*(mu - lam/alpha))``, the differences
    taken relative to the root's nearer pole, or ``None`` when the dense
    solver must decide (repeated poles, an uncoupled root, no convergence).
    """
    n = poles.size
    if previous.shape != (n + 1,) or not np.isfinite(previous).all():
        return None
    if not coupled.any() or np.unique(poles).size != n:
        return None
    index = np.flatnonzero(coupled)
    index = index[np.argsort(poles[index])]
    sorted_poles, sorted_weights = poles[index], weights[index]
    m = index.size
    low = _lowest_secular_root(
        sorted_poles[0], sorted_weights[0], sorted_poles[1:] - sorted_poles[0],
        sorted_weights[1:], max_iter,
    )
    # The highest root is the lowest root of the mirrored poles.
    high = _lowest_secular_root(
        -sorted_poles[-1], sorted_weights[-1], sorted_poles[-1] - sorted_poles[:-1],
        sorted_weights[:-1], max_iter,
    )
    inner = _interior_secular_roots(sorted_poles, sorted_weights, max_iter)
    if low is None or high is None or inner is None:
        return None
    origins = np.concatenate(([0], inner[0], [m - 1]))
    taus = np.concatenate(([low], inner[1], [-high]))
    roots = sorted_poles[origins] + taus
    # Overlaps with the normalized eigenvectors [step; 1] that solve_rfo
    # compares after mapping back to the original coordinates.
    overlaps = np.empty(m + 1)
    for start in range(0, m + 1, rows):
        k = slice(start, start + rows)
        differences = taus[k, None] - (
            sorted_poles[None, :] - sorted_poles[origins[k], None]
        )
        steps = gradient[index] / (alpha * differences)
        overlaps[k] = (steps @ previous[index] + previous[-1]) / np.sqrt(
            (steps * steps).sum(axis=1) + 1.0
        )
    uncoupled = np.flatnonzero(~coupled)
    values = np.concatenate((roots, poles[uncoupled]))
    overlaps = np.concatenate((overlaps, previous[uncoupled]))
    order = np.argsort(values, kind="stable")
    selected = int(order[np.argmax(np.abs(overlaps[order]))])
    if selected > m:
        return None
    origin = sorted_poles[origins[selected]]
    return float(roots[selected]), alpha * (taus[selected] - (poles - origin))


class HessianOptimizer(Optimizer):
    supports_max_atom_trust = False
    rfo_dict = {
        "min": (0, "min"),
        "max": (-1, "max"),
    }

    def __init__(
        self,
        geometry: Geometry,
        trust_radius: float = 0.5,
        trust_update: bool = True,
        trust_min: float = 0.1,
        trust_max: float = 1,
        max_energy_incr: Optional[float] = None,
        hessian_update: HessUpdate = "bfgs",
        hessian_init: HessInit = "fischer",
        hessian_recalc: Optional[int] = None,
        hessian_recalc_adapt: Optional[float] = None,
        hessian_xtb: bool = False,
        hessian_recalc_reset: bool = False,
        small_eigval_thresh: float = 1e-8,
        line_search: bool = False,
        alpha0: float = 1.0,
        max_micro_cycles: int = 25,
        rfo_overlaps: bool = False,
        trust_band: bool = False,
        trust_band_sigma_inc: float = 1.15,
        trust_band_sigma_dec: float = 0.65,
        trust_band_rho_inc: float = 1.035,
        trust_band_rho_dec: float = 5.0,
        hessian_update_window: int = 1,
        # Opt-in: per-coord-type weighted L_inf trust check in lieu of
        # `np.linalg.norm(step)` (L2) when geometry has internals.
        weighted_trust: bool = False,
        weighted_trust_wb: float = 1.0,
        weighted_trust_wa: float = 0.5,
        weighted_trust_wd: float = 0.25,
        weighted_trust_wo: float = 0.5,
        weighted_trust_wx: float = 1.0,
        reject_uphill: bool = False,
        uphill_tolerance: float = 1e-4,
        rejection_trust_floor: float = 1e-7,
        max_rejections_at_floor: int = 3,
        trust_norm: Literal["l2", "max_atom"] = "l2",
        **kwargs,
    ) -> None:
        """Baseclass for optimizers utilizing Hessian information.

        Parameters
        ----------
        geometry
            Geometry to be optimized.
        trust_radius
            Initial trust radius in whatever unit the optimization is carried out.
        trust_update
            Whether to update the trust radius throughout the optimization.
        trust_min
            Minimum trust radius.
        trust_max
            Maximum trust radius.
        trust_norm
            ``l2`` preserves the existing global norm. ``max_atom`` is an
            opt-in Cartesian maximum atomic displacement norm, in Bohr.
            RS-PRFO solves its scalar restriction in this norm; quadratic
            fallback steps retain a conservative global-L2 subproblem.
        max_energy_incr
            Maximum allowed energy increased after a faulty step. Optimization is
            aborted when the threshold is exceeded.
        hessian_update
            Type of Hessian update. Defaults to BFGS for minimizations and Bofill
            for saddle point searches.
        hessian_init
            Type of initial model Hessian.
        hessian_recalc
            Recalculate exact Hessian every n-th cycle instead of updating it.
        hessian_recalc_adapt
            Use a more flexible scheme to determine Hessian recalculation. Undocumented.
        hessian_xtb
            Recalculate the Hessian at the GFN2-XTB level of theory.
        hessian_recalc_reset
            Whether to skip Hessian recalculation after reset. Undocumented.
        small_eigval_thresh
            Threshold for small eigenvalues. Eigenvectors belonging to eigenvalues
            below this threshold are discardewd.
        line_search
            Whether to carry out a line search. Not implemented by a subclassing
            optimizers.
        alpha0
            Initial alpha for restricted-step (RS) procedure.
        max_micro_cycles
            Maximum number of RS iterations.
        rfo_overlaps
            Enable mode-following in RS procedure.
        reject_uphill
            Reject minimization trials whose actual energy rises.
        uphill_tolerance
            Positive energy change tolerated before a trial is rejected.
        rejection_trust_floor
            Emergency trust-radius floor used only while retrying a rejected
            uphill trial; it may be smaller than ``trust_min``.
        max_rejections_at_floor
            Repeated rejected trials allowed at the emergency floor before the
            lower-energy geometry is retained and checked once for convergence;
            the run stops as non-converged only if that check fails.

        Other Parameters
        ----------------
        **kwargs
            Keyword arguments passed to the Optimizer baseclass.
        """
        if trust_norm not in ("l2", "max_atom"):
            raise ValueError("trust_norm must be 'l2' or 'max_atom'")
        if trust_norm == "max_atom":
            if not self.supports_max_atom_trust:
                raise ValueError("trust_norm='max_atom' is supported only by RS-PRFO")
            if geometry.coord_type not in ("cart", "cartesian"):
                raise ValueError("trust_norm='max_atom' requires Cartesian coordinates")
            if getattr(getattr(geometry, "internal", None), "mass_weighted", False):
                raise ValueError("max_atom does not support mass-weighted Cartesian steps")
            if weighted_trust:
                raise ValueError("max_atom and weighted_trust cannot be combined")
            if any(not np.isfinite(x) or x <= 0 for x in
                   (trust_radius, trust_min, trust_max)):
                raise ValueError("max_atom trust radii must be finite and positive")
        self.trust_norm = trust_norm
        self.atomic_trust_conservative_quadratic_steps = 0
        super().__init__(geometry, **kwargs)

        assert not issubclass(
            type(geometry), ChainOfStates
        ), "HessianOptimizer can't be used for and ChainOfStates objects!"

        self.trust_update = bool(trust_update)
        assert trust_min <= trust_max, "trust_min must be <= trust_max!"
        self.trust_min = float(trust_min)
        self.trust_max = float(trust_max)
        self.max_energy_incr = max_energy_incr
        self.reject_uphill = bool(reject_uphill)
        self.uphill_tolerance = float(uphill_tolerance)
        if (
            not np.isfinite(self.uphill_tolerance)
            or self.uphill_tolerance < 0.0
        ):
            raise ValueError(
                "uphill_tolerance must be finite and non-negative"
            )
        self.rejection_trust_floor = float(rejection_trust_floor)
        if self.rejection_trust_floor <= 0.0:
            raise ValueError("rejection_trust_floor must be positive")
        self.max_rejections_at_floor = int(max_rejections_at_floor)
        if self.max_rejections_at_floor < 1:
            raise ValueError("max_rejections_at_floor must be at least 1")
        self.rejected_uphill_steps = 0
        self.rejections_at_floor = 0
        self.uphill_rejection_stalled = False
        self.skipped_bfgs_updates = 0
        # Constrain initial trust radius if trust_max > trust_radius
        self.trust_radius = min(trust_radius, trust_max)
        self.log(f"Initial trust radius: {self.trust_radius:.6f}")
        if self.trust_norm == "max_atom":
            self.log("Trust norm: maximum Cartesian atomic displacement (Bohr)")
        # Optional rho-band trust-update parameters.
        # If trust_band=True, set_new_trust_radius uses gentler sigma_inc/sigma_dec
        # multipliers (1.15 / 0.65) inside an rho-band gate (1/rho_inc < rho < rho_inc
        # = "no update"; rho outside [1/rho_dec, rho_dec] = "shrink"). Default OFF
        # preserves Nocedal 4.1 binary x2/÷4 behaviour for reproducibility.
        self.trust_band = bool(trust_band)
        self.trust_band_sigma_inc = float(trust_band_sigma_inc)
        self.trust_band_sigma_dec = float(trust_band_sigma_dec)
        self.trust_band_rho_inc = float(trust_band_rho_inc)
        self.trust_band_rho_dec = float(trust_band_rho_dec)
        # window>=2 enables multistep_ts_bfgs_update from a sliding buffer of
        # recent (dx, dg) pairs; window=1 keeps single-step Bofill / BFGS / ts_bfgs.
        self.hessian_update_window = max(int(hessian_update_window), 1)
        # When weighted_trust is True AND geometry has internals, update_trust_radius
        # uses weighted_max_internal_step(step, typed_prims, **weights) instead of
        # plain L2 norm so that dihedrals don't burn the trust budget on small
        # cartesian moves (they get wd=0.25 by default vs. wb=1.0 for bonds).
        self.weighted_trust = bool(weighted_trust)
        self.weighted_trust_weights = dict(
            wb=float(weighted_trust_wb),
            wa=float(weighted_trust_wa),
            wd=float(weighted_trust_wd),
            wo=float(weighted_trust_wo),
            wx=float(weighted_trust_wx),
        )
        # Buffers populated lazily in update_hessian() when window>=2.
        self._sy_buffer_S: list = []
        self._sy_buffer_Y: list = []
        self.hessian_update = hessian_update
        self.hessian_update_func = HESS_UPDATE_FUNCS[hessian_update]
        self.hessian_init = hessian_init
        self.hessian_recalc = hessian_recalc
        self.hessian_recalc_adapt = hessian_recalc_adapt
        self.hessian_xtb = hessian_xtb
        self.hessian_recalc_reset = hessian_recalc_reset
        self.small_eigval_thresh = float(small_eigval_thresh)
        self.line_search = bool(line_search)
        # Restricted-step related
        self.alpha0 = alpha0
        self.max_micro_cycles = int(max_micro_cycles)
        assert max_micro_cycles >= 0
        self.rfo_overlaps = rfo_overlaps

        assert self.small_eigval_thresh > 0.0, "small_eigval_thresh must be > 0.!"
        if not self.restarted:
            self.hessian_recalc_in = None
            self.adapt_norm = None
            self.predicted_energy_changes = list()
        hessian_init_exists = Path(self.hessian_init).exists()
        if (
            # Allow actually calculated Hessians for all coordinate systems
            not hessian_init_exists
            and self.hessian_init not in ("calc", "xtb", "xtb1", "xtbff")
            # But disable model Hessian for Cartesian optimizations
            and self.geometry.coord_type in ("cart", "cartesian", "mwcartesian")
        ):
            self.hessian_init = "unit"
            self.log(
                f"Chosen initial (model) Hessian is incompatible with current "
                f"coord_type: {self.geometry.coord_type}!"
            )

        self._prev_eigvec_min = None
        self._prev_eigvec_max = None
        self._using_active_dofs = False
        self._active_dof_indices = None
        self.cur_H = None

    @property
    def using_active_dofs(self):
        return self._using_active_dofs

    @property
    def active_dof_indices(self):
        return self._active_dof_indices

    def _set_active_dofs(self, use_active):
        self._using_active_dofs = use_active
        if not use_active:
            self._active_dof_indices = None
            return
        if getattr(self.geometry, "within_partial_hessian", None) is not None:
            self._active_dof_indices = self.geometry.hess_active_dof_indices
            return
        # Fallback: infer active DOFs from calculator's Hessian-active atoms
        calc = getattr(self.geometry, "calculator", None)
        core = getattr(calc, "core", calc)
        hess_atoms = getattr(core, "hess_active_atoms", None)
        if hess_atoms is not None and len(hess_atoms) > 0:
            act = []
            for a in hess_atoms:
                base = 3 * int(a)
                act.extend([base, base + 1, base + 2])
            self._active_dof_indices = np.asarray(act, dtype=int)
            return
        self._active_dof_indices = self.geometry.active_dof_indices

    def active_from_full(self, vec):
        if not self.using_active_dofs:
            return vec
        inds = self._active_dof_indices
        if inds is None:
            return vec
        # Sanitize indices (drop negatives / out-of-bounds)
        try:
            inds = np.asarray(inds, dtype=int)
            if len(inds) > 0 and np.any(inds < 0):
                inds = inds[inds >= 0]
            # Check compact shape before clamping global indices to its length.
            if vec.shape[0] == len(inds):
                return vec
            if len(inds) > 0:
                max_valid = vec.shape[0] - 1
                if np.any(inds > max_valid):
                    inds = inds[inds <= max_valid]
                if len(inds) > 0:
                    if np.min(inds) < 0 or np.max(inds) >= vec.shape[0]:
                        return vec
        except (ValueError, IndexError, TypeError):
            pass
        try:
            if len(inds) > 0 and vec.shape[0] <= int(np.max(inds)):
                # Indices exceed vector length → already active (compact) vector.
                return vec
        except (ValueError, IndexError, TypeError):
            pass
        if isinstance(vec, torch.Tensor):
            # GPU-native: index_select avoids the CPU round-trip the legacy
            # CUDA branch used. Partial-DOF-correct: returns vec[inds] semantics.
            # Upstream sanitization at L226-251 already clamps inds, so the
            # deleted silent fallback (`except: return vec`) is unreachable in
            # practice and previously masked shape-mismatch bugs downstream.
            idx = torch.as_tensor(inds, dtype=torch.long, device=vec.device)
            return vec.index_select(0, idx)
        return vec[inds]

    def full_from_active(self, vec):
        if not self.using_active_dofs:
            return vec
        inds = self._active_dof_indices
        if inds is None:
            return vec
        if isinstance(vec, torch.Tensor):
            idx = torch.as_tensor(inds, dtype=torch.long, device=vec.device)
            full = torch.zeros(self.geometry.cart_coords.size, dtype=vec.dtype, device=vec.device)
            full.index_copy_(0, idx, vec)
            return full
        full = np.zeros(self.geometry.cart_coords.size, dtype=vec.dtype if hasattr(vec, "dtype") else float)
        full[inds] = vec
        return full

    def active_hessian(self, hessian):
        if not self.using_active_dofs:
            return hessian

        if getattr(self.geometry, "within_partial_hessian", None) is not None:
            act_n_dof = int(self.geometry.within_partial_hessian.get("active_n_dof", 0))
            if hessian.shape == (act_n_dof, act_n_dof):
                return hessian

        inds = self.active_dof_indices
        try:
            inds_arr = np.asarray(inds, dtype=int)
            if hessian.shape[0] == len(inds_arr) and len(inds_arr) > 0:
                if np.max(inds_arr) >= hessian.shape[0]:
                    # Likely already in active order; avoid double-slicing.
                    return hessian
        except (ValueError, IndexError, TypeError):
            pass
        try:
            inds = np.asarray(inds, dtype=int)
            if len(inds) > 0:
                max_valid = hessian.shape[0] - 1
                inds = inds[(inds >= 0) & (inds <= max_valid)]
        except (ValueError, IndexError, TypeError):
            pass
        if isinstance(hessian, torch.Tensor):
            # GPU-native: index_select avoids the CPU round-trip the legacy
            # CUDA branch used. Partial-Hessian-correct: returns (len(inds),)^2
            # identical to H[np.ix_(inds, inds)]. Upstream sanitization at
            # L289-302 already clamps inds to [0, n-1], so the deleted silent
            # fallback (`except: return hessian`) is unreachable in practice
            # and previously masked shape-mismatch bugs downstream.
            # Bounded row-chunk extraction avoids the full
            # (len(inds), n) row temporary of the chained index_select.
            idx = torch.as_tensor(inds, device=hessian.device, dtype=torch.int64)
            return active_square(hessian, idx)
        return hessian[np.ix_(inds, inds)]

    def active_list(self, seq):
        if not self.using_active_dofs:
            return seq
        return [self.active_from_full(item) for item in seq]

    @property
    def prev_eigvec_min(self):
        return self._prev_eigvec_min

    @prev_eigvec_min.setter
    def prev_eigvec_min(self, prev_eigvec_min):
        if self.rfo_overlaps:
            self._prev_eigvec_min = prev_eigvec_min

    @property
    def prev_eigvec_max(self):
        return self._prev_eigvec_max

    @prev_eigvec_max.setter
    def prev_eigvec_max(self, prev_eigvec_max):
        if self.rfo_overlaps:
            self._prev_eigvec_max = prev_eigvec_max

    _skip_cross_basis_update = False

    def reset(self):
        # Don't recalculate the hessian if we have to reset the optimizer
        hessian_init = self.hessian_init
        if (
            (not self.hessian_recalc_reset)
            and hessian_init == "calc"
            and self.geometry.coord_type != "cart"
        ):
            hessian_init = "fischer"
        self.prepare_opt(hessian_init)
        self._skip_cross_basis_update = getattr(self.geometry, "internal", None) is not None

    # def save_hessian(self):
    #     # Don't try to save Hessians of analytical potentials
    #     if self.geometry.is_analytical_2d:
    #         return

    #     h5_fn = self.get_path_for_fn(f"hess_calc_cyc_{self.cur_cycle}.h5")
    #     # Save the cartesian hessian, as it is independent of the
    #     # actual coordinate system that is used.
    #     save_hessian(
    #         h5_fn,
    #         self.geometry,
    #         self.geometry.cart_hessian,
    #         self.geometry.energy,
    #         self.geometry.calculator.mult,
    #     )
    #     self.log(f"Wrote calculated cartesian Hessian to '{h5_fn}'")

    def prepare_opt(self, hessian_init=None):
        if hessian_init is None:
            hessian_init = self.hessian_init

        self.H, hess_str = get_guess_hessian(self.geometry, hessian_init)
        # A rebuilt coordinate basis invalidates even same-sized secant pairs.
        # Checkpoint resumes skip prepare_opt and retain their restored history.
        self._sy_buffer_S = []
        self._sy_buffer_Y = []
        if self.hessian_init != "calc" and self.geometry.is_analytical_2d:
            assert self.H.shape == (3, 3)
            self.H[2, 2] = 0.0

        msg = f"Using {hess_str} Hessian"
        if hess_str == "saved":
            msg += f" from '{hessian_init}'"
        self.log(msg)

        # # Dump to disk if hessian was calculated
        # if self.hessian_init == "calc":
        #     self.save_hessian()

        if (
            hasattr(self.geometry, "coord_type")
            and self.geometry.coord_type in ("dlc", "hdlc")
            # Model Hessians are in the primitive basis.
            and hessian_init in ("fischer", "lindh", "simple", "swart")
        ):
            U = self.geometry.internal.U
            self.H = U.T.dot(self.H).dot(U)

        if self.hessian_recalc_adapt:
            self.adapt_norm = np.linalg.norm(self.geometry.forces)

        if self.hessian_recalc:
            # Already substract one, as we don't do a hessian update in
            # the first cycle.
            self.hessian_recalc_in = self.hessian_recalc - 1

    # Subclass restart keys a checkpoint must carry for a bit-exact resume; the
    # loader rejects a checkpoint missing any of them before changing state.
    # ``trust_norm`` is not required: a checkpoint without it uses the L2 norm.
    required_opt_restart_keys = (
        "adapt_norm",
        "H",
        "H_backend",
        "hessian_recalc_in",
        "predicted_energy_changes",
        "trust_radius",
        "rejections_at_floor",
        "rejected_uphill_steps",
        "uphill_rejection_stalled",
        "_sy_buffer_S",
        "_sy_buffer_Y",
        "_sy_buffer_S_backend",
        "_sy_buffer_Y_backend",
        "_prev_eigvec_min",
        "_prev_eigvec_min_backend",
    )

    @staticmethod
    def _restart_list(value):
        """Serialize an array or tensor without leaving it on its device."""
        if isinstance(value, torch.Tensor):
            return value.detach().cpu().tolist()
        return np.asarray(value).tolist()

    @staticmethod
    def _restart_backend(value):
        """Describe the backend and layout of *value* with safe primitives.

        Nested lists cannot express the layout of an empty array -- a ``(0, 0)``
        active Hessian serializes to ``[]`` -- so the shape travels with the
        backend spec and is restored explicitly.
        """
        if isinstance(value, torch.Tensor):
            return {
                "backend": "torch",
                "dtype": str(value.dtype).rpartition(".")[2],
                "device": str(value.device),
                "shape": [int(size) for size in value.shape],
            }
        array = np.asarray(value)
        return {
            "backend": "numpy",
            "dtype": str(array.dtype),
            "shape": [int(size) for size in array.shape],
        }

    def _restore_array(self, values, backend, key):
        """Rebuild a serialized array in its recorded backend/dtype/device."""
        if not isinstance(backend, dict):
            raise ValueError(
                f"Corrupt checkpoint: {key} must be a mapping with backend, "
                f"dtype and shape, got {type(backend).__name__}."
            )
        shape = backend.get("shape")
        shape = None if shape is None else tuple(int(size) for size in shape)
        if backend.get("backend") != "torch":
            restored = np.array(values, dtype=np.dtype(backend.get("dtype", "float64")))
        else:
            dtype = getattr(torch, str(backend.get("dtype", "float64")), torch.float64)
            device = str(backend.get("device", "cpu"))
            try:
                restored = torch.as_tensor(values, dtype=dtype, device=device)
            except Exception:
                # A device this host lacks (no CUDA, or fewer GPUs than the
                # writer) only changes the placement; the resume continues.
                self.log(
                    f"Checkpoint device {device!r} is unavailable; "
                    "restoring on the CPU."
                )
                restored = torch.as_tensor(values, dtype=dtype, device="cpu")
        return restored if shape is None else restored.reshape(shape)

    def _get_opt_restart_info(self):
        opt_restart_info = {
            "trust_norm": getattr(self, "trust_norm", "l2"),
            "adapt_norm": self.adapt_norm,
            "H": self._restart_list(self.H),
            # Backend of the optimizer Hessian and the overlap vector, so a
            # resume restores the configured backend, dtype, and device instead
            # of silently falling back to NumPy on the CPU.
            "H_backend": self._restart_backend(self.H),
            "hessian_recalc_in": self.hessian_recalc_in,
            "predicted_energy_changes": self.predicted_energy_changes,
            # Per-cycle adaptive trust radius (see update_trust_radius).
            "trust_radius": self.trust_radius,
            # Uphill-rejection adaptive state (reject_current_uphill_step):
            # ``rejections_at_floor`` gates request_stop, so resetting it on a
            # resume changes the retry budget and the cycle a stalled run
            # terminates on.  The other two make the rejection state complete.
            "rejections_at_floor": self.rejections_at_floor,
            "rejected_uphill_steps": self.rejected_uphill_steps,
            "uphill_rejection_stalled": self.uphill_rejection_stalled,
            # Sliding (dx, dg) buffer for the multi-step TS-BFGS update used when
            # ``hessian_update_window >= 2``; the next Hessian update stacks
            # these columns, so an empty buffer on resume diverges the update.
            "_sy_buffer_S": [self._restart_list(s) for s in self._sy_buffer_S],
            "_sy_buffer_Y": [self._restart_list(y) for y in self._sy_buffer_Y],
            "_sy_buffer_S_backend": [
                self._restart_backend(s) for s in self._sy_buffer_S
            ],
            "_sy_buffer_Y_backend": [
                self._restart_backend(y) for y in self._sy_buffer_Y
            ],
            # Previous minimum-mode eigenvector for ``rfo_overlaps`` root
            # following; ``None`` unless overlap-based mode following is active.
            "_prev_eigvec_min": (
                None
                if self._prev_eigvec_min is None
                else self._restart_list(self._prev_eigvec_min)
            ),
            "_prev_eigvec_min_backend": (
                None
                if self._prev_eigvec_min is None
                else self._restart_backend(self._prev_eigvec_min)
            ),
        }
        if self._skip_cross_basis_update:
            opt_restart_info["_skip_cross_basis_update"] = True
        return opt_restart_info

    def _check_restart_trust_norm(self, restart_info):
        stored = restart_info.get("trust_norm", "l2")
        configured = getattr(self, "trust_norm", "l2")
        if stored != configured:
            raise ValueError(
                f"Restart trust_norm={stored!r} does not match configured {configured!r}; "
                "legacy checkpoints use the global L2 norm"
            )

    def set_restart_info(self, restart_info):
        # Reject incompatible units before the base loader mutates histories.
        self._check_restart_trust_norm(restart_info)
        super().set_restart_info(restart_info)

    def _set_opt_restart_info(self, opt_restart_info):
        self._check_restart_trust_norm(opt_restart_info)
        self.adapt_norm = opt_restart_info["adapt_norm"]
        self.H = self._restore_array(
            opt_restart_info["H"], opt_restart_info["H_backend"], "H_backend"
        )
        self.hessian_recalc_in = opt_restart_info["hessian_recalc_in"]
        self._skip_cross_basis_update = opt_restart_info.get("_skip_cross_basis_update", False)
        self.predicted_energy_changes = opt_restart_info["predicted_energy_changes"]
        self.trust_radius = float(opt_restart_info["trust_radius"])
        self.rejections_at_floor = int(opt_restart_info["rejections_at_floor"])
        self.rejected_uphill_steps = int(opt_restart_info["rejected_uphill_steps"])
        self.uphill_rejection_stalled = bool(
            opt_restart_info["uphill_rejection_stalled"]
        )
        backends = opt_restart_info["_sy_buffer_S_backend"]
        self._sy_buffer_S = [
            self._restore_array(s, backends[i], f"_sy_buffer_S_backend[{i}]")
            for i, s in enumerate(opt_restart_info["_sy_buffer_S"])
        ]
        backends = opt_restart_info["_sy_buffer_Y_backend"]
        self._sy_buffer_Y = [
            self._restore_array(y, backends[i], f"_sy_buffer_Y_backend[{i}]")
            for i, y in enumerate(opt_restart_info["_sy_buffer_Y"])
        ]
        stored = opt_restart_info["_prev_eigvec_min"]
        self._prev_eigvec_min = (
            None
            if stored is None
            else self._restore_array(
                stored,
                opt_restart_info["_prev_eigvec_min_backend"],
                "_prev_eigvec_min_backend",
            )
        )

    def update_trust_radius(self):
        # The predicted change should be calculated at the end of optimize
        # of the previous cycle.
        assert (
            len(self.predicted_energy_changes) == len(self.forces) - 1
        ), "Did you forget to append to self.predicted_energy_changes?"
        self.log("Trust radius update")
        self.log(f"\tCurrent trust radius: {self.trust_radius:.6f}")
        predicted_change = self.predicted_energy_changes[-1]
        previous_energy, current_energy = self.energies[-2:]
        for label, value in (
            ("previous energy", previous_energy),
            ("current energy", current_energy),
            ("predicted energy change", predicted_change),
        ):
            if not bool(np.isfinite(value)):
                raise OptimizationError(f"Non-finite {label} in trust-radius energy quality.")
        # Convert numerical overflow into an explicit quality error, while
        # preserving the existing scalar arithmetic for all finite results.
        with np.errstate(over="ignore", invalid="ignore"):
            actual_change = current_energy - previous_energy
        if not bool(np.isfinite(actual_change)):
            raise OptimizationError("Non-finite actual energy change in trust-radius energy quality.")
        # Only report an unexpected increase if we actually predicted a
        # decrease.
        unexpected_increase = (actual_change > 0) and (predicted_change < 0)
        old_trust = self.trust_radius
        if unexpected_increase:
            self.log(f"Energy increased by {actual_change:.6f} au!")
            if self.max_energy_incr and (actual_change > self.max_energy_incr):
                raise OptimizationError("Actual energy change too high!")
        self.log(f"\tPredicted change: {predicted_change:.4e} au")
        self.log(f"\tActual change: {actual_change:.4e} au")
        if predicted_change == 0:
            self.log("\tEnergy quality unavailable: zero predicted change; keeping trust radius.")
            return unexpected_increase
        with np.errstate(over="ignore", invalid="ignore"):
            coeff = actual_change / predicted_change
        if not bool(np.isfinite(coeff)):
            raise OptimizationError(
                "Trust-radius energy-quality ratio overflow from finite changes: "
                f"actual={actual_change!r}, predicted={predicted_change!r}."
            )
        self.log(f"\tCoefficient: {coeff:.2%}")
        step = self.steps[-1]
        # Weighted L_inf norm replaces L2 when weighted_trust is enabled AND
        # geometry has internals with matching typed_prims length.
        internal = getattr(self.geometry, "internal", None)
        typed_prims = getattr(internal, "typed_prims", None) if internal is not None else None
        if getattr(self, "trust_norm", "l2") == "max_atom":
            # Optimizer.run records actual geometry.coords differences.
            # Raw cart uses 3N; CartesianCoords uses its movable-atom vector.
            last_step_norm = self._trust_step_norm(
                step, full=self.geometry.coord_type == "cart"
            )
        elif (
            self.weighted_trust
            and typed_prims is not None
            and len(typed_prims) == len(np.asarray(step).ravel())
        ):
            from pysisyphus.optimizers.restrict_step import weighted_max_internal_step
            last_step_norm = weighted_max_internal_step(
                step, typed_prims, **self.weighted_trust_weights
            )
        else:
            last_step_norm = np.linalg.norm(step)
        rejected_uphill = (
            unexpected_increase
            and self.reject_uphill
            and actual_change > self.uphill_tolerance
        )
        min_radius = self.rejection_trust_floor if rejected_uphill else None
        self.set_new_trust_radius(coeff, last_step_norm, min_radius=min_radius)
        if unexpected_increase:
            self.table.print(
                f"Unexpected energy increase ({actual_change:.6f} au)! "
                f"Trust radius: old={old_trust:.4}, new={self.trust_radius:.4}"
            )
        return unexpected_increase

    def _rollback_trial_state(self):
        if not self.predicted_energy_changes:
            raise RuntimeError("Missing model prediction for Hessian trial rejection.")
        self.predicted_energy_changes.pop()

    def reject_current_uphill_step(self):
        """Reject an uphill minimization trial through the shared transaction."""
        actual_change = float(self.energies[-1] - self.energies[-2])
        self.reject_current_trial()
        self.rejected_uphill_steps += 1
        self.table.print(
            "Rejected uphill RFO trial and restored the previous geometry "
            f"(ΔE={actual_change:+.6f} au)."
        )
        at_floor = self.trust_radius <= self.rejection_trust_floor * (1.0 + 1e-12)
        self.rejections_at_floor = self.rejections_at_floor + 1 if at_floor else 0
        if self.rejections_at_floor >= self.max_rejections_at_floor:
            self.uphill_rejection_stalled = True
            self.table.print(
                "Repeated uphill RFO trials at the emergency trust floor; "
                "retaining the lower-energy geometry and checking it for "
                "convergence."
            )
            self.request_stop(
                "repeated uphill RFO trials at the emergency trust floor"
            )

    def set_new_trust_radius(self, coeff, last_step_norm, min_radius=None):
        if not bool(np.isfinite(coeff)):
            raise ValueError("Trust-radius coefficient must be finite.")
        if min_radius is None:
            min_radius = self.trust_min
        # A rejected RFO trial may deliberately move the radius below the
        # ordinary user-facing trust_min.  Never make a small radius larger in
        # the branch whose purpose is to shrink it.
        min_radius = min(float(min_radius), self.trust_radius)
        if self.trust_band:
            # Optional rho-band trust update.
            # `coeff` here is ΔE_actual / ΔE_predicted -- same definition as Sella's `rho`.
            # rho outside [1/rho_dec, rho_dec]      -> shrink with sigma_dec (default 0.65)
            # rho inside [1/rho_inc, rho_inc] band  -> grow with sigma_inc  (default 1.15)
            # otherwise                              -> keep current trust
            rho = float(coeff)
            if (rho < 1.0 / self.trust_band_rho_dec) or (rho > self.trust_band_rho_dec):
                new_tr = max(last_step_norm * self.trust_band_sigma_dec, min_radius)
                self.trust_radius = min(new_tr, self.trust_max)
                self.log(f"\tTrust band shrink (rho={rho:.3f}): {self.trust_radius:.6f}")
            elif (1.0 / self.trust_band_rho_inc) < rho < self.trust_band_rho_inc:
                new_tr = max(last_step_norm * self.trust_band_sigma_inc, self.trust_radius)
                self.trust_radius = min(new_tr, self.trust_max)
                self.log(f"\tTrust band grow (rho={rho:.3f}): {self.trust_radius:.6f}")
            else:
                self.log(f"\tTrust band keep (rho={rho:.3f}): {self.trust_radius:.6f}")
            return

        # Nocedal, Numerical optimization Chapter 4, Algorithm 4.1

        # If actual and predicted energy change have different signs
        # coeff will be negative and lead to a decreased trust radius,
        # which is fine.
        if coeff < 0.25:
            self.trust_radius = max(self.trust_radius / 4, min_radius)
            self.log("\tDecreasing trust radius.")
        # Only increase trust radius if last step norm was at least 80% of it
        # See [5], Appendix, step size and direction control
        # elif coeff > 0.75 and (last_step_norm >= .8*self.trust_radius):
        #
        # Only increase trust radius if last step norm corresponded approximately
        # to the trust radius, including when the radius is below 1e-3.
        elif coeff > 0.75 and abs(self.trust_radius - last_step_norm) <= min(
            1e-3, 0.01 * self.trust_radius
        ):
            self.trust_radius = min(self.trust_radius * 2, self.trust_max)
            self.log("\tIncreasing trust radius.")
        else:
            self.log(f"\tKeeping current trust radius at {self.trust_radius:.6f}")
            return
        self.log(f"\tUpdated trust radius: {self.trust_radius:.6f}")

    def update_hessian(self):
        # Compare current forces to reference forces to see if we shall recalc the
        # hessian.
        try:
            cur_norm = np.linalg.norm(self.forces[-1])
            ref_norm = self.adapt_norm / self.hessian_recalc_adapt
            recalc_adapt = cur_norm <= ref_norm
            self.log(
                "Check for adaptive Hessian recalculation: "
                f"{cur_norm:.6f} <= {ref_norm:.6f}, {recalc_adapt}"
            )
        except TypeError:
            recalc_adapt = False

        try:
            self.hessian_recalc_in = max(self.hessian_recalc_in - 1, 0)
            self.log(f"Recalculation of Hessian in {self.hessian_recalc_in} cycle(s).")
        except TypeError:
            self.hessian_recalc_in = None

        # Update reference norm if needed
        # TODO: Decide on whether to update the norm when the recalculation is
        # initiated by 'recalc'.
        if recalc_adapt:
            self.adapt_norm = cur_norm

        recalc = self.hessian_recalc_in == 0

        if recalc or recalc_adapt:
            # Free old Hessian from GPU before recalculating
            H_old = self.H
            self.H = None
            self.cur_H = None
            del H_old
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            # Use xtb hessian
            self.log("Requested Hessian recalculation.")
            if self.hessian_xtb:
                self.H = xtb_hessian(self.geometry)
                key = "xtb"
            # Calculated hessian at actual level of theory
            else:
                self.H = self.geometry.hessian
                self._sy_buffer_S = []
                self._sy_buffer_Y = []
                key = "exact"
                # self.save_hessian()
            if self.using_active_dofs:
                # Keep the optimizer Hessian in active-DOF space to avoid
                # shape mismatches during quasi-Newton updates.
                self.H = self.active_hessian(self.H)
            if not (self.cur_cycle == 0):
                self.log(f"Recalculated {key} Hessian in cycle {self.cur_cycle}.")
            # Reset counter. It is also reset when the recalculation was initiated
            # by the adaptive formulation.
            self.hessian_recalc_in = self.hessian_recalc
        # Simple hessian update
        else:
            dx = self.steps[-1]
            dg = -(self.forces[-1] - self.forces[-2])
            H_work = self.H
            if self.using_active_dofs:
                H_work = self.active_hessian(self.H)
                dx = self.active_from_full(dx)
                dg = self.active_from_full(dg)
            curv_cond = dx.dot(dg)
            curv_value = (
                float(curv_cond.detach().cpu())
                if isinstance(curv_cond, torch.Tensor)
                else float(curv_cond)
            )
            if curv_value <= 0.0:
                self.log(
                    f"Curvature condition (s·y = {curv_value:.4f} <= 0) not satisfied!"
                )
                # The BFGS Hessian update divides by s·y and only preserves a
                # minimization model when this curvature condition is positive.
                # Applying it anyway can inject an arbitrarily large negative
                # eigenvalue, which in turn sends RFO to the trust boundary.
                if self.hessian_update == "bfgs":
                    self.skipped_bfgs_updates += 1
                    self.log("Skipped unsafe BFGS Hessian update.")
                    return
            if self.hessian_update_window >= 2:
                # Multi-step TS-BFGS update from a sliding (dx, dg) buffer.
                # Multistep helper is numpy-only, so detach torch tensors to CPU
                # for the update and move the result back to H's device. Same
                # pattern as bofill_update's torch handling.
                from pysisyphus.optimizers.hessian_updates import multistep_ts_bfgs_update
                if isinstance(H_work, torch.Tensor):
                    H_np = H_work.detach().cpu().numpy()
                    dx_np = (
                        dx.detach().cpu().numpy()
                        if isinstance(dx, torch.Tensor) else np.asarray(dx)
                    )
                    dg_np = (
                        dg.detach().cpu().numpy()
                        if isinstance(dg, torch.Tensor) else np.asarray(dg)
                    )
                else:
                    H_np = np.asarray(H_work)
                    dx_np = np.asarray(dx)
                    dg_np = np.asarray(dg)
                self._sy_buffer_S.append(dx_np.copy())
                self._sy_buffer_Y.append(dg_np.copy())
                self._sy_buffer_S = self._sy_buffer_S[-self.hessian_update_window:]
                self._sy_buffer_Y = self._sy_buffer_Y[-self.hessian_update_window:]
                S = np.column_stack(self._sy_buffer_S)
                Y = np.column_stack(self._sy_buffer_Y)
                dH_np, key = multistep_ts_bfgs_update(H_np, S, Y)
                if isinstance(H_work, torch.Tensor):
                    dH = torch.as_tensor(dH_np, dtype=H_work.dtype, device=H_work.device)
                else:
                    dH = dH_np
                self.log(f"Did {key} Hessian update (window={len(self._sy_buffer_S)}).")
                self.H = H_work + dH
            elif (
                isinstance(H_work, torch.Tensor)
                and self.hessian_update == "bofill"
                and not bofill_cpu_offload_enabled()
            ):
                # Copy-on-write rank-two Bofill: clone the accepted Hessian
                # once and apply the low-rank update into the clone with addmm_.
                # This preserves the replacement/rollback invariant (the trial
                # snapshot keeps the old H reference, which is never mutated)
                # while dropping the transient peak from H_work + dH + new_H to
                # H_work + new_H (one fewer dense N x N matrix). Numerically
                # identical to H_work + (U @ C @ U.T) to fp roundoff.
                from pysisyphus.optimizers.hessian_updates import bofill_rank2_factors

                U, C = bofill_rank2_factors(H_work, dx, dg)
                new_H = H_work.clone()
                new_H.addmm_(U, C @ U.t())
                self.H = new_H
                self.log("Did Bofill Hessian update (rank-2, copy-on-write).")
            else:
                # Honor the selected update, including an explicit TS-BFGS choice.
                eigensystem = _take_update_eigensystem(self, H_work)
                if eigensystem is None:
                    dH, key = self.hessian_update_func(H_work, dx, dg)
                else:
                    dH, key = self.hessian_update_func(
                        H_work, dx, dg, eigensystem=eigensystem,
                    )
                    del eigensystem
                self.log(f"Did {key} Hessian update.")
                # The built-in TS-BFGS correction owns its storage. Reuse it
                # for the sum while keeping the accepted model for rollback.
                if self.hessian_update_func is ts_bfgs_update and not (
                    getattr(H_work, "requires_grad", False)
                    or getattr(dH, "requires_grad", False)
                ):
                    xp = torch if isinstance(dH, torch.Tensor) else np
                    self.H = xp.add(H_work, dH, out=dH)
                else:
                    self.H = H_work + dH

    def solve_rfo(self, rfo_mat, kind="min", prev_eigvec=None, *, alpha=1.0):
        """Solve the symmetric augmented problem and recover RFO coordinates.

        Besalú–Bofill Eqs. 22–23 use D = diag(alpha**-0.5, ..., 1).
        The original right eigenvectors are D times the symmetric ones.
        """
        xp = get_xp(rfo_mat)
        alpha = float(alpha)
        if not np.isfinite(alpha) or alpha <= 0.0:
            raise ValueError("RFO alpha must be finite and positive.")
        if not bool(xp.isfinite(rfo_mat).all()):
            raise ValueError("RFO matrix contains NaN/inf.")
        if not bool((rfo_mat == rfo_mat.T).all()):
            raise ValueError("RFO requires the symmetric augmented matrix.")

        eigenvalues, eigenvectors = xp.linalg.eigh(rfo_mat)
        eigenvectors[:-1] /= sqrt(alpha)
        # Root following uses normalized vectors in the ORIGINAL coordinates.
        if xp is torch:
            eigenvectors /= torch.linalg.vector_norm(eigenvectors, dim=0)
        else:
            eigenvectors /= np.linalg.norm(eigenvectors, axis=0)

        self.log("\tdiagonalized augmented Hessian")

        sorted_inds = get_xp(eigenvectors).argsort(eigenvalues)

        # Depending on wether we want to minimize (maximize) along
        # the mode(s) in the rfo mat we have to select the smallest
        # (biggest) eigenvalue and corresponding eigenvector.
        first_or_last, verbose = self.rfo_dict[kind]
        # Given sorted eigenvalue-indices (sorted_inds) use the first
        # (smallest eigenvalue) or the last (largest eigenvalue) index.
        if prev_eigvec is None:
            ind = sorted_inds[first_or_last]
        else:
            if isinstance(prev_eigvec, torch.Tensor):
                ovlps = prev_eigvec.matmul(eigenvectors)
            else:
                ovlps = np.array([prev_eigvec.dot(ev) for ev in eigenvectors.T])
            naive_ind = sorted_inds[first_or_last]
            ind = np.abs(ovlps).argmax() if isinstance(ovlps, np.ndarray) else torch.argmax(torch.abs(ovlps)).item()
            self.log(
                f"Overlap: {ind} ({eigenvalues[ind]:.6f}), "
                f"Naive: {naive_ind} ({eigenvalues[naive_ind]:.6f})"
            )
        # A repeated root can have both finite-step and zero-denominator
        # eigenvectors. Select a finite representative of that SAME root.
        if float(eigenvectors[-1, ind]) == 0.0:
            same_root = eigenvalues == eigenvalues[ind]
            candidates = xp.abs(eigenvectors[-1]) * same_root
            ind = int(candidates.argmax())
            if float(candidates[ind]) == 0.0:
                raise ZeroDivisionError(
                    "RFO extremal root has a zero augmented component; "
                    "no finite RFO step exists for this root."
                )
        follow_eigvec = eigenvectors.T[ind]
        if isinstance(follow_eigvec, torch.Tensor):
            step_nu = follow_eigvec.clone()
        else:
            step_nu = follow_eigvec.copy()
        nu = step_nu[-1]
        self.log(f"\tnu_{verbose}={nu:.8e}")
        # Scale eigenvector so that its last element equals 1. The
        # final is step is the scaled eigenvector without the last element.
        step = step_nu[:-1] / nu
        if not bool(xp.isfinite(step).all()):
            raise ValueError("RFO root produces a nonfinite step.")
        eigval = eigenvalues[ind]
        self.log(f"\teigenvalue_{verbose}={eigval:.8e}")
        # Only the selected mode survives for overlap tracking. The copy
        # already made for the step owns its storage.
        return step, eigval, nu.clone() if xp is torch else nu, step_nu

    def solve_rfo_secular(self, eigvals, gradient, alpha=1.0, kind="min",
                          prev_eigvec=None, max_iter=50):
        """Solve the RFO eigenvalue problem via the secular equation.

        The augmented Hessian has arrowhead structure, so its eigenvalues mu
        solve f(mu) = sum g_i^2/(alpha*mu - lam_i) - mu = 0. The extremal
        root costs O(N) per iteration. With ``prev_eigvec`` all N+1 roots are
        found (O(N^2)) and the root with the largest overlap is followed, as
        in solve_rfo.

        Returns (step, eigval, nu, eigvec) on success, None when the dense
        solver must decide.
        """
        is_torch = isinstance(eigvals, torch.Tensor)

        # Convert all inputs to plain numpy/float for root-finding
        _np = lambda x: np.asarray(x.detach().cpu().numpy() if isinstance(x, torch.Tensor) else x, dtype=np.float64)
        g = _np(gradient)
        lam = _np(eigvals)
        alpha = alpha.detach().cpu().item() if isinstance(alpha, torch.Tensor) else float(alpha)

        if not np.isfinite(alpha) or alpha <= 0.0:
            raise ValueError("RFO alpha must be finite and positive.")
        if not (np.isfinite(lam).all() and np.isfinite(g).all()):
            raise ValueError("RFO eigenvalues and gradient must be finite.")
        if kind not in self.rfo_dict:
            return None

        n = len(lam)
        # Same diagonal and squared coupling as get_augmented_hessian.
        poles = lam / alpha
        weights = g ** 2 / alpha
        nz = weights > 0.0
        if np.any((g != 0.0) & ~nz):
            return None
        if not nz.any():
            if prev_eigvec is not None:
                return None
            adverse_root = (lam < 0.0).any() if kind == "min" else (lam > 0.0).any()
            if adverse_root:
                return None
            step = np.zeros(n)
            eigvec = np.zeros(n + 1); eigvec[-1] = 1.0
            if is_torch:
                step = torch.zeros(n, device=eigvals.device, dtype=eigvals.dtype)
                eigvec = torch.zeros(n + 1, device=eigvals.device, dtype=eigvals.dtype)
                eigvec[-1] = 1.0
            return step, 0.0, 1.0, eigvec

        _, verbose = self.rfo_dict[kind]
        if prev_eigvec is None:
            # Mirror the poles so that the requested root is the lowest one.
            sign = 1.0 if kind == "min" else -1.0
            mirrored = sign * poles
            origin = float(mirrored[nz].min())
            at_origin = nz & (mirrored == origin)
            others = nz & (mirrored > origin)
            tau = _lowest_secular_root(
                origin, float(weights[at_origin].sum()),
                mirrored[others] - origin, weights[others], max_iter,
            )
            if tau is None:
                self.log(f"Secular equation did not converge in {max_iter} iters.")
                return None
            # An uncoupled pole beyond the coupled root is the extremal root;
            # its eigenvector has no augmented component.
            if np.any(mirrored[~nz] - origin <= tau):
                return None
            mu = sign * (origin + tau)
            denom = sign * alpha * (tau - (mirrored - origin))
        else:
            followed = _followed_secular_root(
                poles, weights, g, alpha, nz, _np(prev_eigvec).reshape(-1), max_iter,
            )
            if followed is None:
                return None
            mu, denom = followed

        # Step: s_i = g_i / (alpha*mu - lam_i), with mu - lam_i/alpha taken
        # relative to the nearest pole.
        step_np = np.divide(g, denom, out=np.zeros_like(g), where=nz)
        if not np.isfinite(step_np).all():
            return None

        # Eigenvector for mode tracking
        eigvec_np = np.append(step_np, 1.0)
        eigvec_np /= np.linalg.norm(eigvec_np)
        nu = float(eigvec_np[-1])
        self.log(f"\teigenvalue_{verbose}={mu:.8e} (secular)")
        self.log(f"\tnu_{verbose}={nu:.8e}")

        if is_torch:
            step_np = torch.tensor(step_np, device=eigvals.device, dtype=eigvals.dtype)
            eigvec_np = torch.tensor(eigvec_np, device=eigvals.device, dtype=eigvals.dtype)

        return step_np, mu, nu, eigvec_np

    def filter_small_eigvals(self, eigvals, eigvecs, mask=False, *, own_eigvecs=False):
        # xp.abs handles both backends (torch.abs / np.abs share name + semantics).
        small_inds = get_xp(eigvals).abs(eigvals) < self.small_eigval_thresh
        small_num = int(get_xp(small_inds).count_nonzero(small_inds))
        if (
            small_num == 0
            and own_eigvecs
            and isinstance(eigvecs, torch.Tensor)
            and not eigvecs.requires_grad
        ):
            # Boolean column indexing used to return a row-major matrix.
            # Preserve that layout for matvec rounding without allocating a
            # second full matrix. Torch eigh returns a fresh column-major V.
            if not eigvecs.is_contiguous():
                n = eigvecs.shape[0]
                tile = min(512, max(1, n // 2))
                for i in range(0, n, tile):
                    diagonal = eigvecs[i:i + tile, i:i + tile]
                    diagonal.copy_(diagonal.T.clone())
                    for j in range(i + tile, n, tile):
                        upper = eigvecs[i:i + tile, j:j + tile]
                        lower_t = eigvecs[j:j + tile, i:i + tile].T
                        saved = upper.clone()
                        upper.copy_(lower_t)
                        lower_t.copy_(saved)
                        del saved
                eigvecs = eigvecs.T
        else:
            eigvals = eigvals[~small_inds]
            eigvecs = eigvecs[:, ~small_inds]
        self.log(
            f"Found {small_num} small eigenvalues in Hessian. Removed "
            "corresponding eigenvalues and eigenvectors."
        )
        # assert small_num <= 6, (
        #     "Expected at most 6 small eigenvalues in cartesian hessian "
        #     f"but found {small_num}!"
        # )
        if mask:
            return eigvals, eigvecs, small_inds
        else:
            return eigvals, eigvecs

    def log_negative_eigenvalues(self, eigvals, pre_str=""):
        neg_inds = eigvals < -self.small_eigval_thresh
        neg_eigval_str = array2string(eigvals[neg_inds], precision=6)
        self.log(f"{pre_str}Hessian has {neg_inds.sum()} negative eigenvalue(s).")
        self.log(f"\t{neg_eigval_str}")

    _rechecking_relaxed_geometry = False

    def repropose_after_relaxation(self):
        """Propose a step at the MM-relaxed coordinates in the same macro cycle."""
        self.steps.pop()
        self.predicted_energy_changes.pop()
        self._rechecking_relaxed_geometry = True
        try:
            return self.optimize()
        finally:
            self._rechecking_relaxed_geometry = False

    def _relaxed_geometry_system(self):
        # Replace this cycle's sample. Keep the Hessian model and its update
        # cadence, so a recheck neither adds a secant pair nor costs a cycle.
        self.cur_H = None
        geom = self.geometry
        gradient_full = geom.gradient
        energy = geom.energy
        self.coords[-1] = geom.coords.copy()
        self.cart_coords[-1] = geom.cart_coords.copy()
        self.forces[-1] = -gradient_full
        self.energies[-1] = energy
        gradient, H, eigvals, eigvecs = self._hessian_system(gradient_full)
        return energy, gradient, H, eigvals, eigvecs, True

    def housekeeping(self):
        """Calculate gradient and energy. Update trust radius and hessian
        if needed. Return energy, gradient and hessian for the current cycle."""
        if self._rechecking_relaxed_geometry:
            return self._relaxed_geometry_system()
        # The previous projected/active matrix has already served its step.
        # self.H remains the model for the next update or a rejected trial.
        self.cur_H = None
        gradient_full = self.geometry.gradient
        energy = self.geometry.energy
        self.energies.append(energy)
        self.log(f"    Energy: {energy: >12.6f} au")
        self.log(
            f"norm(grad): {np.linalg.norm(gradient_full): >12.6f} au / bohr (rad)"
        )
        self.log(
            f" rms(grad): {np.sqrt(np.mean(gradient_full**2)): >12.6f} au / bohr (rad)"
        )
        self.forces.append(-gradient_full)

        can_update = (
            # The last step and gradient may belong to another basis of the same size.
            not self._skip_cross_basis_update
            and len(self.forces) > 1
            and (self.forces[-2].shape == gradient_full.shape)
            and len(self.coords) > 1
            and (self.coords[-2].shape == self.coords[-1].shape)
            and len(self.energies) > 1
        )
        self._skip_cross_basis_update = False
        if can_update:
            unexpected_increase = False
            if self.trust_update:
                unexpected_increase = self.update_trust_radius()
            actual_change = self.energies[-1] - self.energies[-2]
            reject_trial = (
                self.reject_uphill
                and actual_change > self.uphill_tolerance
            )
            if reject_trial:
                # A minimizer must not accept an uphill point even if a faulty
                # model happened to predict an increase too.  Such a case does
                # not enter update_trust_radius's "unexpected" branch, so force
                # the radius down here to ensure that the retry differs.
                if not unexpected_increase:
                    self.trust_radius = max(
                        self.trust_radius / 4.0,
                        min(self.rejection_trust_floor, self.trust_radius),
                    )
                self.reject_current_uphill_step()
                energy = self.energies[-1]
                gradient_full = -self.forces[-1]
                can_update = False
            else:
                self.rejections_at_floor = 0
                self.update_hessian()

        gradient, H, eigvals, eigvecs = self._hessian_system(gradient_full)

        resetted = not can_update
        return energy, gradient, H, eigvals, eigvecs, resetted

    def _hessian_system(self, gradient_full):
        """Return the active Hessian eigensystem for ``gradient_full``.

        Keeping this transformation separate lets a safeguarded optimizer
        restore or exactly recalculate its Hessian and rebuild a consistent
        eigensystem without appending duplicate energy/force history entries.
        """
        # Convert gradient to match H device/dtype AFTER update_hessian(),
        # so that hessian_recalc (which may replace self.H with a new tensor
        # on a different device) is accounted for.
        if isinstance(self.H, torch.Tensor):
            gradient_full = torch.from_numpy(gradient_full).to(
                self.H.device, self.H.dtype
            )

        self.cur_H = None
        H = self.H
        if self.geometry.internal:
            # Shift eigenvalues of orthogonal part to high values, so they
            # don't contribute to the actual step.
            H_proj = self.geometry.internal.project_hessian(self.H)
            # Symmetrize hessian, as the projection may break it?!
            H = (H_proj + H_proj.T) / 2
            del H_proj

        if self.geometry.internal:
            # Geometry.hessian expands a partial Cartesian block to 3N before
            # transforming it into the selected internal-coordinate basis.
            # The transformed Hessian and gradient are therefore already a
            # complete, self-consistent internal system. Cartesian PHVA DOF
            # indices cannot be applied to that basis (its dimension/order is
            # unrelated), and expanding its step with those indices causes a
            # shape mismatch in TS optimizers.
            use_active = False
        elif getattr(self.geometry, "within_partial_hessian", None) is not None:
            use_active = True
        elif (
            H.shape[0] != self.geometry.cart_coords.size
            and self.geometry.coord_type in ("cart", "cartesian", "mwcartesian")
        ):
            # Partial Hessian without explicit metadata: still use active slicing.
            # Only applies to Cartesian coordinate types; for internal coordinates
            # (e.g. DLC), the Hessian is naturally smaller than cart_coords.size.
            use_active = True
        else:
            use_active = (
                len(self.geometry.freeze_atoms) > 0
                and self.geometry.coord_type in ("cart", "cartesian", "mwcartesian")
                and H.shape[0] == self.geometry.cart_coords.size
            )
        self._set_active_dofs(use_active)

        H = self.active_hessian(H)
        if gradient_full.shape[0] == H.shape[0]:
            gradient = gradient_full
        else:
            gradient = self.active_from_full(gradient_full)

        # xp.linalg.eigh handles both backends.
        H_eig = self._rigid_projected_hessian(H)
        eigvals, eigvecs = get_xp(H_eig).linalg.eigh(H_eig)
        _keep_update_eigensystem(self, H_eig, eigvals, eigvecs)
        del H_eig
        # Neglect small eigenvalues
        eigvals, eigvecs = self.filter_small_eigvals(
            eigvals, eigvecs, own_eigvecs=True,
        )

        self.cur_H = H
        return gradient, H, eigvals, eigvecs

    def _rigid_projected_hessian(self, H):
        """Return the matrix to diagonalize; minimizers use H unchanged."""
        return H

    def _mw_frequencies_and_modes(self):
        """Return PHVA frequencies/modes using the final ``freq`` criterion.

        The frequency helper assumes a Cartesian full or atom-wise active
        Hessian.  Other coordinate systems retain the legacy raw-Hessian
        criterion because converting their Hessian back to Cartesian space is
        outside this optimizer's responsibility.
        """
        if self.geometry.coord_type not in ("cart", "cartesian"):
            return None

        H = self.cur_H
        if H is None:
            return None

        n_atoms = len(self.geometry.atoms)
        n_full = 3 * n_atoms
        frozen = {
            int(index)
            for index in np.asarray(self.geometry.freeze_atoms, dtype=int)
            if 0 <= int(index) < n_atoms
        }
        n_active = n_full - 3 * len(frozen)
        if tuple(H.shape) not in ((n_full, n_full), (n_active, n_active)):
            self.log(
                "Skipping PHVA saddle verification for a non atom-wise "
                f"partial Hessian with shape {tuple(H.shape)}."
            )
            return None

        # Compact optimizer blocks follow declared DOF order; the frequency
        # helper expects the ascending atom order defined by the frozen mask.
        active_dofs = getattr(self, "active_dof_indices", None)
        if active_dofs is not None and H.shape[0] == n_active:
            active_dofs = np.asarray(active_dofs, dtype=int)
            canonical = np.array([
                3 * atom + axis for atom in range(n_atoms) if atom not in frozen
                for axis in range(3)
            ])
            order = np.argsort(active_dofs)
            if not np.array_equal(active_dofs[order], canonical):
                return None
            if not np.array_equal(active_dofs, canonical):
                H = active_square(H, order)

        from pysisyphus.normal_modes import (
            _frequencies_cm_and_modes, DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
        )
        from pysisyphus.tr_projection import DEFAULT_TR_PROJECTION

        if isinstance(H, torch.Tensor):
            # Reordering created a private matrix, so only the retained
            # Cartesian optimizer model needs a defensive copy.
            H_in = H.detach().to(dtype=torch.float64, copy=H is self.cur_H)
            del H
            device = H_in.device
        else:
            H_in = torch.as_tensor(
                np.array(H, dtype=np.float64, copy=True), dtype=torch.float64
            )
            device = H_in.device

        projection_info = {}
        freqs_cm, modes = _frequencies_cm_and_modes(
            H_in,
            list(self.geometry.atomic_numbers),
            self.geometry.cart_coords.reshape(-1, 3).copy(),
            device,
            freeze_idx=sorted(frozen) or None,
            tr_projection=getattr(
                self.geometry, "tr_projection", DEFAULT_TR_PROJECTION
            ),
            projection_info=projection_info,
            expand_modes=False,
            frequency_zero_cutoff_cm=getattr(
                self, "saddle_imaginary_threshold_cm", DEFAULT_FREQUENCY_ZERO_CUTOFF_CM
            ),
        )
        self._last_rigid_projection_info = projection_info
        return np.asarray(freqs_cm, dtype=float), modes

    def get_augmented_hessian(self, eigvals, gradient, alpha=1.0):
        """Return the symmetric RFO matrix for a positive scaling metric."""
        alpha = float(alpha)
        if not np.isfinite(alpha) or alpha <= 0.0:
            raise ValueError("RFO alpha must be finite and positive.")
        if isinstance(gradient, torch.Tensor):
            dim_ = eigvals.size(0) + 1
            H_aug = torch.zeros((dim_, dim_), device=gradient.device, dtype=gradient.dtype)
            H_aug[: dim_ - 1, : dim_ - 1] = torch.diag(eigvals / alpha)
        else:
            dim_ = eigvals.size + 1
            H_aug = np.zeros((dim_, dim_))
            H_aug[: dim_ - 1, : dim_ - 1] = np.diag(eigvals / alpha)
        coupling = gradient / sqrt(alpha)
        H_aug[-1, :-1] = coupling
        H_aug[:-1, -1] = coupling

        return H_aug

    def get_alpha_step(self, cur_alpha, rfo_eigval, step_norm, eigvals, gradient):
        # Derivative of the squared step w.r.t. alpha
        numer = gradient**2
        denom = (eigvals - rfo_eigval * cur_alpha) ** 3
        # xp.sum / xp.isfinite / xp.abs all share name + semantics across torch+np.
        xp = get_xp(gradient)
        quot = xp.sum(numer / denom)
        self.log(f"quot={quot:.6f}")
        dstep2_dalpha = 2 * rfo_eigval / (1 + step_norm**2 * cur_alpha) * quot
        # bool(...) coerces both numpy scalar and torch 0-d tensor to Python bool.
        dstep2_valid = bool(
            xp.isfinite(dstep2_dalpha) & (xp.abs(dstep2_dalpha) > 1e-12)
        )
        if not dstep2_valid:
            self.log(
                "alpha update skipped due to invalid derivative "
                f"(dstep2_dalpha={dstep2_dalpha})"
            )
            return 0.0
        self.log(f"analytic deriv.={dstep2_dalpha:.6f}")
        # Update alpha
        alpha_step = (
            2 * (self.trust_radius * step_norm - step_norm**2) / dstep2_dalpha
        )
        self.log(f"alpha_step={alpha_step:.4f}")
        min_alpha = 1e-8
        if (cur_alpha + alpha_step) <= min_alpha:
            self.log(
                "alpha update would make alpha non-positive; "
                f"clamping to min_alpha={min_alpha:.1e}"
            )
            alpha_step = min_alpha - cur_alpha
        return alpha_step

    def get_rs_step(self, eigvals, eigvecs, gradient, name="RS"):
        # Transform gradient to basis of eigenvectors
        if isinstance(eigvecs, torch.Tensor):
            if not isinstance(gradient, torch.Tensor):
                gradient = torch.as_tensor(
                    gradient, device=eigvecs.device, dtype=eigvecs.dtype
                )
            elif gradient.device != eigvecs.device:
                gradient = gradient.to(device=eigvecs.device)
            gradient_ = eigvecs.T @ gradient
        else:
            gradient_ = eigvecs.T.dot(gradient)

        alpha = self.alpha0
        for mu in range(self.max_micro_cycles):
            self.log(f"{name} micro cycle {mu:02d}, alpha={alpha:.6f}")
            # Try secular equation solver first (O(N) vs O(N^3))
            secular_result = self.solve_rfo_secular(
                eigvals, gradient_, alpha, kind="min",
                prev_eigvec=self.prev_eigvec_min,
            )
            if secular_result is not None:
                rfo_step_, eigval_min, nu, self.prev_eigvec_min = secular_result
            else:
                # Fallback to full eigendecomposition
                self.log("Secular solver failed; using full eigendecomposition.")
                try:
                    rfo_step_, eigval_min, nu, self.prev_eigvec_min = self.solve_rfo(
                        self.get_augmented_hessian(eigvals, gradient_, alpha),
                        "min", prev_eigvec=self.prev_eigvec_min, alpha=alpha,
                    )
                except ZeroDivisionError:
                    self.log("RFO hard case; using the trust-region Newton step.")
                    return self.get_newton_step_on_trust(eigvals, eigvecs, gradient)
            if isinstance(rfo_step_, torch.Tensor):
                rfo_norm_ = torch.linalg.norm(rfo_step_)
            else:
                rfo_norm_ = np.linalg.norm(rfo_step_)
            self.log(f"norm(rfo step)={rfo_norm_:.6f}")

            if rfo_norm_ <= 0:
                self.log(
                    "RFO step length is zero; falling back to trust-region Newton step."
                )
                step_ = self.get_newton_step_on_trust(
                    eigvals, eigvecs, gradient, transform=False
                )
                break

            if rfo_norm_ <= self.trust_radius * (1.0 + 1e-12):
                step_ = rfo_step_
                break

            alpha_step = self.get_alpha_step(
                alpha, eigval_min, rfo_norm_, eigvals, gradient_
            )
            alpha += alpha_step
            self.log("")
        # Otherwise, use trust region newton step
        else:
            self.log(
                "RS algorithm did not produce a desired step length in "
                f"{self.max_micro_cycles} micro cycles. Trying RFO with α=1.0."
            )
            secular_result = self.solve_rfo_secular(
                eigvals, gradient_, alpha=1.0, kind="min"
            )
            if secular_result is not None:
                rfo_step_, eigval_min, nu, _ = secular_result
            else:
                try:
                    rfo_step_, eigval_min, nu, _ = self.solve_rfo(
                        self.get_augmented_hessian(eigvals, gradient_, alpha=1.0),
                        "min",
                    )
                except ZeroDivisionError:
                    self.log("RFO hard case; using the trust-region Newton step.")
                    return self.get_newton_step_on_trust(eigvals, eigvecs, gradient)
            if isinstance(rfo_step_, torch.Tensor):
                rfo_norm_ = torch.linalg.norm(rfo_step_)
            else:
                rfo_norm_ = np.linalg.norm(rfo_step_)

            # This should always be True if the above algorithm failed but we
            # keep this line nonetheless,  to make it more obvious.
            if rfo_norm_ > self.trust_radius:
                self.log(
                    f"Proposed RFO step with norm {rfo_norm_:.4f} is outside trust "
                    f"radius Δ={self.trust_radius:.4f}. "
                )
                step_ = self.get_newton_step_on_trust(
                    eigvals, eigvecs, gradient, transform=False
                )
                # Simple, downscaled RFO step
                # step_ = rfo_step_ / rfo_norm_ * self.trust_radius
            else:
                step_ = rfo_step_

        # Transform step back to original basis
        if isinstance(eigvecs, torch.Tensor):
            if isinstance(step_, torch.Tensor):
                pass
            else:
                step_ = torch.tensor(step_, device=eigvecs.device, dtype=eigvecs.dtype)
            step = eigvecs @ step_
            step = step.cpu().numpy()
        else:
            step = eigvecs.dot(step_)
        min_step_norm = getattr(self, "min_step_norm", 0.0)
        step_norm = np.linalg.norm(step)
        if step_norm <= min_step_norm:
            self.log(
                "RFO step length below minimum threshold; "
                "falling back to trust-region Newton step."
            )
            step = self.get_newton_step_on_trust(eigvals, eigvecs, gradient)
        if not np.isfinite(step).all():
            self.log(
                "RFO step contains NaN/inf; falling back to trust-region Newton step."
            )
            step = self.get_newton_step_on_trust(eigvals, eigvecs, gradient)
            if not np.isfinite(step).all():
                raise ValueError(
                    "Fallback Newton step still contains NaN/inf; "
                    "aborting to avoid corrupting coordinates."
                )
        return step

    @staticmethod
    def get_shifted_step_trans(eigvals, gradient_trans, shift):
        return -gradient_trans / (eigvals + shift)

    @staticmethod
    def get_newton_step(eigvals, eigvecs, gradient):
        if isinstance(eigvecs, torch.Tensor):
            eigvals = eigvals.to(eigvecs.device, dtype=eigvecs.dtype)
            gradient = gradient.to(eigvecs.device, dtype=eigvecs.dtype)
            return (eigvecs @ (eigvecs.T @ gradient / eigvals)).cpu().numpy()
        else:
            return eigvecs.dot(eigvecs.T.dot(gradient) / eigvals)

    def _trust_step_norm(self, step, *, full=False):
        """Measure a Cartesian step in its ordered working-DOF map.

        ``full=True`` identifies actual full-coordinate displacements and
        avoids ambiguity when a full-size working map is a permutation.
        Frozen/uncontrolled full-coordinate motion is never discarded.
        """
        flat = np.asarray(as_numpy(step), dtype=float).reshape(-1)
        if getattr(self, "trust_norm", "l2") != "max_atom":
            return float(np.linalg.norm(flat))
        if self.geometry.coord_type not in ("cart", "cartesian"):
            raise ValueError("max_atom requires Cartesian displacement coordinates")
        size = int(self.geometry.cart_coords.size)
        indices = None
        if not full and getattr(self, "using_active_dofs", False):
            indices = np.asarray(self.active_dof_indices)
        elif not full and self.geometry.coord_type == "cartesian":
            # CartesianCoords is an internal wrapper whose coordinates omit
            # frozen atoms. It is still unweighted Cartesian displacement.
            internal = self.geometry.internal
            if getattr(internal, "mass_weighted", False):
                raise ValueError("max_atom does not support mass-weighted Cartesian steps")
            indices = np.flatnonzero(internal.move_mask_rep)
        if indices is not None:
            if (indices.ndim != 1 or indices.dtype.kind not in "iu"
                    or len(indices) != flat.size
                    or np.any(indices < 0) or np.any(indices >= size)
                    or len(np.unique(indices)) != len(indices)):
                raise ValueError("max_atom step does not match its ordered active DOFs")
            cart = np.zeros(size, dtype=flat.dtype)
            cart[indices] = flat
        else:
            if flat.size != size:
                raise ValueError("max_atom needs full coordinates or an active-DOF map")
            cart = flat
        if size == 0 or size % 3 or not np.isfinite(cart).all():
            raise ValueError("max_atom requires a finite, nonempty Cartesian step")
        return float(np.max(np.linalg.norm(cart.reshape(-1, 3), axis=1)))

    def _bound_to_trust_radius(self, step, *, label="step"):
        """Return a finite displacement within the current trust radius."""
        if isinstance(step, torch.Tensor):
            finite = bool(torch.isfinite(step).all().detach().cpu())
            step_norm = float(torch.linalg.norm(step).detach().cpu())
        else:
            step = np.asarray(step)
            finite = bool(np.isfinite(step).all())
            step_norm = float(np.linalg.norm(step))
        if not finite:
            raise ValueError(f"{label} contains NaN/inf")
        if getattr(self, "trust_norm", "l2") == "max_atom":
            step_norm = self._trust_step_norm(step)
        if step_norm > self.trust_radius * (1.0 + 1e-12):
            self.log(
                f"Scaled {label} to the trust radius "
                f"({step_norm:.6f} -> {self.trust_radius:.6f})."
            )
            step = step * (self.trust_radius / step_norm)
        return step

    def get_newton_step_on_trust(self, eigvals, eigvecs, gradient, transform=True):
        """Solve the quadratic trust subproblem, including a degenerate hard case.

        Use the nonnegative spectral shift of Moré and Sorensen,
        doi:10.1137/0904038. A missing gradient component in the lowest
        eigenspace is supplied by a bounded negative-curvature component.
        """
        lam = np.asarray(as_numpy(eigvals), dtype=float)
        vectors = np.asarray(as_numpy(eigvecs), dtype=float)
        g = vectors.T @ np.asarray(as_numpy(gradient), dtype=float)
        radius = float(self.trust_radius)
        atomic_trust = getattr(self, "trust_norm", "l2") == "max_atom"
        if atomic_trust:
            self.atomic_trust_conservative_quadratic_steps = getattr(
                self, "atomic_trust_conservative_quadratic_steps", 0
            ) + 1
            self.log("max_atom: conservative L2 quadratic substep; not an atomic-ball optimum")
        if not (np.isfinite(lam).all() and np.isfinite(g).all()):
            raise ValueError("Trust-region Hessian and gradient must be finite.")
        if not np.isfinite(radius) or radius <= 0.0:
            raise ValueError("Trust radius must be finite and positive.")

        def finish(step):
            if transform:
                step = vectors @ step
            elif atomic_trust:
                # These are eigenbasis coefficients, not grouped Cartesian
                # components. The L2 ball is contained in the max-atom ball.
                norm = float(np.linalg.norm(step))
                if not np.isfinite(step).all():
                    raise ValueError("Quadratic substep contains NaN/inf")
                if norm > radius:
                    step = step * (radius / norm)
                return step
            return self._bound_to_trust_radius(step, label="trust-region Newton step")

        # Work in the distance from the lowest admissible shift. This avoids
        # subtracting nearly equal eigenvalues at a pole during the root search.
        minimum = float(lam.min())
        base = lam + max(0.0, -minimum)
        null = base == 0.0
        regular = ~null
        at_boundary = np.zeros_like(g)
        at_boundary[regular] = -g[regular] / base[regular]
        if not np.any(g[null]):
            norm = np.linalg.norm(at_boundary)
            if norm <= radius:
                if minimum < 0.0:
                    # The whole lowest eigenspace can be degenerate. Its
                    # zero-gradient components do not enter the pseudoinverse.
                    index = int(np.flatnonzero(null)[0])
                    at_boundary[index] = sqrt(max(0.0, radius**2 - norm**2))
                return finish(at_boundary)

        def step_norm(offset):
            denom = base + offset
            if np.any((denom == 0.0) & (g != 0.0)):
                return np.inf
            step = np.divide(-g, denom, out=np.zeros_like(g), where=denom != 0.0)
            return np.linalg.norm(step)

        # Use a strict upper bound: the closed bound ||g||/radius can round
        # just outside the ball when every shifted eigenvalue is zero.
        upper = max(2.0 * float(np.linalg.norm(g)) / radius, np.finfo(float).tiny)
        result = root_scalar(
            lambda offset: 1.0 / radius - 1.0 / step_norm(offset),
            bracket=(0.0, upper),
            method="brentq",
            xtol=np.finfo(float).smallest_subnormal,
            rtol=4.0 * np.finfo(float).eps,
        )
        if not result.converged:
            raise ValueError("Trust-region spectral shift did not converge.")
        return finish(-g / (base + result.root))

    @staticmethod
    def _model_energy_change(gradient, hessian, step, *, rational):
        if isinstance(hessian, torch.Tensor):
            gradient = to_xp(gradient, hessian)
            step = to_xp(step, hessian).reshape(-1)
        else:
            gradient = as_numpy(gradient)
            step = as_numpy(step).reshape(-1)
        prediction = step @ gradient + 0.5 * step @ hessian @ step
        if rational:
            prediction = prediction / (1.0 + step @ step)
        return float(prediction)

    @staticmethod
    def quadratic_model(gradient, hessian, step):
        return HessianOptimizer._model_energy_change(
            gradient, hessian, step, rational=False
        )

    @staticmethod
    def rfo_model(gradient, hessian, step):
        return HessianOptimizer._model_energy_change(
            gradient, hessian, step, rational=True
        )

    def get_step_func(self, eigvals, gradient, grad_rms_thresh=1e-2):
        positive_definite = (eigvals < 0).sum() == 0
        gradient_small = rms(gradient) < grad_rms_thresh

        if self.adapt_step_func and gradient_small and positive_definite:
            return self.get_newton_step_on_trust, self.quadratic_model
        # RFO fallback
        else:
            return self.get_rs_step, self.rfo_model
