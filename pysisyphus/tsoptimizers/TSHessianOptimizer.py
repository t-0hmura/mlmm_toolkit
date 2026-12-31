from contextlib import redirect_stdout
from functools import partial
from io import StringIO
from typing import List, Optional

import h5py
import numpy as np

from pysisyphus._array import as_numpy
from pysisyphus.Geometry import Geometry
from pysisyphus._array import as_numpy
from pysisyphus.helpers_pure import log
from pysisyphus.normal_modes import DEFAULT_FREQUENCY_ZERO_CUTOFF_CM, _safe_masses_amu
from pysisyphus.intcoords.augment_bonds import augment_bonds
from pysisyphus.intcoords.PrimTypes import normalize_prim_input, normalize_prim_inputs
from pysisyphus.optimizers import poly_fit
from pysisyphus.optimizers.guess_hessians import ts_hessian, HessInit
from pysisyphus.optimizers.HessianOptimizer import HessianOptimizer, HessUpdate
from pysisyphus.optimizers.Optimizer import ConvInfo, get_data_model
from pysisyphus.tr_projection import (
    DEFAULT_TR_PROJECTION, full_cartesian_tr_basis, project_hessian_inplace,
)

from pysisyphus.helpers import array2string
import torch

class TSHessianOptimizer(HessianOptimizer):
    """Optimizer to find first-order saddle points."""

    valid_updates = ("bofill", "ts_bfgs", "ts_bfgs_org", "ts_bfgs_rev")

    def __init__(
        self,
        geometry: Geometry,
        roots: Optional[List[int]] = None,
        root: int = 0,
        hessian_ref: Optional[str] = None,
        reference_mode=None,
        rx_modes=None,
        prim_coord=None,
        rx_coords=None,
        hessian_init: HessInit = "calc",
        hessian_update: HessUpdate = "bofill",
        hessian_recalc_reset: bool = True,
        max_micro_cycles: int = 50,
        trust_radius: float = 0.3,
        trust_max: float = 0.5,
        augment_bonds: bool = False,
        min_line_search: bool = False,
        max_line_search: bool = False,
        assert_neg_eigval: bool = False,
        track_mode_by_overlap: bool = False,
        reject_mode_loss: bool = False,
        mode_loss_trust_floor: float = 1e-5,
        max_mode_loss_rejections: int = 5,
        verify_saddle: bool = True,
        saddle_imaginary_threshold_cm: float = DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
        saddle_recovery_step: float = 0.01,
        saddle_recovery_check_interval: int = 50,
        saddle_recovery_max_cycles: int = 0,
        max_higher_order_checks: int = 3,
        flatten_enabled: bool = False,
        initial_hessian_is_guess: bool = False,
        **kwargs,
    ) -> None:
        """Baseclass for transition state optimizers utilizing Hessian information.

        Several arguments expect a typed primitive or an iterable of typed primitives.
        A typed primitive is specified as (PrimType, int, int, ...), e.g., for a bond
        between atoms 0 and 1: (BOND, 0, 1) or for a bend between the atom triple 0, 1, 2
        as (BEND, 0, 1, 2).

        Parameters
        ----------
        geometry
            Geometry to be optimized.
        roots
            Indices of modes to maximize along, e.g., to optimize saddle points of 2nd order.
            Overrides 'root'.
        root
            Index of imaginary mode to maximize along. Shortcut for 'roots' with only one root.
        hessian_ref
            Filename pointing to a pysisyphus HDF5 Hessian.
        reference_mode
            Cartesian reaction direction (full 3N or active-DOF vector).  The
            initial Hessian root is selected and tracked by overlap with this
            direction. Path workflows can provide the tangent through the HEI.
        rx_modes : iterable of (iterable of (typed_prim, phase_factor))
            Select initial root(s) by overlap with a modes constructed from the given
            typed primitives with respective phase factors.
        prim_coord : typed_prim
            Select initial root/imaginary mode by overlap with this internal coordinate.
            Shortcut for 'rx_modes' with only one internal coordinate.
        rx_coords : iterable of (typed_prim)
            Construct imaginary mode comprising the given typed prims by modifying
            a model Hessian.
        hessian_init
            Type of initial model Hessian.
        initial_hessian_is_guess
            Treat a preloaded Cartesian Hessian as an initial model only.
        hessian_update
            Type of Hessian update. Defaults to BFGS for minimizations and Bofill
            for saddle point searches.
        hessian_recalc_reset
            Whether to skip Hessian recalculation after reset. Undocumented.
        max_micro_cycles
            Maximum number of RS iterations.
        trust_radius
            Initial trust radius in whatever unit the optimization is carried out.
        trust_max
            Maximum trust radius.
        augment_bonds
            Try to derive additional streching coordinates from the imaginary mode.
        min_line_search
            Carry out line search along the imaginary mode.
        max_line_search
            Carry out line search in the subspace that is minimized.
        assert_neg_eigval
            Check for the existences for at least one significant negative eigenvalue.
            If enabled and no negative eigenvalue is present the optimization will be
            aborted.
        reject_mode_loss
            Once a negative mode has been found, reject trials that leave the
            negative-curvature region and retry with a smaller trust radius.
        mode_loss_trust_floor
            Emergency trust-radius floor for mode-loss retries.
        max_mode_loss_rejections
            Rejections allowed at the emergency floor before stopping without
            reporting convergence.
        verify_saddle
            Recalculate the exact Hessian near apparent convergence and verify
            the saddle with a mass-weighted, translation/rotation-projected
            vibrational analysis.
        saddle_imaginary_threshold_cm
            Minimum absolute imaginary frequency, in cm^-1, required by the
            exact-Hessian saddle-order decision, recovery, and imaginary-mode
            reporting.
        saddle_recovery_step
            Minimum uphill displacement used to escape a near-flat local minimum
            exposed by exact-Hessian validation.
        saddle_recovery_check_interval
            Recovery steps between exact physical-Hessian curvature checks.
        saddle_recovery_max_cycles
            Maximum bounded recovery steps allowed to regain negative curvature;
            zero disables automatic recovery.
        max_higher_order_checks
            Retained for configuration compatibility. Higher-order terminal
            candidates are finalized after one exact validation per optimizer
            attempt and are never revalidated in-place.
        flatten_enabled
            Whether the calling workflow explicitly requested bounded flatten
            attempts after this optimizer attempt. This flag never enables an
            implicit restart inside the optimizer.

        Other Parameters
        ----------------
        **kwargs
            Keyword arguments passed to the HessianOptimizer/Optimizer baseclass.
        """

        assert (
            hessian_update in self.valid_updates
        ), f"Invalid Hessian update. Please chose from: {self.valid_updates}!"

        super().__init__(
            geometry,
            hessian_init=hessian_init,
            hessian_update=hessian_update,
            trust_radius=trust_radius,
            trust_max=trust_max,
            hessian_recalc_reset=hessian_recalc_reset,
            **kwargs,
        )
        self.energy_plateau_requires_forces = True

        if (root is not None) and (roots is None):
            roots = [
                root,
            ]
        elif roots is None:
            roots = list()
        self.roots = roots
        self.track_mode_by_overlap = track_mode_by_overlap
        self.log(f"{self.roots=}")
        self.log(f"{self.track_mode_by_overlap=}")
        self.hessian_ref = hessian_ref
        try:
            with h5py.File(self.hessian_ref, "r") as handle:
                self.hessian_ref = handle["hessian"][:]
            _ = self.geometry.coords.size
            expected_shape = (_, _)
            shape = self.hessian_ref.shape
            # Hessian is not yet converted to the correct coordinate system if
            # coord_type != cart.
            assert (
                self.geometry.coord_type == "cart"
            ), "hessian_ref with internal coordinates are not yet supported."
            assert shape == expected_shape, (
                f"Shape of reference Hessian {shape} doesn't match the expected "
                f"shape {expected_shape} of the Hessian for the current coordinates!"
            )
        except OSError as err:
            self.log(
                f"Tried to load reference Hessian from '{self.hessian_ref}' "
                "but the file could not be found."
            )
            self.hessian_ref = None
        except (ValueError, TypeError) as err:
            self.log(f"No reference Hessian provided.")

        if reference_mode is None:
            self.reference_mode = None
        else:
            reference_mode = np.asarray(reference_mode, dtype=float).reshape(-1)
            mode_norm = float(np.linalg.norm(reference_mode))
            if (
                reference_mode.size == 0
                or not np.all(np.isfinite(reference_mode))
                or mode_norm <= 0.0
            ):
                raise ValueError("reference_mode must be a finite non-zero vector")
            self.reference_mode = reference_mode / mode_norm
            # A path tangent supplies the missing identity of the reaction
            # direction.  Preserve the selected mode by overlap as curvature
            # changes instead of resetting unconditionally to raw root 0.
            self.track_mode_by_overlap = True

        # Select initial root according to highest contribution of 'prim_coord'
        if prim_coord is not None:
            self.log("'prim_coord' given. Overwriting/setting 'rx_modes'.")
            rx_modes = [[[prim_coord, 1.0]]]
        self.prim_coord = prim_coord

        # Construct initial imaginary mode from the given inputs while respecting
        # the given weight/phase factors.
        self.rx_modes = rx_modes

        # Construct initial imaginary mode according the primitive internals in
        # 'rx_coords' by modifying a model Hessian.
        if rx_coords is not None:
            rx_coords = normalize_prim_inputs(rx_coords)
        self.rx_coords = rx_coords

        # Bond augmentation is only useful with calculated hessians
        self.augment_bonds = augment_bonds and (self.hessian_init == "calc")
        self.min_line_search = min_line_search
        self.max_line_search = max_line_search
        self.assert_neg_eigval = assert_neg_eigval
        self.reject_mode_loss = bool(reject_mode_loss)
        self.mode_loss_trust_floor = float(mode_loss_trust_floor)
        if self.mode_loss_trust_floor <= 0.0:
            raise ValueError("mode_loss_trust_floor must be positive")
        self.max_mode_loss_rejections = int(max_mode_loss_rejections)
        if self.max_mode_loss_rejections < 1:
            raise ValueError("max_mode_loss_rejections must be at least 1")
        self.verify_saddle = bool(verify_saddle)
        from pysisyphus.normal_modes import normalize_frequency_zero_cutoff_cm

        self.saddle_imaginary_threshold_cm = normalize_frequency_zero_cutoff_cm(
            saddle_imaginary_threshold_cm
        )
        self.saddle_recovery_step = float(saddle_recovery_step)
        if self.saddle_recovery_step <= 0.0:
            raise ValueError("saddle_recovery_step must be positive")
        self.saddle_recovery_check_interval = int(
            saddle_recovery_check_interval
        )
        if self.saddle_recovery_check_interval < 1:
            raise ValueError(
                "saddle_recovery_check_interval must be at least 1"
            )
        self.saddle_recovery_max_cycles = int(saddle_recovery_max_cycles)
        if self.saddle_recovery_max_cycles < 0:
            raise ValueError("saddle_recovery_max_cycles must be non-negative")
        self.flatten_enabled = bool(flatten_enabled)
        self.initial_hessian_is_guess = initial_hessian_is_guess
        self.max_higher_order_checks = int(max_higher_order_checks)
        if self.max_higher_order_checks < 1:
            raise ValueError("max_higher_order_checks must be at least 1")
        self.negative_mode_seen = False
        self.rejected_mode_loss_steps = 0
        self.mode_loss_rejections_at_floor = 0
        self.exact_saddle_checks = 0
        self.saddle_recovery_cycles = 0
        self.saddle_recovery_steps = 0
        self.higher_order_saddle_checks = 0
        self._saddle_recovery_active = False
        self._saddle_recovery_mode = None
        self._saddle_recovery_sign = None
        self._physical_ts_mode = None
        self._last_recovery_mode_curvature = None
        self._last_recovery_mode_frequency_cm = None
        self._last_exact_frequencies_cm = None
        self._last_exact_modes = None
        self._last_exact_validation = "unavailable"
        self._last_exact_failure_reason = None
        self._last_exact_n_imaginary = None
        self._last_exact_n_negative = None
        self._last_exact_saddle_cycle = None
        self._last_exact_cart_coords = None
        self._last_exact_saddle_verified = False
        self._last_exact_target_mode_index = None
        self._last_exact_target_mode_overlap = None
        self._last_exact_target_mode_is_negative = None
        self._last_exact_target_mode_reanchored = False
        self._last_exact_physical_mode = None
        self._initial_reference_root_mode = None
        self._initial_reference_root_index = None
        self._initial_reference_root_overlap = None
        self._initial_reference_root_eigenvalue = None
        self._best_exact_saddle = None
        self._deferred_cycle_output = []

        self.ts_modes = list()
        self.max_micro_cycles = max_micro_cycles
        self.prim_contrib_thresh = 0.05

        self.alpha0 = 1

    @property
    def root(self):
        return self.roots[0]

    @root.setter
    def root(self, root):
        raise Exception("Setting 'self.root' is deprecated. Set 'self.roots' instead.")

    @property
    def roots(self):
        return self._roots

    @roots.setter
    def roots(self, roots):
        self._roots = np.array(roots, dtype=int)

    def prepare_opt(self, *args, **kwargs):
        if self.augment_bonds:
            self.geometry = augment_bonds(self.geometry, root=self.root)
            # Update the data model, as the number of coordinates may have changed.
            if self.dump:
                self.data_model = get_data_model(
                    self.geometry, self.is_cos, self.max_cycles
                )

        # Calculate/set initial hessian
        super().prepare_opt(*args, **kwargs)
        if self.initial_hessian_is_guess:
            # The optimizer owns the seed now. A calculator result is required
            # for an exact saddle check, even at the starting geometry.
            self.geometry.cart_hessian = None
            self.initial_hessian_is_guess = False

        # Assume a guess hessian when not calculated. This hessian has to be
        # modified according to the assumed reaction coordinates.
        if self.hessian_init != "calc" and (self.rx_coords is not None):
            assert self.geometry.coord_type != "cart", (
                "Using a modified guess Hessian for TS-optimizations is "
                "only supported in redundand internal coordinates "
                "(coord_type=redund)"
            )
            prim_inds = [
                self.geometry.internal.get_index_of_typed_prim(rxc)
                for rxc in self.rx_coords
            ]
            missing_prim_inds = [
                self.rx_coords[i] for i, _ in enumerate(prim_inds) if _ is None
            ]
            assert len(missing_prim_inds) == 0, (
                "Some of the requested reaction coordinates are not defined: "
                f"{missing_prim_inds}"
            )
            _old_H = self.H
            self.H = ts_hessian(_old_H, coord_inds=prim_inds)
            del _old_H
            if torch.cuda.is_available() and isinstance(self.H, torch.Tensor):
                torch.cuda.empty_cache()

        # Determiniation of initial mode either by using a provided
        # reference hessian, or by using a supplied root.

        # Select roots in the same active/projected eigenspace used by the
        # first step. Full Cartesian frozen-coordinate roots have different
        # indices and cannot be carried into a partial-Hessian calculation.
        _, _, eigvals, eigvecs = self._hessian_system(
            np.zeros_like(self.geometry.coords)
        )
        if isinstance(eigvals, torch.Tensor):
            eigvals = eigvals.cpu().numpy()
        neg_inds = eigvals < -self.small_eigval_thresh
        self.log_negative_eigenvalues(eigvals, "Initial ")

        self.log("Determining initial TS mode to follow uphill.")
        if self.reference_mode is not None:
            ref_mode = self._reference_mode_for_eigenspace(eigvecs)
            overlaps = self._metric_overlaps(eigvecs, ref_mode)
            selected_root = self._select_initial_reference_root(eigvals, overlaps)
            self.roots = [selected_root]
            self._initial_reference_root_index = int(selected_root)
            self._initial_reference_root_overlap = float(abs(overlaps[selected_root]))
            self._initial_reference_root_eigenvalue = float(eigvals[selected_root])
            used_str = (
                "overlap-band/curvature selection with mass-weighted Cartesian "
                "path/reference mode"
                if self._cartesian_sqrt_masses(int(eigvecs.shape[0])) is not None
                else "overlap-band/curvature selection with Cartesian "
                "path/reference mode"
            )
        # Select an initial TS-mode by highest overlap with eigenvectors from
        # reference Hessian.
        elif self.hessian_ref is not None:
            eigvals_ref, eigvecs_ref = np.linalg.eigh(
                self.active_hessian(self.hessian_ref)
            )
            self.log_negative_eigenvalues(eigvals_ref, "Reference ")
            assert eigvals_ref[0] < -self.small_eigval_thresh
            ref_mode = eigvecs_ref[:, 0]
            eigvecs_np = as_numpy(eigvecs)
            overlaps = np.einsum("ij,j->i", eigvecs_np.T, ref_mode)
            ovlp_str = array2string(overlaps, precision=4)
            self.log(
                "Overlaps between eigenvectors of current Hessian "
                f"TS mode from reference Hessian:"
            )
            self.log(f"\t{ovlp_str}")

            root = np.abs(overlaps).argmax()
            self.roots = [
                root,
            ]
            self.log(
                "Highest overlap between reference TS mode and "
                f"eigenvector {self.root:02d}."
            )
            used_str = "overlap with reference TS mode"
        # Construct an approximate initial mode according to user input
        # and calculate overlaps with the current eigenvectors.
        elif self.rx_modes is not None:
            self.log(f"Constructing reference mode, according to user input")
            assert self.geometry.coord_type != "cart"
            int_ = self.geometry.internal
            modes = list()
            for i, rx_mode in enumerate(self.rx_modes):
                mode = np.zeros_like(self.geometry.coords)
                for typed_prim, val in rx_mode:
                    typed_prim = normalize_prim_input(typed_prim)[0]
                    ind = int_.get_index_of_typed_prim(typed_prim)
                    mode[ind] = val
                    self.log(
                        f"\tIndex {ind} (coordinate {typed_prim}) set to {val:.4f}"
                    )
                mode /= np.linalg.norm(mode)
                modes.append(mode)
                mode_str = array2string(mode, precision=2)
                self.log(f"Normalized reference mode {i:02d}: {mode_str}")

            # Calculate overlaps in non-redundant subspace by zeroing overlaps
            # in the redundant subspace.
            small_inds = np.abs(eigvals) < self.small_eigval_thresh
            # Take absolute value, because sign of eigenvectors is ambiguous.
            eigvecs_np = as_numpy(eigvecs)
            ovlps = np.abs(np.einsum("ij,ki->kj", eigvecs_np, modes))
            ovlps[:, small_inds] = 0.0
            self.roots = ovlps.argmax(axis=1)
            used_str = "overlap with user-generated mode"
        else:
            used_str = f"root(s)={self.roots}"
        self.log(f"Used {used_str} to select inital TS mode.")

        # Below, some code is found, that checks if the chosen root(s) are a
        # sensible choice, i.e., if they are negative. Currently, it is commented out,
        # as we can also start from the convex region of the PES.
        #
        # Check if the selected mode (root) is a sensible choice.
        #
        # small_eigval_thresh is positive and we dont take the absolute value
        # of the eigenvalues. So we multiply small_eigval_thresh to get a
        # negative number.
        # assert (eigvals[self.roots] < -self.small_eigval_thresh).all(), (
        # "Expected negative eigenvalue(s)! Eigenvalues of selected TS-modes "
        # f"are above the the threshold of self.small_eigval_thresh:.6e}!"
        # )

        # Select an initial TS-mode by root index. self.root may have been
        # modified by using a reference hessian.
        self.ts_modes = eigvecs[:, self.roots].T
        self.ts_mode_eigvals = eigvals[self.roots]
        if self.reference_mode is not None and len(getattr(self, "ts_modes", ())) == 1:
            initial_mode = self.ts_modes[0]
            if isinstance(initial_mode, torch.Tensor):
                initial_mode = initial_mode.detach().cpu().numpy()
            initial_mode = np.asarray(initial_mode, dtype=float).reshape(-1)
            initial_norm = float(np.linalg.norm(initial_mode))
            if np.all(np.isfinite(initial_mode)) and initial_norm > 0.0:
                # Preserve the soft, path-correlated root selected at the
                # original HEI.  It is a bounded fallback when displacements
                # along a kinked discrete MEP tangent repeatedly find only an
                # unrelated imaginary mode.
                self._initial_reference_root_mode = (
                    initial_mode.copy() / initial_norm
                )
        # A raw negative root is not yet proof that the Cartesian path mode is
        # a physical vibration (TR/frozen-coordinate artifacts can be lower).
        # Path-guided runs arm mode-loss rollback only after exact PHVA or an
        # explicit recovery crossing confirms the requested mode.
        self.negative_mode_seen = (
            False
            if self.reference_mode is not None
            else self._has_required_negative_modes(eigvals)
        )
        self.log(
            f"Using root(s) {self.roots} with eigenvalues "
            f"{array2string(self.ts_mode_eigvals, precision=6)} as TS mode.\n"
        )

    def _cartesian_sqrt_masses(self, n_eig):
        """Return sqrt(atomic masses) on the optimizer's Cartesian DOFs, or None."""
        geometry = getattr(self, "geometry", None)
        if (
            geometry is None
            or getattr(geometry, "coord_type", "cart") not in ("cart", "cartesian")
            or self._mode_jacobian() is not None
        ):
            return None
        atomic_numbers = getattr(geometry, "atomic_numbers", None)
        if atomic_numbers is None or len(atomic_numbers) == 0:
            return None
        from pysisyphus.normal_modes import _safe_masses_amu

        masses_3n = np.repeat(
            np.asarray(_safe_masses_amu(atomic_numbers), dtype=float), 3
        )
        masses = None
        if getattr(self, "using_active_dofs", False) and getattr(self, "active_dof_indices", None) is not None:
            inds = np.asarray(self.active_dof_indices, dtype=int).reshape(-1)
            if inds.size == n_eig and (
                inds.size == 0
                or (int(inds.min()) >= 0 and int(inds.max()) < masses_3n.size)
            ):
                masses = masses_3n[inds]
        if masses is None and masses_3n.size == n_eig:
            masses = masses_3n
        if masses is None:
            for attr in ("hess_active_dof_indices", "active_dof_indices"):
                raw_inds = getattr(geometry, attr, None)
                if raw_inds is None:
                    continue
                inds = np.asarray(raw_inds, dtype=int).reshape(-1)
                if inds.size == n_eig and (
                    inds.size == 0
                    or (int(inds.min()) >= 0 and int(inds.max()) < masses_3n.size)
                ):
                    masses = masses_3n[inds]
                    break
        if masses is None or np.any(~np.isfinite(masses)) or np.any(masses <= 0.0):
            return None
        return np.sqrt(masses)

    def _metric_overlaps(self, basis_vectors, reference):
        """Signed overlaps in the mass-weighted metric for Cartesian spaces.

        PHVA normal modes live in mass-weighted coordinates ``M^{1/2} dx``.
        Evaluating overlaps between Cartesian Hessian eigenvectors and a
        Cartesian reference/PHVA vector with the same ``M``-metric eliminates
        spurious matches to soft positive translation-like modes caused by
        heavy/light mass ratios, while reducing to the Euclidean inner product
        for internal coordinates or equal-mass systems.
        """
        is_torch = isinstance(basis_vectors, torch.Tensor)
        is_1d = int(basis_vectors.ndim) == 1 if is_torch else np.asarray(basis_vectors).ndim == 1
        n_eig = int(basis_vectors.shape[0])
        sqrt_m = self._cartesian_sqrt_masses(n_eig)

        if is_torch:
            ref_t = torch.as_tensor(
                reference, dtype=basis_vectors.dtype, device=basis_vectors.device
            ).reshape(-1)
            if sqrt_m is not None:
                sm_t = torch.as_tensor(
                    sqrt_m, dtype=basis_vectors.dtype, device=basis_vectors.device
                )
                ref_w = sm_t * ref_t
                basis_w = sm_t * basis_vectors if is_1d else sm_t[:, None] * basis_vectors
            else:
                ref_w = ref_t
                basis_w = basis_vectors
            ref_norm = float(torch.linalg.norm(ref_w).detach().cpu())
            if not np.isfinite(ref_norm) or ref_norm <= 0.0:
                return 0.0 if is_1d else np.zeros(int(basis_vectors.shape[1]), dtype=float)
            ref_unit = ref_w / ref_norm
            if is_1d:
                b_norm = float(torch.linalg.norm(basis_w).detach().cpu())
                if not np.isfinite(b_norm) or b_norm <= 0.0:
                    return 0.0
                return float(torch.dot(basis_w, ref_unit).detach().cpu()) / b_norm
            b_norms = torch.linalg.norm(basis_w, dim=0)
            raw = basis_w.T @ ref_unit
            valid = torch.isfinite(b_norms) & (b_norms > 0.0)
            safe_norms = torch.where(valid, b_norms, torch.ones_like(b_norms))
            out = torch.where(valid, raw / safe_norms, torch.zeros_like(raw))
            return out.detach().cpu().numpy().astype(float, copy=False)

        basis_np = np.asarray(basis_vectors, dtype=float)
        ref_np = (
            reference.detach().cpu().numpy()
            if isinstance(reference, torch.Tensor)
            else np.asarray(reference, dtype=float)
        ).reshape(-1)
        if sqrt_m is not None:
            ref_w = sqrt_m * ref_np
            basis_w = sqrt_m * basis_np if is_1d else sqrt_m[:, None] * basis_np
        else:
            ref_w = ref_np
            basis_w = basis_np
        ref_norm = float(np.linalg.norm(ref_w))
        if not np.isfinite(ref_norm) or ref_norm <= 0.0:
            return 0.0 if is_1d else np.zeros(int(basis_np.shape[1]), dtype=float)
        ref_unit = ref_w / ref_norm
        if is_1d:
            b_norm = float(np.linalg.norm(basis_w))
            if not np.isfinite(b_norm) or b_norm <= 0.0:
                return 0.0
            return float(np.dot(basis_w, ref_unit)) / b_norm
        b_norms = np.linalg.norm(basis_w, axis=0)
        raw = basis_w.T @ ref_unit
        valid = np.isfinite(b_norms) & (b_norms > 0.0)
        safe_norms = np.where(valid, b_norms, 1.0)
        return np.where(valid, raw / safe_norms, 0.0)

    def _select_initial_reference_root(self, eigvals, signed_overlaps):
        """Choose a soft root when an MEP tangent spans near-tied modes.

        A discrete Cartesian path tangent is generally a combination of normal
        modes. A strict ``argmax(overlap)`` can choose a stiff vibration whose
        overlap beats the relevant soft mode only marginally. Restrict the
        choice to roots carrying at least 90% of the maximum overlap, then take
        the lowest-curvature member. A clearly dominant overlap is unchanged.
        """
        eigvals = np.asarray(eigvals, dtype=float).reshape(-1)
        overlaps = np.abs(np.asarray(signed_overlaps, dtype=float).reshape(-1))
        if eigvals.size != overlaps.size or overlaps.size == 0:
            raise ValueError("reference overlaps must match the Hessian spectrum")
        maximum = float(np.max(overlaps))
        if not np.isfinite(maximum) or maximum <= 0.0:
            raise ValueError("reference mode has no finite Hessian-mode overlap")
        candidates = np.flatnonzero(overlaps >= 0.90 * maximum)
        selected = int(candidates[np.argmin(eigvals[candidates])])
        self.log(
            "Initial reference-root candidates within 90% of maximum "
            f"overlap: {candidates.tolist()}; selected root {selected}."
        )
        return selected

    def _reference_mode_for_eigenspace(self, eigvecs):
        """Return the configured Cartesian reference in ``eigvecs`` space."""
        if self.reference_mode is None:
            return None
        n_eig = eigvecs if isinstance(eigvecs, int) else int(eigvecs.shape[0])
        mode = np.asarray(self.reference_mode, dtype=float).reshape(-1)
        full_size = int(self.geometry.cart_coords.size)
        candidates = (
            self.active_dof_indices,
            getattr(self.geometry, "hess_active_dof_indices", None),
            getattr(self.geometry, "active_dof_indices", None),
        )

        # The public reference is Cartesian. Expand an explicitly active-only
        # vector first, then transform its differential into the optimizer's
        # coordinate space. For redundant/DLC/TRIC coordinates this is dq=B dx;
        # comparing Cartesian dx directly with internal-coordinate Hessian
        # eigenvectors is dimensionally and physically wrong.
        cart_mode = None
        if mode.size == full_size:
            cart_mode = mode
        else:
            for inds in candidates:
                if inds is None:
                    continue
                inds = np.asarray(inds, dtype=int).reshape(-1)
                if mode.size == inds.size and (
                    inds.size == 0 or int(inds.max()) < full_size
                ):
                    cart_mode = np.zeros(full_size, dtype=float)
                    cart_mode[inds] = mode
                    break

        B = self._mode_jacobian()
        if cart_mode is not None and B is not None:
            B = np.asarray(B, dtype=float)
            if B.ndim == 2 and B.shape == (n_eig, full_size):
                mode = B @ cart_mode
            else:
                mode = np.empty(0, dtype=float)
        elif cart_mode is not None and cart_mode.size != n_eig:
            reduced = None
            for inds in candidates:
                if inds is None:
                    continue
                inds = np.asarray(inds, dtype=int).reshape(-1)
                if inds.size == n_eig and (
                    inds.size == 0 or int(inds.max()) < full_size
                ):
                    reduced = cart_mode[inds]
                    break
            mode = reduced if reduced is not None else np.empty(0, dtype=float)
        elif cart_mode is not None:
            mode = cart_mode

        if mode.size != n_eig:
            raise ValueError(
                "reference_mode cannot be mapped from Cartesian coordinates "
                f"to the Hessian space ({self.reference_mode.size} vs {n_eig})"
            )
        norm = float(np.linalg.norm(mode))
        if not np.isfinite(norm) or norm <= 0.0:
            raise ValueError("reference_mode is zero in the active Hessian space")
        return mode / norm

    def _transported_target_mode_for_eigenspace(self, eigvecs):
        """Return the continuously tracked reaction mode in this space.

        ``reference_mode`` identifies the initial root at the HEI. The mode can
        rotate substantially on the way to the stationary point, so exact
        validation must compare against the overlap-transported ``ts_modes``
        vector rather than repeatedly against the fixed initial tangent. If no
        transported mode is available (for example in a focused unit call
        before ``prepare_opt``), fall back to the Cartesian reference mapping.
        """
        n_eig = eigvecs if isinstance(eigvecs, int) else int(eigvecs.shape[0])
        if len(getattr(self, "ts_modes", ())):
            mode = self.ts_modes[0]
            if isinstance(mode, torch.Tensor):
                mode = mode.detach().cpu().numpy()
            mode = np.asarray(mode, dtype=float).reshape(-1)
            norm = float(np.linalg.norm(mode))
            if (
                mode.size == n_eig
                and np.all(np.isfinite(mode))
                and norm > 0.0
            ):
                return mode / norm
        return self._reference_mode_for_eigenspace(eigvecs)

    def _path_recovery_mode_for_eigenspace(self, eigvecs):
        """Return the reaction direction appropriate for an ``n_imag=0`` escape.

        Before the requested mode has ever acquired negative curvature, an MEP
        tangent generally spans several positive Hessian eigenvectors. Replacing
        it by the single largest-overlap eigenvector discards most of that path
        information. Use the complete initial tangent for this first escape.
        Once negative curvature has actually been seen, the continuously
        transported mode is the safer identity through subsequent rotations.
        """
        if self.reference_mode is not None and not self.negative_mode_seen:
            return self._reference_mode_for_eigenspace(eigvecs)
        return self._transported_target_mode_for_eigenspace(eigvecs)

    def _exact_identity_reference_for_eigenspace(self, eigvecs, *, reanchor=False):
        """Return the authoritative identity for an exact saddle check.

        Before exact PHVA has ever confirmed the requested negative mode, the
        raw Hessian root followed by the optimizer is only a numerical uphill
        direction. A coarse MEP tangent can span several positive roots, so
        transporting that single initial root would discard the path identity
        even though recovery correctly keeps using the complete tangent. Keep
        exact validation on the immutable path direction until the first
        physical crossing; only then does continuous mode transport become
        authoritative. Higher-order saddles also re-anchor to the path because
        individual roots can exchange inside the negative subspace.
        """
        if reanchor or not self.negative_mode_seen:
            return self._reference_mode_for_eigenspace(eigvecs)
        return self._transported_target_mode_for_eigenspace(eigvecs)

    def _selected_ts_modes_are_negative(self, eigvals):
        """Whether the currently selected reaction roots are all negative."""
        if len(self.roots) == 0:
            return False
        selected = eigvals[self.roots]
        negative = selected < -self.small_eigval_thresh
        if isinstance(negative, torch.Tensor):
            return bool(torch.all(negative).item())
        return bool(np.all(negative))

    def _has_required_negative_modes(self, eigvals):
        neg = eigvals < -self.small_eigval_thresh
        if isinstance(neg, torch.Tensor):
            neg_num = int(neg.sum().item())
        else:
            neg_num = int(np.count_nonzero(neg))
        return neg_num >= len(self.roots)


    def _recovery_mode_from_mw(
        self, modes, mode_index, *, projection_info=None, internal_jacobian=None,
        hessian_size=None,
    ):
        """Convert one mass-weighted vibration to the optimizer's DOFs."""
        if modes is None or len(modes) == 0:
            return None

        from pysisyphus.constants import AMU2AU
        from pysisyphus.normal_modes import (
            _expand_mw_mode, _mw_mode_to_cart, _safe_masses_amu,
        )

        if projection_info is None:
            projection_info = getattr(self, "_last_rigid_projection_info", None) or {}

        mode_mw = _expand_mw_mode(
            modes[int(mode_index)],
            len(self.geometry.atomic_numbers),
            projection_info.get("active_atoms"),
        )
        masses_au = torch.as_tensor(
            _safe_masses_amu(self.geometry.atomic_numbers) * AMU2AU,
            dtype=mode_mw.dtype,
            device=mode_mw.device,
        )
        mode_full = _mw_mode_to_cart(mode_mw, masses_au)
        if internal_jacobian is not None:
            mode = internal_jacobian @ np.asarray(mode_full)
        else:
            mode = np.asarray(self.active_from_full(mode_full), dtype=float)
        expected = int(self.cur_H.shape[0]) if hessian_size is None else hessian_size
        norm = float(np.linalg.norm(mode))
        if mode.size != expected or not np.isfinite(norm) or norm <= 0.0:
            return None
        return mode / norm

    def _mode_jacobian(self):
        """B-matrix from Cartesian to optimizer coordinates; None for Cartesian ones.

        Microiteration stores that of the last macro step in macro_jacobian, because it
        restores the frozen atoms, and with them other coordinates, afterwards.
        """
        jacobian = getattr(self, "macro_jacobian", None)
        if jacobian is None:
            jacobian = getattr(getattr(self.geometry, "internal", None), "B", None)
        return None if jacobian is None else np.asarray(jacobian, dtype=float)

    def record_plateau_target_mode(self, freqs_cm, modes, projection_info, *, hessian_size=None):
        """Identify the reaction mode in the workflow's exact terminal PHVA."""
        from pysisyphus.normal_modes import resolved_imaginary_mask

        neg_mask = resolved_imaginary_mask(freqs_cm, self.saddle_imaginary_threshold_cm)
        # Terminal PHVA supplies Cartesian modes, even for an internal-coordinate optimizer.
        jacobian = self._mode_jacobian()
        if hessian_size is None and self.cur_H is not None:
            hessian_size = int(self.cur_H.shape[0])
        self._last_exact_physical_mode = None
        physical_mode = self._match_exact_physical_mode(
            freqs_cm, modes, neg_mask, hessian_size,
            partial(
                self._recovery_mode_from_mw, projection_info=projection_info,
                internal_jacobian=jacobian, hessian_size=hessian_size,
            ),
            allow_batch=True,
            batch_projection_info=projection_info,
            batch_internal_jacobian=jacobian,
            batch_hessian_size=hessian_size,
        )
        if self._last_exact_target_mode_is_negative is True and physical_mode is not None:
            self._remember_exact_physical_mode(physical_mode)

    def _max_nonnegative_mw_overlap(
        self,
        modes,
        pos_indices,
        reference,
        *,
        projection_info=None,
        internal_jacobian=None,
        hessian_size=None,
    ):
        """Vectorized equivalent of max_i |metric_overlap(mode_from_mw(i), reference)|.

        Returns ``None`` if the inputs cannot be handled in batch so the caller
        can fall back to the per-mode helper.
        """
        if modes is None or len(pos_indices) == 0:
            return 0.0
        is_torch = isinstance(modes, torch.Tensor)
        if is_torch:
            if modes.ndim != 2:
                return None
            n_phva_dof = int(modes.shape[1])
        else:
            modes_arr = np.asarray(modes, dtype=float)
            if modes_arr.ndim != 2:
                return None
            n_phva_dof = int(modes_arr.shape[1])

        geometry = getattr(self, "geometry", None)
        atomic_numbers = getattr(geometry, "atomic_numbers", None) if geometry is not None else None
        if atomic_numbers is None or len(atomic_numbers) == 0:
            return None

        from pysisyphus.constants import AMU2AU
        from pysisyphus.normal_modes import _safe_masses_amu

        n_atoms = len(atomic_numbers)
        full_size = 3 * n_atoms
        if projection_info is None:
            projection_info = getattr(self, "_last_rigid_projection_info", None) or {}
        active_atoms = projection_info.get("active_atoms")
        if n_phva_dof == full_size:
            phva_dofs = np.arange(full_size, dtype=int)
        elif active_atoms is not None and n_phva_dof == 3 * len(active_atoms):
            act = np.asarray(active_atoms, dtype=int).reshape(-1)
            if act.size and (int(act.min()) < 0 or int(act.max()) >= n_atoms):
                return None
            phva_dofs = (act[:, None] * 3 + np.arange(3, dtype=int)[None, :]).reshape(-1)
        else:
            return None

        expected = int(self.cur_H.shape[0]) if hessian_size is None else int(hessian_size)
        ref_np = (
            reference.detach().cpu().numpy()
            if isinstance(reference, torch.Tensor)
            else np.asarray(reference, dtype=float)
        ).reshape(-1)
        if ref_np.size != expected:
            return None

        masses_amu = np.asarray(_safe_masses_amu(atomic_numbers), dtype=float)
        masses_amu_3n = np.repeat(masses_amu, 3)
        if np.any(~np.isfinite(masses_amu_3n)) or np.any(masses_amu_3n <= 0.0):
            return None
        pos_idx_arr = np.asarray(pos_indices, dtype=int)

        if internal_jacobian is not None:
            J = np.asarray(internal_jacobian, dtype=float)
            if J.ndim != 2 or J.shape != (expected, full_size):
                return 0.0
            sqrt_m = self._cartesian_sqrt_masses(expected)
            ref_w = (sqrt_m * ref_np) if sqrt_m is not None else ref_np
            ref_norm = float(np.linalg.norm(ref_w))
            if not np.isfinite(ref_norm) or ref_norm <= 0.0:
                return 0.0
            ref_unit = ref_w / ref_norm
            inv_sqrt_m_phva = 1.0 / np.sqrt(masses_amu_3n[phva_dofs] * AMU2AU)
            J_eff = J[:, phva_dofs] * inv_sqrt_m_phva[None, :]
            modes_np = modes.detach().cpu().numpy() if is_torch else modes_arr
            max_ov = 0.0
            chunk = 512
            for start in range(0, len(pos_idx_arr), chunk):
                batch_idx = pos_idx_arr[start:start + chunk]
                V = np.asarray(modes_np[batch_idx], dtype=float) @ J_eff.T
                if sqrt_m is not None:
                    V_w = V * sqrt_m[None, :]
                else:
                    V_w = V
                cart_norms = np.linalg.norm(V, axis=1)
                w_norms = cart_norms if sqrt_m is None else np.linalg.norm(V_w, axis=1)
                valid = (
                    np.all(np.isfinite(V), axis=1)
                    & np.isfinite(cart_norms)
                    & (cart_norms > 0.0)
                    & np.isfinite(w_norms)
                    & (w_norms > 0.0)
                )
                if np.any(valid):
                    dots = np.abs(V_w[valid] @ ref_unit)
                    max_ov = max(max_ov, float(np.max(dots / w_norms[valid])))
            return max_ov

        # Cartesian optimizer space: determine the exact DOF slice used by active_from_full.
        opt_dofs = np.arange(full_size, dtype=int)
        if getattr(self, "using_active_dofs", False) and getattr(self, "_active_dof_indices", None) is not None:
            inds = np.asarray(self._active_dof_indices, dtype=int).reshape(-1)
            if inds.size > 0 and np.any(inds < 0):
                inds = inds[inds >= 0]
            if inds.size > 0 and full_size != inds.size:
                max_valid = full_size - 1
                if np.any(inds > max_valid):
                    inds = inds[inds <= max_valid]
                if inds.size > 0 and int(inds.min()) >= 0 and int(inds.max()) < full_size:
                    opt_dofs = inds
        if opt_dofs.size != expected:
            return 0.0

        sqrt_m = self._cartesian_sqrt_masses(expected)
        ref_w = (sqrt_m * ref_np) if sqrt_m is not None else ref_np
        ref_norm = float(np.linalg.norm(ref_w))
        if not np.isfinite(ref_norm) or ref_norm <= 0.0:
            return 0.0
        ref_unit = ref_w / ref_norm

        phva_pos = np.full(full_size, -1, dtype=int)
        phva_pos[phva_dofs] = np.arange(phva_dofs.size, dtype=int)
        mapped = phva_pos[opt_dofs]
        valid_opt = mapped >= 0
        if not np.any(valid_opt):
            return 0.0

        col_phva = mapped[valid_opt]
        ref_sub = ref_unit[valid_opt]
        # Mode conversion multiplies each MW component by 1/sqrt(m_amu * AMU2AU).
        # The constant 1/sqrt(AMU2AU) cancels in the normalized cosine overlap.
        if sqrt_m is not None:
            col_scale = sqrt_m[valid_opt] / np.sqrt(masses_amu_3n[opt_dofs[valid_opt]])
        else:
            col_scale = 1.0 / np.sqrt(masses_amu_3n[opt_dofs[valid_opt]])
        unit_scale = bool(np.allclose(col_scale, 1.0, rtol=0.0, atol=1.0e-12))

        max_ov = 0.0
        chunk = 2048
        if is_torch:
            device = modes.device
            dtype = torch.float64 if modes.dtype == torch.float64 else torch.float32
            col_t = torch.as_tensor(col_phva, dtype=torch.long, device=device)
            ref_t = torch.as_tensor(ref_sub, dtype=dtype, device=device)
            scale_t = None if unit_scale else torch.as_tensor(col_scale, dtype=dtype, device=device)
            with torch.no_grad():
                for start in range(0, len(pos_idx_arr), chunk):
                    row_t = torch.as_tensor(pos_idx_arr[start:start + chunk], dtype=torch.long, device=device)
                    sub = modes.index_select(0, row_t).index_select(1, col_t).to(dtype=dtype)
                    if scale_t is not None:
                        sub = sub * scale_t
                    norms = torch.linalg.norm(sub, dim=1)
                    valid = torch.isfinite(sub).all(dim=1) & torch.isfinite(norms) & (norms > 0.0)
                    if bool(torch.any(valid).item()):
                        dots = torch.abs(sub[valid] @ ref_t)
                        max_ov = max(max_ov, float((dots / norms[valid]).max().detach().cpu()))
            return max_ov

        for start in range(0, len(pos_idx_arr), chunk):
            batch_idx = pos_idx_arr[start:start + chunk]
            sub = np.asarray(modes_arr[batch_idx][:, col_phva], dtype=float)
            if not unit_scale:
                sub = sub * col_scale[None, :]
            norms = np.linalg.norm(sub, axis=1)
            valid = np.all(np.isfinite(sub), axis=1) & np.isfinite(norms) & (norms > 0.0)
            if np.any(valid):
                dots = np.abs(sub[valid] @ ref_sub)
                max_ov = max(max_ov, float(np.max(dots / norms[valid])))
        return max_ov

    def _match_exact_physical_mode(
        self,
        freqs_cm,
        modes,
        neg_mask,
        eigenspace,
        mode_from_mw,
        *,
        allow_batch=False,
        batch_projection_info=None,
        batch_internal_jacobian=None,
        batch_hessian_size=None,
    ):
        self._last_exact_target_mode_index = None
        self._last_exact_target_mode_overlap = None
        self._last_exact_target_mode_is_negative = None
        self._last_exact_target_mode_reanchored = False
        if self.reference_mode is None and not len(getattr(self, "ts_modes", ())):
            return None

        # Individual roots can exchange within the negative subspace.
        reanchor = self.reference_mode is not None and np.count_nonzero(neg_mask) > len(self.roots)
        reference = (
            self._exact_identity_reference_for_eigenspace(eigenspace, reanchor=reanchor)
            if self.reference_mode is not None
            else self._transported_target_mode_for_eigenspace(eigenspace)
        )
        if reference is None:
            return None
        candidates = []
        pos_indices = []
        for index in range(len(freqs_cm)):
            if abs(float(freqs_cm[index])) <= 1.0e-6:
                continue
            if neg_mask[index]:
                mode = mode_from_mw(modes, int(index))
                if mode is not None:
                    candidate = np.asarray(mode, dtype=float)
                    overlap = abs(float(self._metric_overlaps(candidate, reference)))
                    candidates.append((int(index), overlap, candidate))
            elif self.reference_mode is None:
                pos_indices.append(int(index))
        if not candidates:
            self._last_exact_target_mode_is_negative = False
            return None

        index, overlap, physical_mode = max(candidates, key=lambda item: item[1])
        self._last_exact_target_mode_index = index
        self._last_exact_target_mode_overlap = overlap
        # A path tangent names the imaginary mode to keep. Without one, the followed mode may
        # no longer be imaginary.
        if self.reference_mode is not None:
            is_negative = True
        else:
            other_overlap = None
            if allow_batch:
                other_overlap = self._max_nonnegative_mw_overlap(
                    modes,
                    pos_indices,
                    reference,
                    projection_info=batch_projection_info,
                    internal_jacobian=batch_internal_jacobian,
                    hessian_size=batch_hessian_size,
                )
            if other_overlap is None:
                other_overlap = 0.0
                for pos_index in pos_indices:
                    mode = mode_from_mw(modes, int(pos_index))
                    if mode is not None:
                        candidate = np.asarray(mode, dtype=float)
                        other_overlap = max(
                            other_overlap,
                            abs(float(self._metric_overlaps(candidate, reference))),
                        )
            is_negative = overlap > 0.0 and overlap >= other_overlap
        self._last_exact_target_mode_is_negative = is_negative
        self._last_exact_target_mode_reanchored = bool(reanchor)
        return physical_mode

    def _fallback_recovery_mode(self, eigvecs):
        root = int(self.roots[0]) if len(self.roots) else 0
        root = min(max(root, 0), eigvecs.shape[1] - 1)
        mode = eigvecs[:, root]
        if isinstance(mode, torch.Tensor):
            return mode.detach().clone()
        return np.asarray(mode, dtype=float).copy()

    def _verify_exact_vibrational_structure(self, eigvals, eigvecs):
        """Verify exact curvature in the same space used by final TS freq."""
        # The non-Cartesian fallback below retains its existing optimizer-space
        # criterion; without complete physical PHVA it has no strict certificate.
        self._last_exact_n_negative = None
        try:
            frequency_data = self._mw_frequencies_and_modes()
            if frequency_data is not None:
                from pysisyphus.normal_modes import _strict_negative_count
                n_strict = _strict_negative_count(
                    frequency_data[0], getattr(self, "_last_rigid_projection_info", None)
                )
                if n_strict is None:
                    raise ValueError("Incomplete/nonfinite PHVA partition cannot certify saddle order.")
        except Exception as err:
            self._last_exact_validation = "unavailable"
            self._last_exact_saddle_verified = False
            self._last_exact_saddle_cycle = None
            self._last_exact_failure_reason = f"{type(err).__name__}: {err}"
            self._last_exact_frequencies_cm = None
            self._last_exact_modes = None
            self._last_exact_n_imaginary = None
            self._last_exact_cart_coords = self.geometry.cart_coords.copy()
            self.table.print(
                "Exact PHVA saddle verification failed; stopping without "
                f"convergence ({type(err).__name__}: {err})."
            )
            self.request_stop("exact PHVA saddle verification failed")
            return False, None, True

        if frequency_data is None:
            self._last_exact_frequencies_cm = None
            self._last_exact_modes = None
            # Internal/custom coordinate spaces cannot use the Cartesian PHVA
            # helper, but a supplied path tangent can still be transformed to
            # this Hessian space for root-selection diagnostics.
            neg = eigvals < -self.small_eigval_thresh
            if isinstance(neg, torch.Tensor):
                negative_count = int(neg.sum().item())
                eigvals_np = eigvals.detach().cpu().numpy()
                eigvecs_np = eigvecs.detach().cpu().numpy()
            else:
                negative_count = int(np.count_nonzero(neg))
                eigvals_np = np.asarray(eigvals)
                eigvecs_np = np.asarray(eigvecs)

            physical_mode = None
            target_is_negative = None
            self._last_exact_target_mode_index = None
            self._last_exact_target_mode_overlap = None
            self._last_exact_target_mode_is_negative = None
            self._last_exact_target_mode_reanchored = False
            if self.reference_mode is not None or len(getattr(self, "ts_modes", ())):
                # Individual eigenvectors are not uniquely transportable inside
                # a multi-negative subspace: near-degenerate roots can exchange
                # identity even when cycle-to-cycle overlap is continuous.  At
                # a higher-order saddle, re-anchor the mode that must survive
                # flattening to the immutable MEP tangent. At order zero/one,
                # retain the path itself until the first physical crossing,
                # then use overlap transport so genuine rotation is followed.
                reanchor = self.reference_mode is not None and negative_count > len(self.roots)
                reference = (
                    self._exact_identity_reference_for_eigenspace(eigvecs, reanchor=reanchor)
                    if self.reference_mode is not None
                    else self._transported_target_mode_for_eigenspace(eigvecs)
                )
                negative_indices = np.flatnonzero(
                    eigvals_np < -self.small_eigval_thresh
                )
                if negative_indices.size and reference is not None:
                    negative_vectors = eigvecs_np[:, negative_indices]
                    overlaps = np.abs(negative_vectors.T @ reference)
                    selected = int(np.argmax(overlaps))
                    target_index = int(negative_indices[selected])
                    target_overlap = float(overlaps[selected])
                    physical_mode = eigvecs_np[:, target_index].copy()
                    other_overlap = np.max(
                        np.abs(eigvecs_np[:, eigvals_np >= -self.small_eigval_thresh].T @ reference), initial=0.0,
                    )
                    target_is_negative = self.reference_mode is not None or bool(
                        target_overlap > 0.0 and target_overlap >= other_overlap
                    )
                    self._last_exact_target_mode_index = target_index
                    self._last_exact_target_mode_overlap = target_overlap
                    self._last_exact_target_mode_is_negative = target_is_negative
                    self._last_exact_target_mode_reanchored = reanchor

            # The reference mode guides root selection and remains diagnostic;
            # it is not an additional terminal gate. A first-order saddle is
            # certified by exact curvature, while reaction identity is tested
            # by the downstream IRC.
            has_saddle_modes = negative_count >= len(self.roots)
            exact_order = negative_count == len(self.roots) and has_saddle_modes
            self._last_exact_n_imaginary = negative_count
            self._last_exact_cart_coords = self.geometry.cart_coords.copy()
            self._last_exact_saddle_verified = exact_order
            self._last_exact_saddle_cycle = (
                self.cur_cycle if exact_order else None
            )
            if exact_order:
                self._record_exact_saddle_candidate()
            self.higher_order_saddle_checks = int(negative_count > len(self.roots))
            self._last_exact_validation = (
                "first_order" if exact_order else
                "higher_order" if negative_count > len(self.roots) else
                "no_imaginary"
            )
            if negative_count > len(self.roots):
                action = (
                    "the caller may run an explicit bounded flatten attempt"
                    if self.flatten_enabled
                    else "automatic flattening is disabled"
                )
                self.table.print(
                    "Exact validation found a higher-order saddle; "
                    + action + "."
                )
            self.table.print(
                "Exact optimizer-space saddle validation: "
                f"n_imag={negative_count}."
            )
            if self._last_exact_target_mode_reanchored:
                self.table.print(
                    "Re-anchored the reaction-mode identity to the MEP "
                    "tangent inside the higher-order negative subspace."
                )
            if target_is_negative is True and physical_mode is not None:
                self._remember_exact_physical_mode(physical_mode)
            return has_saddle_modes, physical_mode, physical_mode is not None

        freqs_cm, modes = frequency_data
        self._last_exact_frequencies_cm = freqs_cm.copy()
        self._last_exact_modes = (
            modes.detach().cpu().clone()
            if isinstance(modes, torch.Tensor)
            else np.asarray(modes, dtype=float).copy()
        )
        self._last_exact_failure_reason = None
        from pysisyphus.normal_modes import resolved_imaginary_mask

        neg_mask = resolved_imaginary_mask(
            freqs_cm, self.saddle_imaginary_threshold_cm
        )
        n_imaginary = int(np.count_nonzero(neg_mask))
        self._last_exact_n_imaginary = n_imaginary
        self._last_exact_n_negative = n_strict
        self._last_exact_cart_coords = self.geometry.cart_coords.copy()
        physical_mode = self._match_exact_physical_mode(
            freqs_cm,
            modes,
            neg_mask,
            eigvecs,
            self._recovery_mode_from_mw,
            allow_batch=True,
            batch_projection_info=getattr(self, "_last_rigid_projection_info", None),
            batch_internal_jacobian=None,
            batch_hessian_size=None,
        )

        # The reference tangent guides root following but does not redefine a
        # first-order saddle. Exact PHVA supplies the order; IRC supplies the
        # endpoint-connectivity test.
        has_saddle_modes = n_imaginary >= len(self.roots)
        # Raw negative signs remain diagnostic after the complete-packet guard.
        exact_order = n_imaginary == len(self.roots) and has_saddle_modes
        # Higher-order saddles are retained as converged terminal candidates;
        # the caller may optionally flatten them or continue a diagnostic IRC.
        self.higher_order_saddle_checks = int(n_imaginary > len(self.roots))
        self._last_exact_validation = (
            "first_order" if exact_order else
            "higher_order" if n_imaginary > len(self.roots) else
            "no_imaginary"
        )
        if n_imaginary > len(self.roots):
            action = (
                "the caller may run an explicit bounded flatten attempt"
                if getattr(self, "flatten_enabled", False)
                else "automatic flattening is disabled"
            )
            self.table.print(
                "Exact validation found a higher-order saddle; "
                + action + "."
            )
        self._last_exact_saddle_verified = exact_order
        self._last_exact_saddle_cycle = (
            self.cur_cycle if exact_order else None
        )
        if exact_order:
            self._record_exact_saddle_candidate()
        lowest = f"{float(freqs_cm[0]):+.2f} cm^-1" if freqs_cm.size else "n/a"
        self.table.print(
            "Exact PHVA saddle validation: "
            f"n_imag={n_imaginary}, n_negative={n_strict}, lowest={lowest}."
        )
        if self._last_exact_target_mode_reanchored:
            self.table.print(
                "Re-anchored the reaction-mode identity to the MEP tangent "
                "inside the higher-order imaginary-mode subspace."
            )

        negative_indices = np.flatnonzero(neg_mask)
        if physical_mode is None and negative_indices.size:
            candidate_modes = []
            candidate_indices = []
            for mode_index in negative_indices:
                candidate = self._recovery_mode_from_mw(modes, int(mode_index))
                if candidate is not None:
                    candidate_modes.append(np.asarray(candidate, dtype=float))
                    candidate_indices.append(int(mode_index))
            if candidate_modes:
                selected = 0
                selected_overlap = None
                if self.reference_mode is not None:
                    reference = self._transported_target_mode_for_eigenspace(eigvecs)
                    overlaps = [
                        abs(float(self._metric_overlaps(candidate, reference)))
                        for candidate in candidate_modes
                    ]
                    selected = int(np.argmax(overlaps))
                    selected_overlap = float(overlaps[selected])
                physical_mode = candidate_modes[selected]
                self._last_exact_target_mode_index = candidate_indices[selected]
                self._last_exact_target_mode_overlap = selected_overlap
        if (
            not has_saddle_modes
            and physical_mode is None
            and self.reference_mode is not None
        ):
            # At a local minimum the lowest vibration is not necessarily the
            # intended reaction coordinate.  A path tangent carries that
            # otherwise missing information and therefore takes precedence
            # for saddle recovery.
            physical_mode = self._path_recovery_mode_for_eigenspace(eigvecs)
        elif physical_mode is None and freqs_cm.size:
            # Retaining soft physical modes must not change the established
            # recovery choice, which used the resolved subset of this spectrum.
            from pysisyphus.normal_modes import resolved_frequency_mask
            eligible = np.flatnonzero(resolved_frequency_mask(
                freqs_cm, self.saddle_imaginary_threshold_cm
            ))
            if eligible.size:
                mode_index = int(eligible[np.argmin(freqs_cm[eligible])])
                physical_mode = self._recovery_mode_from_mw(modes, mode_index)
        if not has_saddle_modes and physical_mode is None:
            physical_mode = self._fallback_recovery_mode(eigvecs)
        if self._last_exact_target_mode_is_negative is True and physical_mode is not None:
            self._remember_exact_physical_mode(physical_mode)
        return has_saddle_modes, physical_mode, True

    def _remember_exact_physical_mode(self, mode):
        """Snapshot a PHVA/physical path mode for cross-optimizer handoff."""
        if isinstance(mode, torch.Tensor):
            mode = mode.detach().cpu().numpy()
        mode = np.asarray(mode, dtype=float).reshape(-1)
        norm = float(np.linalg.norm(mode))
        if np.all(np.isfinite(mode)) and norm > 0.0:
            self._last_exact_physical_mode = mode.copy() / norm

    def _record_exact_saddle_candidate(self):
        """Keep the best exact first-order saddle seen during this run."""
        if self.forces:
            force = np.asarray(self.forces[-1], dtype=float).reshape(-1)
        else:
            force = np.asarray(self.geometry.cart_forces, dtype=float).reshape(-1)
        score = (
            float(np.max(np.abs(force))) if force.size else float("inf"),
            float(np.sqrt(np.mean(force**2))) if force.size else float("inf"),
        )
        if self._best_exact_saddle is None or score < self._best_exact_saddle["score"]:
            self._best_exact_saddle = {
                "score": score,
                "cart_coords": self.geometry.cart_coords.copy(),
                "cycle": int(self.cur_cycle),
            }

    def _restore_best_exact_saddle(self):
        """Restore a verified n_imag=order point before a guarded failure."""
        if self._best_exact_saddle is None:
            return False
        current = np.asarray(self.geometry.cart_coords)
        best = np.asarray(self._best_exact_saddle["cart_coords"])
        if current.shape == best.shape and np.allclose(
            current, best, rtol=0.0, atol=1e-12
        ):
            return False
        self.geometry.cart_coords = best.copy()
        self._print_or_defer_cycle_message(
            "Restored the best exact first-order saddle candidate from cycle "
            f"{self._best_exact_saddle['cycle']} after guarded TS failure "
            "(run remains non-converged)."
        )
        return True

    def _exact_phva_matches_current_geometry(self):
        """Whether exact PHVA evaluated the geometry that is current now."""
        if self._last_exact_cart_coords is None:
            return False
        current = np.asarray(self.geometry.cart_coords)
        verified = np.asarray(self._last_exact_cart_coords)
        return current.shape == verified.shape and np.allclose(
            current, verified, rtol=0.0, atol=1e-12
        )

    def _exact_terminal_candidate_matches_current_geometry(self):
        """Whether one exact PHVA accepted the current terminal TS candidate.

        Numerical optimization convergence is independent of saddle order. A
        current geometry with at least the requested number of imaginary modes
        is therefore a terminal candidate; first- versus higher-order status is
        reported separately and optional flattening is owned by the caller.
        """
        return bool(
            self._exact_phva_matches_current_geometry()
            and self._last_exact_n_imaginary is not None
            and self._last_exact_n_imaginary >= len(self.roots)
        )

    def _exact_saddle_matches_current_geometry(self):
        """Whether exact PHVA verified the geometry that is current now.

        An optimizer cycle can verify a trial and later roll it back.  A cycle
        number therefore does not identify the verified coordinates.  Keep the
        coordinate identity explicit so a stale ``n_imag=1`` result can never
        authorize convergence at a different (possibly minimum) geometry.
        """
        return bool(
            self._last_exact_saddle_verified
            and self._exact_phva_matches_current_geometry()
            and (
                self._last_exact_frequencies_cm is None  # legacy optimizer-space fallback
                or (
                    self._last_exact_n_negative is not None
                    and self._last_exact_n_imaginary == len(self.roots)
                )
            )
        )

    def _recovery_mode_has_negative_curvature(self, H, mode=None):
        """Test the target recovery direction, ignoring unrelated TR artifacts."""
        if mode is None:
            mode = self._saddle_recovery_mode
        if mode is None:
            return False
        if isinstance(H, torch.Tensor):
            mode_t = torch.as_tensor(mode, dtype=H.dtype, device=H.device)
            mode_t = mode_t / torch.linalg.norm(mode_t)
            curvature = float((mode_t @ H @ mode_t).detach().cpu())
            mode_np = mode_t.detach().cpu().numpy()
        else:
            mode_arr = np.asarray(mode, dtype=float)
            mode_arr = mode_arr / np.linalg.norm(mode_arr)
            curvature = float(mode_arr @ np.asarray(H) @ mode_arr)
            mode_np = mode_arr
        self._last_recovery_mode_curvature = curvature

        # Do not treat a sub-threshold soft trial direction as recovered.
        if self.geometry.coord_type in ("cart", "cartesian"):
            from ase import units
            from pysisyphus.constants import AU2EV, BOHR2ANG
            from pysisyphus.normal_modes import _safe_masses_amu

            masses_3n = np.repeat(
                _safe_masses_amu(self.geometry.atomic_numbers), 3
            )
            masses = np.asarray(self.active_from_full(masses_3n), dtype=float)
            if masses.size == mode_np.size:
                mass_norm = float(np.dot(masses, mode_np**2))
                if mass_norm > 0.0:
                    omega2 = curvature / mass_norm
                    conversion = (
                        units._hbar
                        * 1e10
                        / np.sqrt(units._e * units._amu)
                        * np.sqrt(AU2EV)
                        / BOHR2ANG
                        / units.invcm
                    )
                    frequency_cm = float(
                        np.copysign(conversion * np.sqrt(abs(omega2)), omega2)
                    )
                    self._last_recovery_mode_frequency_cm = frequency_cm
                    return frequency_cm < -self.saddle_imaginary_threshold_cm

        return curvature < -self.small_eigval_thresh

    def _restore_hessian_trial_state(self, snapshot):
        self.H = snapshot["H"]
        self.hessian_recalc_in = snapshot["hessian_recalc_in"]
        self.adapt_norm = snapshot["adapt_norm"]
        self._sy_buffer_S = snapshot["sy_S"]
        self._sy_buffer_Y = snapshot["sy_Y"]

    def _reject_lost_mode_trial(self, snapshot):
        self.trust_radius = max(
            self.trust_radius / 4.0,
            min(self.mode_loss_trust_floor, self.trust_radius),
        )
        self._restore_hessian_trial_state(snapshot)
        self.reject_current_trial()
        self.rejected_mode_loss_steps += 1
        at_floor = self.trust_radius <= self.mode_loss_trust_floor * (1.0 + 1e-12)
        self.mode_loss_rejections_at_floor = (
            self.mode_loss_rejections_at_floor + 1 if at_floor else 0
        )
        self.table.print(
            "Rejected TS trial that lost the required saddle mode; restored the "
            f"previous saddle-side geometry (trust={self.trust_radius:.3e})."
        )
        if self.mode_loss_rejections_at_floor >= self.max_mode_loss_rejections:
            self._restore_best_exact_saddle()
            self.request_stop(
                "repeated TS mode-loss trials at the emergency trust floor"
            )

        energy = self.energies[-1]
        gradient_full = -np.asarray(self.forces[-1])
        gradient, H, eigvals, eigvecs = self._hessian_system(gradient_full)
        return energy, gradient, H, eigvals, eigvecs, True

    def _refresh_exact_saddle_model(self, gradient_full):
        self._last_exact_cartesian_hessian = None
        if getattr(self.geometry, "coord_type", "cart") not in ("cart", "cartesian"):
            raw_hessian = self.geometry.cart_hessian
            self._last_exact_cartesian_hessian = (
                torch.as_tensor(raw_hessian).detach().to("cpu", copy=True),
                self.geometry.within_partial_hessian,
                self.geometry.energy,
            )
        self.H = self.geometry.take_hessian()
        if self.using_active_dofs:
            self.H = self.active_hessian(self.H)
        if self.hessian_recalc is not None:
            self.hessian_recalc_in = self.hessian_recalc
        self.exact_saddle_checks += 1
        return self._hessian_system(np.asarray(gradient_full))

    def _refresh_and_verify_exact_saddle_model(self, gradient_full):
        """Run exact validation while retaining its output for the cycle row."""
        output = StringIO()
        try:
            with redirect_stdout(output):
                exact_model = self._refresh_exact_saddle_model(gradient_full)
                verification = self._verify_exact_vibrational_structure(
                    exact_model[2], exact_model[3]
                )
        except Exception:
            captured = output.getvalue()
            if captured:
                print(captured, end="" if captured.endswith("\n") else "\n")
            raise
        captured = output.getvalue()
        if captured:
            self._deferred_cycle_output.append(captured)
        return exact_model, verification

    def has_deferred_cycle_output(self):
        return bool(self._deferred_cycle_output)

    def _print_or_defer_cycle_message(self, *args, **kwargs):
        if not self.has_deferred_cycle_output():
            self.table.print(*args, **kwargs)
            return
        output = StringIO()
        with redirect_stdout(output):
            self.table.print(*args, **kwargs)
        self._deferred_cycle_output.append(output.getvalue())

    def print_opt_progress(self, conv_info):
        super().print_opt_progress(conv_info)
        for output in self._deferred_cycle_output:
            print(output, end="" if output.endswith("\n") else "\n")
        self._deferred_cycle_output.clear()

    defer_terminal_saddle_validation = False

    def housekeeping(self):
        if self._rechecking_relaxed_geometry:
            return super().housekeeping()
        recovery_active_at_entry = self._saddle_recovery_active
        can_reject_trial = (
            self.reject_mode_loss
            and self.negative_mode_seen
            and not self._saddle_recovery_active
            and len(self.coords) > 1
            and len(self.steps) > 0
            and len(self.predicted_energy_changes) > 0
        )
        snapshot = None
        if can_reject_trial:
            snapshot = {
                # update_hessian replaces self.H instead of mutating it, so a
                # reference is sufficient and avoids an extra NxN copy.
                "H": self.H,
                "hessian_recalc_in": self.hessian_recalc_in,
                "adapt_norm": self.adapt_norm,
                "sy_S": list(self._sy_buffer_S),
                "sy_Y": list(self._sy_buffer_Y),
            }

        energy, gradient, H, eigvals, eigvecs, resetted = super().housekeeping()
        has_negative = (
            self._selected_ts_modes_are_negative(eigvals)
            if self.reference_mode is not None
            else self._has_required_negative_modes(eigvals)
        )
        if recovery_active_at_entry:
            has_negative = self._recovery_mode_has_negative_curvature(H)
        elif self._physical_ts_mode is not None:
            # Once a physical saddle mode has been recovered/verified, follow
            # that mode rather than allowing an unrelated raw-Hessian
            # translation/rotation artifact to satisfy the mode guard.
            has_negative = self._recovery_mode_has_negative_curvature(
                H, self._physical_ts_mode
            )

        if has_negative:
            # For a path-guided run that started in a convex region, a
            # quasi-Newton eigenvalue can flicker negative before the physical
            # reaction mode is established. Arming mode-loss rollback on that
            # transient traps the optimizer at the emergency trust floor.
            # Require exact PHVA or an explicit recovery crossing first.
            if (
                self.reference_mode is None
                or self.negative_mode_seen
                or recovery_active_at_entry
                or self._physical_ts_mode is not None
            ):
                self.negative_mode_seen = True
            self.mode_loss_rejections_at_floor = 0
            if self._saddle_recovery_active:
                self.table.print("Recovered negative curvature; resuming TS optimization.")
                mode = self._saddle_recovery_mode
                if isinstance(mode, torch.Tensor):
                    mode = mode.detach().clone()
                elif mode is not None:
                    mode = np.asarray(mode, dtype=float).copy()
                self._physical_ts_mode = mode
            self._saddle_recovery_active = False
            self._saddle_recovery_mode = None
            self._saddle_recovery_sign = None
            self.saddle_recovery_cycles = 0
        elif self._saddle_recovery_active:
            if recovery_active_at_entry:
                self.saddle_recovery_cycles += 1
            recovery_at_limit = (
                self.saddle_recovery_cycles
                >= self.saddle_recovery_max_cycles
            )
            recovery_checkpoint = (
                recovery_active_at_entry
                and (
                    recovery_at_limit
                    or self.saddle_recovery_cycles
                    % self.saddle_recovery_check_interval
                    == 0
                )
            )
            if recovery_checkpoint:
                # Bofill updates can lag behind the actual curvature while a
                # recovery displacement crosses out of a local-minimum basin.
                # Recheck at bounded intervals so the optimizer neither misses
                # a real crossing nor runs indefinitely along a stale model.
                recovered_on_exact = False
                physical_mode = None
                if self.verify_saddle:
                    snapshot = None
                    self.H = None
                    self.cur_H = None
                    del H, eigvals, eigvecs
                    if torch.cuda.is_available():
                        torch.cuda.empty_cache()
                    (
                        (gradient, H, eigvals, eigvecs),
                        (has_negative, physical_mode, physical_checked),
                    ) = self._refresh_and_verify_exact_saddle_model(
                        -np.asarray(self.forces[-1])
                    )
                    resetted = True
                    if has_negative and not self.stop_requested:
                        self.negative_mode_seen = True
                        self.mode_loss_rejections_at_floor = 0
                        self._saddle_recovery_active = False
                        self._saddle_recovery_mode = None
                        self._saddle_recovery_sign = None
                        self.saddle_recovery_cycles = 0
                        if physical_checked:
                            self._physical_ts_mode = physical_mode
                        self._print_or_defer_cycle_message(
                            "Exact recovery checkpoint found negative "
                            "curvature; resuming TS optimization."
                        )
                        recovered_on_exact = True
                if (
                    not recovered_on_exact
                    and not recovery_at_limit
                    and not self.stop_requested
                ):
                    if physical_mode is not None:
                        if isinstance(physical_mode, torch.Tensor):
                            physical_mode = (
                                physical_mode.detach().cpu().numpy()
                            )
                        updated_mode = np.asarray(
                            physical_mode, dtype=float
                        ).reshape(-1)
                        previous_mode = self._saddle_recovery_mode
                        if previous_mode is not None:
                            previous_mode = np.asarray(
                                previous_mode, dtype=float
                            ).reshape(-1)
                            if (
                                previous_mode.size == updated_mode.size
                                and float(
                                    np.dot(previous_mode, updated_mode)
                                )
                                < 0.0
                            ):
                                updated_mode = -updated_mode
                        self._saddle_recovery_mode = updated_mode
                    self._print_or_defer_cycle_message(
                        "Exact recovery checkpoint still has no requested "
                        "negative mode; continuing bounded recovery "
                        f"({self.saddle_recovery_cycles}/"
                        f"{self.saddle_recovery_max_cycles})."
                    )
                elif not recovered_on_exact:
                    self._restore_best_exact_saddle()
                    if not self.stop_requested:
                        self.request_stop(
                            "exact-Hessian saddle recovery did not regain "
                            "negative curvature"
                        )
        elif can_reject_trial:
            del H, eigvals, eigvecs
            self.cur_H = None
            return self._reject_lost_mode_trial(snapshot)

        return energy, gradient, H, eigvals, eigvecs, resetted

    @staticmethod
    def _all_configured_criteria_met(conv_info):
        """Whether every configured convergence criterion passed."""
        return all(
            (
                conv_info.energy_converged,
                conv_info.max_force_converged,
                conv_info.rms_force_converged,
                conv_info.max_step_converged,
                conv_info.rms_step_converged,
            )
        )

    def _all_configured_values_met(self, step):
        """Evaluate configured convergence criteria for an actual proposed step."""
        if not self.forces or self.thresh == "never":
            return False
        if len(self.modified_forces) == len(self.forces):
            forces = self.modified_forces[-1]
        else:
            forces = self.forces[-1]
        forces = self._active_convergence_vector(forces)
        step = self._active_convergence_vector(step)
        values = {
            "max_force_thresh": np.abs(forces).max(),
            "rms_force_thresh": np.sqrt(np.mean(np.square(forces))),
            "max_step_thresh": np.abs(step).max(),
            "rms_step_thresh": np.sqrt(np.mean(np.square(step))),
        }
        criteria_met = all(
            values[key] <= getattr(self, key)
            for key in self.convergence
        )
        if self.thresh == "baker":
            energy_ok = False
            if len(self.energies) >= 2:
                current = np.asarray(self.energies[-1])
                previous = np.asarray(self.energies[-2])
                energy_ok = bool(
                    current.shape == previous.shape
                    and np.all(np.abs(current - previous) < 1e-6)
                )
            if values["max_step_thresh"] <= self.min_step_norm:
                energy_ok = True
            criteria_met = criteria_met and energy_ok
        return bool(criteria_met)

    def validate_terminal_step_basis(self, gradient, step):
        """Retain the proposal across a terminal exact-Hessian basis refresh.

        Validation can discover a different ordered Cartesian active space.
        Carry the existing proposal through full coordinates before that change;
        remap it and the current physical gradient without generating a new step
        or requesting another Hessian. Same-basis calls retain their inputs.
        """
        previous = getattr(self, "active_dof_indices", None)
        previous = None if previous is None else np.asarray(previous).copy()
        full_step = self.full_from_active(step)
        full_step = (
            full_step.clone() if isinstance(full_step, torch.Tensor)
            else np.asarray(full_step).copy()
        )
        self.validate_terminal_saddle_for_step(step)
        current = getattr(self, "active_dof_indices", None)
        if np.array_equal(previous, current):
            return gradient, step

        physical_gradient = -np.asarray(self.forces[-1])
        if isinstance(gradient, torch.Tensor):
            physical_gradient = torch.as_tensor(
                physical_gradient, dtype=gradient.dtype, device=gradient.device
            )
        if current is not None:
            # Both arrays are explicitly full, even when len(current) == 3N.
            # active_from_full cannot distinguish that same-size permutation.
            indices = np.asarray(current, dtype=int)
            if isinstance(full_step, torch.Tensor):
                idx = torch.as_tensor(indices, dtype=torch.long, device=full_step.device)
                full_step = full_step.index_select(0, idx)
            else:
                full_step = full_step[indices]
            if isinstance(physical_gradient, torch.Tensor):
                idx = torch.as_tensor(indices, dtype=torch.long, device=physical_gradient.device)
                physical_gradient = physical_gradient.index_select(0, idx)
            else:
                physical_gradient = physical_gradient[indices]
        return physical_gradient, full_step

    def validate_terminal_saddle_for_step(self, step):
        """Run exact PHVA after the actual step satisfies convergence criteria."""
        if self.defer_terminal_saddle_validation:
            return
        criteria_met = self._all_configured_values_met(step)
        if (
            self.verify_saddle
            and not self._saddle_recovery_active
            and not self.stop_requested
            and not self._exact_phva_matches_current_geometry()
            and criteria_met
        ):
            self._validate_terminal_exact_saddle()

    def _validate_terminal_exact_saddle(self):
        """Run exact curvature validation after convergence."""
        self.H = None
        self.cur_H = None
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        (
            (_, _, eigvals, eigvecs),
            (has_negative, physical_mode, physical_checked),
        ) = self._refresh_and_verify_exact_saddle_model(
            -np.asarray(self.forces[-1])
        )
        self.update_ts_mode(eigvals, eigvecs)

        if has_negative:
            self.negative_mode_seen = True
            self.mode_loss_rejections_at_floor = 0
            self._saddle_recovery_active = False
            self._saddle_recovery_mode = None
            self._saddle_recovery_sign = None
            self.saddle_recovery_cycles = 0
            if physical_checked:
                self._physical_ts_mode = physical_mode
        elif self.saddle_recovery_max_cycles == 0:
            self.request_stop("exact PHVA found no physical imaginary mode")
            self._print_or_defer_cycle_message(
                "Exact saddle validation found no physical imaginary mode; "
                "stopping without accepting a local minimum."
            )
        else:
            self._saddle_recovery_active = True
            self._saddle_recovery_mode = physical_mode
            self._saddle_recovery_sign = None
            self._physical_ts_mode = None
            self.saddle_recovery_cycles = 0
            self._print_or_defer_cycle_message(
                "Exact saddle validation found no physical imaginary mode; "
                "continuing with saddle-recovery steps instead of accepting "
                "a local minimum."
            )

    def energy_plateau_candidate(self, conv_info, *, curvature_ok=True):
        if self._saddle_recovery_active:
            return None
        return super().energy_plateau_candidate(conv_info, curvature_ok=curvature_ok)

    def check_convergence(self, *args, **kwargs):
        # The TS optimizer owns saddle-recovery vs. energy-plateau precedence,
        # so it always suppresses the base plateau stall (allow_stall=False),
        # decides exact-saddle convergence/recovery first, and only then
        # applies the configured plateau stop.
        kwargs = dict(kwargs)
        outer_allow_stall = kwargs.pop("allow_stall", True)
        base_converged, conv_info = super().check_convergence(
            *args, allow_stall=False, **kwargs
        )
        converged = base_converged
        if self._saddle_recovery_active or self.stop_requested:
            # A wrong/missing physical mode arms bounded saddle recovery, and a
            # pre-existing bounded stop already owns the outcome; neither is an
            # energy-plateau stall.
            return False, conv_info
        if self.verify_saddle:
            # Exact PHVA is the final curvature test and cannot replace the
            # iterative Hessian before every convergence criterion passes.
            terminal_criteria = bool(
                self.thresh != "never"
                and self._all_configured_criteria_met(conv_info)
            )
            if self.defer_terminal_saddle_validation:
                return terminal_criteria, conv_info
            exact_current_candidate = (
                self._exact_terminal_candidate_matches_current_geometry()
            )
            conv_info = ConvInfo(
                conv_info.cur_cycle,
                conv_info.energy_converged,
                conv_info.max_force_converged,
                conv_info.rms_force_converged,
                conv_info.max_step_converged,
                conv_info.rms_step_converged,
                exact_current_candidate,
            )
            converged = bool(exact_current_candidate and terminal_criteria)
        if not converged and outer_allow_stall and not self.defer_terminal_saddle_validation:
            self._maybe_request_energy_plateau_stall(conv_info, curvature_ok=True)
        return converged, conv_info

    def apply_saddle_recovery_step(self, step):
        """Ensure a finite uphill component while escaping a local minimum."""
        if not self._saddle_recovery_active or self.stop_requested:
            return step
        mode = self._saddle_recovery_mode
        if mode is None:
            mode = self.ts_modes[0]
        amplitude = min(self.trust_radius, self.saddle_recovery_step)
        if isinstance(step, torch.Tensor):
            if not isinstance(mode, torch.Tensor):
                mode = torch.as_tensor(mode, dtype=step.dtype, device=step.device)
            mode = mode / torch.linalg.norm(mode)
            component = torch.dot(step, mode)
            comp_value = float(component.detach().cpu())
            if self._saddle_recovery_sign is None and self.steps:
                incoming = self.active_from_full(np.asarray(self.steps[-1]))
                incoming = torch.as_tensor(
                    incoming, dtype=step.dtype, device=step.device
                )
                incoming_component = float(torch.dot(incoming, mode).detach().cpu())
                if abs(incoming_component) > 1e-14:
                    sign = -1.0 if incoming_component > 0.0 else 1.0
                elif abs(comp_value) > 1e-14:
                    sign = 1.0 if comp_value > 0.0 else -1.0
                else:
                    pivot = int(torch.argmax(torch.abs(mode)).item())
                    sign = 1.0 if float(mode[pivot].detach().cpu()) >= 0.0 else -1.0
                self._saddle_recovery_sign = sign
            elif self._saddle_recovery_sign is None:
                if abs(comp_value) > 1e-14:
                    sign = 1.0 if comp_value > 0.0 else -1.0
                else:
                    pivot = int(torch.argmax(torch.abs(mode)).item())
                    sign = 1.0 if float(mode[pivot].detach().cpu()) >= 0.0 else -1.0
                self._saddle_recovery_sign = sign
            sign = self._saddle_recovery_sign
            if sign * comp_value < amplitude:
                step = step + (sign * amplitude - component) * mode
                component = torch.dot(step, mode)
                orthogonal = step - component * mode
                orthogonal_norm = torch.linalg.norm(orthogonal)
                orthogonal_limit = np.sqrt(
                    max(self.trust_radius**2 - amplitude**2, 0.0)
                )
                if float(orthogonal_norm.detach().cpu()) > orthogonal_limit:
                    if orthogonal_limit == 0.0:
                        orthogonal = torch.zeros_like(orthogonal)
                    else:
                        orthogonal = orthogonal * (
                            orthogonal_limit / orthogonal_norm
                        )
                    step = component * mode + orthogonal
        else:
            mode = np.asarray(mode, dtype=float)
            mode = mode / np.linalg.norm(mode)
            component = float(np.dot(step, mode))
            if self._saddle_recovery_sign is None and self.steps:
                incoming = np.asarray(self.active_from_full(self.steps[-1]), dtype=float)
                incoming_component = float(np.dot(incoming, mode))
                if abs(incoming_component) > 1e-14:
                    sign = -1.0 if incoming_component > 0.0 else 1.0
                elif abs(component) > 1e-14:
                    sign = 1.0 if component > 0.0 else -1.0
                else:
                    pivot = int(np.argmax(np.abs(mode)))
                    sign = 1.0 if mode[pivot] >= 0.0 else -1.0
                self._saddle_recovery_sign = sign
            elif self._saddle_recovery_sign is None:
                if abs(component) > 1e-14:
                    sign = 1.0 if component > 0.0 else -1.0
                else:
                    pivot = int(np.argmax(np.abs(mode)))
                    sign = 1.0 if mode[pivot] >= 0.0 else -1.0
                self._saddle_recovery_sign = sign
            sign = self._saddle_recovery_sign
            if sign * component < amplitude:
                step = step + (sign * amplitude - component) * mode
                component = float(np.dot(step, mode))
                orthogonal = step - component * mode
                orthogonal_norm = float(np.linalg.norm(orthogonal))
                orthogonal_limit = np.sqrt(
                    max(self.trust_radius**2 - amplitude**2, 0.0)
                )
                if orthogonal_norm > orthogonal_limit:
                    if orthogonal_limit == 0.0:
                        orthogonal = np.zeros_like(orthogonal)
                    else:
                        orthogonal *= orthogonal_limit / orthogonal_norm
                    step = component * mode + orthogonal
        self.saddle_recovery_steps += 1
        return step

    def _rigid_projected_hessian(self, H):
        """Remove the rigid motions that the frozen atoms leave free.

        Away from a stationary point a Cartesian rotation has curvature
        -g.L^2x/|Lx|^2 and can become the followed root. Projected directions
        get a zero eigenvalue, which filter_small_eigvals drops, so they are
        neither followed nor stepped along. self.H stays unprojected for the
        quasi-Newton update. Without free rigid motions H itself is returned.
        """
        geometry = self.geometry
        internal = geometry.internal
        if internal:
            if not internal.hybrid_for_frozen and not internal.tric:
                return H
        elif geometry.coord_type not in ("cart", "cartesian"):
            return H
        n_atoms = len(geometry.atoms)
        dofs = np.arange(3 * n_atoms)
        if self.using_active_dofs and not internal:
            dofs = np.asarray(self.active_dof_indices, dtype=int).reshape(-1)
        if (
            dofs.size == 0
            or (dofs.size != H.shape[0] and not internal)
            or np.unique(dofs).size != dofs.size
            or dofs.min() < 0
            or dofs.max() >= 3 * n_atoms
        ):
            return H
        # Atoms outside the optimizer space are as fixed as frozen atoms.
        movable = np.bincount(dofs // 3, minlength=n_atoms) == 3
        movable[np.asarray(geometry.freeze_atoms, dtype=int)] = False
        basis, _ = full_cartesian_tr_basis(
            torch.as_tensor(geometry.cart_coords.reshape(-1, 3)),
            torch.as_tensor(_safe_masses_amu(geometry.atomic_numbers)),
            np.flatnonzero(movable),
            mode=getattr(geometry, "tr_projection", DEFAULT_TR_PROJECTION),
        )
        if basis.shape[1] == 0:
            return H
        if internal:
            B = np.asarray(internal.B)
            columns = B.dot(np.asarray(basis))
            if columns.shape[0] != H.shape[0]:
                return H
            if internal.tric:
                vectors, singular, _ = np.linalg.svd(columns, full_matrices=False)
                cutoff = 1e-10 * np.linalg.norm(B, ord=np.inf)
                basis = torch.from_numpy(vectors[:, singular > cutoff])
            else:
                basis = torch.from_numpy(np.linalg.qr(columns)[0])
        else:
            basis = basis[torch.as_tensor(dofs)]
        if isinstance(H, torch.Tensor):
            return project_hessian_inplace(H.clone(), basis)
        projected = np.array(H, copy=True)
        project_hessian_inplace(torch.from_numpy(projected), basis)
        return projected

    def _translation_mode_mask(self, eigvecs):
        """Identify pure, feasible whole-system translations in Cartesian space."""
        is_torch = isinstance(eigvecs, torch.Tensor)
        empty = (
            torch.zeros(eigvecs.shape[1], dtype=torch.bool, device=eigvecs.device)
            if is_torch else np.zeros(eigvecs.shape[1], dtype=bool)
        )
        n_full = self.geometry.cart_coords.size
        if (
            self.geometry.coord_type not in ("cart", "cartesian")
            or len(self.geometry.freeze_atoms)
            or eigvecs.shape[0] != n_full
            or n_full == 0
        ):
            return empty
        vectors = (
            eigvecs.to(dtype=torch.float64) if is_torch
            else np.asarray(eigvecs, dtype=np.float64)
        )
        if self.using_active_dofs and self.active_dof_indices is not None:
            indices = np.asarray(self.active_dof_indices)
            if not np.array_equal(np.sort(indices), np.arange(n_full)):
                return empty
            order = np.argsort(indices)
            if is_torch:
                order = torch.as_tensor(order, dtype=torch.long, device=vectors.device)
            vectors = vectors[order]
        displacements = vectors.reshape(n_full // 3, 3, -1)
        if is_torch:
            residual = displacements - displacements.mean(dim=0, keepdim=True)
            norm = torch.linalg.vector_norm(vectors, dim=0)
            residual_norm = torch.linalg.vector_norm(residual, dim=(0, 1))
            return torch.isfinite(norm) & (norm > 0.) & (residual_norm <= 1e-10 * norm)
        residual = displacements - displacements.mean(axis=0, keepdims=True)
        norm = np.linalg.norm(vectors, axis=0)
        return (
            np.isfinite(norm) & (norm > 0.)
            & (np.linalg.norm(residual, axis=(0, 1)) <= 1e-10 * norm)
        )

    def update_ts_mode(self, eigvals, eigvecs):
        neg_eigval_inds = eigvals < -self.small_eigval_thresh
        neg_num = neg_eigval_inds.sum()
        self.log_negative_eigenvalues(eigvals)

        # A recovered/PHVA-verified vibration is the chemically meaningful TS
        # direction. Select the raw-Hessian eigenvector with maximum overlap
        # among significant negative roots, so a spurious TR root cannot take
        # over merely because it has the lowest unprojected eigenvalue.
        if self._physical_ts_mode is not None and len(self.roots) == 1:
            reference = self._physical_ts_mode
            if isinstance(eigvecs, torch.Tensor):
                reference = torch.as_tensor(
                    reference, dtype=eigvecs.dtype, device=eigvecs.device
                )
                if reference.shape[0] != eigvecs.shape[0]:
                    reference = self.active_from_full(reference)
                overlaps = np.abs(self._metric_overlaps(eigvecs, reference))
                negative = (
                    (eigvals < -self.small_eigval_thresh).detach().cpu().numpy()
                    if isinstance(eigvals, torch.Tensor)
                    else np.asarray(eigvals) < -self.small_eigval_thresh
                )
                if self.reference_mode is not None:
                    selected = int(np.argmax(overlaps))
                elif np.any(negative):
                    selected = int(np.argmax(np.where(negative, overlaps, -1.0)))
                else:
                    selected = None
            else:
                reference = np.asarray(as_numpy(reference), dtype=float)
                if reference.shape[0] != eigvecs.shape[0]:
                    reference = self.active_from_full(reference)
                overlaps = np.abs(self._metric_overlaps(eigvecs, reference))
                negative = np.asarray(eigvals) < -self.small_eigval_thresh
                if self.reference_mode is not None:
                    selected = int(np.argmax(overlaps))
                else:
                    selected = (
                        int(np.argmax(np.where(negative, overlaps, -1.0)))
                        if np.any(negative)
                        else None
                    )
            if selected is not None:
                self.roots = np.array([selected], dtype=int)
                self.ts_modes = eigvecs[:, self.roots].T
                self.ts_mode_eigvals = eigvals[self.roots]
                if self.reference_mode is not None:
                    mode = self.ts_modes[0]
                    self._physical_ts_mode = (
                        mode.detach().clone()
                        if isinstance(mode, torch.Tensor)
                        else np.asarray(mode, dtype=float).copy()
                    )
                self.log(
                    "Following PHVA-verified TS mode at raw-Hessian root "
                    f"{selected}."
                )
                return

        if not self.track_mode_by_overlap:
            # Fixed-root mode follows the roots requested by the caller.  Root
            # zero is only the constructor default; replacing every configured
            # root with zero silently changes higher-order saddle searches.
            roots = np.asarray(self.roots, dtype=int)
            if roots.ndim != 1 or roots.size == 0:
                raise ValueError("At least one TS root must be configured.")
            if np.any(roots < 0) or np.any(roots >= eigvecs.shape[1]):
                raise ValueError(
                    f"TS roots {roots.tolist()} are outside the available "
                    f"Hessian-root range 0..{eigvecs.shape[1] - 1}."
                )
            if np.unique(roots).size != roots.size:
                raise ValueError(f"TS roots must be unique: {roots.tolist()}.")
            self.roots = roots
            self.ts_modes = eigvecs[:, self.roots].T
            self.ts_mode_eigvals = eigvals[self.roots]
            return

        # --- Overlap-based mode tracking (track_mode_by_overlap=True) ---
        if (
            self.reference_mode is None
            and (self.ts_mode_eigvals < 0).all()
            and neg_num > 0
        ):
            infix = "imaginary "
            ovlp_eigvecs = eigvecs[:, :neg_num]
            eigvals = eigvals[:neg_num]
        elif self.assert_neg_eigval and neg_num == 0:
            raise AssertionError(
                "Need at least 1 negative eigenvalue for TS optimization."
            )
        else:
            infix = ""
            ovlp_eigvecs = eigvecs

        if (
            self.using_active_dofs
            and self.ts_modes is not None
            and self.ts_modes.shape[1] != ovlp_eigvecs.shape[0]
        ):
            self.log("Projecting previous TS mode(s) onto active DOFs.")
            if isinstance(self.ts_modes, torch.Tensor):
                self.ts_modes = torch.stack(
                    [self.active_from_full(mode) for mode in self.ts_modes]
                )
            else:
                self.ts_modes = np.stack(
                    [self.active_from_full(mode) for mode in self.ts_modes]
                )

        # Exact refresh can replace a NumPy model with a Torch Hessian (or
        # vice versa) without changing its coordinate basis. Match only the
        # small mode history after the existing active-DOF projection.
        if isinstance(ovlp_eigvecs, torch.Tensor):
            self.ts_modes = torch.as_tensor(
                self.ts_modes, dtype=ovlp_eigvecs.dtype, device=ovlp_eigvecs.device
            )
        else:
            self.ts_modes = np.asarray(as_numpy(self.ts_modes), dtype=ovlp_eigvecs.dtype)

        self.log(f"Overlaps of previous TS mode with current {infix}mode(s):")
        if isinstance(eigvecs, torch.Tensor):
            ovlps = torch.abs(torch.einsum("ij,ki->kj", ovlp_eigvecs, self.ts_modes))
            ovlps = ovlps.cpu().numpy()
        else:
            ovlps = np.abs(np.einsum("ij,ki->kj", ovlp_eigvecs, self.ts_modes))
        for i, ovlp in enumerate(ovlps):
            self.log(f"\tTS mode {i:02d}: {array2string(ovlp, precision=3)}")
        max_ovlp_inds = np.argmax(ovlps, axis=1)
        for i in range(len(getattr(self, "ts_modes", ()))):
            max_ovlp_ind = int(max_ovlp_inds[i])
            self.log(
                f"Mode {i}: highest overlap: {ovlps[i, max_ovlp_ind]:.6f} with mode "
                f"{max_ovlp_ind}"
            )
        self.roots = max_ovlp_inds
        self.ts_modes = ovlp_eigvecs.T[self.roots]
        self.ts_mode_eigvals = eigvals[self.roots]
    def _all_mw_freqs_cm(self):
        """Return all mass-weighted frequencies (cm⁻¹) from current Hessian."""
        try:
            result = self._mw_frequencies_and_modes()
            if result is None:
                return []
            freqs_cm, _ = result
            return [float(f) for f in freqs_cm]
        except Exception as err:
            self.log(f"Mass-weighted frequency analysis failed: {err}")
            return []

    @staticmethod
    def do_line_search(e0, e1, g0, g1, prev_step, maximize, logger=None):
        poly_fit_kwargs = {
            "e0": e0,
            "e1": e1,
            "g0": prev_step.dot(g0),
            "g1": prev_step.dot(g1),
            "maximize": maximize,
        }
        prefix = "Max" if maximize else "Min"

        fit_result = poly_fit.quartic_fit(**poly_fit_kwargs)
        fit_energy = None
        fit_grad = None
        fit_step = None
        if fit_result and (0.0 < fit_result.x <= 2.0):
            x = fit_result.x
            log(logger, f"{prefix}-subspace interpolation succeeded: x={x:.6f}")
            fit_energy = fit_result.y
            fit_step = (1 - x) * -prev_step
            fit_grad = (1 - x) * g0 + x * g1
        return fit_energy, fit_grad, fit_step

    def step_and_grad_from_line_search(
        self,
        energy,
        gradient_trans,
        eigvecs,
        min_indices,
        max_indices,
    ):
        ip_step = np.zeros_like(gradient_trans)
        ip_gradient_trans = gradient_trans.copy()

        # ``prev_*`` are consumed by BOTH the max and the min line search below,
        # so compute them once above both blocks; otherwise min_line_search=True
        # with max_line_search=False references undefined names (NameError).
        if (self.max_line_search or self.min_line_search) and self.cur_cycle > 0:
            prev_energy = self.energies[-2]
            prev_gradient = -self.forces[-2]
            try:
                prev_gradient_trans = eigvecs.T.dot(prev_gradient)
                prev_step = self.steps[-1]
                prev_step_trans = eigvecs.T.dot(prev_step)
            # Coordinates may have been rebuilt with a different array shape.
            except ValueError:
                return ip_step, ip_gradient_trans

        if self.max_line_search and self.cur_cycle > 0:
            # Max subspace
            max_energy, max_gradient, max_step = self.do_line_search(
                prev_energy,
                energy,
                prev_gradient_trans[max_indices],
                gradient_trans[max_indices],
                prev_step=prev_step_trans[max_indices],
                maximize=True,
                logger=self.logger,
            )
            if max_gradient is not None:
                ip_gradient_trans[max_indices] = max_gradient
                ip_step[max_indices] = max_step

        if self.min_line_search and self.cur_cycle > 0:
            # Min subspace
            # min_energy, min_gradient, min_step = self.do_min_line_search(
            min_energy, min_gradient, min_step = self.do_line_search(
                prev_energy,
                energy,
                prev_gradient_trans[min_indices],
                gradient_trans[min_indices],
                prev_step=prev_step_trans[min_indices],
                maximize=False,
                logger=self.logger,
            )
            if min_gradient is not None:
                ip_gradient_trans[min_indices] = min_gradient
                ip_step[min_indices] = min_step
        return ip_step, ip_gradient_trans
