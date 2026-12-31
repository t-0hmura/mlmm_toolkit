import abc
from dataclasses import dataclass
import functools
from itertools import count
import logging
import os
from pathlib import Path
import sys
import textwrap
import time
from typing import Literal, Optional, Tuple

import numpy as np

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.Geometry import Geometry
from pysisyphus.helpers import (
    check_for_end_sign,
    fit_rigid,
    get_coords_diffs,
    procrustes,
)
from pysisyphus.helpers_pure import highlight_text
from pysisyphus.intcoords.exceptions import RebuiltInternalsException
from pysisyphus.intcoords.helpers import interfragment_distance
from pysisyphus.intcoords.PrimTypes import PrimTypes
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.TablePrinter import TablePrinter

import torch

def get_data_model(geometry, is_cos, max_cycles):
    try:
        # Attribute is only present in COS classes
        image_num = geometry.max_image_num
        dummy_geom = geometry.images[0]
    except AttributeError:
        image_num = 1
        dummy_geom = geometry

    # Define dataset shapes. As pysisyphus offers growing COS methods where
    # the number of images changes along the optimization we have to define
    # the shapes accordingly by considering the maximum number of images.
    # These shapes are retained as metadata only; optimizer history itself is
    # kept in growable Python lists.  An unlimited run therefore needs no
    # artificial integer cycle cap here.
    cycle_capacity = 0 if max_cycles is None else max_cycles
    _1d = (cycle_capacity,)
    _2d = (cycle_capacity, image_num * dummy_geom.coords.size)
    _image_inds = (cycle_capacity, image_num)
    # Number of cartesian coordinates is probably different from the number
    # of internal coordinates.
    _2d_cart = (cycle_capacity, image_num * dummy_geom.cart_coords.size)
    # The dimensionality of energies depends on whether a COS is optimized or
    # not. I know this is probably not the best idea...
    _energy = _1d if (not is_cos) else (cycle_capacity, geometry.max_image_num)

    data_model = {
        "image_nums": _1d,
        "image_inds": _image_inds,
        "cart_coords": _2d_cart,
        "coords": _2d,
        "energies": _energy,
        "forces": _2d,
        # AFIR related
        "true_energies": _energy,
        "true_forces": _2d_cart,
        "steps": _2d,
        # Convergence related
        "max_forces": _1d,
        "rms_forces": _1d,
        "max_steps": _1d,
        "rms_steps": _1d,
        # Misc
        "cycle_times": _1d,
        "modified_forces": _2d,
        # COS specific
        "tangents": _2d,
    }

    return data_model


CONV_THRESHS = {
    #                max_force, rms_force, max_step, rms_step
    "nwchem_loose": (4.5e-3, 3.0e-3, 5.4e-3, 3.6e-3),
    "gau_loose": (2.5e-3, 1.7e-3, 1.0e-2, 6.7e-3),
    "gau": (4.5e-4, 3.0e-4, 1.8e-3, 1.2e-3),
    "gau_tight": (1.5e-5, 1.0e-5, 6.0e-5, 4.0e-5),
    "gau_vtight": (2.0e-6, 1.0e-6, 6.0e-6, 4.0e-6),
    "baker": (3.0e-4, 2.0e-4, 3.0e-4, 2.0e-4),
    # Dummy thresholds
    "never": (2.0e-6, 1.0e-6, 6.0e-6, 4.0e-6),
}
Thresh = Literal["gau_loose", "gau", "gau_tight", "gau_vtight", "baker", "never"]


@dataclass(frozen=True)
class ConvInfo:
    cur_cycle: int
    energy_converged: bool
    max_force_converged: bool
    rms_force_converged: bool
    max_step_converged: bool
    rms_step_converged: bool
    desired_eigval_structure: bool

    def get_convergence(self):
        return (
            self.energy_converged,
            self.max_force_converged,
            self.rms_force_converged,
            self.max_step_converged,
            self.rms_step_converged,
            self.desired_eigval_structure,
        )

    def is_converged(self):
        return all(self.get_convergence())


class Optimizer(metaclass=abc.ABCMeta):
    # Class-level dedupe set so the "Convergence thresholds:" block prints
    # once per (thresh, overachieve) key per Python process rather than at
    # every optimizer instantiation in an ONIOM / IRC / path-opt pipeline.
    _printed_thresh_keys: set = set()

    # Subclass-specific restart_info keys that ``_set_opt_restart_info`` reads
    # unconditionally (i.e. with ``opt_restart_info[key]``, not a tolerant
    # ``.get``).  A transactional checkpoint loader validates the presence of
    # these keys *before* any base history is mutated, so a truncated/partial
    # checkpoint raises a typed validation error instead of a bare ``KeyError``
    # after coords/energies/forces/steps have already been overwritten.  The
    # base optimizer stores no subclass state, so its required set is empty.
    required_opt_restart_keys: tuple = ()

    def __init__(
        self,
        geometry: Geometry,
        thresh: Thresh = "gau_loose",
        max_step: float = 0.04,
        max_cycles: Optional[int] = 150,
        min_step_norm: float = 1e-8,
        assert_min_step: bool = True,
        rms_force: Optional[float] = None,
        rms_force_only: bool = False,
        max_force_only: bool = False,
        force_only: bool = False,
        converge_to_geom_rms_thresh: float = 0.05,
        align: bool = False,
        align_factor: float = 1.0,
        dump: bool = False,
        dump_restart: bool = False,
        print_every: int = 1,
        prefix: str = "",
        reparam_thresh: float = 1e-3,
        reparam_check_rms: bool = True,
        reparam_when: Optional[Literal["before", "after"]] = "after",
        overachieve_factor: float = 0.0,
        check_eigval_structure: bool = False,
        check_coord_diffs: bool = True,
        coord_diff_thresh: float = 0.01,
        energy_plateau: bool = False,
        energy_plateau_thresh: float = 1e-5,
        energy_plateau_window: int = 50,
        baker_energy_convergence: bool = True,
        fragments: Optional[Tuple] = None,
        monitor_frag_dists: int = 0,
        out_dir: str = ".",
        h5_fn: str = "optimization.h5",
        h5_group_name: str = "opt",
    ) -> None:
        """Optimizer baseclass. Meant to be subclassed.

        Parameters
        ----------
        geometry
            Geometry to be optimized.
        thresh
            Convergence threshold.
        max_step
            Maximum absolute component of the allowed step vector. Utilized in
            optimizers that don't support a trust region or line search.
        max_cycles
            Maximum number of allowed optimization cycles. ``None`` means no
            cycle cap; convergence, numerical failure, or interruption still
            stop the optimization.
        min_step_norm
            Minimum norm of an allowed step. If the step norm drops below
            this value a ZeroStepLength-exception is raised. The unit depends
            on the coordinate system of the supplied geometry.
        assert_min_step
            Flag that controls whether the norm of the proposed step is check
            for being too small.
        rms_force
            Root-mean-square of the force from which user-defined thresholds
            are derived. When 'rms_force' is given 'thresh' is ignored.
        rms_force_only
            When set, convergence is signalled only based on rms(forces).
        max_force_only
            When set, convergence is signalled only based on max(|forces|).
        force_only
            When set, convergence is signalled only based on max(|forces|) and rms(forces).
        baker_energy_convergence
            Include the energy-change test for the Baker preset. MM force-only
            micro relaxations disable this test.
        converge_to_geom_rms_thresh
            Threshold for the RMSD with another geometry. When the RMSD drops
            below this threshold convergence is signalled. Only used with
            Growing Newton trajectories.
        align
            Flag that controls whether the geometry is aligned in every step
            onto the coordinates of the previous step. Must not be used with
            internal coordinates.
        align_factor
            Factor that controls the strength of the alignment. 1.0 means
            full alignment, 0.0 means no alignment. The factor mixes the
            rotation matrix of the alignment with the identity matrix.
        dump
            Flag to control dumping/writing of optimization progress to the
            filesystem
        dump_restart
            Flag to control whether restart information is dumped to the
            filesystem.
        print_every
            Report optimization progress every nth cycle.
        prefix
            Short string that is prepended to several files created by
            the optimizer. Allows distinguishing several optimizations carried
            out in the same directory.
        reparam_thresh
            Controls the minimal allowed similarity between coordinates
            after two successive reparametrizations. Convergence is signalled
            if the coordinates did not change significantly.
        reparam_check_rms
            Whether to check for (too) similar coordinates after reparametrization.
        reparam_when
            Reparametrize before or after calculating the step. Can also be turned
            off by setting it to None.
        overachieve_factor
            Signal convergence when max(forces) and rms(forces) fall below the
            chosen threshold, divided by this factor. Convergence of max(step) and
            rms(step) is ignored.
        check_eigval_structure
            Check the eigenvalues of the modes we maximize along. Convergence requires
            them to be negative. Useful if TS searches are started from geometries close
            to a minimum.
        check_coord_diffs
            Whether coordinates of chain-of-sates images are checked for being
            too similar.
        coord_diff_thresh
            Unitless threshold for similary checking of COS image coordinates.
            The first image is assigned 0, the last image is assigned to 1.
        fragments
            Tuple of lists containing atom indices, defining two fragments.
        monitor_frag_dists
            Monitor fragment distances for N cycles. The optimization is terminated
            when the interfragment distances falls below the initial value after N
            cycles.
        out_dir
            String poiting to a directory where optimization progress is
            dumped.
        h5_fn
            Retained for signature compatibility. No HDF5 file is written;
            progress is dumped as trajectories and restart information.
        h5_group_name
            Retained for signature compatibility, and used only to keep the
            per-optimization label unique.
        """
        assert thresh in CONV_THRESHS.keys()

        self.geometry = geometry
        self.thresh = thresh
        self.max_step = max_step
        self.min_step_norm = min_step_norm
        self.assert_min_step = assert_min_step
        self.rms_force_only = rms_force_only
        self.max_force_only = max_force_only
        self.force_only = force_only
        self.converge_to_geom_rms_thresh = converge_to_geom_rms_thresh
        self.align = align
        self.align_factor = align_factor
        self.dump = dump
        self.dump_restart = dump_restart
        print_every = int(print_every)
        assert print_every >= 1
        self.print_every = print_every
        self.prefix = f"{prefix}_" if prefix else prefix
        self.reparam_thresh = reparam_thresh
        self.reparam_check_rms = reparam_check_rms
        self.reparam_when = reparam_when
        assert self.reparam_when in ("after", "before", None)
        self.overachieve_factor = float(overachieve_factor)
        self.check_eigval_structure = check_eigval_structure
        self.check_coord_diffs = check_coord_diffs
        self.coord_diff_thresh = float(coord_diff_thresh)
        self.energy_plateau = energy_plateau
        self.energy_plateau_thresh = float(energy_plateau_thresh)
        self.energy_plateau_window = int(energy_plateau_window)
        self.baker_energy_convergence = baker_energy_convergence
        self.energy_plateau_requires_forces = False
        self.energy_plateau_history = []
        self.stopped_on_energy_plateau = False

        self.logger = logging.getLogger("optimizer")
        self.is_cos = issubclass(type(self.geometry), ChainOfStates)

        # Set up convergence thresholds
        self.convergence = self.make_conv_dict(
            thresh, rms_force, rms_force_only, max_force_only, force_only
        )
        for key, value in self.convergence.items():
            setattr(self, key, value)

        if max_cycles is not None:
            if isinstance(max_cycles, bool) or int(max_cycles) != max_cycles or max_cycles <= 0:
                raise ValueError("max_cycles must be a positive integer or None")
            max_cycles = int(max_cycles)

        if self.thresh == "never":
            self.dump = False
            self.log(
                f"Got threshold {self.thresh}, kept max_cycles={max_cycles} "
                "and disabled dumping!"
            )
            self.conv_dict = {}
        try:
            self.converge_to_geom = self.geometry.converge_to_geom
        except AttributeError:
            # TODO: log that attribute is not present at debug level
            self.converge_to_geom = None
        self.max_cycles = max_cycles

        self.fragments = fragments
        self.monitor_frag_dists = monitor_frag_dists
        if self.monitor_frag_dists:
            assert (
                len(self.fragments) == 2
            ), "Interfragment monitoring requires two fragments!"
            assert all(
                [len(frag) > 0 for frag in self.fragments]
            ), "Fragments must not be empty!"
        # Setting some default values
        self.monitor_frag_dists_counter = self.monitor_frag_dists
        self.interfrag_dists = list()
        self.resetted = False
        try:
            out_dir = Path(out_dir)
        except TypeError:
            out_dir = Path(".")
        self.out_dir = out_dir.resolve()
        self.out_dir.mkdir(parents=True, exist_ok=True)

        # Compatibility attributes; see the constructor documentation. No prefix,
        # so different optimizations keep distinguishable labels.
        self.h5_fn = self.get_path_for_fn(h5_fn, with_prefix=False)
        self.h5_group_name = h5_group_name

        current_fn = "current_geometries_trj.xyz" if self.is_cos else "current_geometry.xyz"
        self.current_fn = self.get_path_for_fn(current_fn)
        final_fn = "final_geometries_trj.xyz" if self.is_cos else "final_geometry.xyz"
        self.final_fn = self.get_path_for_fn(final_fn)
        self.hei_trj_fn = self.get_path_for_fn("cos_hei_trj.xyz")
        try:
            os.remove(self.hei_trj_fn)
        except FileNotFoundError:
            pass

        # Setting some empty lists as default. The actual shape of the respective
        # entries is not considered, which gives us some flexibility.
        self.data_model = get_data_model(self.geometry, self.is_cos, self.max_cycles)
        for la in self.data_model.keys():
            setattr(self, la, list())

        if self.dump:
            out_trj_fn = self.get_path_for_fn("optimization_trj.xyz")
            self.out_trj_handle = open(out_trj_fn, "w")
        if self.prefix:
            self.log(f"Created optimizer with prefix {self.prefix}")

        self.restarted = False
        self.last_cycle = 0
        self.cur_cycle = 0
        header = "cycle Δ(energy) max(|force|) rms(force) max(|step|) rms(step) s/cycle".split()
        col_fmts = "int float float float float float float_short".split()
        self.table = TablePrinter(header, col_fmts, width=12)
        self.is_converged = False
        self.stop_requested = False
        self.stop_reason = ""
        # Additive terminal outcome: an energy-only plateau (the energy
        # stopped decreasing while the configured force/step convergence
        # criteria are NOT met) is a *stalled* stop, never convergence.
        self.is_stalled = False
        # Forces of the final geometry, set by final_summary().
        self.final_max_force = None
        self.final_rms_force = None

    def get_path_for_fn(self, fn, with_prefix=True):
        prefix = self.prefix if with_prefix else ""
        return self.out_dir / (prefix + fn)

    def make_conv_dict(
        self, key, rms_force=None, rms_force_only=False, max_force_only=False, force_only=False
    ):
        if not rms_force:
            threshs = CONV_THRESHS[key]
        else:
            print(
                "Deriving convergence threshold from supplied "
                f"rms_force={rms_force}."
            )
            threshs = (
                1.5 * rms_force,
                rms_force,
                6 * rms_force,
                4 * rms_force,
            )
        keys = keep_keys = [
            "max_force_thresh",
            "rms_force_thresh",
            "max_step_thresh",
            "rms_step_thresh",
        ]
        conv_dict = {k: v for k, v in zip(keys, threshs)}

        # Only used gradient information for COS optimizations
        if self.is_cos:
            keep_keys = ["max_force_thresh", "rms_force_thresh"]

        if rms_force_only:
            self.log("Checking convergence with rms(forces) only!")
            keep_keys = ["rms_force_thresh"]
        elif max_force_only:
            self.log("Checking convergence with max(forces) only!")
            keep_keys = ["max_force_thresh"]
        elif force_only:
            self.log("Checking convergence with max(forces) and rms(forces) only!")
            keep_keys = ["max_force_thresh", "rms_force_thresh"]

        # The dictionary should only contain pairs that are needed
        conv_dict = {key: value for key, value in conv_dict.items() if key in keep_keys}
        return conv_dict

    def report_conv_thresholds(self):
        oaf = self.overachieve_factor

        # Overachieved
        def oa(val):
            return f", ({val/oaf:.6f})" if oaf > 0.0 else ""

        internal_coords = self.geometry.coord_type not in (
            "cart",
            "cartesian",
            "mwcartesian",
        )
        fu = "E_h a_0⁻¹" + (" (rad⁻¹)" if internal_coords else "")  # forces unit
        su = "a_0" + (" (rad)" if internal_coords else "")  # step unit

        try:
            rms_thresh = f"\tmax(|force|) <= {self.max_force_thresh:.6f}{oa(self.max_force_thresh)} {fu}"
        except AttributeError:
            rms_thresh = None
        try:
            max_thresh = f"\t  rms(force) <= {self.rms_force_thresh:.6f}{oa(self.rms_force_thresh)} {fu}"
        except AttributeError:
            max_thresh = None
        threshs = (rms_thresh, max_thresh)

        if self.rms_force_only:
            use_threshs = (threshs[1],)
        elif self.max_force_only:
            use_threshs = (threshs[0],)
        elif self.force_only:
            use_threshs = threshs
        elif self.is_cos:
            use_threshs = threshs
        else:
            use_threshs = threshs + (
                f"\t max(|step|) <= {self.max_step_thresh:.6f} {su}",
                f"\t   rms(step) <= {self.rms_step_thresh:.6f} {su}",
            )
        if self.thresh == "baker" and self.baker_energy_convergence:
            # The preset requires the energy change in addition to the four
            # force/step thresholds printed above.
            use_threshs = use_threshs + ("\t   Δ(energy) <= 0.000001 E_h",)
        # Print the threshold block once per process for the same key (=
        # `thresh` setting). Subsequent optimizer instances using the
        # identical thresholds skip the 5-line repeat that otherwise fills
        # pipeline logs with ~10-20 copies of the same data. The set lives
        # on the class so all subclasses share the dedupe state.
        _key = (self.thresh, oaf > 0.0)
        if _key in Optimizer._printed_thresh_keys:
            return
        Optimizer._printed_thresh_keys.add(_key)
        print(
            "Convergence thresholds"
            + (", (overachieved when)" if oaf > 0.0 else "")
            + ":\n"
            + "\n".join(use_threshs)
            + f"\n\t'Superscript {self.table.mark}' indicates convergence"
            + "\n"
        )

    def log(self, message, level=50):
        return  # silenced: per-cycle trace leaked to stderr, bypassing the CLI -v gate
        # self.logger.log(level, message)

    def request_stop(self, reason):
        """Request a clean stop after the current retained-geometry check.

        Optimizer subclasses use this when further retries would only repeat a
        rejected step. Genuine convergence found by the next full convergence
        check takes precedence; otherwise the request terminates the run without
        convergence.
        """
        self.stop_requested = True
        self.stop_reason = str(reason)

    def request_stall(self, reason):
        """Request an additive 'stalled' stop.

        A stall is an energy-only plateau: the energy has stopped decreasing
        over the configured window while the configured force/step convergence
        criteria are still NOT satisfied.  It is never convergence, so it must
        never be reported as ``is_converged=True``; it stops further trials the
        same way ``request_stop`` does.  Legacy callers that only read
        ``is_converged`` continue to see ``False``.
        """
        self.is_stalled = True
        self.is_converged = False
        self.request_stop(reason)

    @property
    def termination_status(self):
        """Public terminal outcome: ``stalled`` > ``converged`` > ``not_converged``.

        ``stalled`` (the additive energy-plateau outcome) takes precedence so a
        stalled run is never mislabeled as a converged stationary point.
        """
        if self.is_stalled:
            return "stalled"
        if self.is_converged:
            return "converged"
        return "not_converged"

    def _energy_plateau_range(self):
        """Scalar energy range over the plateau window, or ``None`` if the
        plateau path does not apply (COS, disabled, or too few samples).

        A returned float below ``energy_plateau_thresh`` is a genuine plateau;
        the caller decides whether that plateau should stall.
        """
        W = self.energy_plateau_window
        if not self.energy_plateau or self.is_cos or W < 1:
            return None
        e_window = self.energies[-W:]
        if len(e_window) < W:
            missing = W - len(e_window)
            e_window = self.energy_plateau_history[-missing:] + e_window
        if len(e_window) < W:
            return None
        return float(np.max(e_window) - np.min(e_window))

    def energy_plateau_candidate(self, conv_info, *, curvature_ok=True):
        """Return the plateau range if this geometry can stop on a plateau."""
        if self.is_stalled or self.stop_requested or self.thresh == "never":
            return None
        if self.energy_plateau_requires_forces and not (
            all(key in self.convergence for key in ("max_force_thresh", "rms_force_thresh"))
            and conv_info.max_force_converged
            and conv_info.rms_force_converged
        ):
            return None
        if not curvature_ok:
            return None
        e_range = self._energy_plateau_range()
        if e_range is not None and e_range < self.energy_plateau_thresh:
            return e_range
        return None

    def _maybe_request_energy_plateau_stall(self, conv_info, *, curvature_ok):
        """Transition to the additive 'stalled' outcome for an energy plateau.

        Fires only when a genuine plateau coincides with failed configured
        force/step criteria, ``thresh`` is not ``never``, and any required
        eigenvalue-structure gate (``curvature_ok``) holds.  Returns ``True``
        when a stall was requested.  A plateau never makes a failed configured
        force or step boolean true.
        """
        e_range = self.energy_plateau_candidate(conv_info, curvature_ok=curvature_ok)
        if e_range is None:
            return False
        failed = [
            label
            for label, key, ok in (
                ("max_force", "max_force_thresh", conv_info.max_force_converged),
                ("rms_force", "rms_force_thresh", conv_info.rms_force_converged),
                ("max_step", "max_step_thresh", conv_info.max_step_converged),
                ("rms_step", "rms_step_thresh", conv_info.rms_step_converged),
            )
            if key in self.convergence and not ok
        ]
        reason = (
            f"energy plateau: range={e_range:.2e} au over "
            f"{self.energy_plateau_window} steps below "
            f"{self.energy_plateau_thresh:.1e}; configured convergence criteria "
            f"not met ({', '.join(failed) if failed else 'none'})"
        )
        self.table.print(
            f"Energy plateau detected (range={e_range:.2e} au over "
            f"{self.energy_plateau_window} steps) without meeting the "
            "configured force/step criteria; stopping as stalled (not "
            "converged)."
        )
        self.request_stall(reason)
        self.stopped_on_energy_plateau = self.energy_plateau_requires_forces
        return True

    def _rollback_trial_state(self):
        """Rollback hook for optimizer-specific per-trial state."""

    def reject_current_trial(self):
        """Restore the last accepted geometry and discard the current trial.

        ``run()`` records trial coordinates before calling ``optimize()``.  At
        that point the matching energy, force, and incoming step are also the
        final entries in their histories.  Rejection must remove all of them
        atomically so a subsequent quasi-Newton update never compares records
        belonging to different geometries.
        """
        if len(self.coords) < 2 or len(self.cart_coords) < 2:
            raise RuntimeError("Cannot reject a trial without an accepted predecessor.")
        if not self.energies or not self.forces or not self.steps:
            raise RuntimeError("Incomplete optimizer histories for trial rejection.")

        previous_cart_coords = self.cart_coords[-2].copy()
        # A microiteration can move atoms that are frozen during the macro trial.
        self.geometry.set_coords(previous_cart_coords, cartesian=True, restore_frozen=True)

        self.coords.pop()
        self.cart_coords.pop()
        self.energies.pop()
        if len(self.true_energies) > len(self.energies):
            self.true_energies.pop()
        self.forces.pop()
        self.steps.pop()
        self._rollback_trial_state()

        # These records are appended alongside coordinates before optimize().
        if len(self.image_inds) > len(self.coords):
            self.image_inds.pop()
        if len(self.image_nums) > len(self.coords):
            self.image_nums.pop()

        # Internal-coordinate back-transformation can introduce roundoff.
        # Make the surviving record exactly match the restored Geometry.
        self.coords[-1] = self.geometry.coords.copy()
        self.cart_coords[-1] = self.geometry.cart_coords.copy()

    def _movable_cartesian_forces(self):
        """Cartesian forces used to check convergence in internal coordinates."""
        geometry = self.geometry.images[0] if self.is_cos else self.geometry
        freeze_atoms = np.asarray(getattr(geometry, "freeze_atoms", ()), dtype=int)
        internal = getattr(geometry, "internal", None)
        if internal is None:
            return None
        if freeze_atoms.size == 0 and not (
            not self.is_cos
            and geometry.coord_type in ("redund", "dlc")
            and len(getattr(internal, "fragments", ())) > 1
            and any(prim[0] == PrimTypes.HYDROGEN_BOND for prim in internal.bond_typed_prims)
        ):
            return None
        if self.is_cos:
            forces = self.geometry.perpendicular_cartesian_forces()
        elif len(self.modified_forces) == len(self.forces):
            return None
        else:
            forces = geometry.cart_forces
        if isinstance(forces, torch.Tensor):
            forces = forces.detach().cpu().numpy()
        forces = np.asarray(forces, dtype=float).reshape(-1, len(geometry.atoms), 3)
        movable = np.delete(forces, freeze_atoms, axis=1) if freeze_atoms.size else forces
        return movable if movable.size else None

    def check_convergence(
        self, step=None, multiple=1.0, overachieve_factor=None, allow_stall=True
    ):
        """Check if the current convergence of the optimization
        is equal to or below the required thresholds, or a multiple
        thereof. The latter may be used in initiating the climbing image.

        ``allow_stall`` gates the energy-plateau stall side effect.
        The run-loop's final check passes ``True``; internal provisional
        probes (RFOptimizer's ref_step probe, TSHessianOptimizer's exact-saddle
        wrapper) pass ``False`` so a plateau does not stall a mid-cycle guess.
        """

        if step is None:
            step = self.steps[-1]
        if overachieve_factor is None:
            overachieve_factor = self.overachieve_factor

        if isinstance(step, torch.Tensor):
            step = step.detach().cpu().numpy()

        # When using a ChainOfStates method we are only interested
        # in optimizing the forces perpendicular to the MEP.
        if self.is_cos:
            forces = self.geometry.perpendicular_forces
        elif len(self.modified_forces) == len(self.forces):
            self.log("Using modified forces to determine convergence!")
            forces = self.modified_forces[-1]
        else:
            forces = self.forces[-1]

        forces = self._active_convergence_vector(forces)
        step = self._active_convergence_vector(step)
        rms_force = np.sqrt(np.mean(np.square(forces)))
        rms_step = np.sqrt(np.mean(np.square(step)))

        max_force = np.abs(forces).max()
        max_step = np.abs(step).max()
        cartesian_forces = self._movable_cartesian_forces()
        if cartesian_forces is not None:
            max_force = max(max_force, np.abs(cartesian_forces).max())
            rms_force = max(rms_force, np.sqrt(np.mean(np.square(cartesian_forces))))

        self.max_forces.append(max_force)
        self.rms_forces.append(rms_force)
        self.max_steps.append(max_step)
        self.rms_steps.append(rms_step)

        # Give geometry a chance to signal convergence, e.g. GrowingNT that
        # is supposed to stop when a TS was passed.
        try:
            geom_converged = self.geometry.check_convergence()
        except AttributeError:
            geom_converged = False

        converged_to_geom = False
        if self.converge_to_geom is not None:
            rmsd = np.sqrt(
                np.mean((self.converge_to_geom.coords - self.geometry.coords) ** 2)
            )
            converged_to_geom = rmsd < self.converge_to_geom_rms_thresh

        this_cycle = {
            "max_force_thresh": max_force,
            "rms_force_thresh": rms_force,
            "max_step_thresh": max_step,
            "rms_step_thresh": rms_step,
        }

        def check(key):
            # Always return True if given key is not checked
            key_is_checked = key in self.convergence
            if key_is_checked:
                result = this_cycle[key] <= getattr(self, key) * multiple
            else:
                result = True
            return result

        convergence = {
            "energy_converged": True,
            "max_force_converged": check("max_force_thresh"),
            "rms_force_converged": check("rms_force_thresh"),
            "max_step_converged": check("max_step_thresh"),
            "rms_step_converged": check("rms_step_thresh"),
        }
        # For TS optimizations we also try to check the eigenvalue structure of the
        # Hessian. A saddle point of order n must have exatcly only n significant negative
        # eigenvalues. We try to check this below.
        #
        # Currently, this is not totally strict,
        # as only the values in self.ts_mode_eigvals are checked but actually all eigenvalues
        # would have to be checked.
        desired_eigval_structure = True
        if self.check_eigval_structure:
            try:
                desired_eigval_structure = bool(
                    (
                        # Acutally all eigenvalues would have to be checked, but
                        # currently they are not stored anywhere.
                        self.ts_mode_eigvals
                        < -self.small_eigval_thresh
                    ).sum()
                    == len(self.roots)
                )
            except AttributeError:
                self.log(
                    "Skipping check of eigenvalue structure, as information is unavailable."
                )
        convergence["desired_eigval_structure"] = desired_eigval_structure
        conv_info = ConvInfo(self.cur_cycle, **convergence)

        # Check if force convergence is overachieved. If the eigenvalue-structure is
        # checked, a wrong structure will prevent overachieved convergence.
        overachieved = False
        if overachieve_factor > 0 and desired_eigval_structure:
            max_thresh = self.convergence.get("max_force_thresh", 0) / overachieve_factor
            rms_thresh = self.convergence.get("rms_force_thresh", 0) / overachieve_factor
            max_ = max_force < max_thresh
            rms_ = rms_force < rms_thresh
            overachieved = max_ and rms_
            if max_:
                self.log("max(force) is overachieved")
            if rms_:
                self.log("rms(force) is overachieved")
            if max_ and rms_:
                self.log("Force convergence overachieved!")

        converged = all([val for val in convergence.values()])
        not_never = self.thresh != "never"

        if self.thresh == "baker" and self.baker_energy_convergence:
            energy_converged = False
            if len(self.energies) >= 2:
                cur_energy = np.asarray(self.energies[-1])
                prev_energy = np.asarray(self.energies[-2])
                if cur_energy.shape == prev_energy.shape:
                    energy_converged = np.all(np.abs(cur_energy - prev_energy) < 1e-6)

            # A zero-length step cannot move the geometry, so the energy cannot
            # change either: |Δ(energy)| is zero by construction and needs no
            # further cycle to be observed.  Every force and step threshold
            # below still has to hold on its own.
            if not energy_converged and max_step <= self.min_step_norm:
                energy_converged = True

            # This preset is a deliberately TIGHTENED variant of the published
            # criterion: max(force), rms(force), max(step), rms(step) and
            # |Δ(energy)| must all hold.  The original rule of Bakken & Helgaker,
            # J. Chem. Phys. 117, 9160 (2002), doi:10.1063/1.1515483 requires
            # only max(force) AND (|Δ(energy)| OR max(step)).  That looser form
            # accepts geometries whose remaining RMS force still displaces the
            # structure, which on MLIP surfaces terminates on higher-order
            # saddle points; the deviation is documented in the convergence
            # reference and the CHANGELOG.
            convergence["energy_converged"] = bool(energy_converged)
            conv_info = ConvInfo(self.cur_cycle, **convergence)
            converged = desired_eigval_structure and all(convergence.values())
            # Keep it strict: don't bypass the energy criterion via overachievement.
            overachieved = False
        # Real (physical) terminal convergence, computed WITHOUT the energy
        # plateau.  An energy-only plateau is NOT convergence ; it is
        # an additive 'stalled' outcome handled separately below.
        real_terminal = any(
            (
                converged_to_geom,
                converged,
                overachieved,
                geom_converged,
            )
        )
        if self.check_eigval_structure:
            real_terminal = real_terminal and desired_eigval_structure
        real_converged = real_terminal and not_never

        # A real convergence result wins if it coincides with a plateau.  Only
        # when there is no real convergence does a genuine energy plateau
        # stall (never converge).  ``allow_stall`` lets internal provisional
        # probes suppress this side effect.  The required eigenvalue-structure
        # gate (for TS searches) is carried via ``curvature_ok``.
        if not real_converged and allow_stall:
            self._maybe_request_energy_plateau_stall(
                conv_info,
                curvature_ok=(
                    not self.check_eigval_structure or desired_eigval_structure
                ),
            )

        return real_converged, conv_info

    def _active_convergence_vector(self, vector):
        """Return the coordinate components this optimizer actually controls."""
        flat = np.asarray(vector).reshape(-1)

        if self.is_cos:
            indices = []
            block_size = int(self.geometry.coords_length)
            for image_index in self.geometry.moving_indices:
                image = self.geometry.images[int(image_index)]
                if image.coord_type in ("cart", "cartesian", "mwcartesian"):
                    local = np.asarray(image.active_dof_indices, dtype=int)
                else:
                    local = np.arange(block_size, dtype=int)
                indices.extend(
                    (int(image_index) * block_size + local).tolist()
                )
            indices = np.asarray(indices, dtype=int)
        elif self.geometry.coord_type in ("cart", "cartesian", "mwcartesian"):
            use_optimizer_basis = bool(
                getattr(self, "using_active_dofs", False)
            )
            optimizer_indices = getattr(self, "active_dof_indices", None)
            if use_optimizer_basis and optimizer_indices is not None:
                indices = np.asarray(optimizer_indices, dtype=int)
            else:
                indices = np.asarray(
                    self.geometry.active_dof_indices, dtype=int,
                )
        else:
            indices = np.arange(flat.size, dtype=int)

        if indices.size == 0:
            raise ValueError("Optimization has no active degrees of freedom.")

        # Some Hessian paths already supply a compact active-space vector.
        if (
            not self.is_cos
            and flat.size == indices.size
            and flat.size != self.geometry.cart_coords.size
        ):
            return flat
        if np.any(indices < 0) or np.any(indices >= flat.size):
            raise ValueError("Convergence basis does not match the vector shape.")
        return flat[indices]

    def convergence_marks(self, conv_info):
        """Marks of the energy, force and step columns of a progress row."""
        # desired_eigval_structure is also returned, but currently not reported.
        # Unchecked criteria report True, so mark only the ones this preset checks.
        checked = (
            self.thresh == "baker" and self.baker_energy_convergence,
            *(
                key in self.convergence
                for key in (
                    "max_force_thresh",
                    "rms_force_thresh",
                    "max_step_thresh",
                    "rms_step_thresh",
                )
            ),
        )
        return [
            bool(met) and is_checked
            for met, is_checked in zip(conv_info.get_convergence()[:-1], checked)
        ]

    def print_opt_progress(self, conv_info):
        try:
            energy_diff = self.energies[-1] - self.energies[-2]
        # ValueError: maybe raised when the number of images differ in cycles
        # IndexError: raised in first cycle when only one energy is present
        except (ValueError, IndexError):
            energy_diff = float("nan")

        # Try to sum COS energies
        try:
            energy_diff = sum(energy_diff)
        except TypeError:
            pass

        if (self.cur_cycle > 1) and (self.cur_cycle % 10 == 0):
            self.table.print_sep()

        marks = [False, *self.convergence_marks(conv_info), False]
        if not np.all(np.isfinite(np.asarray(energy_diff))):
            marks[1] = False
        try:
            cycle_time = self.cycle_times[-1]
        except IndexError:
            cycle_time = 0.0
        self.table.print_row(
            (
                self.cur_cycle,
                energy_diff,
                self.max_forces[-1],
                self.rms_forces[-1],
                self.max_steps[-1],
                self.rms_steps[-1],
                cycle_time,
            ),
            marks=marks,
        )
        try:
            # Geometries/ChainOfStates objects can also do some printing.
            add_info = self.geometry.get_additional_print()
            if add_info:
                self.table.print(add_info)
        except AttributeError:
            pass

    def has_deferred_cycle_output(self):
        """Whether a subclass has output that belongs after the cycle row."""
        return False

    def fit_rigid(self, *, vectors=None, vector_lists=None, hessian=None):
        return fit_rigid(
            self.geometry,
            vectors=vectors,
            vector_lists=vector_lists,
            hessian=hessian,
            align_factor=self.align_factor,
        )

    def procrustes(self):
        """Wrapper for procrustes that passes additional arguments along."""
        procrustes(self.geometry, self.align_factor)

    def scale_by_max_step(self, steps):
        steps_max = np.abs(steps).max()
        if steps_max > self.max_step:
            steps *= self.max_step / steps_max
        return steps

    def prepare_opt(self):
        pass

    def postprocess_opt(self):
        pass

    @abc.abstractmethod
    def optimize(self):
        pass

    def write_to_out_dir(self, out_fn, content, mode="w"):
        out_path = self.out_dir / out_fn
        with open(out_path, mode) as handle:
            handle.write(content)

    def write_image_trjs(self):
        base_name = "image_{:03d}_trj.xyz"
        for i, image in enumerate(self.geometry.images):
            image_fn = base_name.format(i)
            comment = f"cycle {self.cur_cycle}"
            as_xyz = image.as_xyz(comment)
            self.write_to_out_dir(image_fn, as_xyz + "\n", "a")

    def write_cycle_to_file(self):
        as_xyz_str = self.geometry.as_xyz()

        if self.is_cos:
            out_fn = "cycle_{:03d}_trj.xyz".format(self.cur_cycle)
            self.write_to_out_dir(out_fn, as_xyz_str)
            # Also write separate _trj.xyz files for every image in the cos
            self.write_image_trjs()

            # Dump current HEI
            max_ind = np.argmax(self.energies[-1])
            with open(self.hei_trj_fn, "a") as handle:
                handle.write(self.geometry.images[max_ind].as_xyz() + "\n")

        else:
            # Append to _trj.xyz file
            self.out_trj_handle.write(as_xyz_str + "\n")
            self.out_trj_handle.flush()
            return as_xyz_str

    def final_summary(self):
        # If the optimization was stopped _forces may not be set, so
        # then we force a calculation if it was not already set.
        _ = self.geometry.forces
        # Keep the forces of the final geometry in the convergence basis of
        # max_forces/rms_forces. A max-cycles stop takes a step after the
        # last evaluation, so the history then lags one geometry behind.
        if (
            self.max_forces
            and self.cart_coords
            and np.array_equal(self.geometry.cart_coords, self.cart_coords[-1])
        ):
            self.final_max_force = float(self.max_forces[-1])
            self.final_rms_force = float(self.rms_forces[-1])
        else:
            active_forces = self._active_convergence_vector(self.geometry.forces)
            self.final_max_force = float(np.abs(active_forces).max())
            self.final_rms_force = float(np.sqrt(np.mean(np.square(active_forces))))
            cartesian = None if self.is_cos else self._movable_cartesian_forces()
            if cartesian is not None:
                self.final_max_force = max(
                    self.final_max_force, float(np.abs(cartesian).max())
                )
                self.final_rms_force = max(
                    self.final_rms_force, float(np.sqrt(np.mean(np.square(cartesian))))
                )
        cart_forces = self.geometry.cart_forces
        max_cart_forces = np.abs(cart_forces).max()
        rms_cart_forces = np.sqrt(np.mean(cart_forces**2))
        int_str = ""
        if self.geometry.coord_type not in ("cart", "cartesian", "mwcartesian"):
            int_forces = self.geometry.forces
            max_int_forces = np.abs(int_forces).max()
            rms_int_forces = np.sqrt(np.mean(int_forces**2))
            int_str = f"""
            \tmax(forces, internal): {max_int_forces:.6f} hartree/(bohr,rad)
            \trms(forces, internal): {rms_int_forces:.6f} hartree/(bohr,rad)"""
        energy = self.geometry.energy
        final_summary = f"""
        Final summary:{int_str}
        \tmax(forces,cartesian): {max_cart_forces:.6f} hartree/bohr
        \trms(forces,cartesian): {rms_cart_forces:.6f} hartree/bohr
        \tenergy: {energy:.8f} hartree
        """
        return textwrap.dedent(final_summary.strip())

    _au_header_shown = False

    def run(self):
        if not Optimizer._au_header_shown:
            print("If not specified otherwise, all quantities are given in au.\n")
            Optimizer._au_header_shown = True

        if not self.restarted:
            prep_start_time = time.time()
            self.prepare_opt()
            self.log(f"{self.geometry.coords.size} degrees of freedom.")
            prep_end_time = time.time()
            prep_time = prep_end_time - prep_start_time
            self.report_conv_thresholds()
            print(f"Spent {prep_time:.1f} s preparing the first cycle.")

        self.table.print_header(with_sep=False)
        self.stopped = False
        # Actual optimization loop
        cycle_iter = (
            count(self.last_cycle)
            if self.max_cycles is None
            else range(self.last_cycle, self.max_cycles)
        )
        last_dump_xyz = None
        exhausted_cycles = False
        for self.cur_cycle in cycle_iter:
            start_time = time.time()
            self.log(highlight_text(f"Cycle {self.cur_cycle:03d}"))

            if self.is_cos and self.check_coord_diffs:
                image_coords = [image.cart_coords for image in self.geometry.images]
                align = len(image_coords[0]) > 3
                cds = get_coords_diffs(image_coords, align=align)
                # Differences of coordinate differences ;)
                cds_diffs = np.diff(cds)
                min_ind = cds_diffs.argmin()
                if cds_diffs[min_ind] < self.coord_diff_thresh:
                    similar_inds = min_ind, min_ind + 1
                    msg = (
                        f"Cartesian coordinates of images {similar_inds} are "
                        "too similar. Stopping optimization!"
                    )
                    # I should improve my logging :)
                    print(msg)
                    self.log(msg)
                    sim_fn = "too_similar_trj.xyz"
                    with open(sim_fn, "w") as handle:
                        handle.write(self.geometry.as_xyz())
                    print(f"Dumped latest coordinates to '{sim_fn}'.")
                    break

            # Check if something considerably changed in the optimization,
            # e.g. new images were added/interpolated. Then the optimizer
            # should be reset.
            reset_flag = False
            if self.cur_cycle > 0 and self.is_cos:
                reset_flag = self.geometry.prepare_opt_cycle(
                    self.coords[-1], self.energies[-1], self.forces[-1]
                )
            # Reset when number of coordinates changed
            elif self.cur_cycle > 0:
                reset_flag = reset_flag or (
                    self.geometry.coords.size != self.coords[-1].size
                )

            if reset_flag:
                self.reset()

            # Coordinates may be updated here.
            if self.reparam_when == "before" and hasattr(
                self.geometry, "reparametrize"
            ):
                # This call actually returns a bool, but right now we just drop it.
                self.geometry.reparametrize()

            self.coords.append(self.geometry.coords.copy())
            self.cart_coords.append(self.geometry.cart_coords.copy())

            # Determine and store number of currenctly actively optimized images
            try:
                image_inds = self.geometry.image_inds
                image_num = len(image_inds)
            except AttributeError:
                image_inds = [
                    0,
                ]
                image_num = 1
            self.image_inds.append(image_inds)
            self.image_nums.append(image_num)

            # Here the actual step is obtained from the actual optimizer class.
            try:
                step = self.optimize()
            except OptimizationError:
                if self.dump:
                    self.out_trj_handle.close()
                raise
            step_norm = np.linalg.norm(step)
            self.log(f"norm(step)={step_norm:.6f} au (rad)")
            for source, target in (
                ("true_energy", "true_energies"),
                ("true_forces", "true_forces"),
            ):
                try:
                    if (value := getattr(self.geometry, source)) is not None:
                        getattr(self, target).append(value)
                except AttributeError:
                    pass

            if step is None:
                # Remove the previously added coords
                self.coords.pop(-1)
                self.cart_coords.pop(-1)
                continue

            if self.is_cos:
                self.tangents.append(self.geometry.get_tangents().flatten())

            # Coerce step to numpy if it's a torch tensor — keeps the steps
            # history from pinning per-cycle GPU tensors (RFOptimizer line
            # search can return torch).
            if isinstance(step, torch.Tensor):
                self.steps.append(step.detach().cpu().numpy())
            else:
                self.steps.append(step)

            # Convergence check
            self.is_converged, conv_info = self.check_convergence()

            end_time = time.time()
            elapsed_seconds = end_time - start_time
            self.cycle_times.append(elapsed_seconds)

            if self.dump:
                last_dump_xyz = self.write_cycle_to_file()
                with open(self.current_fn, "w") as handle:
                    handle.write(self.geometry.as_xyz())

            if (
                (self.cur_cycle % self.print_every) == 0
                or self.is_converged
                or self.stop_requested
                or self.has_deferred_cycle_output()
            ):
                self.print_opt_progress(conv_info)
            if self.is_converged:
                # A safeguard may have requested a stop immediately before
                # this final check. Genuine convergence of the retained
                # lower-energy geometry takes precedence.
                self.stop_requested = False
                self.stop_reason = ""
                self.table.print("Converged!")
                break
            elif self.stop_requested:
                if self.is_stalled:
                    self.table.print(
                        f"Stalled without convergence: {self.stop_reason}"
                    )
                else:
                    self.table.print(
                        f"Stopped without convergence: {self.stop_reason}"
                    )
                self.stopped = True
                break
            # Allow convergence, before checking for too small steps
            elif self.assert_min_step and (step_norm <= self.min_step_norm):
                raise ZeroStepLength

            # Update coordinates
            new_coords = self.geometry.coords.copy() + step
            try:
                self.geometry.coords = new_coords
                # Use the actual step. It may differ from the proposed step
                # when internal coordinates are used, as the internal-Cartesian
                # transformation is done iteratively.
                self.steps[-1] = self.geometry.coords - self.coords[-1]
            except RebuiltInternalsException as exception:
                self.logger.debug("Rebuilt internal coordinates.")
                rebuilt_fn = self.get_path_for_fn("rebuilt_primitives.xyz")
                with open(rebuilt_fn, "w") as handle:
                    handle.write(self.geometry.as_xyz())
                if self.is_cos:
                    for image in self.geometry.images:
                        image.reset_coords(exception.typed_prims)
                self.reset()

                if self.dump:
                    self.data_model = get_data_model(
                        self.geometry, self.is_cos, self.max_cycles
                    )
                    self.h5_group_name += "_rebuilt"

            # Coordinates may be updated here.
            if (self.reparam_when == "after") and hasattr(
                self.geometry, "reparametrize"
            ):
                reparametrized = self.geometry.reparametrize()
            else:
                reparametrized = False

            cur_coords = self.geometry.coords
            prev_coords = self.coords[-1]
            if (
                self.is_cos
                and self.reparam_check_rms
                and reparametrized
                and (cur_coords.size == prev_coords.size)
            ):
                self.log("Did reparametrization")

                rms = np.sqrt(np.mean((prev_coords - cur_coords) ** 2))
                self.log(f"rms of coordinates after reparametrization={rms:.6f}")
                self.is_converged = rms < self.reparam_thresh
                if self.is_converged:
                    self.table.print(
                        "Insignificant coordinate change after "
                        "reparametrization. Signalling convergence!"
                    )
                    break

            # Alternative: calcualte overlap of AFIR force and step. If this
            # overlap is negative the step is taken against the AFIR force.
            if self.monitor_frag_dists_counter > 0:
                interfrag_dist = interfragment_distance(
                    *self.fragments, self.geometry.coords3d
                )
                try:
                    prev_interfrag_dist = self.interfrag_dists[-1]
                    if interfrag_dist > prev_interfrag_dist:
                        print("Interfragment distances increased!")
                        self.stopped = True  # Can't use := in if clause
                        break
                except IndexError:
                    pass
                self.interfrag_dists.append(interfrag_dist)
                self.monitor_frag_dists_counter -= 1

            sys.stdout.flush()
            sign = check_for_end_sign()
            if sign == "stop":
                self.stopped = True
                break
            elif sign == "converged":
                self.is_converged = True
                self.table.print("Operator indicated convergence!")
                break

            # capture a resumable checkpoint only at the post-step
            # boundary — after the actual transformed step and any
            # reparametrization are known — so a resumed optimizer continues the
            # same trajectory instead of re-applying an uncommitted step.
            if (
                self.dump
                and self.dump_restart
                and (self.cur_cycle % self.dump_restart) == 0
            ):
                # A class without checkpoint support warns once, stops dumping
                # and keeps optimizing.
                from pysisyphus.optimizers.checkpoint import CheckpointUnsupportedError

                try:
                    self.dump_restart_info()
                except CheckpointUnsupportedError as exc:
                    self.dump_restart = 0
                    self.log(f"Checkpoint dumping disabled: {exc}")
                    print(
                        f"Checkpoint dumping is not available for "
                        f"{type(self).__name__}: {exc} Continuing without restart "
                        f"snapshots."
                    )

            self.log("")
        else:
            # ``itertools.count`` never exhausts.  This branch is reached only
            # for an explicitly finite cycle budget.
            self.table.print("Number of cycles exceeded!")
            exhausted_cycles = True

        # Outside loop
        print()
        try:
            if (not self.is_cos) and (not self.stopped):
                print(self.final_summary())
                try:
                    os.remove(self.current_fn)
                except FileNotFoundError:
                    self.log(f"Tried to delete '{self.current_fn}'. Couldn't find it.")
            final_xyz = self.geometry.as_xyz()
            if exhausted_cycles and not self.is_cos and last_dump_xyz is not None:
                # Compare the atom rows. The comment can change when the final
                # summary evaluates energy even if the coordinates are identical.
                if final_xyz.split("\n", 2)[2] != last_dump_xyz.split("\n", 2)[2]:
                    self.out_trj_handle.write(final_xyz + "\n")
        finally:
            if self.dump:
                self.out_trj_handle.close()
        with open(self.final_fn, "w") as handle:
            handle.write(final_xyz)
        print(f"Wrote final geometry to '{self.final_fn.name}'\n")
        self.postprocess_opt()
        sys.stdout.flush()

    def _get_opt_restart_info(self):
        """To be re-implemented in the derived classes."""
        return dict()

    def _set_opt_restart_info(self, opt_restart_info):
        """To be re-implemented in the derived classes."""
        return

    def get_restart_info(self):
        restart_info = {
            "geom_info": self.geometry.get_restart_info(),
            "last_cycle": self.cur_cycle,
            "max_cycles": self.max_cycles,
            "energies": self.energies,
            "coords": self.coords,
            "forces": [forces.tolist() for forces in self.forces],
            "steps": [step.tolist() for step in self.steps],
            # An uphill rejection after a resume restores cart_coords[-2]
            # (see reject_current_trial).
            "cart_coords": [np.asarray(cc).tolist() for cc in self.cart_coords],
        }
        restart_info.update(self._get_opt_restart_info())
        return restart_info

    def set_restart_info(self, restart_info):
        # Set restart information general to all optimizers
        self.last_cycle = restart_info["last_cycle"] + 1

        must_resize = (
            self.max_cycles is not None and self.last_cycle >= self.max_cycles
        )
        if must_resize:
            previous_max_cycles = restart_info["max_cycles"]
            if previous_max_cycles is not None:
                self.max_cycles += previous_max_cycles

        self.coords = [np.array(coords) for coords in restart_info["coords"]]
        self.energies = restart_info["energies"]
        self.forces = [np.array(forces) for forces in restart_info["forces"]]
        self.steps = [np.array(step) for step in restart_info["steps"]]
        self.cart_coords = [np.array(cc) for cc in restart_info["cart_coords"]]

        # Set subclass specific information
        self._set_opt_restart_info(restart_info)

        # Propagate restart information downwards to the geometry
        self.geometry.set_restart_info(restart_info["geom_info"])

    def dump_restart_info(self):
        # write a safe-primitive, atomic, post-step checkpoint.  An
        # optimizer class whose complete resumable state is not declared fails
        # loud (CheckpointUnsupportedError) rather than writing a partial or
        # self-unreloadable restart file.
        from pysisyphus.optimizers import checkpoint as _checkpoint

        restart_fn = f"restart_{self.cur_cycle:03d}.yaml"
        _checkpoint.save_checkpoint(self, self.out_dir / restart_fn)
