# mlmm/core/defaults.py

"""
Central configuration defaults for mlmm workflows.

All default dictionaries are defined here to avoid redundant definitions across modules.
Modules should import defaults from here instead of defining local copies.

Project-specific overrides are commented with rationale.
"""

from copy import deepcopy
from typing import Any, Dict, Mapping, Optional

import click
from pysisyphus.tr_projection import DEFAULT_TR_PROJECTION
from pysisyphus.normal_modes import DEFAULT_FREQUENCY_ZERO_CUTOFF_CM


# B-factor values encode atom layer membership in PDB files:
#   ML atoms: 0.0
#   Movable MM atoms: 10.0
#   Frozen MM atoms: 20.0
#
# NOTE:
#   BFACTOR_HESS_MM uses the same value as movable MM for unified 3-layer encoding.
#   Hessian-target MM atoms are selected dynamically (e.g., by hess_cutoff),
#   not by a dedicated B-factor layer.
BFACTOR_ML = 0.0
BFACTOR_MOVABLE_MM = 10.0
BFACTOR_HESS_MM = BFACTOR_MOVABLE_MM
BFACTOR_FROZEN = 20.0

# Tolerance for B-factor matching (allow small variations)
BFACTOR_TOLERANCE = 1.0


# Convergence preset choices (single source of truth so opt/tsopt/
# path_opt/path_search/scan/all all reject unknown --thresh values at
# Click parse time).

PLOT_DEFAULT = True

THRESH_CHOICES = ("gau_loose", "gau", "gau_tight", "gau_vtight", "baker", "never")

# The numerical engines require an integer loop bound even when the public
# contract is unlimited.  Keep that implementation detail in one place: CLI
# defaults stay ``None`` and only an explicitly supplied cycle option creates a
# user-visible cap.
OUT_DIR_OPT = "./result_opt/"
OUT_DIR_SCAN = "./result_scan/"
OUT_DIR_SCAN2D = "./result_scan2d/"
OUT_DIR_SCAN3D = "./result_scan3d/"
OUT_DIR_FREQ = "./result_freq/"
OUT_DIR_IRC = "./result_irc/"
OUT_DIR_TSOPT = "./result_tsopt/"
OUT_DIR_PATH_OPT = "./result_path_opt/"
OUT_DIR_PATH_SEARCH = "./result_path_search/"
OUT_DIR_ALL = "./result_all/"
OUT_DIR_DFT = "./result_dft/"
OUT_DIR_SP = "./result_sp/"

# `all`-pipeline layout dirnames — one source for the deliverable/scratch split.
SEGMENTS_DIRNAME = "segments"  # per-segment deliverables: segments/seg_NN/<subcmd>/
WORK_DIRNAME = "_work"  # pipeline-wide scratch (safe to rm -rf)


GEOM_KW_DEFAULT: Dict[str, Any] = {
    "coord_type": "cart",
    "freeze_atoms": [],
    "tr_projection": DEFAULT_TR_PROJECTION,
}

# Single source of truth for the default UMA model name. Every code default
# (backend factory, calculators, workflows) references this instead of a
# hardcoded literal so the release model can be bumped in one place.
DEFAULT_UMA_MODEL = "uma-s-1p2p1"
# Default ORB model (OrbMol-v2, conservative); the ORB backend and the
# calculator signatures reference it the same way.
DEFAULT_ORB_MODEL = "orbmol-v2"

# Calculator defaults (ML/MM with MLIP backend + hessian_ff MM)

MLMM_CALC_KW: Dict[str, Any] = {
    "input_pdb": None,
    "real_parm7": None,
    "model_pdb": None,
    "model_charge": 0,
    "model_mult": 1,
    "link_mlmm": None,
    "link_atom_method": "scaled",  # "scaled" (g-factor, Gaussian ONIOM standard) | "fixed" (1.09/1.01 Å legacy)
    # ML backend selection: "uma" | "orb" | "mace" | "aimnet2"
    "backend": "uma",
    "uma_model": DEFAULT_UMA_MODEL,
    "uma_task_name": "omol",
    "uma_precision": "fp32",  # "tf32" | "fp32" (default, IEEE FP32) | "fp64" (full-precision base inference)
    "uma_inference_settings": None,  # Optional dict overriding fairchem InferenceSettings fields
    "uma_overrides": None,           # Optional dict forwarded to fairchem predictor overrides
    "workers": 1,             # MLIP predictor workers; >1 uses ParallelMLIPPredictUnit (UMA only). Combining it with an explicit Analytical Hessian is an error.
    "workers_per_node": 1,    # Workers per node when the parallel predictor is used (workers>1).
    "orb_model": DEFAULT_ORB_MODEL,
    # float64 is the product default. --precision fp32 selects IEEE FP32
    # ("float32-highest") and --precision tf32 ORB's TF32 mode ("float32-high");
    # the bare "float32" is aliased through _OrbBackend._PRECISION_ALIASES.
    "orb_precision": "float64",
    "mace_model": "MACE-OMOL-0",
    "mace_dtype": "float64",
    "aimnet2_model": "aimnet2",
    # None lets the command select the compilation default. True and False are explicit.
    "compile_model": None,
    # ML Hessian mode: "FiniteDifference" or "Analytical"
    "hessian_calc_mode": "FiniteDifference",
    "out_hess_torch": True,
    "H_double": True,
    "ml_device": "auto",
    "ml_cuda_idx": 0,
    "mm_backend": "hessian_ff",  # "hessian_ff" (analytical) | "openmm" (FD Hessian)
    "openmm_cpu_fp64": False,    # Use OpenMM double-precision Reference platform on CPU
    "use_cmap": True,            # Preserve parm7 CMAP in both REAL and MODEL MM layers
    "mm_device": "cpu",
    "mm_cuda_idx": 0,
    "mm_threads": 16,
    # None follows the MM backend: hessian_ff uses its analytical Hessian and
    # OpenMM uses finite differences. true/false force finite differences or
    # the analytical Hessian.
    "mm_fd": None,
    # None follows mm_fd. Algorithms that intentionally use only high-level
    # curvature set the explicit internal mode "none".
    "mm_hessian_mode": None,
    "mm_fd_dir": None,
    "mm_fd_delta": 1e-3,         # Displacement step for OpenMM FD Hessian (Å)
    "symmetrize_hessian": True,  # Symmetrize final Hessian as 0.5*(H+H^T)
    "print_timing": True,        # Print ML/MM Hessian timing breakdown
    "print_vram": True,          # Print CUDA VRAM usage (peak) during Hessian
    "return_partial_hessian": True,
    "freeze_atoms": [],
    # 3-layer B-factor configuration:
    #   ML region (B=0)
    #   Movable MM (B=10)
    #   Frozen MM (B=20)
    # Hessian-target MM is selected by hess_cutoff (distance from ML),
    # independent of B-factor layer.
    "hess_cutoff": None,      # Å, MM atoms within this distance of ML get MM Hessian (None = all movable MM, so freq/irc/opt analyze every movable atom). tsopt's Dimer TS search pins an ML-only Hessian (0.0) only under the opt-in ml_only_hessian_dimer.
    "movable_cutoff": None,   # Å, MM atoms within this distance of ML are movable (None = use freeze_atoms)
    # CLI defaults to --detect-layer for layer-aware commands.
    # Keep the base default aligned so config merge semantics stay consistent.
    "use_bfactor_layers": True,  # If True, read layer assignments from input PDB B-factors
    # Explicit YAML-based layer specification (1-based indices, takes precedence over cutoffs/B-factors)
    "hess_mm_atoms": None,    # Explicit Hessian-target MM atom indices
    "movable_mm_atoms": None, # Explicit movable MM atom indices
    "frozen_mm_atoms": None,  # Explicit frozen MM atom indices
    # Optional xTB point-charge correction.
    "embedcharge": False,
    "embedcharge_step": 1.0e-3,
    # Finite-difference Hessian with electrostatic embedding. "full" displaces the
    # ML atoms and the MM charges; "approx" displaces the ML atoms only and leaves
    # out the change of the ML density in the MM-MM block. None: approx with the
    # xTB correction and MACE-POLAR, full with DFT and --calc-file calculators.
    "embedcharge_hessian": None,
    # None embeds every MM atom except those 1-2 bonds from the ML region
    # (ONIOM-EE, as in Gaussian); a float (Å) keeps only atoms that close.
    "embedcharge_cutoff": None,
    # Structure whose coordinates decide embedcharge_cutoff (None: the input
    # PDB); `all` sets it so that every stage selects the same point charges.
    "embedcharge_reference": None,
    "xtb_cmd": "xtb",              # xTB executable command
    "xtb_acc": 0.2,                # xTB accuracy parameter
    "xtb_workdir": "tmp",          # xTB working directory
    "xtb_keep_files": False,       # Keep xTB temporary files
    "xtb_ncores": 4,               # Number of cores for xTB
}

# Optimizer base (common to LBFGS & RFO)

OPT_BASE_KW: Dict[str, Any] = {
    "thresh": "gau",
    "max_cycles": 100000,
    "print_every": 100,
    "min_step_norm": 1e-8,
    "assert_min_step": True,
    "rms_force": None,
    "rms_force_only": False,
    "max_force_only": False,
    "force_only": False,
    "converge_to_geom_rms_thresh": 0.05,
    "overachieve_factor": 0.0,
    "check_eigval_structure": False,
    # Opt-in: an energy plateau is a wasted-cycle heuristic, not physics.
    # Ordinary minimizations report `stalled` on an opt-in energy plateau.
    # TS optimizers enable a force-gated plateau stop in their own defaults.
    "energy_plateau": False,
    "energy_plateau_thresh": 1e-4,
    "energy_plateau_window": 50,
    "line_search": True,
    "dump": False,
    "dump_restart": False,
    "prefix": "",
    "out_dir": OUT_DIR_OPT,
}


LBFGS_KW: Dict[str, Any] = {
    **OPT_BASE_KW,
    "keep_last": 7,
    "beta": 1.0,
    "gamma_mult": False,
    "max_step": 0.30,
    "control_step": True,
    "double_damp": True,
    "mu_reg": None,
    "max_mu_reg_adaptions": 10,
    "reject_uphill": False,
    "uphill_tolerance": 1e-4,
    "rejection_step_floor": 1e-7,
    "max_rejections_at_floor": 3,
}


RFO_KW: Dict[str, Any] = {
    **OPT_BASE_KW,
    "trust_radius": 0.10,
    "trust_update": True,
    "trust_min": 1e-4,
    "trust_max": 0.10,
    "max_energy_incr": None,
    "reject_uphill": False,
    "uphill_tolerance": 1e-4,
    "rejection_trust_floor": 1e-7,
    "max_rejections_at_floor": 3,
    "hessian_update": "ts_bfgs",
    "hessian_init": "calc",
    "hessian_recalc": 500,
    "hessian_recalc_adapt": None,
    "small_eigval_thresh": 1e-8,
    "alpha0": 1.0,
    "max_micro_cycles": 50,
    "rfo_overlaps": False,
    "gediis": False,
    "gdiis": True,
    "gdiis_thresh": 2.5e-3,
    "gediis_thresh": 1.0e-2,
    "gdiis_test_direction": True,
    "adapt_step_func": True,
}

# Bias (harmonic well) defaults

BIAS_KW: Dict[str, Any] = {
    "k": 300,
}


BOND_KW: Dict[str, Any] = {
    "device": "auto",
    "bond_factor": 1.20,
    "margin_fraction": 0.05,
    "delta_fraction": 0.05,
    "metal_delta_fraction": 0.40,
}


OPT_MODE_ALIASES = (
    (("grad", "lbfgs"), "lbfgs"),
    (("hess", "rfo"), "rfo"),
)

# DMF (Direct Max Flux) defaults for path optimization

DMF_KW: Dict[str, Any] = {
    "backend": "gpu",  # DMF backend: "gpu" (dmf.torch / CUDA, default) or "cpu" (dmf / NumPy)
    "max_cycles": 3000,
    "correlated": True,
    "sequential": True,
    "fbenm_only_endpoints": False,
    "fbenm_options": {
        "delta_scale": 0.2,
        "bond_scale": 1.25,
        "fix_planes": True,
    },
    "cfbenm_options": {
        "bond_scale": 1.25,
        "corr0_scale": 1.10,
        "corr1_scale": 1.50,
        "corr2_scale": 1.60,
        "eps": 0.05,
        "pivotal": True,
        "single": True,
        "remove_fourmembered": True,
    },
    "dmf_options": {
        "remove_rotation_and_translation": False,
        "mass_weighted": False,
        "parallel": False,
        "eps_vel": 0.01,
        "eps_rot": 0.01,
        "beta": 10.0,
        "update_teval": False,
    },
    "k_fix": 300.0,
}


# Top-level ``dmf`` keys the path workflows consume; the last three are set by the workflows.
DMF_TOP_LEVEL_KEYS: frozenset = frozenset(DMF_KW) | {
    "ipopt_options",
    "max_cycles",
    "tol",
}


def fresh_dmf_config(
    overrides: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Return an invocation-local DMF configuration.

    ``DMF_KW`` contains nested mappings.  A shallow ``dict(DMF_KW)`` copy
    therefore aliases the process-wide templates and lets a recursive YAML
    merge leak into later in-process runs.  Clone both the defaults and any
    replacement values at this request boundary.
    """

    config = deepcopy(DMF_KW)

    def _merge(dst: Dict[str, Any], src: Mapping[str, Any]) -> None:
        for key, value in src.items():
            if isinstance(value, Mapping) and isinstance(dst.get(key), dict):
                _merge(dst[key], value)
            else:
                dst[key] = deepcopy(value)

    if overrides:
        unknown = sorted(set(overrides) - DMF_TOP_LEVEL_KEYS)
        if unknown:
            raise click.BadParameter(
                "Unknown top-level dmf key(s): "
                + ", ".join(f"dmf.{name}" for name in unknown)
                + ". Supported: "
                + ", ".join(f"dmf.{name}" for name in sorted(DMF_TOP_LEVEL_KEYS))
                + "."
            )
        _merge(config, overrides)
    return config


# GrowingString (path representation) defaults

GS_KW: Dict[str, Any] = {
    "fix_first": True,
    "fix_last": True,
    "max_nodes": 20,
    "perp_thresh": 5e-3,
    "reparam_check": "rms",
    "reparam_every": 1,
    "reparam_every_full": 1,
    "param": "equi",
    "max_micro_cycles": 10,
    "reset_dlc": True,
    "climb": True,
    "climb_rms": 5e-4,
    "climb_lanczos": True,
    "climb_lanczos_rms": 5e-4,
    "climb_fixed": False,
    "scheduler": None,
}

# StringOptimizer (optimization control) defaults

STOPT_KW: Dict[str, Any] = {
    "type": "string",
    "thresh": "gau_loose",
    "stop_in_when_full": 300,
    "align": False,
    "scale_step": "global",
    "max_cycles": 300,
    "dump": False,
    "dump_restart": False,
    "reparam_thresh": 0.0,
    "coord_diff_thresh": 0.0,
    "out_dir": OUT_DIR_PATH_OPT,
    "print_every": 10,
}


SEARCH_KW: Dict[str, Any] = {
    "max_depth": 10,
    "stitch_rmsd_thresh": 1.0e-4,
    "bridge_rmsd_thresh": 1.0e-4,
    "max_nodes_segment": 20,
    "max_nodes_bridge": 5,
    "kink_max_nodes": 3,
    "max_seq_kink": 2,
    "refine_mode": None,
}


IRC_KW: Dict[str, Any] = {
    "step_length": 0.10,
    "max_cycles": 125,
    "downhill": False,
    "forward": True,
    "backward": True,
    "root": 0,
    "hessian_init": "calc",
    "displ": "energy",
    "displ_energy": 1.0e-3,
    "displ_length": 0.10,
    "rms_grad_thresh": 1.0e-3,
    "hard_rms_grad_thresh": None,
    "energy_thresh": 1.0e-6,
    "energy_increase_thresh": 0.0,
    "imag_below": 0.0,
    "force_inflection": True,
    "check_bonds": False,
    "out_dir": OUT_DIR_IRC,
    "prefix": "",
    "hessian_update": "bofill",
    "hessian_recalc": None,
    # Low-level periodic checkpointing is disabled by default. The checkpoint
    # contains coordinates/energies/gradients only, never a dense Hessian.
    "dump_fn": "irc_data.h5",
    "dump_every": None,
    "max_pred_steps": 500,
    "loose_cycles": 3,
    "corr_func": "mbs",
    # Opt-in: bypass gradient and energy endpoint criteria and trace to
    # max_cycles. Numerical/integration failure and interruption still stop.
    "never_stop": False,
}

# Microiteration defaults (Hessian-based opt / tsopt)

MICROITER_KW: Dict[str, Any] = {
    "quadmac": False,                # Move ML and movable MM together in the macro step
    # The MM relaxation is held to the SAME preset as the macro step: the macro
    # step's convergence is read from forces that depend on where the MM
    # environment sits, so a micro converged more loosely than the macro would
    # declare a stationary point while the shell still carries force and drift.
    "micro_thresh": None,           # Convergence threshold for MM relaxation (None → same as macro thresh)
    # A backstop, NOT a schedule. The micro exits on convergence, so this bound
    # only ever matters for the few transient relaxations that follow a large
    # rearrangement. Measured on the release-smoke ML/MM TS lane under the
    # `baker` macro preset: 791 relaxations, median 56 cycles, and exactly three
    # transients above 10000 (16815 / 13167 / 10624). At 10000 those three
    # reported `not_converged`, whose fail-closed handling aborted the macro
    # search after 45 of 791 steps; with this bound every relaxation converges
    # and the search reaches a certified saddle (n_imag=1).
    "micro_max_cycles": 100000,
}


FREQ_KW: Dict[str, Any] = {
    "zero_cutoff_cm": DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    "amplitude_ang": 0.8,
    "n_frames": 20,
    "max_write": 10,
    "sort": "value",
    "out_dir": OUT_DIR_FREQ,
}


THERMO_KW: Dict[str, Any] = {
    "temperature": 298.15,
    "pressure_atm": 1.0,
    "symmetry_number": None,
    "dump": False,
}


TSOPT_MODE_ALIASES = (
    (("grad", "dimer"), "dimer"),
    (("hess", "rsprfo"), "rsprfo"),
    (("rsirfo",), "rsirfo"),
    (("trim",), "trim"),
)

# Saddle certification counts modes above the configured 5 cm^-1 magnitude
# gate; it does not assess their chemical character. Warn, without changing
# status, when the leading certified mode is still very soft so the mode shape
# and IRC connectivity receive explicit review.
TS_IMAG_SOFT_WARN_CM = 50.0


DIMER_KW: Dict[str, Any] = {
    "length": 0.0189,
    "rotation_max_cycles": 15,
    "rotation_method": "fourier",
    "rotation_thresh": 1e-4,
    "rotation_tol": 1,
    "rotation_max_element": 0.001,
    "rotation_interpolate": True,
    "rotation_disable": False,
    "rotation_disable_pos_curv": True,
    "rotation_remove_trans": True,
    "trans_force_f_perp": True,
    "bonds": None,
    "N_hessian": None,
    "bias_rotation": False,
    "bias_translation": False,
    "bias_gaussian_dot": 0.1,
    "seed": None,
    "write_orientations": False,
    "forward_hessian": True,
}


HESSIAN_DIMER_KW: Dict[str, Any] = {
    "thresh_loose": "gau_loose",
    "thresh": "baker",
    "update_interval_hessian": 500,
    "neg_freq_thresh_cm": DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    "flatten_amp_ang": 0.10,
    "flatten_max_iter": 50,
    "flatten_sep_cutoff": 0.0,
    "flatten_k": 10,
    "flatten_loop_bofill": False,
    # After the +/- flatten_amp_ang probe, extend each flatten displacement in
    # 0.1 Å steps while the energy keeps decreasing, up to
    # flatten_line_search_max_amp_ang (opt, and tsopt with RS-P-RFO, RS-I-RFO
    # or TRIM; the Dimer path keeps the fixed amplitude).
    "flatten_line_search": True,
    "flatten_line_search_max_amp_ang": 0.5,
    "mem": 100000,
    "device": "auto",
    "root": 0,
    # --- ONIOM-specific keys ---
    "partial_hessian_flatten": True,
    "ml_only_hessian_dimer": False,
}

# Shared Hessian TS optimizer defaults (RS-P-RFO default; RS-I-RFO / TRIM explicit)

# Inherit shared keys from RFO_KW, but drop two groups the TS optimizers must
# not take from RFO_KW: the gdiis/gediis family (the base Optimizer has no
# **kwargs, so RSIRFOptimizer would raise TypeError), and the reject_uphill
# group (accepted via TSHessianOptimizer, but deliberately not forced on TS
# optimizers — keep HessianOptimizer's reject_uphill=False default).
_RFO_ONLY_KEYS = {
    "gediis", "gdiis", "gdiis_thresh", "gediis_thresh",
    "gdiis_test_direction", "adapt_step_func", "rfo_overlaps",
    "reject_uphill", "uphill_tolerance", "rejection_trust_floor",
    "max_rejections_at_floor",
}

RSIRFO_KW: Dict[str, Any] = {
    **{k: v for k, v in RFO_KW.items() if k not in _RFO_ONLY_KEYS},
    # Stop on a plateau only after both force criteria pass. TSOPT then
    # verifies saddle order with the exact terminal Hessian.
    "energy_plateau": True,
    "thresh": "baker",
    "check_eigval_structure": False,
    "trust_radius": 0.10,
    "trust_max": 0.10,
    "max_energy_incr": None,
    "hessian_update": "bofill",
    "hessian_init": "calc",
    "hessian_recalc": 500,
    "small_eigval_thresh": 1e-8,
    "assert_neg_eigval": False,
    "track_mode_by_overlap": False,
    # Keep the default on the standard restricted-step/root-following path.
    # Exact PHVA below remains the terminal saddle-order authority.
    "reject_mode_loss": False,
    "mode_loss_trust_floor": 1e-5,
    "max_mode_loss_rejections": 5,
    "verify_saddle": True,
    "saddle_imaginary_threshold_cm": DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    "saddle_recovery_step": 0.01,
    "saddle_recovery_check_interval": 50,
    "saddle_recovery_max_cycles": 0,
    "out_dir": OUT_DIR_TSOPT,
}


DFT_KW: Dict[str, Any] = {
    "func_basis": "wb97m-v/def2-svp",
    "max_cycle": 100,
    "conv_tol": 1e-9,
    "grid_level": 3,
    "verbose": 0,      # PySCF mol.verbose at default (quiet); `-v` raises it to >=4 in dft.py for the [INPUT]/SCF dump.
    "out_dir": OUT_DIR_DFT,
    "lowmem": True,  # Use gpu4pyscf rks_lowmem for closed-shell GPU DFT
    "scf_stepwise_grid": True,  # coarse-grid first SCF stage (see backends.pyscf_dft)
}
