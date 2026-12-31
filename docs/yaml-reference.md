# YAML Reference

This page lists, section by section, the keys and default values you can set in a YAML configuration file (`--config`). The list of sections, the order of precedence, and the mapping from CLI flags to YAML keys come first.

The YAML document must be a mapping. Write each key once per mapping. An empty document uses the defaults.

| Section | Description | Used by |
|---------|-------------|---------|
| [`geom`](#geom) | Geometry and coordinate settings | all, opt, scan, scan2d, scan3d, tsopt, freq, irc, sp, dft, path-opt, path-search |
| [`calc`](#calc) | ML/MM calculator settings (alias: `mlmm:`) | all, opt, scan, scan2d, scan3d, tsopt, freq, irc, sp, dft, path-opt, path-search |
| [`sp`](#sp-section) | Single-point output settings | sp |
| [`opt`](#opt) | Shared optimizer settings | all, opt, scan, scan2d, scan3d, tsopt, path-opt, path-search |
| [`lbfgs`](#lbfgs) | L-BFGS optimizer settings | all, opt, scan, scan2d, scan3d, tsopt (microiteration MM relaxation), path-opt, path-search |
| [`rfo`](#rfo) | RFO optimizer settings | all, opt, scan, scan2d, scan3d, path-opt, path-search |
| [`gs`](#gs) | Growing String Method settings | all, path-opt, path-search |
| [`dmf`](#dmf) | Direct Max Flux settings | all, path-opt, path-search |
| [`irc`](#irc-section) | IRC integration settings | all, irc |
| [`freq`](#freq-section) | Vibrational analysis settings | all, freq |
| [`thermo`](#thermo) | Thermochemistry settings | all, freq |
| [`dft`](#dft-section) | DFT calculation settings | all, dft |
| [`bias`](#bias) | Harmonic bias settings | all, scan, scan2d, scan3d |
| [`bond`](#bond) | Bond-change detection settings | all, scan, path-search, irc |
| [`search`](#search) | Recursive path search settings | all, path-search |
| [`hessian_dimer`](#hessian_dimer) | Hessian Dimer TS optimization | all, tsopt |
| [`rsirfo`](#rsirfo) | Hessian TS optimization settings | all, tsopt |
| [`stopt`](#stopt) | String optimizer settings | all, path-opt, path-search |
| [`microiter`](#microiter) | Micro-iteration (MM relaxation) settings | all, opt, tsopt |

(yaml-configuration-precedence)=
## Configuration precedence

Settings are applied in the following order (later sources override earlier ones):

```
built-in defaults  <  --config (YAML)  <  CLI flags
```

1. **Built-in defaults** — the values shown by `mlmm <subcmd> --help-advanced` and as `[default: …]` in the [Command Reference](reference/commands/index.md).
2. **`--config`** — a YAML file that overrides defaults (e.g., `--config my_settings.yaml`).
3. **CLI flags** — explicit command-line options (e.g., `-q -1`, `--thresh gau_loose`). Only *explicitly supplied* flags override YAML; options left at their CLI default do not mask YAML values.

For example, if the YAML sets `calc.model_charge: 0` but the CLI passes `-q -1`, the ML-region charge will be `-1`.

This precedence applies to every command that takes `--config`.

To check the values a run uses, run it with {ref}`-v 3 <verbosity-levels>`, which prints each section as its name, a dashed underline, and the values in effect:

```text
opt
---
thresh: gau
max_cycles: 100000
…
```

A misspelled section name prints `[config] WARNING: YAML section(s) … are not recognized and were ignored.` and the run goes on without that section.

(common-cli-to-yaml-mapping)=
## Common CLI-to-YAML mapping

| CLI flag | YAML key | Section |
|----------|----------|---------|
| `-q` / `--charge` | `model_charge` | `calc` |
| `-m` / `--multiplicity` | `model_mult` | `calc` |
| `-b` / `--backend` | `backend` | `calc` |
| `--backend-model` | `uma_model`, `orb_model`, `mace_model`, or `aimnet2_model` (the key of the selected backend) | `calc` |
| `--precision` | `uma_precision`, `orb_precision`, or `mace_dtype` (the key of the selected backend) | `calc` |
| `--compile/--no-compile` | `compile_model` | `calc` |
| `--workers` | `workers` | `calc` |
| `--link-atom-method` | `link_atom_method` | `calc` |
| `--mm-backend` | `mm_backend` | `calc` |
| `--cmap/--no-cmap` | `use_cmap` | `calc` |
| `--detect-layer/--no-detect-layer` | `use_bfactor_layers` | `calc` |
| `--hess-cutoff` | `hess_cutoff` | `calc` |
| `--movable-cutoff` | `movable_cutoff` (also sets `use_bfactor_layers: false`) | `calc` |
| `--embedcharge/--no-embedcharge` | `embedcharge` | `calc` |
| `--embedcharge-cutoff` | `embedcharge_cutoff` | `calc` |
| `--thresh` | `thresh` | `opt` for `opt`, `tsopt`, and the scan commands; `lbfgs` and `rfo` for `path-opt` and `path-search` |
| `--thresh-gsm` | `thresh` | `stopt` |
| `--dmf-tol` / `--thresh-dmf` | `tol` | `dmf` |
| `--max-cycles` | `max_cycles` | Command-specific: `opt` for `opt`/`tsopt`/`scan` and `irc` for `irc` |
| `--max-cycles-gsm` | `max_cycles` | `stopt` (also sets `stopt.stop_in_when_full`) |
| `--dmf-max-iterations` / `--max-cycles-dmf` | `max_cycles` | `dmf` |
| `--gsm-param` | `param` | `gs` |
| `--max-nodes` | `max_nodes` | `gs` (`path-search` also sets `search.max_nodes_segment`) |
| `--preopt-max-cycles` | `max_cycles` | `lbfgs` and `rfo` |
| `--dump` | `dump` | `opt` (opt, tsopt, scan), `stopt` (path-opt, path-search), `thermo` (freq) |
| `--step-size` (irc) | `step_length` | `irc` |
| `--hess-device` (tsopt, opt, irc, freq, all) | _(CLI only)_ | — |
| `--freeze-atoms` | `freeze_atoms` (merged with the YAML list) | `geom` |
| `--coord-type` | `coord_type` | `geom` |
| `--temperature` (freq, `all --freq-temperature`) | `temperature` | `thermo` |
| `--pressure` (freq, `all --freq-pressure`) | `pressure_atm` | `thermo` |
| `--dft-engine` / `--engine` | `engine` | `dft` for the `dft` command; `calc.dft` for `--backend dft` |

### Default `--thresh` per subcommand

The default `--thresh` differs per subcommand.

| Subcommand | Default `--thresh` |
|------------|-------------------|
| `opt` | `gau` |
| `tsopt` (Hessian Dimer, RS-P-RFO, RS-I-RFO, TRIM) | `baker` |
| `scan` | `gau` |
| `scan2d`, `scan3d` | `baker` |
| `path-opt`, `path-search` (endpoint preoptimization) | `gau` |
| `path-opt`, `path-search`, `all` (input alignment, independent of `--thresh`) | `gau` |
| `path-opt`, `path-search` (GSM string: `--thresh-gsm`, `stopt.thresh`) | `gau_loose` |
| `path-opt`, `path-search` (DMF path: `--dmf-tol`, `dmf.tol`) | `tight` (0.04; not a Gaussian preset) |
| `all` (`--thresh`: single-structure optimizations and scan relaxations) | `gau` |
| `all` (`--thresh-post`: TS and post-IRC endpoint optimizations) | `baker` |

Accepted values: `gau_loose`, `gau`, `gau_tight`, `gau_vtight`, `baker`, `never`. Override per run with `--thresh <preset>` or under `opt.thresh` in YAML. The MM relaxation of microiteration uses `microiter.micro_thresh`, which follows the macro-step preset when it is not set.

```{note}
**Subcommands without `--thresh`.** `irc`, `freq`, `dft`, and `sp` do **not** expose `--thresh`:

- [`irc`](#irc-section) — convergence is governed by `irc.rms_grad_thresh`, `irc.energy_thresh`, and `irc.max_cycles`. The optimizer presets do not apply because IRC follows a predictor–corrector integrator, not a force-based minimizer.
- `freq` and `sp` — there is no optimization step, so no `--thresh`.
- `dft` — SCF convergence uses `dft.conv_tol` (default `1e-9` hartree) and `dft.max_cycle`, not the `gau`/`baker` presets. See the [`dft` section](#dft-section).
```

## Shared Sections

### `geom`

Geometry loading and coordinate handling.

```yaml
geom:
 coord_type: cart # "cart" (Cartesian), "redund" (redundant internals), "dlc" (delocalized internals), or "tric" (translation-rotation internals) for opt and tsopt; all uses cart or dlc; path-opt and path-search always use cart
 freeze_atoms: [] # 1-based frozen-atom indices
```

**Notes:**
- `freeze_atoms` from YAML is merged with the atoms given by `--freeze-atoms`
- Frozen atoms have zeroed forces; their Hessian columns are also zeroed
- In Cartesian PHVA (partial Hessian vibrational analysis), only the rigid motions of the whole system that keep the frozen atoms in place are removed; see [freq](freq.md#rigid-modes-with-frozen-boundaries)
- For `irc`, `geom.coord_type` is always `cart`, whatever YAML or the CLI sets

---

(calc)=
### `calc`

ML/MM calculator settings: input files, the ML region and its charge, the MLIP backend, the MM backend, the layers, and the Hessian.

```yaml
calc:
 # --- Input files ---
 input_pdb: null # Input PDB file path (usually set by CLI)
 real_parm7: null # Amber parm7 topology for the full (real) system
 model_pdb: null # PDB defining the ML (model) region atoms
 model_indices: null # ML atom indices used when model_pdb is omitted
 model_indices_base: 1 # 1 or 0; applies only to YAML model_indices
 model_charge: 0 # Charge of the ML (model) region; no built-in default — without -q, -l, or this key the run stops
 model_mult: 1 # Spin multiplicity of the ML (model) region
 link_mlmm: null # null: derive from parm7 bonds; list: atom pairs using input identifiers
 link_atom_method: scaled    # Link atom placement: "scaled" (g-factor) or "fixed" (1.09/1.01 Å)

 # --- MLIP backend selection ---
 backend: uma # High-level backend: uma, orb, mace, aimnet2, or dft
 compile_model: null # UMA and ORB: true enables compilation; null and false leave the model uncompiled. Analytical Hessians use uncompiled models.

 # --- UMA backend settings ---
 uma_model: uma-s-1p2p1 # uma-s-1p2p1 | uma-s-1p2p1-ft-d4rev | uma-s-1p2 | uma-m-1p1
 uma_task_name: omol # Task tag recorded in UMA batches (UMA backend only)
 uma_precision: fp32 # tf32 | fp32 | fp64 (UMA backend numerical precision; tf32 = TF32 matmul)
 uma_inference_settings: null # Optional dict overriding fairchem.core InferenceSettings fields (UMA only)
 uma_overrides: null # Optional dict passed as overrides to UMA predictor loaders

 # --- ORB backend settings ---
 orb_model: orbmol-v2  # ORB model name (ORB backend only): orbmol-v2 | orb_v3_conservative_omol
 orb_precision: float64  # ORB floating-point precision (ORB backend only; "float32-high" = TF32 matmul, also set by --precision tf32; "float32-highest" = IEEE FP32, also set by --precision fp32 or "float32")

 # --- MACE backend settings ---
 mace_model: MACE-OMOL-0 # MACE model name (MACE backend only): MACE-OMOL-0 | MACE-POLAR-1-S | MACE-POLAR-1-M | MACE-POLAR-1-L
 mace_dtype: float64      # MACE floating-point precision (MACE backend only)

 # --- AIMNet2 backend settings ---
 aimnet2_model: aimnet2   # AIMNet2 model name (AIMNet2 backend only): aimnet2 | aimnet2-2025 | aimnet2-nse | aimnet2-pd

 # --- PySCF/GPU4PySCF high-level backend ---
 dft:
  func_basis: wb97m-v/def2-svp
  engine: gpu # gpu | cpu
  lowmem: true # direct JK without a persistent DF tensor
  scf_stepwise_grid: true # coarse-grid first SCF (--scf-stepwise-grid)
  density_fit: false # enabled by --no-dft-low-memory unless set explicitly
  nprocs: auto # PySCF/OpenMP threads from scheduler/affinity
  memory: auto # host RAM limit, e.g. 64GB (not GPU VRAM)
  save_scf_checkpoint: false
  checkpoint_path: null # default when enabled, except in all: <out-dir>/_work/dft_scf/state.chk
  pyscf:
   mol: {}
   mf: {}
   grids: {}
   density_fit: {}
   with_df: {}

 # --- ML device & Hessian ---
 ml_device: auto # Device for ML inference: "cuda", "cpu", or "auto"
 ml_cuda_idx: 0 # CUDA device index for ML inference
 hessian_calc_mode: FiniteDifference # ML Hessian mode: "Analytical" or "FiniteDifference"

 # --- Optional electrostatic embedding ---
 embedcharge: false # Native MACE-POLAR, embed() of a calc_file calculator, xTB correction for other MLIPs, native PySCF for DFT
 embedcharge_cutoff: null # MM point-charge cutoff from the ML region (Å); null = every MM atom except those 1-2 bonds from the ML region
 embedcharge_reference: null # structure on which embedcharge_cutoff is measured; null = the input PDB
 embedcharge_step: 0.001 # Numerical Hessian step for the embedding correction (unused by dft)
 embedcharge_hessian: null # full or approx; null = approx for the xTB correction and MACE-POLAR, full for dft and a calc_file calculator with embed()
 xtb_cmd: xtb # xTB executable
 xtb_acc: 0.2 # xTB accuracy parameter
 xtb_workdir: tmp # xTB working directory
 xtb_keep_files: false # Keep xTB temporary files
 xtb_ncores: 4 # xTB process count

 # --- MM backend settings ---
 mm_backend: hessian_ff # MM backend: "hessian_ff" | "openmm"; Hessian method is selected by mm_fd below
 use_cmap: true         # Preserve parm7 CMAP in both REAL and MODEL MM layers
 mm_device: cpu # Device for MM calculation: "cuda" or "cpu" (hessian_ff is CPU-only)
 openmm_cpu_fp64: false # OpenMM CPU only: use double-precision Reference platform instead of single-precision CPU platform (slower; avoids CPU finite-difference Hessian precision drift)
 mm_cuda_idx: 0 # CUDA device index for MM calculation (OpenMM only)
 mm_threads: 16 # Number of threads for MM calculation
 workers: 1 # Local ML worker processes (supported backends only)
 workers_per_node: 1 # Workers per node when workers > 1 (UMA parallel predictor)
 mm_fd: null # MM Hessian method: null follows mm_backend (hessian_ff analytical, openmm finite difference); true = finite difference, false = analytical
 mm_hessian_mode: null # Explicit finite_difference/analytical mode; null follows mm_fd
 mm_fd_dir: null # Directory for the MM finite-difference logs (real.log / model.log)
 mm_fd_delta: 0.001 # Finite-difference displacement for the MM Hessian (Å)

 # --- Hessian output settings ---
 out_hess_torch: true # Return Hessian as torch.Tensor
 H_double: true # Assemble/return Hessian in float64
 symmetrize_hessian: true # Symmetrize final Hessian as 0.5*(H+H^T)
 return_partial_hessian: true # Active-block partial Hessian (CLI wrappers default to true)

 # --- Layer configuration ---
 freeze_atoms: [] # Inherited from geom.freeze_atoms
 hess_cutoff: null # Å; null = all movable MM included in Hessian (default); >0.0 = only MM within this distance of ML
 movable_cutoff: null # Å; MM atoms within this distance of ML are movable (null = use freeze_atoms)
 use_bfactor_layers: true # If true, read layer assignments from input PDB B-factors
 hess_mm_atoms: null # Explicit Hessian-target MM atom indices (1-based; overrides cutoffs)
 movable_mm_atoms: null # Explicit movable MM atom indices (1-based; overrides cutoffs)
 frozen_mm_atoms: null # Explicit frozen MM atom indices (1-based; overrides cutoffs)

 # --- Diagnostics ---
 print_timing: true # Print ML/MM Hessian timing breakdown
 print_vram: true # Print CUDA VRAM usage during Hessian
```

**Notes:**
- CLI `--model-indices` is always 1-based. YAML accepts a list or range string in
  `calc.model_indices`; set `calc.model_indices_base: 0` only for zero-based YAML data.
- `backend` selects the high-level backend: `uma` (default), `orb`, `mace`, `aimnet2`, or PySCF/GPU4PySCF `dft`.
- With `backend: dft`, `embedcharge: true` uses PySCF point charges and MM-site forces. Its Hessian is a finite difference of the PySCF forces on the ML atoms and the MM charges, so the ML–MM response is included.
- Backend-specific model keys are only relevant when the corresponding backend is selected:
  - `uma_model`, `uma_task_name` — UMA backend only
  - `orb_model`, `orb_precision` — ORB backend only
  - `mace_model`, `mace_dtype` — MACE backend only
  - `aimnet2_model` — AIMNet2 backend only
- `hessian_calc_mode: Analytical` requests the backend's analytical Hessian. UMA, ORB, MACE, AIMNet2, and DFT (without `--embedcharge`) implement this path; an incompatible installed backend version raises an error instead of silently changing methods. Runtime and memory depend on the backend and system, so compare both modes on a representative pilot. `workers > 1` cannot be combined with an analytical Hessian and raises an error.
- `mm_fd: true` uses a finite-difference MM Hessian; `false` uses the
  analytical `hessian_ff` Hessian. When it is `null` (the default),
  `hessian_ff` uses its analytical Hessian and `openmm` uses finite
  differences. `mm_hessian_mode` sets the same choice by name
  (`finite_difference` or `analytical`); when it is `null`, `mm_fd` decides.
- `use_cmap: true` (default) preserves CMAP in both REAL and MODEL MM layers when the parm7 contains it. Set `false` only for an explicit modified-force-field calculation; the opt-out removes CMAP from both layers.
- `real_parm7` is required for standalone ML/MM calculations. ML membership can come from `model_pdb`, explicit model indices, or valid B-factor layers.
- Explicit `-q` and `-m` override `model_charge` and `model_mult` from YAML for the ML region; YAML fills omitted values.
- `opt`, `tsopt`, `irc`, and `freq` use a partial Hessian by default when `calc.return_partial_hessian` is not explicitly set in YAML.
- To force full Hessian output in those commands, set `calc.return_partial_hessian: false` explicitly.

### `opt`

Shared optimizer controls used by both L-BFGS and RFO. Every key here reaches
the optimizer of the `opt` command (with or without `--microiter`) and the Hessian-based macro optimizer of `tsopt`, which
takes [`rsirfo`](#rsirfo) on top; the Dimer takes only the shared keys named in [`hessian_dimer`](#hessian_dimer). Only values
you actually changed here are forwarded, so an optimizer-specific section stays
authoritative for the keys you left alone. Two different values for the same
setting in one YAML file stop the run with an error, including a common `opt`
key and the same key of the selected optimizer section.

```yaml
opt:
 thresh: gau # Convergence preset: gau_loose, gau, gau_tight, gau_vtight, baker, never
 max_cycles: 100000 # Optimizer cycle cap
 print_every: 100 # Logging stride
 min_step_norm: 1.0e-08 # Minimum step norm for acceptance
 assert_min_step: true # Stop if steps fall below threshold
 rms_force: null # Explicit RMS force target
 rms_force_only: false # Rely only on RMS force convergence
 max_force_only: false # Rely only on max force convergence
 force_only: false # Skip displacement checks
 converge_to_geom_rms_thresh: 0.05 # RMS threshold when converging to reference geometry
 overachieve_factor: 0.0 # 0.0 = off; >0: converge when forces < thresh/factor, ignoring step (not used by baker)
 check_eigval_structure: false # Validate Hessian eigenstructure
 energy_plateau: false # Opt-in for minimizations (--stop-plateau; TS optimization: see below): stop the optimizer as stalled (optimization_status: "stalled", never converged) when the energy plateaus
 energy_plateau_thresh: 1.0e-4 # Energy range tolerance in au (~0.06 kcal/mol)
 energy_plateau_window: 50 # Number of trailing steps used for plateau detection
 line_search: true # Enable line search
 dump: false # Dump trajectory/restart data
 dump_restart: false # Dump restart checkpoints
 prefix: "" # Filename prefix
 out_dir: ./result_opt/ # Output directory
```

**Convergence Presets** (forces in Hartree/Bohr and steps in Bohr in Cartesian coordinates):

| Preset | Max Force | RMS Force | Max Step | RMS Step |
|--------|-----------|-----------|----------|----------|
| `gau_loose` | 2.5e-3 | 1.7e-3 | 1.0e-2 | 6.7e-3 |
| `gau` | 4.5e-4 | 3.0e-4 | 1.8e-3 | 1.2e-3 |
| `gau_tight` | 1.5e-5 | 1.0e-5 | 6.0e-5 | 4.0e-5 |
| `gau_vtight` | 2.0e-6 | 1.0e-6 | 6.0e-6 | 4.0e-6 |
| `baker` | 3.0e-4 | 2.0e-4 | 3.0e-4 | 2.0e-4 |

`baker` requires all four columns plus `|delta E| < 1e-6` hartree against the
previous cycle, which is stricter than the Baker criterion as stated by Bakken and
Helgaker (*J. Chem. Phys.* **117**, 9160 (2002)): `max(|force|) <= 3e-4`
**and** (`|delta E| < 1e-6` **or** `max(|step|) <= 3e-4`). We use the stricter
form because the published one can accept geometries with a remaining RMS force,
which on machine-learned surfaces end on higher-order saddle points. A step no
longer than `min_step_norm` counts as meeting the energy criterion.

For the other presets, `overachieve_factor` greater than 0 declares convergence
when both `max(force)` and `rms(force)` fall below `threshold / overachieve_factor`,
even if the step criteria are not yet met. It is `0.0` (off) by default, and
`baker` never uses it.

**Energy plateau stop (off by default for minimizations):**

`energy_plateau` is `false` by default; `--stop-plateau` on `opt` / `all` turns it
on (in `all`, for the endpoint optimizations), and `--stop-plateau-thresh` / `--stop-plateau-window` set the
two values above. When it is on, a plateau stops the optimizer with
`optimization_status: "stalled"` if the energy range `max(E) - min(E)` over the
last `energy_plateau_window` steps falls below `energy_plateau_thresh`.

It saves cycles when the MLIP force noise keeps the forces above the convergence
thresholds. A flat energy is not evidence of a stationary point, though, so the
stop of a minimization is off unless you ask for it and `max_cycles` is always the real bound on a run.

TS optimization has the stop on by default (`rsirfo.energy_plateau` and
`hessian_dimer.lbfgs.energy_plateau` are `true`; `--no-stop-plateau` turns it off),
but stops only after both force criteria (max and RMS) are met. The final Hessian
then counts the imaginary modes: with exactly one, the TS is reported as converged;
otherwise it is `stalled`.

The plateau check is skipped for chain-of-states optimizers (GSM, DMF) and for the
MM relaxation of a `--microiter` run, where stopping would leave the environment
unrelaxed. `microiter.micro_max_cycles` caps each MM relaxation, which normally
ends on convergence.

---

### `lbfgs`

L-BFGS optimizer settings (extends `opt`).

```yaml
lbfgs:
 # Inherits all opt settings, plus:
 keep_last: 7 # History size for L-BFGS buffers
 beta: 1.0 # Initial damping beta
 gamma_mult: false # Multiplicative gamma update toggle
 max_step: 0.3 # Maximum step length
 control_step: true # Control step length adaptively
 double_damp: true # Double damping safeguard
 mu_reg: null # Regularization strength
 max_mu_reg_adaptions: 10 # Cap on mu adaptations
 reject_uphill: false # Opt in to rejecting energy rises above the tolerance
 uphill_tolerance: 0.0001 # Energy-rise tolerance (Hartree)
 rejection_step_floor: 1.0e-07 # Smallest retry step
 max_rejections_at_floor: 3 # Stop after repeated rejection at the floor
```

---

### `rfo`

Rational Function Optimizer settings (extends `opt`).

```yaml
rfo:
 # Inherits all opt settings, plus:
 trust_radius: 0.10 # Trust-region radius
 trust_update: true # Enable trust-region updates
 trust_min: 0.0001 # Minimum trust radius
 trust_max: 0.10 # Maximum trust radius (tuned for ML/MM stability)
 max_energy_incr: null # Allowed energy increase per step
 reject_uphill: false # Opt in to rejecting energy rises above the tolerance
 uphill_tolerance: 0.0001 # Energy-rise tolerance (Hartree)
 rejection_trust_floor: 1.0e-07 # Smallest retry trust radius
 max_rejections_at_floor: 3 # Stop after repeated rejection at the floor
 hessian_update: ts_bfgs # Hessian update scheme: ts_bfgs, bfgs, bofill, etc.
 hessian_init: calc # Hessian initialization: calc, unit, etc.
 hessian_recalc: 500 # Rebuild Hessian every N steps
 hessian_recalc_adapt: null # Adaptive Hessian rebuild factor
 small_eigval_thresh: 1.0e-08 # Eigenvalue threshold for stability
 alpha0: 1.0 # Initial micro step
 max_micro_cycles: 50 # RS iterations per step (not ML/MM microiteration)
 rfo_overlaps: false # Enable RFO overlaps
 gediis: false # Enable GEDIIS
 gdiis: true # Enable GDIIS
 gdiis_thresh: 0.0025 # GDIIS acceptance threshold
 gediis_thresh: 0.01 # GEDIIS acceptance threshold
 gdiis_test_direction: true # Test descent direction before DIIS
 adapt_step_func: true # Adaptive step scaling
```

---

### `microiter`

Micro-iteration settings for ML/MM optimization. When `--microiter` is enabled,
the MM region is relaxed (with frozen ML atoms) between each macro-step of the
ML-region optimizer. This can substantially reduce the number of expensive
ML Hessian evaluations needed.

```yaml
microiter:
 micro_thresh: null       # Convergence preset for MM relaxation (L-BFGS); null → same as macro thresh
 micro_max_cycles: 100000 # Micro-iteration cycle cap
 quadmac: false           # Move ML and movable MM atoms together in the macro step (--quadmac)
```

**Notes:**
- Enabled via `--microiter` / `--no-microiter` CLI flag (default: on)
- Available in `opt --opt-mode hess` and every Hessian TS mode (`hess`, `rsirfo`, `rsprfo`, `trim`)
- Uses L-BFGS to minimize MM-region forces while ML atoms are frozen
- `micro_thresh` accepts the same presets as `opt.thresh` (gau_loose, gau, gau_tight, etc.); when `null` or omitted, defaults to the same threshold as the macro step
- Each MM relaxation stops once every criterion of `micro_thresh` is met. When a macro step meets its convergence criteria, the MM region is relaxed once more and the macro criteria are checked again

---

## Path Optimization Sections

### `gs`

Growing String Method settings.

```yaml
gs:
 fix_first: true # Keep first endpoint fixed
 fix_last: true # Keep last endpoint fixed
 max_nodes: 20 # Maximum string nodes (internal images)
 perp_thresh: 0.005 # Perpendicular force threshold for adding new string nodes
 reparam_check: rms # Reparameterization check metric
 reparam_every: 1 # Reparameterization stride
 reparam_every_full: 1 # Full reparameterization stride
 param: equi # Parameterization scheme
 max_micro_cycles: 10 # RS iterations per step (not ML/MM microiteration)
 reset_dlc: true # Rebuild delocalized coordinates each step
 climb: true # Enable climbing image
 climb_rms: 0.0005 # Climbing RMS threshold
 climb_lanczos: true # Lanczos refinement for climbing
 climb_lanczos_rms: 0.0005 # Lanczos RMS threshold
 climb_fixed: false # Keep climbing image fixed
 scheduler: null # Optional scheduler backend
```

`gs.param` accepts `equi` or `energy`. Energy weighting is applied only after the GSM string is fully grown and shifts node density toward high-energy regions. The equivalent CLI option is `--gsm-param`.

---

### `dmf`

Direct Max Flux settings for MEP optimization.

```yaml
dmf:
 backend: gpu # DMF backend: "gpu" (dmf.torch / CUDA) or "cpu" (dmf / NumPy)
 max_cycles: 3000 # DMF/IPOPT iteration cap
 tol: tight # IPOPT dual_inf_tol: tight (0.04) | middle (0.10) | loose (0.20) or a positive float (overridden by --dmf-tol)
 correlated: true # Correlated DMF propagation
 sequential: true # Sequential DMF execution
 fbenm_only_endpoints: false # Run FB-ENM beyond endpoints
 fbenm_options:
   delta_scale: 0.2 # FB-ENM displacement scaling
   bond_scale: 1.25 # Bond cutoff scaling
   fix_planes: true # Enforce planar constraints
 cfbenm_options:
   bond_scale: 1.25 # CFB-ENM bond cutoff scaling
   corr0_scale: 1.1 # Correlation scale for corr0
   corr1_scale: 1.5 # Correlation scale for corr1
   corr2_scale: 1.6 # Correlation scale for corr2
   eps: 0.05 # Correlation epsilon
   pivotal: true # Pivotal residue handling
   single: true # Single-atom pivots
   remove_fourmembered: true # Prune four-membered rings
 dmf_options:
   remove_rotation_and_translation: false # Keep rigid-body motions
   mass_weighted: false # Toggle mass weighting
   parallel: false # Enable parallel DMF
   eps_vel: 0.01 # Velocity tolerance
   eps_rot: 0.01 # Rotational tolerance
   beta: 10.0 # Beta parameter for DMF
   update_teval: false # Update transition evaluation
 k_fix: 300.0 # Harmonic constant for restraints
```

`dmf.tol` is the tolerance the DMF solve applies last, so it takes precedence over an `ipopt_options.dual_inf_tol` set in the same file. Set only `ipopt_options.dual_inf_tol` (and leave `dmf.tol` unset) to pin the raw IPOPT option instead. Gaussian presets such as `gau_tight` are rejected here; they belong to `--thresh` and `--thresh-gsm`.

---

### `search`

Recursive path search settings (path-search only).

```yaml
search:
 max_depth: 10 # Recursive subdivision levels allowed (0 = no subdivision)
 stitch_rmsd_thresh: 0.0001 # RMSD threshold for stitching segments
 bridge_rmsd_thresh: 0.0001 # RMSD threshold for bridging nodes
 max_nodes_segment: 20 # Max nodes per segment
 max_nodes_bridge: 5 # Max nodes per bridge
 kink_max_nodes: 3 # Max nodes for kink optimizations
 max_seq_kink: 2 # Max sequential kinks
 refine_mode: null # Refinement strategy: peak, minima, or null (auto)
```

---

### `stopt`

String optimizer settings for path-opt and path-search. Controls GrowingString
optimization (not individual node optimization).

```yaml
stopt:
 type: string           # Optimizer type label
 thresh: gau_loose      # Convergence preset for string optimization (overridden by --thresh-gsm)
 stop_in_when_full: 300 # Always set to max_cycles in path-opt/path-search
 align: false           # Alignment toggle
 scale_step: global     # Step scaling mode
 max_cycles: 300         # String-optimizer cycle cap
 dump: false            # Dump trajectory/restart data
 dump_restart: false    # Dump restart checkpoints
 reparam_thresh: 0.0    # Reparameterization threshold
 coord_diff_thresh: 0.0 # Coordinate difference threshold
 out_dir: ./result_path_opt/  # Output directory
 print_every: 10        # Logging stride
 lbfgs:
   # Same keys as lbfgs section (for single-structure optimizer)
   thresh: gau
   # max_cycles: 100000 # optional override
   #... (see lbfgs section)
```

**Notes:**
- `stopt.lbfgs` / `stopt.rfo` configure the selected single-structure
  optimizer for endpoint preoptimization, HEI±1 refinement, and kink nodes.
- The outer `stopt` keys control the GrowingString optimizer (DMF uses the `dmf` section)
- The path commands set the output directory and prefix of each of their runs themselves.

---

## TS Optimization Sections

### `hessian_dimer`

Hessian Dimer TS optimization settings (`tsopt --opt-mode grad`). If
`opt.thresh` and `hessian_dimer.thresh` are both explicit, they must match.
One explicit value is used by both; otherwise the Dimer default wins.

```yaml
hessian_dimer:
 thresh_loose: gau_loose # Loose convergence preset
 thresh: baker # Main convergence preset
 update_interval_hessian: 500 # Hessian rebuild cadence
 flatten_amp_ang: 0.1 # Flattening amplitude (Å)
 flatten_max_iter: 50 # Cap used when flattening is enabled (--flatten or this key); tsopt runs no flattening by default
 flatten_sep_cutoff: 0.0 # Minimum distance between representative atoms
 flatten_k: 10 # Representative atoms sampled per mode
 flatten_loop_bofill: false # Bofill update for flatten displacements
 flatten_line_search: true # Extend each flatten displacement while the energy falls (RS-P-RFO, RS-I-RFO, TRIM)
 flatten_line_search_max_amp_ang: 0.5 # Longest extended displacement (Å)
 partial_hessian_flatten: true # Use partial Hessian for imaginary mode detection
 ml_only_hessian_dimer: false # Use only ML-region atoms for Dimer rotation
 mem: 100000 # Memory limit for solver
 device: auto # Device selection for eigensolver
 root: 0 # Targeted TS root index
 dimer:
   length: 0.0189 # Dimer separation (Bohr)
   rotation_max_cycles: 15 # Max rotation iterations
   rotation_method: fourier # Rotation optimizer method
   rotation_thresh: 0.0001 # Rotation convergence threshold
   rotation_tol: 1 # Rotation tolerance factor
   rotation_max_element: 0.001 # Max rotation matrix element
   rotation_interpolate: true # Interpolate rotation steps
   rotation_disable: false # Disable rotations entirely
   rotation_disable_pos_curv: true # Disable when positive curvature detected
   rotation_remove_trans: true # Remove the selected rigid-null components
   trans_force_f_perp: true # Project forces perpendicular to translation
   bonds: null # Bond list for constraints
   N_hessian: null # Hessian size override
   bias_rotation: false # Bias rotational search
   bias_translation: false # Bias translational search
   bias_gaussian_dot: 0.1 # Gaussian bias dot product
   seed: null # RNG seed for rotations
   write_orientations: false # Write Dimer directions at each force evaluation
   forward_hessian: true # Propagate Hessian forward
 lbfgs:
   # Same keys as lbfgs section
   thresh: baker
   line_search: false # Required: Dimer effective force is not energy-conjugate
```

**Notes:**
- Without `--flatten`, `tsopt` runs no flattening iterations unless the YAML enables them. When flattening is enabled, `flatten_max_iter` sets its cap (default 50).
- In `tsopt` and `all`, `--flatten` enables the flattening loop with the default `flatten_max_iter`, and `--no-flatten` sets `flatten_max_iter` to 0. An explicit YAML value for `flatten_max_iter` takes precedence when provided alongside `--flatten`.
- Inner L-BFGS settings live under `hessian_dimer.lbfgs`, not the top-level `lbfgs` section. Shared `print_every` and `energy_plateau*` values follow the conflict rule above. `line_search` is fixed to `false`; `true` is rejected because Dimer's effective force is not the gradient of the reported physical energy. `max_cycles` is not configurable because each segment receives the cycles remaining from `opt.max_cycles`.

---

### `rsirfo`

Shared Hessian TS optimization settings. They apply to the default RS-P-RFO
(`tsopt --opt-mode hess` / `rsprfo`) and to explicit `rsirfo` or `trim` modes.

```yaml
rsirfo:
 thresh: baker # Hessian TS convergence preset
 max_cycles: 100000 # Cycle cap shared with opt.max_cycles
 print_every: 100 # Logging stride
 min_step_norm: 1.0e-08 # Minimum accepted step norm
 assert_min_step: true # Stop if steps fall below threshold
 roots: [0] # One target root; empty or multi-root lists are rejected
 hessian_ref: null # Reference Hessian
 rx_modes: null # Reaction-mode definitions
 prim_coord: null # Primary coordinates to monitor
 rx_coords: null # Reaction coordinates to monitor
 hessian_update: bofill # Hessian update scheme
 hessian_init: calc # Hessian initialization
 hessian_recalc_reset: true # Reset recalc counter after exact Hessian
 max_micro_cycles: 50 # RS iterations per step (not ML/MM microiteration)
 augment_bonds: false # Augment reaction path based on bond analysis
 min_line_search: false # Always false: RS-P-RFO does not use line searches
 max_line_search: false # Always false: RS-P-RFO does not use line searches
 assert_neg_eigval: false # Require negative eigenvalue at convergence
 track_mode_by_overlap: false # mlmm-specific: track the target mode by overlap
 trust_radius: 0.10 # Trust region radius
 trust_update: true # Trust region update
 trust_min: 0.0001 # Minimum trust radius
 trust_max: 0.10 # Maximum trust radius (tuned for ML/MM stability)
 hessian_recalc: 500 # Hessian rebuild cadence
 small_eigval_thresh: 1.0e-08 # Eigenvalue threshold for stability
 out_dir: ./result_tsopt/ # Output directory
```

RS-P-RFO does not use line searches: an explicit `true` for `min_line_search`
or `max_line_search` prints a warning and falls back to `false`.

Settings duplicated in `opt` and `rsirfo` must match when both are explicit.
One explicit value is used by both; otherwise the `rsirfo` default wins.

---

## IRC Section

(irc-section)=
### `irc` (section)

IRC integration settings.

```yaml
irc:
 step_length: 0.1 # Integration step length
 never_stop: false # Ignore physical endpoint criteria and trace to max_cycles
 max_cycles: 125 # IRC-step cap
 forward: true # Propagate in forward direction
 backward: true # Propagate in backward direction
 root: 0 # Normal-mode root index
 hessian_init: calc # Hessian initialization source
 hessian_update: bofill # Hessian update scheme
 hessian_recalc: null # Hessian rebuild cadence
 displ: energy # Displacement construction method
 displ_energy: 0.001 # Energy-based displacement scaling
 displ_length: 0.1 # Length-based displacement fallback
 rms_grad_thresh: 0.001 # RMS gradient convergence threshold; the largest component must be within 3x this value
 hard_rms_grad_thresh: null # Hard RMS gradient stop
 energy_thresh: 0.000001 # Energy change threshold
 energy_increase_thresh: 0.0   # Stop on any one-step rise in ordinary mode
 imag_below: 0.0 # Imaginary frequency cutoff
 force_inflection: true # Enforce inflection detection
 check_bonds: false # Check bonds during propagation
 out_dir: ./result_irc/ # Output directory
 prefix: "" # Filename prefix
 dump_fn: irc_data.h5 # Checkpoint filename without directory components
 dump_every: null # Disabled by default; set a positive dump stride to opt in
 max_pred_steps: 500 # Maximum predictor steps (positive integer)
 loose_cycles: 3 # Loose cycles before tightening
 corr_func: mbs # EulerPC corrector function
```

---

## Vibrational Analysis Sections

(freq-section)=
### `freq` (section)

Vibrational frequency analysis settings.

```yaml
freq:
 active_dof_mode: partial # Active-atom selection: "all" | "ml-only" | "partial" | "unfrozen"
 zero_cutoff_cm: 5.0 # Imaginary modes satisfy nu < -zero_cutoff_cm
 amplitude_ang: 0.8 # Displacement amplitude for modes (Å)
 n_frames: 20 # Number of frames per mode trajectory
 max_write: 10 # Maximum number of modes to write
 sort: value # Sort order: "value" or "abs"
 out_dir: ./result_freq/ # Output directory
```

`freq.zero_cutoff_cm` is shared by standalone `freq`, `opt` flattening, Dimer,
and Hessian-family TS optimization. `hessian_dimer.neg_freq_thresh_cm` and
`rsirfo.saddle_imaginary_threshold_cm` are other names for the same cutoff;
two different values stop the run with an error.

The default classifies ν < −5.00 cm⁻¹ as imaginary. n_imag gives the saddle order, and `n_negative_modes` counts every negative frequency. `n_negative_modes` does not change optimizer convergence. The output keeps every signed physical mode. Thermochemistry uses every positive mode and the absolute value of the negative modes from −`zero_cutoff_cm` to 0.

**Notes:**
- `active_dof_mode` selects which atoms participate in the vibrational analysis. `all` uses every atom; `ml-only` restricts to ML-region atoms; `partial` (default) uses ML + Movable-MM atoms; `unfrozen` uses every non-frozen atom. The CLI flag `--active-dof-mode` overrides the YAML value when explicitly passed.

---

### `thermo`

Thermochemistry settings.

```yaml
thermo:
 temperature: 298.15 # Thermochemistry temperature (K)
 pressure_atm: 1.0 # Thermochemistry pressure (atm)
 symmetry_number: null # Auto-detect; a positive integer is an advanced override
 dump: false # Write thermoanalysis.yaml
```

---

## Single-Point Section

### `sp` (section)

Single-point settings. Read only by `mlmm sp`.

```yaml
sp:
 hess: false # Also compute the active-coordinate ONIOM Hessian block
 hessian_calc_mode: FiniteDifference # "FiniteDifference" | "Analytical"
 out_dir: ./result_sp/ # Output directory
```

**Notes:**
- `--hess`, `--hessian-calc-mode`, and `-o/--out-dir` override these when passed explicitly.

---

## DFT Section

(dft-section)=
### `dft` (section)

DFT calculation settings.

```yaml
dft:
 func_basis: wb97m-v/def2-svp # Combined "FUNC/BASIS" string
 conv_tol: 1.0e-09 # SCF convergence tolerance (Hartree)
 max_cycle: 100 # SCF iteration cap
 grid_level: 3 # PySCF grid level
 engine: gpu # Compute engine: "gpu" (gpu4pyscf) or "cpu" (pyscf); CLI --dft-engine takes precedence
 ecp: null # ECP name; null uses the ECP associated with the basis set
 lowmem: true # Low-memory direct JK; false enables density fitting
 scf_stepwise_grid: true # Coarse-grid first SCF stage (--scf-stepwise-grid)
 nprocs: auto # PySCF/OpenMP threads from scheduler/affinity
 memory: auto # Host RAM limit, e.g. 64GB (not GPU VRAM)
 verbose: 0 # PySCF verbosity level; CLI -v 2/3 raises runtime PySCF verbosity to >=4
 out_dir: ./result_dft/ # Output directory
```

**Notes:**
- `engine`: `gpu` runs through gpu4pyscf, and closed-shell runs with `lowmem: true` use `rks_lowmem.RKS`; `cpu` uses standard PySCF RKS/UKS.
- `ecp`: When `null`, uses the ECP associated with the basis set for the elements it covers, and stops if PySCF has none. Set explicitly to override.

---

## Scan Sections

### `bias`

Harmonic bias settings for scans.

```yaml
bias:
 k: 300.0 # Harmonic bias strength (eV/Å² for distances; eV/rad² for angles and dihedrals)
```

---

### `bond`

Covalent-radius bond-change detection.

```yaml
bond:
 device: auto # Compute device for pairwise distance evaluation
 bond_factor: 1.2 # Covalent-radius scaling for cutoff
 margin_fraction: 0.05 # Fractional tolerance for comparisons
 delta_fraction: 0.05 # Minimum relative change to flag bond formation/breaking
 metal_delta_fraction: 0.40 # Minimum relative change for pairs that contain a metal atom
```

---

## Example: Complete Configuration File

```yaml
# mlmm configuration example

geom:
 coord_type: cart
 freeze_atoms: []

calc:
 model_charge: 0
 model_mult: 1
 backend: uma                  # High-level backend: "uma", "orb", "mace", "aimnet2", or "dft"
 uma_model: uma-s-1p2p1        # uma-s-1p2p1 | uma-s-1p2p1-ft-d4rev | uma-s-1p2 | uma-m-1p1
 ml_device: auto
 hessian_calc_mode: Analytical   # Compare with FiniteDifference on a pilot
 mm_device: cpu
 use_bfactor_layers: true # Read layers from PDB B-factors

gs:
 max_nodes: 20
 climb: true
 climb_lanczos: true

opt:
 # thresh: gau # optional override (also overrides tsopt's baker default when set)
 max_cycles: 100000 # optimizer cycle cap
 dump: false
 out_dir: ./result_all/

stopt:
 thresh: gau_loose
 max_cycles: 300 # string-optimizer cycle cap
 lbfgs:
   thresh: gau
   # max_cycles: 100000 # optional override

bond:
 bond_factor: 1.2
 delta_fraction: 0.05

search:
 max_depth: 10
 max_nodes_segment: 20

freq:
 max_write: 10
 amplitude_ang: 0.8

thermo:
 temperature: 298.15
 pressure_atm: 1.0
 symmetry_number: null

dft:
 func_basis: wb97m-v/def2-svp
 grid_level: 3
```

## Notes

- `calc:` and `mlmm:` are both accepted as the name of the calculator section. If both are present, their keys are merged; the same key with two different values stops the run with an error.
- `opt.lbfgs` and `opt.rfo` are other names for `lbfgs` and `rfo`, and `freq.thermo` is another name for `thermo`, which `all --thermo` also reads.
- `mlmm all` consumes only the sections for its selected active stages.
- `--show-config` (not on `scan`, `scan2d`, or `scan3d`) prints the loaded YAML file and its top-level keys, and the run then continues; `sp` prints its merged settings and exits without calculating.

## See Also

- [all](all.md) — End-to-end workflow
- [opt](opt.md) — Single-structure optimization
- [tsopt](tsopt.md) — Transition state optimization
- [path-search](path-search.md) — Recursive MEP search
- [freq](freq.md) — Vibrational analysis
- [dft](dft.md) — DFT calculations
- [ML/MM Calculator](mlmm-calc.md) — ML/MM layers, link atoms, and the ONIOM energy
- [Backends](backends.md) — MLIP backend details
- [Troubleshooting](troubleshooting.md) — What to do when a run fails
