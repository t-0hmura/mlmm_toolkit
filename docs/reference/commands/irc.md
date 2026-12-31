# `mlmm irc`

```text
Usage: mlmm irc [OPTIONS]

  Run an IRC calculation with EulerPC. Settings without a CLI option come from
  YAML.

Options:
  -v, --verbose LEVEL             Console verbosity 0-3 (default 2). 0=silent;
                                  1=milestones only; 2=+optimizer cycle tables,
                                  per-stage timing, VRAM, output paths;
                                  3=everything (full config blocks, per-file
                                  paths, DEBUG logging).  [0<=x<=3]
  --help-advanced                 Show all options (including advanced settings)
                                  and exit.
  -i, --input FILE                Input structure file (.pdb, .cif, .mmcif, or
                                  .xyz with --ref-pdb).  [required]
  --parm7, --parm FILE            Amber parm7 topology for the whole enzyme (MM
                                  region). If omitted, must be provided in YAML
                                  as calc.real_parm7.
  --model-pdb FILE                PDB or mmCIF selection of ML-region atoms,
                                  without link H. --detect-layer still reads
                                  valid movable/frozen MM B-factors.
  --model-indices TEXT            Comma-separated atom indices for the ML region
                                  (ranges allowed like 1-5). Used when --model-
                                  pdb is omitted.
  -q, --charge INTEGER            Net charge of the ML region/model system;
                                  overrides calc.model_charge from YAML.
                                  Required unless --ligand-charge or YAML
                                  calc.model_charge gives it.
  -l, --ligand-charge TEXT        Total charge for unknown ligand residues or a
                                  per-resname mapping (e.g., GPP:-3,SAM:1), used
                                  to derive the ML-region charge when -q is
                                  omitted (requires PDB/mmCIF input or --ref-
                                  pdb).
  -m, --multiplicity INTEGER RANGE
                                  Spin multiplicity (2S+1); overrides
                                  calc.model_mult from YAML.  [default: (1);
                                  x>=1]
  --max-cycles INTEGER RANGE      Maximum number of IRC steps.  [default: (125);
                                  x>=1]
  --step-size FLOAT               Step length in Bohr (unweighted Cartesian
                                  coordinates); overrides irc.step_length from
                                  YAML.  [default: (0.10)]
  --root INTEGER                  Imaginary mode index used for the initial
                                  displacement; overrides irc.root from YAML.
                                  [default: (0)]
  --forward / --no-forward        Run the forward IRC; overrides irc.forward
                                  from YAML.  [default: (forward)]
  --backward / --no-backward      Run the backward IRC; overrides irc.backward
                                  from YAML.  [default: (backward)]
  --never-stop / --no-never-stop  Ignore RMS-gradient, hard-gradient, energy-
                                  rise, and energy-change stops and trace until
                                  max-cycles. Numerical/integration failures and
                                  external interruption still stop the run;
                                  default off.  [default: (no-never-stop)]
  -o, --out-dir TEXT              Output directory; overrides irc.out_dir from
                                  YAML.  [default: ./result_irc/]
  --hessian-calc-mode [analytical|finitedifference]
                                  How the backend computes the Hessian.
                                  [default: (FiniteDifference)]
  --config FILE                   Base YAML configuration file applied before
                                  explicit CLI options.
  --show-config / --no-show-config
                                  Print the loaded YAML file and its top-level
                                  keys, then continue.  [default: no-show-
                                  config]
  --dry-run / --no-dry-run        Validate options and inputs without running
                                  IRC.  [default: no-dry-run]
  --ref-pdb FILE                  Reference PDB/mmCIF topology to use when
                                  --input is XYZ (keeps XYZ coordinates).
  --convert-files / --no-convert-files
                                  Convert XYZ/TRJ outputs into PDB companions
                                  based on the input format.  [default: convert-
                                  files]
  -b, --backend [uma|orb|mace|aimnet2|dft]
                                  High-level backend for the ONIOM model region.
                                  [default: (uma)]
  --embedcharge / --no-embedcharge
                                  Enable electrostatic embedding: native MACE-
                                  POLAR, xTB correction for other MLIPs, or
                                  native PySCF point charges for dft.  [default:
                                  no-embedcharge]
  --embedcharge-cutoff FLOAT      Distance cutoff (Å) from the ML region for the
                                  embedded MM point charges, measured on the -i
                                  PDB (or the --ref-pdb structure when given) so
                                  that all states share one point-charge set. A
                                  cutoff lowers the cost, but the default (none:
                                  every MM atom except those one or two bonds
                                  from the ML region) is the correct
                                  electrostatic embedding and is recommended.
                                  [default: (none)]
  --link-atom-method [scaled|fixed]
                                  Link-atom position mode: scaled (g-factor) or
                                  fixed (1.09/1.01 Å).  [default: (scaled)]
  --mm-backend [hessian_ff|openmm]
                                  MM backend: 'hessian_ff' (the MM engine
                                  bundled with mlmm-toolkit; default) or
                                  'openmm'. hessian_ff computes the MM Hessian
                                  analytically; openmm uses finite differences.
                                  [default: (hessian_ff)]
  --openmm-cpu-fp64 / --no-openmm-cpu-fp64
                                  When using '--mm-backend openmm' on CPU,
                                  switch to OpenMM's double-precision Reference
                                  platform instead of the single-precision CPU
                                  platform.  [default: (no-openmm-cpu-fp64)]
  --cmap / --no-cmap              Preserve CMAP terms in both real and model MM
                                  layers when present in parm7.  [default:
                                  (cmap)]
  --hess-device [auto|cuda|cpu]   Device for initial Hessian storage and IRC
                                  operations (auto/cuda/cpu). Use 'cpu' for
                                  large unfrozen systems to avoid VRAM limits.
                                  Applies when irc.hessian_init is calc (the
                                  default).  [default: auto]
  --read-hess FILE                Start from the Hessian in this .npy file (e.g.
                                  from freq or tsopt --dump-hess): the Cartesian
                                  Hessian of the input geometry in
                                  Hartree/bohr^2, for all atoms or only the
                                  atoms in the Hessian calculation. The file
                                  takes priority over a Hessian from an earlier
                                  stage and fresh computation.  [default:
                                  (None)]
  --freeze-atoms TEXT             Comma-separated 1-based atom indices to freeze
                                  (e.g., '1,3,5').
  --out-json / --no-out-json      Write result.json to the output directory.
                                  [default: no-out-json]
  --detect-layer / --no-detect-layer
                                  Automatically detect ML/MM layers from input
                                  PDB B-factors (ML=0, MovableMM=10,
                                  FrozenMM=20) when explicit ML membership is
                                  absent. With explicit membership, retain valid
                                  movable/frozen MM B-factor layers.  [default:
                                  detect-layer]
  --precision [tf32|fp32|fp64]    MLIP backend precision: tf32, fp32 (IEEE) or
                                  fp64. tf32 uses TF32 matmul for speed (uma,
                                  orb only); avoid it for Hessians. aimnet2:
                                  fp32 only.  [default: (per backend: uma fp32;
                                  orb, mace fp64)]
  --compile / --no-compile        Compile the UMA or ORB model with
                                  torch.compile. The first call is slower.
                                  Analytical Hessians use an uncompiled model.
                                  [default: (off)]
  --uma-workers, --workers INTEGER
                                  MLIP predictor workers (UMA). >1 uses a
                                  parallel predictor (needs fairchem-core[ray]);
                                  combining it with an analytical Hessian is an
                                  error. Default 1.  [default: (1)]
  --uma-workers-per-node, --workers-per-node INTEGER
                                  Workers per node when the parallel MLIP
                                  predictor is used (--workers > 1).  [default:
                                  (1)]
  --backend-model TEXT            Model variant for the selected --backend (e.g.
                                  uma-s-1p2p1 / uma-s-1p2p1-ft-d4rev / uma-m-1p1
                                  for uma, orbmol-v2 / orb_v3_conservative_omol
                                  for orb, MACE-OMOL-0 / MACE-POLAR-1-M for
                                  mace, aimnet2 / aimnet2-nse for aimnet2).
                                  [default: (the selected backend's own model)]
  --embedcharge-hessian [full|approx]
                                  Finite-difference Hessian with --embedcharge.
                                  'full' displaces the ML atoms and the MM
                                  charges. 'approx' displaces only the ML atoms:
                                  the MM-MM part leaves out how the ML region
                                  responds to a moving MM charge, and the cost
                                  does not grow with the number of MM atoms. DFT
                                  and a --calc-file calculator with embed()
                                  support only 'full'. With MACE-POLAR,
                                  --hessian-calc-mode Analytical replaces both.
                                  [default: (approx; full with DFT and a --calc-
                                  file calculator with embed())]
  --calc-file FILE                Python file exposing get_calculator(...) -> an
                                  ASE Calculator for the ML region (overrides
                                  --backend). Works with GFN-xTB, DFTB+ or any
                                  ASE engine. See --calc-file-func-name.
  --calc-factory, --calc-file-func-name TEXT
                                  Name of the callable in --calc-file that
                                  returns an ASE Calculator (or a module-level
                                  Calculator instance).  [default:
                                  (get_calculator)]
  --deterministic / --no-deterministic
                                  Make repeated runs on the same software
                                  versions and hardware give identical results
                                  (PyTorch deterministic algorithms; antechamber
                                  ligand charges are not covered, so reuse one
                                  parm7). Slower; raises an error on unsupported
                                  ops; custom calculators (--calc-file) and
                                  AIMNet2 are not supported: the run stops.
                                  [default: no-deterministic]
  --allow-charge-mult-mismatch    Skip the ML-region charge/multiplicity
                                  electron-parity check (logs that it was
                                  skipped). An open-shell ML region needs a
                                  matching multiplicity; use this only for an
                                  intentional nonstandard input such as a
                                  covalently-cut region.
  --irc-pos-def / --no-irc-pos-def
                                  Require pos-def Hessian at IRC convergence
                                  (blocks shoulder false-convergence).
                                  [default: (no-irc-pos-def (gradient-only
                                  criterion))]
  --func-basis TEXT               High-level method as FUNCTIONAL/BASIS;
                                  HF/BASIS is accepted.  [default:
                                  (wb97m-v/def2-svp)]
  --dft-engine, --engine [gpu|cpu]
                                  PySCF execution engine used by --backend dft.
                                  [default: (gpu)]
  --save-scf-checkpoint / --no-save-scf-checkpoint
                                  Save a structure-bound PySCF checkpoint.
                                  [default: (disabled)]
  --scf-checkpoint FILE           Load/save the optional structure-bound PySCF
                                  checkpoint.
  --dft-low-memory, --lowmem / --no-dft-low-memory, --no-lowmem
                                  Use GPU4PySCF rks_lowmem for closed-shell GPU
                                  DFT; open-shell GPU and CPU use standard
                                  direct JK. --no-lowmem enables density
                                  fitting.  [default: (lowmem)]
  --scf-stepwise-grid / --no-scf-stepwise-grid
                                  Converge the first SCF on a coarse grid, then
                                  on the final grid (later SCFs reuse the
                                  previous density as usual).  [default:
                                  (enabled)]
  --dft-nprocs INTEGER RANGE      PySCF/OpenMP CPU threads; GPU count is
                                  unaffected.  [default: (auto); x>=1]
  --dft-memory, --dft-mem TEXT    PySCF host RAM limit (for example 64GB or
                                  120000MB).  [default: (auto)]
  --plot / --no-plot              Write workflow plots. Use --no-plot to skip
                                  figures.  [default: plot]
  -h, --help                      Show this message and exit.
```
