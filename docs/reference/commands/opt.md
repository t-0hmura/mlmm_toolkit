# `mlmm opt`

```text
Usage: mlmm opt [OPTIONS]

  ML/MM geometry optimization with L-BFGS or RFO.

Options:
  -v, --verbose LEVEL             Console verbosity 0-3 (default 2). 0=silent;
                                  1=milestones only; 2=+optimizer cycle tables,
                                  per-stage timing, VRAM, output paths;
                                  3=everything (full config blocks, per-file
                                  paths, DEBUG logging).  [0<=x<=3]
  --help-advanced                 Show all options (including advanced settings)
                                  and exit.
  -i, --input FILE                Input structure file (PDB/mmCIF, or XYZ). XYZ
                                  provides higher coordinate precision. If XYZ,
                                  use --ref-pdb to specify PDB topology for atom
                                  ordering and output conversion.  [required]
  --ref-pdb FILE                  Reference PDB topology when input is XYZ. XYZ
                                  coordinates are used (higher precision) while
                                  PDB provides atom ordering and residue
                                  information for output conversion.
  --parm7, --parm FILE            Amber parm7 topology covering the whole enzyme
                                  complex.  [required]
  --model-pdb FILE                PDB or mmCIF selection of ML-region atoms,
                                  without link H. --detect-layer still reads
                                  valid movable/frozen MM B-factors.
  --model-indices TEXT            Comma-separated atom indices for the ML region
                                  (ranges allowed like 1-5). Used when --model-
                                  pdb is omitted.
  --freeze-atoms TEXT             Comma-separated 1-based atom indices to freeze
                                  (e.g., '1,3,5').
  --hessian-cutoff, --hess-cutoff FLOAT
                                  Distance cutoff (Å) from ML region for MM
                                  atoms to include in Hessian calculation.
                                  Applied to movable MM atoms and can be
                                  combined with --detect-layer.  [default: (all
                                  movable MM atoms)]
  --movable-cutoff FLOAT          Distance cutoff (Å) from ML region for movable
                                  MM atoms. MM atoms beyond this are frozen.
                                  Providing --movable-cutoff disables --detect-
                                  layer and uses distance-based layer
                                  assignment.  [default: (use freeze_atoms)]
  --distance-restraint, --dist-freeze TEXT
                                  Distance restraints: inline Python literal
                                  (e.g. '[(1,5,1.4)]') or a YAML/JSON spec file
                                  path. Format: (i,j,target_Å) triples. Target
                                  may be omitted to freeze at the current
                                  distance: (i,j).
  --one-based / --zero-based      Interpret --distance-restraint indices as
                                  1-based or 0-based.  [default: one-based]
  --restraint-k, --bias-k FLOAT   Harmonic restraint strength k [eV/Å^2] for
                                  --distance-restraint.  [default: (300.0)]
  --max-cycles INTEGER RANGE      Maximum number of optimization cycles.
                                  [default: (100000); x>=1]
  --dump / --no-dump              Write optimization trajectories
                                  ('optimization_trj.xyz' and
                                  'optimization_all_trj.xyz').  [default: no-
                                  dump]
  -o, --out-dir TEXT              Output directory.  [default: ./result_opt/]
  --thresh [gau_loose|gau|gau_tight|gau_vtight|baker|never]
                                  Convergence preset.  [default: (gau)]
  --opt-mode [grad|hess|lbfgs|rfo]
                                  Optimization mode: grad/lbfgs or hess/rfo.
                                  [default: grad]
  --microiter / --no-microiter    Alternate one RFO step with MM L-BFGS
                                  relaxation. Used in hess mode without
                                  embedding.  [default: microiter]
  --quadmac / --no-quadmac        With --microiter, move the ML and movable MM
                                  atoms together in each macro step, with
                                  analytical MM Hessian blocks (QuadMac). Can
                                  remove leftover imaginary modes that involve
                                  the MM atoms.  [default: (no-quadmac)]
  --hess-device [auto|cuda|cpu]   Device for Hessian storage and matrix
                                  operations in RFO and --flatten. Does not
                                  change the calculator device.  [default: auto]
  --flatten / --no-flatten        Enable/disable imaginary-mode flatten loop
                                  after optimization.  [default: no-flatten]
  --reject-uphill / --no-reject-uphill
                                  Reject uphill RFO steps in hess mode
                                  (tolerance: 1e-4 Hartree) and shrink the trust
                                  radius; after repeated rejections at the
                                  smallest radius, keep the lower-energy
                                  geometry and stop after one convergence check.
                                  Ignored in grad/lbfgs mode.  [default: no-
                                  reject-uphill]
  --config FILE                   Base YAML configuration file applied before
                                  explicit CLI options.
  --show-config / --no-show-config
                                  Print the loaded YAML file and its top-level
                                  keys, then continue.  [default: no-show-
                                  config]
  --dry-run / --no-dry-run        Validate options and inputs without running
                                  optimization.  [default: no-dry-run]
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
  --mm-only / --no-mm-only        Skip the MLIP component entirely and minimize
                                  using only the MM force field on the full
                                  system. Layers (movable/frozen) are still
                                  honored via B-factor encoding or --movable-
                                  cutoff. Only --opt-mode grad (L-BFGS) is
                                  supported in this mode; microiteration is
                                  automatically disabled.  [default: no-mm-only]
  --cmap / --no-cmap              Preserve CMAP terms in both real and model MM
                                  layers when present in parm7.  [default:
                                  (cmap)]
  --out-json / --no-out-json      Write result.json to the output directory.
                                  [default: no-out-json]
  --detect-layer / --no-detect-layer
                                  Automatically detect ML/MM layers from input
                                  PDB B-factors (ML=0, MovableMM=10,
                                  FrozenMM=20) when explicit ML membership is
                                  absent. With explicit membership, retain valid
                                  movable/frozen MM B-factor layers.  [default:
                                  detect-layer]
  -q, --charge INTEGER            ML region charge. Required unless --ligand-
                                  charge or YAML calc.model_charge gives it.
  -l, --ligand-charge TEXT        Total charge for unknown ligand residues or a
                                  per-resname mapping (e.g., GPP:-3,SAM:1), used
                                  to derive the ML-region charge when -q is
                                  omitted (requires PDB/mmCIF input or --ref-
                                  pdb).
  -m, --multiplicity INTEGER RANGE
                                  Spin multiplicity (2S+1) for the ML region.
                                  [default: (1); x>=1]
  --coord-type [cart|redund|dlc|tric]
                                  Optimization coordinate system.  [default:
                                  (cart)]
  --print-every INTEGER RANGE     Print optimizer status every N cycles.
                                  [default: (100); x>=1]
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
  --stop-plateau / --no-stop-plateau
                                  Stop when the energy stops changing while the
                                  convergence criteria are still unmet, and
                                  report the run as stalled. It never signals
                                  convergence. Intermediate MM relaxations use
                                  the maximum and RMS force criteria. The final
                                  MM relaxation uses the full convergence
                                  criteria.  [default: no-stop-plateau]
  --stop-plateau-thresh FLOAT     Energy range (hartree) below which --stop-
                                  plateau treats the window as flat.  [default:
                                  (1e-4)]
  --stop-plateau-window INTEGER   Number of consecutive cycles --stop-plateau
                                  inspects.  [default: (50)]
  -h, --help                      Show this message and exit.
```
