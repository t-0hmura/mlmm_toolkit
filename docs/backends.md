# MLIP Backends

This page explains how to choose the backend that computes the ML region and
lists, for each backend, the install command, model names, precision,
reproducibility settings, and Hessian evaluation mode. The default backend is
**UMA** (Meta's Universal Models for Atoms); `-b/--backend` also selects
**ORB**, **MACE**, and **AIMNet2**. All four are machine-learning interatomic
potentials (MLIPs). Whichever backend you choose, the MM region is computed
from the Amber topology (`--parm7`) and the two are combined by ONIOM.

## Per-backend characteristics

Select a backend with `-b/--backend` on any ML/MM calculation command, or set
`calc.backend` in YAML:

```bash
# UMA (default)
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0

# ORB
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b orb

# MACE
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b mace

# AIMNet2
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b aimnet2
```

| backend | install | model identifier | `--precision` |
|---------|---------|------------------|------------------|
| `uma` | `pip install mlmm-toolkit` (`fairchem-core` is a core dependency) + [Hugging Face login](installation.md) or {ref}`shared weights <backends-shared-model-dir>` | `uma-s-1p2p1` (default) / `uma-s-1p2p1-ft-d4rev` / `uma-s-1p2` / `uma-m-1p1` | `tf32` / `fp32` / `fp64` |
| `orb` | separate Python 3.12 env: `pip uninstall fairchem-core && pip install orb-models` (UMA stays in the main env) | `orbmol-v2` (default) / `orb_v3_conservative_omol` (conservative models only, which take the forces from the energy gradient) | `tf32` / `fp32` / `fp64` |
| `mace` | dedicated env: `pip uninstall fairchem-core && pip install mace-torch` (UMA does not run in this env) | `MACE-OMOL-0` (default) / `MACE-POLAR-1-S` / `-M` / `-L` | `fp32` / `fp64` |
| `aimnet2` | `pip install "mlmm-toolkit[aimnet]"` | `aimnet2` (default) / `aimnet2-2025` / `aimnet2-nse` / `aimnet2-pd` | `fp32` only |

`--backend-model NAME` overrides the model variant for the selected `--backend`
(e.g. `--backend uma --backend-model uma-m-1p1`). `-b dft` computes the ML region with
[DFT](#dftmm-backend), and `--calc-file` plugs in
{ref}`any ASE calculator <backends-custom-calculator>`.

Notes on the models in the table:

- `uma-s-1p2p1-ft-d4rev`: UMA-S-1.2.1 fine-tuned at ωB97M-D4rev on about 4M
  OMol25 structures. Dispersion is included, so do not add a dispersion
  correction; it has the `omol` task only, ships no isolated-atom reference
  energies, and needs fairchem-core >= 2.24.
- `orbmol-v2` (the default, OrbMol-v2): a conservative model that takes the
  total charge and spin multiplicity, adds learnable per-atom charges with a
  long-range Coulomb term, and was trained on OMol25 and OPoly26 at
  ωB97M-V/def2-TZVPD. `--backend-model orb_v3_conservative_omol` selects
  OrbMol-v1.
- `MACE-POLAR-1-S` / `-M` / `-L`: trained on OMol25 at ωB97M-V, with long-range
  electrostatics from learned charge and spin densities, for any total charge
  and spin. They need
  `pip install 'mace-torch[polar]>=0.3.17'`, which installs graph-longrange 0.4.4 or later.
- AIMNet2: `aimnet2` (the default, wB97M-D3), `aimnet2-2025` (improved B97-3c),
  and `aimnet2-pd` (B97-3c with CPCM(THF) solvation built into the model;
  covers Pd) are closed-shell only. `aimnet2-nse` (wB97M-D3) handles
  open-shell systems; set the multiplicity with `-m`.

The run prints the backend and model it loads, for example
`[backend] Preparing MLIP model (UMA / UMA-S-1.2.1 (OMol))...`, and the
[JSON output](json-output.md#common-envelope) records them as `mlip_backend`,
`mlip_model`, and `mlip_precision`.

(backends-shared-model-dir)=
### Weights in a shared directory (`MLMM_MODEL_DIR`)

Each backend downloads its weights to the user's cache on first use, and UMA
needs a Hugging Face login for that. When the weights are already in a shared
directory, set `MLMM_MODEL_DIR` to it; every user then loads them from there,
with no download and no login:

```bash
export MLMM_MODEL_DIR=/shared/mlip-weights
```

For a model of backend `uma`, `orb`, `mace` or `aimnet2`, mlmm looks for
`$MLMM_MODEL_DIR/<backend>/<file>` and then `$MLMM_MODEL_DIR/<file>`, where
`<file>` is the name the backend downloads (the end of its download URL).
`MLMM_MODEL_DIR` may list several directories separated by `:`; the first one
that has the file is used. A model whose file is in none of them is downloaded
as before, and a listed directory that does not exist is reported and skipped.
For example:

```text
/shared/mlip-weights/
├── uma/uma-s-1p2p1.pt
├── uma/references/iso_atom_elem_refs.yaml
├── uma/references/form_elem_refs.yaml
├── orb/orbmol-v2-teqabfhg-20260523.ckpt
├── mace/MACE-omol-0-extra-large-1024.model
└── aimnet2/aimnet2_wb97m_d3_0.pt
```

| backend | file names | where to download them |
|---------|------------|------------------------|
| `uma` | as in `checkpoints/` (`uma-s-1p2p1.pt`, `uma-m-1p1.pt`, …) | <https://huggingface.co/facebook/UMA> (license acceptance and login) |
| `orb` | the end of the `weights_path` URL of the orb-models loader (`orbmol-v2-teqabfhg-20260523.ckpt`, `orb-v3-conservative-omol-20250820.ckpt`) | `https://orbitalmaterials-public-models.s3.us-west-1.amazonaws.com/forcefields/<file>` |
| `mace` | `MACE-omol-0-extra-large-1024.model`, `MACE-POLAR-1-S.model` / `-M` / `-L`, `MACE-OFF23_small.model` / `_medium` / `_large` | <https://github.com/ACEsuit/mace-foundations/releases> (MACE-OFF23: <https://github.com/ACEsuit/mace-off>) |
| `aimnet2` | `aimnet2_wb97m_d3_0.pt` (`aimnet2`), `aimnet2_2025_b973c_d3_0.pt` (`aimnet2-2025`), `aimnet2nse_wb97m_0.pt` (`aimnet2-nse`), `aimnet2-pd_0.pt` (`aimnet2-pd`) | `https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/<file>` (`AIMNet2NSE/` for `aimnet2-nse` and `AIMNet2Pd/` for `aimnet2-pd` in place of `AIMNet2/`) |

For UMA, also put `references/iso_atom_elem_refs.yaml` and
`references/form_elem_refs.yaml` from the same Hugging Face repository in a
`references/` directory next to the checkpoint. Without them the run prints a
warning and continues; only a single-atom ML region needs these reference
energies.

When the weights come from the directory, the run prints
`[backend] Using local weights: <path>` after the `Preparing MLIP model` line.
When `MLMM_MODEL_DIR` is set but does not hold the file, it prints
`[backend] <file> is not in MLMM_MODEL_DIR; the backend loads its own download.`
The model name in the output and in the JSON output does not change. The
weights keep the license they are distributed under; share them only as that
license allows.

### Precision

`--precision tf32|fp32|fp64` sets the floating-point precision of MLIP inference.
`fp32` is IEEE single precision and `fp64` double precision on every backend.
`tf32` keeps tensors in float32 but runs matrix multiplications in TF32 on NVIDIA
GPUs (Ampere or newer; for UMA, see [Notes](#notes)): faster, and less precise.
In `all`, `--precision-post`
sets the precision of TS optimization, IRC, the endpoint optimizations and freq;
without it, they use `--precision`. When `--precision` is not
given, each backend takes its own default:

| backend | without `--precision` | `--precision fp64` | `--precision tf32` |
|---------|-----------------------|--------------------|--------------------|
| `uma` | fp32 (IEEE FP32 with TF32 off, regardless of what the installed fairchem-core selects by default) | accepted | accepted |
| `orb` | fp64 | accepted | accepted (`float32-high`) |
| `mace` | fp64 | accepted | error |
| `aimnet2` | fp32 (no precision setting; `--precision fp32` changes nothing) | error | error |
| `custom` (`--calc-file`) | the calculator's own setting | error (`--precision fp32` is also an error) | error |

Which value to choose depends on the purpose:

| Purpose | Recommended | Why |
| --- | --- | --- |
| Routine run | Leave unset | Keeps the defaults above: UMA/AIMNet2 fp32, ORB/MACE fp64. |
| Speed screening | `--precision tf32` (UMA, ORB) or `fp32` (ORB, MACE) only when needed | Both lower the precision (see [Notes](#notes)). |
| Final TS/Hessian | Leave unset; with UMA, compare `--precision fp64` when n_imag ≥ 2 ([tsopt](tsopt.md#wrong-imaginary-mode-count-after-optimization)) | Whatever the precision, check n_imag from the final Hessian of `tsopt` and confirm with IRC and the endpoint optimizations that the TS connects the intended R and P. |

Enable fp64 with:

```bash
mlmm tsopt -i ts.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
mlmm freq -i opt.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
mlmm irc -i ts.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
```

Or via YAML config:

```yaml
calc:
 precision: fp64
```

## Determinism and reproducibility

`--deterministic` makes repeated runs with the same input give the same result
on the same software and GPU. Without it, two GPU runs with identical inputs can
differ in the last digits.

```bash
mlmm opt -i complex.pdb --parm7 enzyme.parm7 --model-pdb ml_region.pdb -q 0 --deterministic
mlmm all -i r_complex.pdb p_complex.pdb -c PRE -q -1 --deterministic
```

| ML backend | `--deterministic` |
|---|---|
| `uma` | Requires `--uma-workers 1` |
| `orb` / `mace` | PyTorch's deterministic mode is turned on; check that two runs match for the installed backend version |
| `aimnet2` | **Not supported**: the run stops with an error (see [Notes](#notes)) |
| `custom` (`--calc-file`) | **Not supported**: the run stops with an error, because the supplied calculator is outside mlmm-toolkit's control |

## Workers and Hessian mode

`--uma-workers N` (default 1) runs N parallel UMA predictors (this needs
`pip install "fairchem-core[ray]"`), and `--uma-workers-per-node` (default 1) sets how
many of them run on each node. Both flags exist on `opt`, `tsopt`, `freq`,
`irc`, `sp`, `all`, `path-opt`, `path-search`, `scan`, `scan2d`, and `scan3d`.
The other backends ignore them with a warning. HPC job templates are in
[Device Configuration & HPC Setup](device-hpc.md).

### Hessian evaluation mode

`--hessian-calc-mode` chooses how the Hessian of the ML region is computed; it
exists on `freq`, `irc`, `tsopt`, `sp`, and `all`, and YAML uses
`calc.hessian_calc_mode`. `FiniteDifference` (default) takes central differences of the forces;
`Analytical` uses the autograd or native Hessian of the backend. UMA (with one
worker), ORB, MACE, and AIMNet2 compute analytical Hessians when the installed
version provides them, and the DFT backend does so without `--embedcharge`. A custom calculator supports only
`FiniteDifference`. When the analytical Hessian is not available for the
selected backend, the run stops with an error. The [MM part of the Hessian](mlmm-calc.md) is
set separately.

On a GPU, UMA and supported ORB versions evaluate finite-difference displacements in batches. The batch size depends on free GPU memory. With `--deterministic`, the budget is 80% of total GPU memory minus the memory already reserved by the process before the Hessian. If a batch runs out of memory, its size is reduced and `--deterministic` warns that the Hessian columns may be grouped differently between runs. CPU runs, multi-worker UMA, UMA `tf32`, and single-atom UMA runs evaluate displacements one at a time.

UMA and ORB models are compiled only with `--compile` or `calc.compile_model: true`. With compilation, the first evaluation takes longer and subsequent ones run faster. Analytical Hessians and single-worker UMA `tf32` use uncompiled models. On a CPU without a C++ compiler, `--compile` stops with setup instructions.

## Electrostatic embedding

`--embedcharge` includes MM charges in the high-level calculation using ONIOM-EE. The treatment depends on the backend. With OpenMM, electrostatic embedding requires a topology without virtual sites.

- **MLIPs**: electrostatic effects from MM point charges are corrected at the xTB level.
- **MACE-POLAR**: Computes polarization and electrostatic interactions with MM charges natively, without requiring xTB. The model treats charges as Gaussians of width 1.5 Å, which interact more weakly than point charges below about 5 Å; this short-range difference remains at the force-field level.
- **DFT**: MM point charges are included directly in the PySCF Hamiltonian.
- **Custom calculator** (`--calc-file`): Calculators implementing ASE's `embed()` method handle embedding natively; all others use the xTB correction. See [Electrostatic embedding of a custom model](#electrostatic-embedding-of-a-custom-model).

With electrostatic embedding, the input MM point charges also receive forces from the ML region, which are added to the corresponding MM atoms.

Without `--embedcharge`, electrostatic interactions between the ML and MM regions are treated only by the MM force field, and polarization of the ML region by MM point charges is not included in the high-level calculation ([ML/MM Calculator](mlmm-calc.md)).

The Hessian of the xTB correction is computed by central differences of the forces and added to the MLIP Hessian. MACE-POLAR includes the embedding in its own Hessian, by central differences or, with `--hessian-calc-mode Analytical`, analytically. `--embedcharge-hessian` sets which atoms the differences move: `approx` (default) only the ML atoms and link hydrogens, `full` also the MM charges.

For MACE-POLAR, both ML and MM forces are energy derivatives, and link-H forces are projected onto the real atoms. Native embedding requires `mace-torch[polar]>=0.3.17` and `graph-longrange>=0.4.4`. Install them in the existing {ref}`MACE environment <mace-polar-embedding-install>`.

```bash
pip install 'mace-torch[polar]>=0.3.17' 'graph-longrange>=0.4.4'
```

### xTB electrostatic correction

For MLIPs other than MACE-POLAR, the correction is `E_xTB(ML + link H + MM point charges) - E_xTB(ML + link H)`, with the corresponding force and Hessian difference. xTB sees the same ML region and link hydrogens as the MLIP.

## DFT/MM backend

The 11 ML/MM calculation commands (`all`, `opt`, `tsopt`, `irc`, `freq`,
`scan`, `scan2d`, `scan3d`, `path-opt`, `path-search`, and `sp`) accept
`-b dft --func-basis FUNCTIONAL/BASIS --dft-engine gpu|cpu` (defaults
`wb97m-v/def2-svp` and `gpu`), which computes the ML region with
PySCF/GPU4PySCF while the MM region stays on the Amber force field. The
separate `mlmm dft` command gives single points with population analysis.
Low-memory mode is described in [`dft`](dft.md#how-it-works); CPU threads,
host RAM, and SCF checkpoints are listed in the
[`all` reference](reference/commands/all.md).

(backends-custom-calculator)=
## Custom backend — bring your own ASE Calculator (`--calc-file`)

Beyond the built-in MLIP backends, the **ML region** can be computed by any
[ASE](https://wiki.fysik.dtu.dk/ase/) Calculator supplied at run time with
`--calc-file`, without modifying mlmm-toolkit. This couples the ML side of the
ML/MM ONIOM scheme to GFN-xTB (via `tblite` / `xtb-python`), DFTB+, ORCA,
Psi4, or any other engine with an ASE calculator — the boundary is the standard ASE
Calculator interface (energy in eV, forces in eV/Å).

Write a Python file exposing a `get_calculator` factory that returns an ASE
Calculator:

```python
# my_calc.py  (minimal illustrative example)
from ase.calculators.emt import EMT

def get_calculator(charge=0, spin=1, device="auto", **kwargs):
    return EMT()
```

Swap `EMT()` for the engine you want — e.g. `tblite.ase.TBLite(...)` for
GFN-xTB, the DFTB+ ASE calculator, or `ase.calculators.orca.ORCA(...)`. Then
pass the file to a subcommand or to `all`; it selects the `custom` ML backend and
overrides `--backend`:

```bash
mlmm sp    -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm opt   -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm freq  -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm all   -i R.pdb P.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
```

- The factory receives `charge`, `spin` (multiplicity; also offered as `mult` /
  `multiplicity`), and `device` when its signature accepts them, or
  unconditionally if it declares `**kwargs`, so engines that need the total
  charge (e.g. xTB) can be configured. Use a different factory name with
  `--calc-file-func-name NAME`; a Calculator instance assigned to that name is
  also accepted.
- The custom calculator computes the **ML region only**; the MM side keeps its
  usual `hessian_ff` / OpenMM engine and the ONIOM coupling is unchanged.
  Hessians use finite differences, so `freq` and `tsopt --opt-mode hess` work
  with any engine. Frozen atoms are honored as usual.
- Available on `all` and every standalone ML/MM calculation command.
  `all` forwards the same factory to every stage that uses a calculator. For a
  permanent, installable backend with its own `--backend` name, see
  [For developers](#for-developers).

### Electrostatic embedding of a custom model

With `--embedcharge`, a calculator implementing the `embed()` method of ASE's
QM/MM interface computes the electrostatic embedding itself; any other calculator
uses the xTB correction.

```python
class PointCharges:
    def __init__(self, charges):         # MM charges (e)
        self.charges = charges

    def set_positions(self, positions):  # MM positions (Å), set at every step
        self.positions = positions

    def get_forces(self, calculator):    # forces on the MM charges (eV/Å)
        return calculator.point_charge_forces


class MyModel(Calculator):
    implemented_properties = ["energy", "forces"]

    def embed(self, charges):
        self.point_charges = PointCharges(charges)
        return self.point_charges

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        ...  # energy and forces in the field of self.point_charges
```

- The energy includes the interaction between the ML region and the point charges,
  but not the interaction among the point charges themselves.
- A model that smears charges as Gaussians, which interact as erf(r/2σ)/r,
  specifies σ (Å) in the attribute `embedding_smearing_width`. MODEL-low then uses
  the same Gaussian charges, so the short-range difference from point charges
  remains at the force-field level.
- As with DFT, the ML-region part of the Hessian comes from finite differences of
  the forces on the ML atoms and the charges.

## Python API

In Python, select the backend with the `backend` argument of `MLMMCore` or of
the pysisyphus calculator `mlmm`. The classes, their parameters, and a runnable
example are in [ML/MM Calculator › Python API](mlmm-calc.md#python-api).

## For developers

### Backend dispatcher pattern

`MLMMCore` hands the ML region to the adapter of the selected backend and
does the MM calculation and the ONIOM coupling itself. An unknown backend name raises
`ValueError`; mlmm-toolkit has no `auto` backend, and the workflows pass the
backend chosen on the command line.

### File map

| file | role |
|------|------|
| `mlmm/backends/__init__.py` | Turns `--precision`, `--backend-model`, `--calc-file`, and `--uma-workers` into the calculator settings of the selected backend |
| `mlmm/backends/mlmm_calc.py` | `MLMMCore` (ML/MM ONIOM coupling), `MLMMASECalculator` (ASE), `mlmm` (pysisyphus Calculator), the per-backend adapters, finite-difference Hessian assembly, and unit conversion |
| `mlmm/backends/pyscf_dft.py` | PySCF/GPU4PySCF DFT backend for the ML region, with electrostatic embedding; reuses the SCF state between steps |

To add a built-in backend with its own `--backend` name, follow recipe 3.2
"Add an MLIP backend" in
[CONTRIBUTING](https://github.com/t-0hmura/mlmm_toolkit/blob/main/CONTRIBUTING.md).

### GPU memory during an ML/MM stage

During an ML/MM stage, GPU memory is used by the selected ML backend and its
Hessian intermediates; topology handling and the analytical MM force field run
on the CPU. Standalone DFT is a separate stage. Stage runners release
calculators between stages to limit GPU memory use.

### ONIOM coupling vs raw MLIP

The MLIP adapters in `mlmm/backends/mlmm_calc.py` evaluate the **ML region
only**. The subtractive ONIOM energy formula (`# CHEMISTRY-RULE:1`), the
link-atom Hessian projection (`# CHEMISTRY-RULE:2`), and the three-layer partial
Hessian assembly (`# CHEMISTRY-RULE:8`) live in the same file. A new MLIP
backend does not need to know the ONIOM coupling; it only needs to return the
ML-region energy, forces, and Hessian in the correct units.

## Notes

- `--precision tf32`, and `--precision fp32` on ORB or MACE, are for screening
  only; check n_imag before you use the result.
- With UMA and one worker, `--precision tf32` runs FAIR-Chem's UMA Nitro. In
  fairchem-core 2.27, Nitro runs only `uma-s-1p2p1` and its fine-tunes, such as
  `uma-s-1p2p1-ft-d4rev`, on A100, H100, H200, GB200 and GB300 GPUs; anything else stops with an error. FAIR-Chem logs
  `Running in a reduced-precision mode` for every tf32 run on a GPU.
- AIMNet2 supports neither `--precision fp64` nor `--deterministic`; both stop
  the run with an error. AIMNet2 casts its model inputs to float32, and it
  computes forces with its own CUDA code outside PyTorch's deterministic mode.
  When you need repeatable runs, use UMA, ORB, or MACE with `--deterministic`
  and run twice in the same environment to compare.
- `--deterministic` turns on PyTorch's deterministic algorithms (`torch.use_deterministic_algorithms`) and replaces one PyTorch operation that has no deterministic GPU version.
- `--deterministic` applies to the whole process: set on `all`, it covers every MLIP stage that `all` runs, so you do not pass it per stage.
- `--deterministic` can be slower: deterministic GPU operations may use different, slower implementations. Use it only when you need repeated runs to match.
- `--deterministic` stops with an error when PyTorch has no deterministic version of an operation in the run, instead of silently giving non-reproducible output.
- The environment variable `MLMM_STRICT_DETERMINISTIC=1` turns on the same mode for CI jobs or the Python API; with it set, `--no-deterministic` does not turn the mode off.
- With UMA, `--uma-workers` above 1 cannot be combined with
  `--hessian-calc-mode Analytical`: the run stops with an error because the
  parallel predictor has no autograd model. Use `--uma-workers 1` for an
  analytical Hessian, or `FiniteDifference` with several workers.
- For MLIPs other than MACE-POLAR, `--embedcharge` runs xTB with and without the MM point charges at every
  energy, force, and Hessian evaluation; keep the ML region to about 200–300
  atoms and benchmark the actual system first. By default, the Hessian of the xTB
  correction displaces only the ML atoms and link hydrogens, so the number of
  xTB runs does not grow with the number of MM atoms; with
  `--embedcharge-hessian full` it does.
- On GeForce GPUs (RTX 3090, 4080, 5080 and similar), double precision runs far
  slower than single precision, so `--precision fp64`, `--precision-post fp64`,
  and the fp64 default of ORB and MACE can make finite-difference Hessians tens
  of times slower. On these GPUs, keep the UMA default (fp32), or run fp64 on a
  data-center GPU such as A100, H100, GH200 or GB200.

## See Also

- [ML/MM Calculator](mlmm-calc.md) — ONIOM coupling, MM Hessian, and the Python API (`MLMMCore`, `MLMMASECalculator`, `mlmm`).
- [Architecture](architecture.md) — directory map and dependency direction.
- [Device Configuration & HPC Setup](device-hpc.md) — GPU/CPU placement and job templates.
- [Validate the MLIP TS structure with DFT](dft-backend.md) — DFT settings, memory, and checkpoints.
- [Troubleshooting](troubleshooting.md) — when a run fails.
