# Backends and environment

Per-backend install notes, the CUDA and PyTorch pairing, and probes for an
unknown host. The install order, verification, and failure table are in
[SKILL.md](SKILL.md).

- [UMA](#uma)
- [ORB (separate environment)](#orb-separate-environment)
- [MACE (separate environment)](#mace-separate-environment)
- [AIMNet2](#aimnet2)
- [DFT (PySCF, GPU4PySCF)](#dft-pyscf-gpu4pyscf)
- [xTB point-charge correction](#xtb-point-charge-correction)
- [CUDA and PyTorch](#cuda-and-pytorch)
- [Probe the compute environment](#probe-the-compute-environment)

## UMA

UMA (Universal Model for Atoms, Meta FAIR) is the default backend and covers
the broadest element and chemistry range of the four. It comes through
`fairchem-core`, a core dependency, so no extra is needed:

```bash
pip install mlmm-toolkit                      # fairchem-core comes along
python -c "import fairchem.core; print('fairchem :', fairchem.core.__version__)"
```

The weights are gated on Hugging Face. Accept the FAIR Chemistry License at
<https://huggingface.co/facebook/UMA>, then log in:

```bash
hf auth login               # paste a Read token from huggingface.co/settings/tokens
hf auth whoami
```

The token is cached in `~/.cache/huggingface/`; later runs and batch jobs pick
it up. Model variants are selected by name, not by separate repos.

When the site keeps the weights in a shared directory, skip the login and point
`MLMM_MODEL_DIR` at it (several directories may be joined with `:`):

```bash
export MLMM_MODEL_DIR=/shared/mlip-weights   # uses <dir>/uma/<file>, else <dir>/<file>
```

`<file>` is the name in `checkpoints/` of `facebook/UMA` (`uma-s-1p2p1.pt`);
put the repository's `references/iso_atom_elem_refs.yaml` and
`references/form_elem_refs.yaml` in `references/` next to it, or the run warns
that a single-atom ML region has no reference energies. The run prints
`[backend] Using local weights: <path>`; a model whose file is absent is
downloaded as before, after `[backend] <file> is not in MLMM_MODEL_DIR`. ORB, MACE and AIMNet2 read the same variable, from
`orb/`, `mace/` and `aimnet2/` with the file names they download
(`docs/backends.md`, "Weights in a shared directory").

`-b uma` is the default. Pick another variant with `--backend-model` or
`calc.uma_model` in YAML:

```bash
mlmm all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' --tsopt --thermo -b uma
mlmm all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' -b uma --backend-model uma-m-1p1
```

| Model (`--backend-model`) | Notes |
|---|---|
| `uma-s-1p2p1` (default) | Small model (UMA-S-1.2.1) |
| `uma-s-1p2p1-ft-d4rev` | Small model fine-tuned at ωB97M-D4rev; `omol` task only; dispersion is included, so do not add a dispersion correction; needs fairchem-core >= 2.24 |
| `uma-s-1p2` | Small model (UMA-S-1.2) |
| `uma-m-1p1` | Larger model; benchmark accuracy and cost on the target system |

Pitfalls:

- `GatedRepoError` or `401 Client Error: Unauthorized`: the token is missing
  or lacks access to `facebook/UMA`. Accept the license and re-run
  `hf auth login`, or set `MLMM_MODEL_DIR` to a directory that holds the
  weights.
- `e3nn` install conflict: `fairchem-core` clashes with `mace-torch`; put MACE
  in its own env ([MACE](#mace-separate-environment)).
- `--uma-workers` above 1 needs Ray (`pip install "fairchem-core[ray]"`) and finite-difference
  Hessians; an analytical Hessian needs one worker.
- A frequency calculation runs out of VRAM: compare Hessian modes and model
  sizes on a representative pilot, or move Hessian assembly to the CPU.
- The first call is slower than later ones: the model is downloaded once
  (cache in `$FAIRCHEM_CACHE_DIR`, default `~/.cache/fairchem`) and the
  kernels are compiled.
- Compute nodes without internet access: with the same env and the same
  `FAIRCHEM_CACHE_DIR` on a shared filesystem, fetch each model once on a
  login node, e.g.
  `python -c "from fairchem.core import pretrained_mlip; pretrained_mlip.get_predict_unit('uma-s-1p2p1', device='cpu')"`,
  then `export HF_HUB_OFFLINE=1` in the job script.

## ORB (separate environment)

ORB (`-b orb`) uses `orb-models`; weights download on first use with no login.
Its `nvalchemi-toolkit-ops` requirement conflicts with UMA's `fairchem-core`.
Give ORB its own environment, remove `fairchem-core`, and install `orb-models`.
ORB needs Python 3.12: `orb-models` pins `dm-tree==0.1.8`, which has no Python 3.13 wheel.

```bash
pip uninstall -y fairchem-core && pip install orb-models   # in the ORB env
python -c "import orb_models; print('orb backend OK:', orb_models.__version__)"
```

If installation fails, read the resolver error instead of adding unrelated
PyG packages.

```bash
mlmm all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' --tsopt --thermo -b orb
```

The default model is `orbmol-v2` (OrbMol-v2) in fp64, and
`--backend-model orb_v3_conservative_omol` selects OrbMol-v1. Check the installed
`orb-models` model card for checkpoint provenance, supported elements, and
runtime requirements; dataset coverage alone does not establish what a
checkpoint can do. ORB is a conservative energy/force model with a
reduced-precision option and an easy install, but its TS and frequency
behavior must be validated on the target system. Compare candidate geometries
and frequencies against the production backend before mixing backends in one
workflow.

Pitfalls:

- `--precision tf32` selects ORB's `float32-high` (TF32) mode and `--precision fp32`
  IEEE FP32 (`float32-highest`); use either for screening only.
- Extra imaginary modes: inspect the modes and compare the supported
  precisions on the target system before recomputing frequencies or IRC.
- A TS candidate with n_imag above 1 is not a first-order saddle point;
  tighten or restart the optimization and inspect every mode's displacement.

## MACE (separate environment)

MACE-OMOL-0 is an MLIP trained on the OMol25 dataset for molecular chemistry,
including biomolecules and transition-metal complexes. Validate it on
representative structures and stationary points for your system.

`mace-torch` pins `e3nn==0.4.4`, while `fairchem-core` (UMA) needs
`e3nn>=0.5`, so the two cannot share an env. Keep UMA in your default env and
put MACE in a second env. ORB also gets its own env; AIMNet2, DFT,
and xTB can sit in any of them. mlmm-toolkit is the same code in both envs; only
the backend set differs.

```bash
# PyTorch from conda-forge for your CUDA driver (see CUDA and PyTorch)
conda create -n <YOUR_MACE_ENV> -c conda-forge python=3.12 ambertools=24.8 "numpy>=2,<2.5" pdbfixer cyipopt xtb "pytorch=2.13.0=cuda130*" -y
conda activate <YOUR_MACE_ENV>

# Install mlmm first, then replace its incompatible UMA dependency with MACE.
pip install mlmm-toolkit
pip uninstall -y fairchem-core && pip install mace-torch

python -c "import mace; print('mace:', mace.__version__)" && echo "mlmm + mace backend OK"
```

Keep this order. `fairchem-core` is a core dependency of mlmm-toolkit, so it
must be removed before MACE is installed; installing mlmm-toolkit after MACE
would pull `fairchem-core` back in and replace `e3nn==0.4.4` with an
incompatible `e3nn>=0.5`. The same env can come from the
[conda template](SKILL.md#conda-env-template) with plain
`mlmm-toolkit`; run the two swap commands above after activating it.

```bash
conda activate <YOUR_MACE_ENV>
mlmm all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' --tsopt --thermo -b mace
```

The default model is `MACE-OMOL-0` in fp64; `--backend-model MACE-POLAR-1-S`,
`-M`, or `-L` selects MACE-POLAR-1 (OMol25, long-range electrostatics), which
needs
`pip install 'mace-torch[polar]>=0.3.17'` (this also installs graph-longrange 0.4.4 or later).
MACE has broad molecular and
elemental coverage, analytical Hessians in mlmm, and a configurable model and
precision. It needs the separate env, its runtime and memory depend on the
system, device, and precision, and it has no multi-GPU sharding.

Pitfalls:

- An error such as
  `ImportError: e3nn 0.5.x requires ... but mace-torch installed e3nn 0.4.x`
  means UMA and MACE share one env. Remove the env
  (`conda env remove -n <env>`) and start over.
- `RuntimeError: Expected all tensors to be on the same device`: mixed CPU and
  CUDA tensors after a `.to()` round trip. Restart Python and keep the device
  `cuda` throughout.
- Slow Hessians in fp64: fp64 usually costs more than fp32. Benchmark both on
  the target system and keep the precision that gives stable curvature.

## AIMNet2

AIMNet2 (`-b aimnet2`) comes from the `aimnet` package. Element support is
checkpoint-specific: check the installed checkpoint's card for its elements,
charge, multiplicity, and system size, and do not infer support from the
package name or another model generation. Validate energies, forces,
structures, and frequencies on the target system.

```bash
pip install 'mlmm-toolkit[aimnet]'         # pulls aimnet>=0.2.0
pip install 'aimnet>=0.2.0'                # when mlmm-toolkit is already installed
python -c "import aimnet; print('aimnet:', aimnet.__version__)" && echo "mlmm + aimnet2 backend OK"
mlmm all -i R.pdb P.pdb -c 'A:LIG:301' -l 'LIG:-1' --tsopt --thermo -b aimnet2
```

The default model is `aimnet2`, fp32 only. `aimnet2`, `aimnet2-2025`, and
`aimnet2-pd` are closed-shell only; `aimnet2-nse` handles open-shell systems
with the multiplicity from `-m`. Use a model only when the installed
checkpoint covers the target elements, charge, and multiplicity and the
target-system comparison meets the required error tolerance.

Pitfalls:

- `--precision fp64` stops with an error.
- `KeyError` on an element during atom-type lookup: the checkpoint does not
  support that element; choose a checkpoint or backend that does.
- Give the ML-region total charge `-q` and multiplicity `-m`; they are model
  inputs, not per-atom charges.
- Unexpected behavior for a charge or multiplicity: confirm the state is in
  the checkpoint's documented domain and compare against a reference method.

## DFT (PySCF, GPU4PySCF)

`mlmm dft` and `-b dft` run PySCF on the CPU or GPU4PySCF on CUDA x86_64. The
DFT pieces are optional and are not part of the default install.

```bash
pip install 'mlmm-toolkit[dft]'
# with the cuda129 PyTorch build: pip install 'mlmm-toolkit[dft-cuda12]'
```

`[dft]` pulls `pyscf>=2.13.0` and `basis-set-exchange>=0.11` on every platform,
and `gpu4pyscf-cuda13x>=1.8.1,<2` with `cupy-cuda13x>=13.6,<15` on Linux x86_64
only; `[dft-cuda12]` pulls the CUDA 12 builds instead. On aarch64
(`uname -m`), the extra installs PySCF and basis-set-exchange but no
GPU4PySCF; build GPU4PySCF from source (<https://github.com/pyscf/gpu4pyscf>)
or run with `--dft-engine cpu`.

A source build that works with Python 3.12 and a CUDA 12 toolkit module:

```bash
pip install 'pyscf>=2.13.0' pyscf-dispersion cupy-cuda12x
git clone --depth 1 --branch v1.8.1 https://github.com/pyscf/gpu4pyscf.git
cd gpu4pyscf
cmake -S gpu4pyscf/lib -B build/temp.gpu4pyscf -DCUDA_ARCHITECTURES=90-real -DBUILD_LIBXC=ON
cmake --build build/temp.gpu4pyscf -j "$(nproc)"
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
```

Set `CUDA_ARCHITECTURES` to the GPU's compute capability (`90-real` for
Hopper). Build in place and use `PYTHONPATH`: the package's `setup.py`
expects the separate libxc wheel, which has no aarch64 build. The libxc step
downloads its sources, so the build node needs network access. Before
production, run one small GPU SCF in the same environment, for example water
with `wb97m-v/def2-svp`.

```bash
python -c "import pyscf; print('pyscf       :', pyscf.__version__)"
python -c "import gpu4pyscf; print('gpu4pyscf   :', gpu4pyscf.__version__)"   # only on x86_64
python -c "import cupy; print('cupy        :', cupy.__version__)"
```

Usage and the CPU or GPU choice are in [dft](../mlmm-cli/dft.md).

## Native MACE-POLAR embedding

With a MACE-POLAR model, `--embedcharge` automatically uses native MACE-POLAR polarization and electrostatics. xTB is not required. In the MACE environment, install the external-source operators:

```bash
pip install 'mace-torch[polar]>=0.3.17' 'graph-longrange>=0.4.4'
```

MM-charge selection, the cutoff, and one-/two-bond exclusions follow the same ONIOM-EE rules. ML and MM forces are energy derivatives; the Hessian uses central force differences (`--embedcharge-hessian` sets which atoms move) or is analytical with `--hessian-calc-mode Analytical`. Without `--embedcharge`, the model is evaluated in vacuum. Do not fall back to xTB when native embedding fails.

## xTB point-charge correction

For MLIP/MM commands other than MACE-POLAR, `--embedcharge` adds this correction:

```text
ΔE = E_xTB(ML + link H + MM point charges) - E_xTB(ML + link H)
```

Forces and Hessians use the corresponding difference. xTB sees the same ML
region and link hydrogens as the MLIP. The correction is off by default
and expensive, because each correction runs xTB with and without the MM point
charges. Keep the ML region to roughly 200–300 atoms or fewer as a practical
guideline, then benchmark the actual system, point-charge count, and hardware;
this is not a hard atom limit. In `mlmm dft`, the same flag instead adds the
Amber MM point charges directly to the PySCF Hamiltonian, without xTB. Both
follow ONIOM-EE: MM atoms one or two bonds from the ML region are not point
charges, and MODEL-low adds the Coulomb energy between the ML force-field
charges and the point charges.

The MLIP/MM correction calls the standalone `xtb` executable:

```bash
conda install -c conda-forge xtb
xtb --version
```

The executable must stay on `PATH` in batch jobs. Configure the correction
under `calc` as listed in `docs/yaml-reference.md`; use `--help-advanced` for
the corresponding CLI options.

## CUDA and PyTorch

FAIR-Chem selects PyTorch 2.13. The mlmm env takes PyTorch 2.13.0 from
conda-forge in the same command as AmberTools and cyipopt,
so that all compiled packages share one C++ runtime.

### Pick a build

`nvidia-smi` shows `CUDA Version` at its top right, the newest CUDA the driver
supports; use `"pytorch=2.13.0=cuda130*"`, or `cuda129*` when it is below
13.0.
Do not install a pip `torch` into this env: on hosts with an older libstdc++
(RHEL 8, for example), the pip wheel loads the host library first, and
conda-forge extensions such as numpy, cyipopt, and OpenMM then fail with
`GLIBCXX_3.4.29 not found` or `CXXABI_1.3.15 not found`. Use `cpu` only when
no NVIDIA GPU is assigned. The decisive check is the smoke test below.

### Driver, not toolkit

The conda-forge PyTorch brings its CUDA user-space libraries as conda
packages. It needs a compatible NVIDIA driver and an allocated GPU, not
`CUDA_HOME`. Start with a clean runtime and check the driver with `nvidia-smi`.
UMA on a GPU, and `--compile`, also compile code at run time for speed and need
gcc and the CUDA headers, which this PyTorch does not include: load the site's
gcc and CUDA modules, or install `cuda-nvcc` in the env
([System packages](SKILL.md#system-packages)).

To build a C/CUDA extension from source, for example a source-built GPU4PySCF
or an architecture not covered by the builds, use the administrator's
compatible module pair and keep it in both the build and the job environment:

```bash
module load <CUDA_MODULE>           # exact site-provided name
module load <COMPILER_MODULE>       # only when required by that toolkit
nvcc --version
```

The MM side runs on CPU threads (`calc.mm_threads`, default 16), so request
`ppn` or `--cpus-per-task` of at least that many. No cross-node MPI launcher
is involved.

### Check torch

```bash
python -c "
import torch
print('torch    :', torch.__version__)
print('cuda     :', torch.version.cuda)
print('available:', torch.cuda.is_available())
print('device 0 :', torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'cpu')
"
```

If `torch.cuda.is_available()` is `False` despite a working `nvidia-smi`,
capture `python -m torch.utils.collect_env`, `python -m pip check`, and
`CUDA_VISIBLE_DEVICES` before changing the build. A CPU build, an
unassigned GPU, an unsupported architecture, or mixed module libraries give
the same symptom.

### Library-loading collisions

The conda-forge PyTorch loads its CUDA libraries from `$CONDA_PREFIX/lib`. A
system or module `LD_LIBRARY_PATH` can load an incompatible `libcusolver`, `libcudnn`,
`libnvrtc`, or `libnvJitLink` first. The symptoms are
`OSError: libcusolver.so.<N>: cannot open shared object file` (N is 12 for
`cuda130`, 11 for `cuda129`), `Could not load symbol cublasLtCreate`, and
`undefined symbol: cusparseLoggerSetCallback`. Compare against a clean
environment:

```bash
env -u LD_LIBRARY_PATH python -c "import torch; print(torch.cuda.is_available())"
python -m pip check
```

If the clean check works, remove the conflicting module or path entry from the
job. Do not use `PYTORCH_NO_CUDA_PRELOAD`; it is not a documented PyTorch
control variable.

### CPU only

Write `"pytorch=2.13.0=cpu*"` in place of the CUDA build:

```bash
conda create -n <YOUR_ENV> -c conda-forge python=3.12 ambertools=24.8 "numpy>=2,<2.5" pdbfixer cyipopt xtb "pytorch=2.13.0=cpu*" -y
```

MLIP backends run on the CPU but usually much slower; benchmark a
representative structure. `mlmm dft` does not switch to the CPU by itself:
with the default `--dft-engine gpu` and no working GPU stack it stops with an
error, so pass `--dft-engine cpu` (or `dft.engine: cpu` in YAML).

### aarch64

When `uname -m` reports `aarch64` (ARM servers, Apple Silicon under Linux
containers, some HPC nodes):

- Torch wheels exist for aarch64 with CUDA in recent versions; check
  <https://download.pytorch.org/whl/torch/>.
- `gpu4pyscf-cuda13x` is x86_64 only; see [DFT](#dft-pyscf-gpu4pyscf).
- For UMA, ORB, MACE, and AIMNet2 wheels, check each backend's PyPI page.
- The aarch64 wheel of `warp-lang` 1.18.0, which UMA loads through `fairchem-core`, needs glibc 2.35 and stops the import with `GLIBC_2.35' not found` on older systems (`ldd --version`); there, install `warp-lang==1.17.0` (`nvalchemi-toolkit-ops` needs 1.13.0 or newer).

### Check an existing env

This is the standard check of a CUDA and torch env:

```bash
conda activate <YOUR_ENV>
python - <<'PY'
import torch, sys
print(f"python   : {sys.version.split()[0]}")
print(f"torch    : {torch.__version__}")
print(f"cuda     : {torch.version.cuda}")
print(f"cudnn    : {torch.backends.cudnn.version()}")
print(f"available: {torch.cuda.is_available()}")
if torch.cuda.is_available():
    print(f"device 0 : {torch.cuda.get_device_name(0)} ({torch.cuda.get_device_properties(0).total_memory // 1024**3} GB)")
PY
```

## Probe the compute environment

Use these probes only when the host is unknown. The report below fills every
placeholder used by the other mlmm skills.

```bash
{
  echo "=== Scheduler ==="
  command -v qsub   >/dev/null && echo "PBS"      # Torque or PBSPro
  command -v sbatch >/dev/null && echo "SLURM"
  command -v qsub >/dev/null || command -v sbatch >/dev/null || echo "local only"

  echo; echo "=== Architecture ==="
  uname -mrs                        # x86_64 / aarch64, Linux / Darwin
  lscpu | grep -E "^(Architecture|Model name|CPU\(s\)):"

  echo; echo "=== GPU ==="
  nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv 2>&1 || echo "no GPU"

  echo; echo "=== CUDA toolkit ==="
  command -v module >/dev/null && module avail cuda 2>&1 | head -20    # HPC modulefile
  command -v nvcc && nvcc --version                                    # system install
  ls "$(conda info --base 2>/dev/null)/envs"/*/bin/nvcc 2>/dev/null    # inside a conda env

  echo; echo "=== PBS queues and nodes (if PBS) ==="
  command -v qstat >/dev/null && qstat -Qf 2>/dev/null
  pbsnodes -a 2>/dev/null | grep -E "^[a-z0-9]|^ *(np|properties|gpus)" | head

  echo; echo "=== SLURM partitions (if SLURM) ==="
  command -v sinfo >/dev/null && sinfo -o "%P %l %N %G" 2>/dev/null

  echo; echo "=== Conda envs with mlmm ==="
  for env in $(conda env list 2>/dev/null | awk '/^[a-zA-Z]/{print $1}'); do
    conda run -n "$env" python -c \
      'import mlmm; print("'"$env"':", mlmm.__version__)' 2>/dev/null
  done

  echo; echo "=== Loaded modules ==="
  command -v module >/dev/null && module list 2>&1
} 2>&1
```

Follow-up per scheduler:

```bash
qstat -u "$USER"                  # PBS: your running and queued jobs
scontrol show partition           # SLURM: full partition table
squeue -u "$USER"                 # SLURM: your jobs
```

Reading the report:

- `aarch64`: the `gpu4pyscf-cuda13x` wheel is missing, so DFT needs
  `--dft-engine cpu` (CPU PySCF) unless GPU4PySCF is built from source. The
  MLIP backends work where wheels exist for the driver.
- No GPU: the MLIP backends run on the CPU (`ml_device: auto`), `dft` needs
  `--dft-engine cpu`, and any `gpus=N` request is dropped from the PBS
  preamble.
- With a GPU, note the driver version and VRAM; they bound the torch wheel and
  the model size.
- Without a CUDA module, UMA on a GPU needs `cuda-nvcc` in the env for the CUDA
  headers ([CUDA and PyTorch](#cuda-and-pytorch)).
- `pbsnodes -a` gives each node's `np` (CPU count) and `gpus` (GPU count).
- The env where `import mlmm` succeeds is `<YOUR_ENV>`. If none does, follow
  [Install order](SKILL.md#install-order).

| Placeholder | How to fill it |
|---|---|
| `<YOUR_QUEUE>` | A queue from `qstat -Q` (PBS) whose `resources_max.walltime` covers the job |
| `<YOUR_PARTITION>` | A partition from `sinfo -o "%P %l %N %G"` (SLURM) whose `TIMELIMIT` covers the job |
| `<NCPU>` | `np` from `pbsnodes -a` (PBS) or the `--cpus-per-task` budget (SLURM) |
| `<NGPU>` | `gpus = N` from `pbsnodes -a` (PBS) or `--gres=gpu:N` (SLURM) |
| `<MEM>` | A safe fraction of the node memory: `pbsnodes -a \| grep totalmem` (PBS) or `sinfo -o "%m"` (SLURM) |
| `<CUDA_MODULE>` | A line from `module avail 2>&1 \| grep -i cuda` (names vary: `cuda`, `cudatoolkit`, `nvhpc`); not needed when the env has `cuda-nvcc` |
| `<YOUR_ENV>` | The conda env that imported mlmm-toolkit |
| `<HH:MM:SS>` | The estimated walltime, capped by the queue's `resources_max.walltime` |

Do not save the raw report in a project or repository: it can contain private
host names, paths, scheduler policy, and env names. If you need a file, write
it under `${TMPDIR:-/tmp}` with mode `0600`, redact it, and delete it after
copying the placeholder values.

## See also

- [SKILL.md](SKILL.md): install order, verification, failure table.
- [ambertools.md](ambertools.md): AmberTools for `mm-parm`.
- [mlmm-hpc](../mlmm-hpc/SKILL.md): job scripts that use the placeholders above.
- [tsopt](../mlmm-cli/tsopt.md) and [freq](../mlmm-cli/freq.md): Hessian mode and the TS checks per backend.
- [dft](../mlmm-cli/dft.md): the `dft` command and DFT//MLIP/MM single points.
- [mlmm-model-setup](../mlmm-model-setup/SKILL.md#charge-and-multiplicity): choosing `-q` and `-m`.
- Docs: [Installation](../../docs/installation.md), [MLIP Backends](../../docs/backends.md), [Validate the MLIP TS structure with DFT](../../docs/dft-backend.md).
