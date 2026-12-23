# `pysisyphus/` (bundled fork)

> **This is a repo-internal fork of [pysisyphus](https://github.com/eljost/pysisyphus), NOT the upstream PyPI package. Do not `pip install pysisyphus` alongside this package — it will silently overwrite the bundled copy and break long-running jobs.**

The fork is shipped inside this repository; treat it as part of `mlmm_toolkit` rather than a swappable upstream.

## Why a fork?

The upstream `pysisyphus` does not natively handle the constraints of full-protein ML/MM ONIOM jobs:

- **MLIP backends with autograd Hessians** evaluated on a GPU, while the ONIOM macro coordinates iterate on CPU
- **Macro / micro alternation** in the optimiser, where the ML region and the Movable MM region take alternating steps (chemistry-rule #3)
- **GPU-resident rank-two Bofill updates**, applied in place where ownership permits, with explicit `PYSIS_BOFILL_CPU_OFFLOAD=1` fallback
- **VRAM-aware stage handoff** — explicit `del` between IRC / tsopt / freq stages to free CUDA memory before the next stage loads its model
- **Initial-displacement memory hygiene** in IRC for full-system Hessian workflows
- **Atomic optimizer rollback, exact first-order-saddle validation, and frozen-boundary PHVA** for robust ML/MM paths

The bundled fork keeps these divergences explicit in the table below so future upstream improvements remain reviewable.

## Divergent files (do NOT replace with upstream)

| file | divergence | rule |
|------|------------|------|
| `pysisyphus/Geometry.py`, `pysisyphus/tr_projection.py` | ordered full/active PHVA metadata, non-mutating normal modes, and constrained rigid-null projection (five rigid motions for a linear molecule) | frozen-boundary vibrational physics |
| `pysisyphus/normal_modes.py` | constrained-complement and active-block normal-mode analysis with retained-root metadata and compact output for selected-mode export | frozen-boundary PHVA reporting |
| `pysisyphus/irc/IRC.py` | initial displacement projects only the chosen mode, contracted-ML-macro path, constrained rigid-null treatment, and CPU storage for the backward TS seed and forward endpoint Hessian; opt-in PSD convergence guard | freq-stage VRAM invariant, OOM bugfix |
| `pysisyphus/irc/DWI.py`, `pysisyphus/irc/EulerPC.py` | reuse the working Hessian and Bofill update factors for interpolation; preserve snapshots on the CPU across other updates and recalculation | IRC corrector cost and Hessian memory |
| `pysisyphus/optimizers/Optimizer.py`, `LBFGS.py`, `RFOptimizer.py` | atomic coordinate/history rollback and uphill-trial rejection for minimizers; progress-table convergence marks only for the criteria the preset checks; trajectory includes the final geometry when the cycle budget is exhausted | optimizer state integrity |
| `pysisyphus/optimizers/HessianOptimizer.py` | rho-band trust updates, multistep TS-BFGS, weighted trust, rejected-trial rollback, and torch/numpy dispatch, including vectorized eigenvalue counting and on-device energy prediction | TSopt step-control / trust radius |
| `pysisyphus/optimizers/hessian_updates.py` | device-resident rank-two `bofill_update`, in-place application where ownership permits, and opt-in CPU offload; `multistep_ts_bfgs_update` helper; re-exports `_outer / _dot` from `_array` shim | bounded device memory with explicit fallback |
| `pysisyphus/optimizers/restrict_step.py` | `per_coord_type_weights` + `weighted_max_internal_step` helpers | weighted L∞ trust check |
| `pysisyphus/optimizers/gdiis.py` | `get_xp`-based torch/numpy dispatch (xp.linalg.norm / xp.sum) | torch/numpy backend share |
| `pysisyphus/calculators/Dimer.py` | frozen/rigid-basis projection and per-instance deterministic random state, normalized seed directions, and optional per-evaluation direction files | constrained Dimer invariants |
| `pysisyphus/cos/ChainOfStates.py` | safe tangent normalization, geometric fallback for equal-energy neighbours, no energy lookup for inactive climbing, a climbing-image Lanczos start from the upwinding tangent without frozen-atom components, and a climbing-start RMS over the movable DOFs of moving images | finite COS tangent invariant |
| `pysisyphus/cos/GrowingString.py` | constant Cartesian components bypass cubic fitting; retain only the perpendicular forces used to decide whether to grow an image | string reparametrization, bounded force history |
| `pysisyphus/modefollow/lanczos.py` | reuse the cached base gradient at matching coordinates | Lanczos tangent |
| `pysisyphus/tsoptimizers/{TSHessianOptimizer,RSIRFOptimizer,RSPRFOptimizer,TRIM}.py` | restricted-step root following with a cancellation-free Eq. 18 alpha derivative, a 1e-9 relative round-off allowance when `RSPRFOptimizer` checks the Cartesian combined step against the trust radius, removal of the free rigid motions from the diagonalized Hessian, exact PHVA saddle-order validation, optional path-mode guidance, and ONIOM macro/micro step control; RS-I-RFO reuses Hessian eigenpairs for the image step | tsopt convergence + CHEMISTRY-RULE:3 |
| `pysisyphus/_array.py` | torch/numpy backend dispatch shim (`get_xp`, `_outer`, `_dot`, `_eigh`, `as_numpy`, `to_xp`) | used by `hessian_updates.py` + `HessianOptimizer.py` + `gdiis.py` |


## Scope vs upstream

This fork ships only the modules that mlmm_toolkit needs:
`Calculator` / `Dimer` (calculators), `cos.GrowingString`, `irc.EulerPC`,
`optimizers.{LBFGS, RFOptimizer, StringOptimizer, HessianOptimizer, gdiis,
restrict_step, hessian_updates,...}`, `tsoptimizers.{RSIRFOptimizer,
RSPRFOptimizer, TRIM, TSHessianOptimizer}`, `intcoords/`, `io/`, `cos/`,
`helpers`, `constants`, `elem_data`, `TablePrinter`, `xyzloader`,
`exceptions`, and the `_array` shim.

The upstream `pysisyphus run` CLI driver, the wavefunction-analysis subtree,
and the 30+ QM calculator backends are not part of this fork. Any external
caller that imported `from pysisyphus import run` must use mlmm's own
subcommand layer (`mlmm/cli/app.py`).

## Change policy

Logic edits require a demonstrated defect or approved numerical feature,
focused regression tests, and the relevant HEAVY/GPU validation. Preserve the
public symbols and signatures used by the workflow and backend modules listed
in the divergent-file table.

## Upstream compatibility

If you `pip install pysisyphus` into the same environment as `mlmm_toolkit`, Python's import machinery may resolve to the bundled copy or the upstream copy depending on `sys.path` order. The flat-top placement at `<repo-top>/pysisyphus/` is required for the bundled copy to take precedence in the editable-install path; do not move it under `mlmm/`.

## See also

- [`../docs/architecture.md`](../docs/architecture.md) §5.3, §6 — repo-internal fork policy
- [`../CONTRIBUTING.md`](../CONTRIBUTING.md) §4.3 — bundled-fork validation gate
- `THIRD_PARTY_NOTICES.txt` — pysisyphus upstream attribution
