# `tsopt` (transition-state optimization)

`tsopt` optimizes a transition-state (TS) candidate on a layered ML/MM enzyme model to a first-order saddle point, then computes the Hessian at the final geometry and counts its imaginary frequencies (n_imag). A successful TS optimization gives one imaginary mode along the reaction coordinate.

---

## What it is for

* **Refining a TS candidate**: turn the selected structure (HEI) of [`path-opt`](path-opt.md) / [`path-search`](path-search.md), or the top of a [`scan`](scan.md), into an optimized TS.
* **Checking a structure you built**: confirm that a hand-made candidate is a TS (n_imag = 1) and watch its reaction mode as an animation.
* **Rerunning the TS step of `all`**: optimize the TS of an [`all`](all.md) run again on its own, with different settings.

The ML region uses **UMA**, Meta's pretrained [machine-learning interatomic potential (MLIP)](backends.md), by default; `-b/--backend` also selects **ORB**, **MACE**, **AIMNet2**, or **DFT**. The MM region uses the Amber parameters in `--parm7`.

If you do not have a candidate yet, make one first:

| What you have | Command that gives a candidate |
| --- | --- |
| The reactant **and** the product | [`path-opt`](path-opt.md) (two structures; `hei.xyz`) or [`path-search`](path-search.md) (two or more structures; one `hei_seg_NN.xyz` per segment with bond changes) |
| Only the reactant, or a bond you want to drive | [`scan`](scan.md) drives the reacting distance step by step and relaxes everything else |

Optimize the candidate with `tsopt`, then follow the TS with [`irc`](irc.md). The [`all`](all.md) command runs all of these steps in one go.

---

## Examples

In these examples, `ts_guess.pdb` is the full-system candidate that matches `real.parm7`, and `ml_region.pdb` defines the [ML region](model-setup.md).

### 1. Default run (RS-P-RFO)

Give the charge and the spin multiplicity of the ML region explicitly.

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
  -q 0 -m 1 --out-dir ./result_tsopt
```

### 2. Dimer method

Use this when repeatedly computing the full Hessian is too expensive, or to try a second method on a difficult candidate.

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
  -q 0 -m 1 --opt-mode dimer --out-dir ./result_tsopt_dimer
```

### 3. Remove extra imaginary modes

Add `--flatten` when the candidate has more than one imaginary frequency.

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
  -q 0 -m 1 --flatten --out-dir ./result_tsopt_flatten
```

### 4. Start from a saved Hessian

Read a Hessian saved with `--dump-hess` at this same geometry (for example by `freq` on `ts_guess.pdb`), instead of computing it again.

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
  -q 0 -m 1 --read-hess ts_guess_hess.npy --out-dir ./result_tsopt
```

---

## How it works

1. **Reading the model and freezing the boundary**: the ML region comes from `--model-pdb` and the Movable-MM and Frozen-MM layers from the B-factors of the input PDB; the {ref}`charge <charge-specification>` of the ML region comes from `-q` or `-l`. The Frozen-MM layer and the atoms in `--freeze-atoms` stay fixed, and the final Hessian covers the atoms chosen by `--active-dof-mode` (PHVA: partial Hessian vibrational analysis). An `.xyz` candidate needs the full-system PDB with `--ref-pdb` for the atom order and the layers.
2. **Choosing the optimizer** (`--opt-mode`): `hess` (default) runs **RS-P-RFO** (restricted-step partitioned rational function optimization), which uses the full Hessian; `rsirfo` and `trim` select RS-I-RFO (restricted-step image RFO) and TRIM (trust-region image minimization). `dimer` (or `grad`) runs the **Hessian-guided Dimer** method, which follows the lowest mode with gradients and refreshes its direction from an exact Hessian at intervals.
3. **Climbing along the reaction mode**: the optimizer goes uphill along the reaction mode and downhill along every other direction until the convergence criteria (`--thresh`, default `baker`) are met. `baker` needs all five at once (atomic units): max force below 3 × 10⁻⁴, RMS force below 2 × 10⁻⁴, max step below 3 × 10⁻⁴, RMS step below 2 × 10⁻⁴, and an energy change below 10⁻⁶ hartree, all tighter than Gaussian's default (`gau`). Once the max and RMS force criteria are met, the optimization also stops when the energy stays within 1 × 10⁻⁴ hartree over the last 50 cycles (`--stop-plateau`, on by default). RS-P-RFO updates the Hessian with the Bofill formula and keeps each step within a trust radius of 0.1 bohr (`rsirfo.trust_max`). With microiteration (`--microiter`, on by default), each macro step moves the ML region and the boundary MM atoms bonded to it, and the movable MM atoms then relax with L-BFGS.
4. **Final check**: after convergence or a plateau stop, `tsopt` computes the Hessian at the final geometry, counts n_imag, and writes each imaginary mode as an animation. Frozen atoms are handled as in [`freq`](freq.md#rigid-modes-with-frozen-boundaries).
5. **Removing extra imaginary modes (only with `--flatten`)**: if more than one imaginary mode remains, `tsopt` displaces the structure along the extra modes and optimizes again, until one mode is left or the round limit is reached. With RS-P-RFO, RS-I-RFO and TRIM, each displacement is extended in 0.10 Å steps up to 0.5 Å while the energy keeps falling. In Dimer mode, each round also computes the exact Hessian again, refreshes the dimer direction, and runs a short Dimer + L-BFGS segment.

---

## Reading the TS result

How the run ended decides what you get.

| How it ended | Console line | What `tsopt` leaves | What `all` does next |
| --- | --- | --- | --- |
| Converged (n_imag ≥ 1) | `[microiter] Converged!` or `[tsopt] Numerical optimization converged.`, then `[tsopt] Wrote N final imaginary mode(s).`; with n_imag ≥ 2, also `[tsopt] WARNING: Higher-order stationary point (n_imag=N). …` | Final geometry, n_imag, and the imaginary modes (exit code 0) | Continues to IRC |
| Relaxed to a minimum (n_imag = 0) | `[tsopt] ERROR: No imaginary mode detected (relaxed to a minimum). Try all --refine-path.` | Final geometry, `n_imaginary_modes: 0`, `saddle_validation: "no_imaginary"`, and `stop_reason` (exit code 1) | Stops before IRC |
| Stopped on an energy plateau after both force criteria were met | `[microiter] Stalled (energy plateau; not converged)` or `[tsopt] Stalled (energy plateau; not converged)`; with n_imag = 1, followed by `[tsopt] Accepted the force-converged plateau after exact saddle validation.` | Final geometry, n_imag, the imaginary modes, and `stopped_on_energy_plateau: true`; with n_imag = 1, `optimization_status: converged` | Continues to IRC if n_imag = 1; otherwise stops before IRC |
| Reached `--max-cycles` without converging | `[microiter] Reached max macro iterations (M).` or `[tsopt] Reached max cycles (N/M).` | Final geometry; no Hessian | Stops before IRC |
| Converged with `--skip-final-freq` | `[tsopt] WARNING: Skipped post-convergence frequency analysis (--skip-final-freq). …` (Dimer: `[tsopt] WARNING: TS saddle-point order is not verified (--skip-final-freq).`) | Final geometry | Stops before IRC |
| The final Hessian failed | `[tsopt] ERROR: Terminal PHVA failed.` | Final geometry, with `hessian_status: failed` and the reason | Stops the whole run (exit 1) |

Read n_imag as follows:

| n_imag | Meaning |
| --- | --- |
| 1 | A first-order saddle point. Check that the mode moves the intended atoms, then run [`irc`](irc.md). |
| 0 | No imaginary mode: the structure has relaxed toward a minimum. |
| 2 or more | A higher-order saddle point: extra imaginary modes remain. `all` still runs IRC along the imaginary mode that the optimizer followed (the lowest imaginary mode when that one is not available), so the IRC endpoints show where that mode leads. |

A mode counts as imaginary when ν < −5.00 cm⁻¹. Values between −5.00 and 0 cm⁻¹ are treated as numerical noise.

(wrong-imaginary-mode-count)=
### Wrong imaginary-mode count after optimization

If n_imag is not 1, or the mode does not move the atoms of the intended reaction, try the following. The remedies can be combined.

| Result | What to try |
| --- | --- |
| n_imag = 0 | Either the candidate is not near a saddle, or {ref}`the optimization lost the reaction mode <lost-reaction-mode>`. In the first case, get a better candidate from a path search or a scan. In `all`, `--refine-path` runs a recursive `path-search` that resolves the HEI more finely; it costs more, because each new step gets its own TS optimization and IRC. |
| n_imag ≥ 2 | Watch each mode. If your computational resources allow, re-optimizing with `--precision fp64` is recommended. Alternatively, try `--flatten`, which adds a step that removes the extra imaginary modes. On HPC, `--precision fp64` is recommended. |
| One mode, but the wrong motion | Check which atoms move, and start from a candidate closer to the intended reaction. If the candidate had the imaginary mode of the reaction, check whether {ref}`the optimization lost it <lost-reaction-mode>`. |

For example, to retry in fp64 with flattening on:

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 \
    --precision fp64 --flatten -o result_tsopt
```

(lost-reaction-mode)=
### When the optimization loses the reaction mode

Even when the candidate has the imaginary mode of the reaction, `tsopt` can lose it during optimization and end with n_imag = 0 or a mode for another motion. The main cause is drift in the approximate Hessian. RS-P-RFO, RS-I-RFO, and TRIM recompute the exact Hessian only every 500 cycles by default and update it approximately from force changes in between. When the curvature or direction of the reaction mode changes sharply, as in a hydrogen transfer, the approximation departs from the actual curvature, and the optimizer follows a direction away from the saddle.

**Check**: run `freq` on the candidate to see whether it has the imaginary mode of the reaction. If needed, save intermediate structures with `--dump` and compare their exact-Hessian imaginary modes with those of the candidate.

```bash
# Imaginary modes of the candidate
mlmm freq -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
    -q 0 -m 1 -o freq_start

# Keep the structures of the first 20 cycles (it stops unconverged, as intended)
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
    -q 0 -m 1 --dump --max-cycles 21 -o check

# Extract the structure after 10 cycles (frame 11) and check it
T=check/optimization_all_trj.xyz; N=$(head -1 $T); k=11
sed -n "$(( (k-1)*(N+2)+1 )),$(( k*(N+2) ))p" $T > frame_$k.xyz
mlmm freq -i frame_$k.xyz --ref-pdb ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
    -q 0 -m 1 -o freq_$k
```

Check several structures, for example after 5, 10, 15, and 20 cycles.

| Imaginary mode of the reaction | What it means |
| --- | --- |
| Missing in the candidate | The candidate is not near a saddle. Get a better one |
| Present in the candidate, but missing in the final result (weakens or disappears along the run) | The optimization lost it on the way. Retry as below |

**Fix**: recompute the exact Hessian more often and retry from the same candidate. Write this to `recalc.yaml` and pass it with `--config`:

```yaml
rsirfo:
  hessian_recalc: 5   # default: 500
```

```bash
mlmm tsopt -i ts_guess.pdb --parm7 real.parm7 --model-pdb ml_region.pdb \
    -q 0 -m 1 --config recalc.yaml -o result_tsopt_recalc
```

A shorter interval needs more Hessian evaluations and takes longer. If the mode is still lost, get another candidate from a path search or a scan. `all` takes the same `--config`.

For more ideas, see {ref}`When the TS search fails <ts-search-fails>`; for other failures, see [Troubleshooting](troubleshooting.md).

---

## Output files

When the run finishes, `--out-dir` (default `./result_tsopt/`) contains:

```text
result_tsopt/
├─ final_geometry.xyz               # Final geometry (always written)
├─ final_geometry.pdb               # Same, as PDB (B-factors mark the layers)
├─ vib/
│  ├─ imag_01_-385.20cm-1_trj.xyz   # Animation of each imaginary mode
│  └─ imag_01_-385.20cm-1.pdb       # Same, as PDB (with file conversion enabled)
├─ optimization_all_trj.xyz         # Optimization trajectory (--dump)
├─ optimization_all.pdb             # Same, as PDB (--dump)
├─ .dimer_mode.dat                  # Current Dimer direction (Dimer only)
└─ result.json                      # Summary (--out-json)
```

{ref}`mmCIF input <mmcif-input>`, and PDB input too large for the PDB columns, also get `.cif` files that keep the original identifiers.

* **Final geometry**: `final_geometry.*` is the TS to pass to [`irc`](irc.md). In `final_geometry.pdb`, the B-factor is 0 for the ML region, 10 for movable MM atoms, and 20 for frozen MM atoms.
* **Reaction mode**: open `vib/imag_*_trj.xyz` in PyMOL or VMD and check that the atoms move along the bonds that form or break.
* **Summary**: with `--out-json`, [`result.json`](json-output.md#tsopt) records how the run ended (`optimization_status`: `converged`, `stalled`, or `not_converged`), `hessian_status`, and n_imag.

---

## Main options

The options shared by every ML/MM calculation command are explained once in {ref}`ML/MM options <mlmm-options>`; the table below lists only the options specific to `tsopt`.

| Option | Type | Default | Description |
| --- | --- | --- | --- |
| `-i, --input` | path | (required) | One full-system structure (`.pdb`, `.cif`, `.mmcif`, or `.xyz` with `--ref-pdb`). For a trajectory, extract one frame to `.xyz` first (see {ref}`Extract one frame from a trajectory <trajectory-one-frame>`) |
| `-q, --charge` | integer | `None` | Charge of the ML region. Required unless `-l` or YAML `calc.model_charge` gives it |
| `-m, --multiplicity` | integer | `1` | Spin multiplicity (2S+1) of the ML region |
| `-l, --ligand-charge` | text | `None` | Total charge of unknown ligands or a charge per residue name (for example `'GPP:-3,SAM:1'`), used to derive the ML-region charge when `-q` is omitted (PDB/mmCIF input or `--ref-pdb`) |
| `-o, --out-dir` | path | `./result_tsopt/` | Output directory |
| `-b, --backend` | text | `uma` | Backend for the ML region (`uma`, `orb`, `mace`, `aimnet2`, `dft`) |
| `--opt-mode` | `hess` / `dimer` / `rsirfo` / `trim` | `hess` | Optimizer: RS-P-RFO / Dimer / RS-I-RFO / TRIM (`rsprfo` = `hess`, `grad` = `dimer`). On `opt`, `grad` means L-BFGS (see {ref}`--opt-mode by command <opt-mode-semantics>`) |
| `--hess-device` | `auto` / `cuda` / `cpu` | `auto` | Device for storing and using the Hessian in all TS optimizers and frequency analysis. `cpu` moves the evaluated matrix to CPU |
| `--ref-mode` | path | `None` | Reference direction for the reaction mode (`.npz`, `.npy`, or text). `all` passes it from the MEP; you normally leave it unset. Not used by Dimer |
| `--microiter/--no-microiter` | flag | `True` | Alternate each macro TS step with an L-BFGS relaxation of the movable MM atoms. Not used by Dimer; with `--embedcharge`, the optimization runs without microiteration |
| `--quadmac/--no-quadmac` | flag | `False` | With RS-P-RFO, move the ML and movable MM atoms together in each macro step ({ref}`QuadMac <microiteration>`) |
| `--hessian-calc-mode` | `FiniteDifference` / `Analytical` | `FiniteDifference` | How the ML-region Hessian is computed |
| `--flatten/--no-flatten` | flag | `False` | Remove extra imaginary modes |
| `--freeze-atoms` | text | `None` | Extra atoms to freeze (1-based, comma-separated, for example `'1,3,5'`) |
| `--active-dof-mode` | `all` / `ml-only` / `partial` / `unfrozen` | `partial` | Atoms in the final frequency analysis: all atoms / ML region only / ML region and movable MM atoms / every atom outside the frozen layer |
| `--thresh` | preset | `baker` | Convergence criteria (`gau_loose`, `gau`, `gau_tight`, `gau_vtight`, `baker`, `never`) |
| `--max-cycles` | integer | `100000` | Maximum number of optimization cycles |
| `--stop-plateau/--no-stop-plateau` | flag | `True` | After both force criteria (max and RMS) are met, stop when the energy stops changing (range below 1e-4 hartree over 50 cycles), then compute the Hessian; with n_imag = 1 the run counts as converged |
| `--skip-final-freq/--no-skip-final-freq` | flag | `False` | Skip post-convergence frequency analysis and mode output |
| `--read-hess` | path | `None` | Start from the Hessian in a `.npy` file instead of computing it (Cartesian, Hartree/bohr², for all atoms, only the movable ones, or only the atoms in the Hessian calculation) |
| `--dump-hess` | path | `None` | Save the final-geometry Hessian to a `.npy` file for `--read-hess` in `freq`, `tsopt`, or `irc`. Written only when the final Hessian is computed |
| `--precision` | `tf32` / `fp32` / `fp64` | per backend (`uma`: `fp32`; `orb`, `mace`: `fp64`) | Backend precision. `mace` and `aimnet2` reject `tf32`, and `aimnet2` rejects `fp64` (see [MLIP Backends: Precision](backends.md#precision)) |
| `--compile/--no-compile` | flag | `False` | torch.compile the UMA or ORB model (not with `--hessian-calc-mode Analytical`): slower first call, slightly faster afterwards |
| `--coord-type` | `cart` / `redund` / `dlc` / `tric` | `cart` | Optimization coordinates: Cartesian / redundant internal / delocalized internal (DLC) / translation-rotation internal (TRIC) |
| `--config` | path | `None` | YAML file applied before the command-line options |
| `--dump/--no-dump` | flag | `False` | Write the optimization trajectory `optimization_all_trj.xyz` |
| `--out-json/--no-out-json` | flag | `False` | Write a summary to `result.json` ([JSON Output Reference](json-output.md)) |

For every option, run `mlmm tsopt --help-advanced` or see the [generated CLI reference](reference/commands/tsopt.md).

> **Note:** in YAML, Dimer reads the `hessian_dimer:` block, RS-P-RFO, RS-I-RFO, and TRIM share the `rsirfo:` block, and microiteration reads `microiter:`. See [`rsirfo`](yaml-reference.md#rsirfo), [`hessian_dimer`](yaml-reference.md#hessian_dimer), and [`microiter`](yaml-reference.md#microiter) in the YAML Reference.

> **Note:** if the reaction mode switches to another Hessian eigenvector (root) during the optimization, set `rsirfo.track_mode_by_overlap: true`.

> **Note:** if convergence is slow, lower `rsirfo.hessian_recalc` (default `500`) to 50–200 to recompute the exact Hessian more often, at the cost of more Hessian evaluations.

---

## Notes

(flatten-precedence-caveat)=
### When `--flatten` is on

`--flatten` is off by default. One YAML key, `hessian_dimer.flatten_max_iter`, sets the number of flatten rounds for every optimizer, Dimer and RS-P-RFO / RS-I-RFO / TRIM alike.

| Command line | Flatten rounds |
| --- | --- |
| Neither `--flatten` nor `--no-flatten` | `0` (off), unless YAML sets `hessian_dimer.flatten_max_iter` |
| `--flatten` | The YAML value if it is positive, otherwise `50` |
| `--no-flatten` | `0`, even if YAML sets a value |

`--flatten` removes extra imaginary modes. It cannot create a reaction mode that is missing; when n_imag = 0, get a better candidate instead.

### Other notes

* **Uphill steps are always allowed**: a saddle search has to go uphill along the reaction mode, so `tsopt` keeps `reject_uphill: false` even if YAML sets it. `--reject-uphill/--no-reject-uphill` belongs to `opt` and to the endpoint optimization in `all`.
* **Barrier from a product-side scan**: if the scan that made this candidate started from the product, read its barrier as described in [`scan` → Barrier sign](scan.md#barrier-sign).
* **One root**: the optimizer climbs along one root (`0` is the lowest eigenvalue). Set it as a one-item list such as `rsirfo.roots: [0]`; Dimer uses `hessian_dimer.root`. `tsopt` has no `--root` flag.
* **Other RS-P-RFO settings**: `trust_norm: max_atom` limits the displacement of each atom instead of the whole step (Cartesian coordinates only), and `hessian_update: ts_bfgs` selects the TS-BFGS update instead of Bofill. Neither changes the trust radii.
* **Extra searches are opt-in**: after convergence, `tsopt` does not search further on its own, even when n_imag is not 1. Use `--flatten`, or set `rsirfo.saddle_recovery_max_cycles` above `0` (default `0`) to let RS-P-RFO / RS-I-RFO / TRIM step uphill when the exact Hessian shows no imaginary mode.
* **Flags that cannot be combined**: `--skip-final-freq` with `--dump-hess`; [`--uma-workers`](backends.md#workers-and-hessian-mode) (parallel MLIP workers) above 1 with `--hessian-calc-mode Analytical`.
* **`--skip-final-freq` and `--flatten`**: With `--skip-final-freq`, RS-P-RFO, RS-I-RFO, and TRIM still check the saddle during optimization when `rsirfo.verify_saddle` is enabled (the default). They skip `--flatten`. A plateau stop still runs the full frequency analysis, writes the mode files, and runs `--flatten` if requested.
* **`--read-hess` with RS-P-RFO / RS-I-RFO / TRIM**: Keep `rsirfo.hessian_init: calc` (the default) to use the file as the initial Hessian model. Other values stop with an error. Saddle validation uses a Hessian evaluated at the candidate structure.
* **MM relaxation threshold in microiteration**: `microiter.micro_thresh` sets the convergence criteria of the MM relaxation; when it is unset, the MM relaxation uses the same criteria as the macro step. Each MM relaxation stops once all of them are met. Before a macro step is accepted as converged or as a plateau stop, the MM atoms are relaxed once more and the macro criteria are checked again at the relaxed geometry.
* **Energy plateau and microiteration**: `--stop-plateau` watches the macro steps; it never stops the MM relaxation.
* **`--ref-mode` and frozen atoms**: `--ref-mode` only gives the reaction direction from the MEP; it does not change how frozen boundaries are treated.
* **At least one atom must move**: if every atom is frozen, `tsopt` stops with an error.

---

## See also

* [irc](irc.md) — follow the reaction path from the optimized TS
* [freq](freq.md) — full vibrational analysis and thermochemistry
* [path-opt](path-opt.md) / [path-search](path-search.md) / [scan](scan.md) — make a TS candidate
* [all](all.md) — model building, MEP, TS optimization, IRC, and frequencies in one run
* [Tips for studying reaction mechanisms](mechanism-tips.md) — what to try when the TS search fails
* [Troubleshooting](troubleshooting.md) — when a run fails
* [YAML Reference](yaml-reference.md) — every `rsirfo`, `hessian_dimer`, and `microiter` setting
* [Glossary](glossary.md) — TS, Dimer, Hessian, and other terms
* {ref}`Exit codes <exit-codes>` — what each exit status means
