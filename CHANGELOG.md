# Changelog

All notable changes to **mlmm-toolkit** will be documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]

## [0.12.0] — 2027-01-01

### Breaking changes

- When inferring charges from PDB or mmCIF inputs, standard amino acids and catalogued residues now require their expected atom composition. Any mismatch stops with an error and asks for `-q` or `-l` instead of assuming a default charge.
- `tsopt` now exits with status 1 instead of 0 when the optimized structure relaxes to a minimum (`n_imag = 0`).
- Passing integer atom indices (such as `--freeze-atoms` or `--scan-lists`) with a PDB that contained alternate locations now stops with an error, because dropping alternate locations shifts atom numbering. Run `fix-altloc` first or use residue/atom selectors.
- `trj2fig -r none --unit hartree` now writes two CSV columns (`frame`, `energy_hartree`) instead of duplicating `energy_hartree`.

### Added

- `--openmm-cpu-fp64` (YAML `calc.openmm_cpu_fp64`) to run CPU OpenMM on its double-precision Reference platform and avoid single-precision finite-difference Hessian noise, with a warning when running fp32 CPU OpenMM finite-difference Hessians.
- `uma_inference_settings` and `uma_overrides` in YAML and the Python API to pass settings directly to `fairchem.core`.
- Warnings for missing loop boundaries in `extract`, non-contiguous ML 1–3/1–4 exclusions, and fixed GLYCAM 1–4 scaling factors in `oniom-export`.
- `trj2fig` and `energy-diagram` back up an existing `summary.json` to `summary.json.bk` with a warning before overwriting.

### Changed

- Restrained `opt` (`--distance-restraint`), `scan`, `scan2d`, and `scan3d` now write restraint-free energies in output XYZ comments instead of energies with the harmonic bias.
- `all` now runs `define-layer` automatically for unlayered PDB inputs instead of treating crystal B-factors as ML/MM layers.
- `all --dft` now plots full ML(DFT)/MM energies in `energy_diagram_DFT*.png` instead of bare ML-region DFT energies.
- Exact TS mode matching (including normal microiteration convergence) and `--flatten` mode tracking now use mass-weighted eigenvectors consistently and are vectorized.
- IRC now reports an accepted gradient convergence instead of a predictor step-limit stop, checks the largest gradient component in addition to RMS gradient for inflection points in large models, and flips TS-only `irc_plot.png` / `irc_plot_all.png` when needed to match the R → TS → P energy-diagram order.
- 1D/2D/3D scan plots unwrap dihedral axes across ±180°, GJF coordinate output keeps at least 6 decimal places, and nonlinear rotational symmetry numbers default to a 0.01 Å tolerance.

### Fixed

- `mm-parm` omitted `OP` Lennard-Jones and `CC-NA-P-OP` dihedral terms for phosphorylated residues (`phosaa19SB`); those terms are now included without duplicating CMAPs.
- `path-search` dropped outer intervals without bond changes and mishandled bridge re-tagging and `kinklimit`. Outer conformer intervals are now preserved and segment tracking is fixed.
- `redund` and `dlc` coordinates used an unsquared SVD threshold, could leak rigid motion on linear bends, and failed on linear molecules or isolated 3-fragment systems. These are fixed.
- L-BFGS could produce NaNs on zero-step updates or corrupt its history; `--reject-uphill` rollback, `--thresh never`, and `--flatten` OOM recovery or `--dump` output failed in edge cases. These are fixed.
- ML/MM and Hessian fixes: read-only `parm7` loading, `mm_hessian_mode="none"` with `--embedcharge`, `frozen_mm_atoms`-only setups, `dE_embed` reporting, 180° collinear angles in `hessian_ff`, negative `freeze_atoms` indices, `MLMM_MODEL_DIR` for `mp:` models, and the 2-core cap on xTB during Hessians.
- DFT and scan fixes: `calc.dft` / open-shell `wb97m-v` / `rhf`/`uhf` / open-shell IAO handling, RBF distance/angle scaling in `scan2d`/`scan3d`, and two-sided 1D scan geometry restore.
- Workflow and I/O fixes across `mm-parm`, `oniom-export`, `oniom-import`, `define-layer`, `freq`, 5-digit or >9,999-residue PDBs, XYZ trailing blank lines, failed-run `summary.json`, and `trj2fig` directory creation.

## [0.11.0] — 2026-12-28

### Breaking changes

- `extract` and `all` choose the residues of the ML region by rule (contacts of the centers, then their salt-bridge, metal and hydrogen-bond partners), with at most 500 atoms including link hydrogens, instead of by a radius of 2.6 Å. Giving `-r`, `--radius-het2het` or `--exclude-backbone` selects by radius as before.
- The structures in `segments/seg_XX/` are named `seg_XX_reactant`, `seg_XX_ts` and `seg_XX_product` instead of `reactant`, `ts` and `product`.
- With `--embedcharge`, finite-difference Hessians of MACE-POLAR leave out the response of the ML region to moving charges in the MM–MM part, as the xTB correction does. `--embedcharge-hessian full` includes it.
- The MACE model names `small`, `medium` and `large` are refused, because the two packages read them as different models. Use `off:small` (MACE-OFF23) or `mp:small` (MACE-MP).
- `mm-parm` stops for ligands with a multiplicity above 1, whose charges had been computed as closed-shell, and for an unknown residue inside a chain, which had been built without its peptide bonds. Supply the topology with `--parm`.

### Added

- `extract` and `all` have `--selection`, `--max-atoms` and `--min-atoms`.
- The Colab notebook has a choice between the rule and the radius, with the rule as default.
- `--embedcharge-hessian full|approx` for the xTB correction and MACE-POLAR. With `--hessian-calc-mode Analytical`, MACE-POLAR includes the point charges in its analytical Hessian.
- With `--thermo`, `all` reports the number of imaginary modes of R and P.

### Changed

- Static figures are drawn with matplotlib. Chrome and Kaleido are no longer needed.
- MACE-POLAR with `--embedcharge` had been evaluated three times per structure. It is now evaluated once: 2.3 times faster, with 3.4 instead of 8.8 GiB of GPU memory (150 ML atoms).
- Fewer model evaluations: analytical Hessians skip frozen atoms, `sp` and `--calc-file` calculators evaluate each structure once, and `all` reuses the energies and Hessians of its stages.

### Fixed

- Free energies: a mode between −5 and 0 cm⁻¹ was left out, while one between 0 and 5 cm⁻¹ was counted. Both now count with their absolute value.
- IRC: large models were reported as converged midway, and a branch could end on a slope.
- `all` from a TS: R and P were named by the energies before the endpoint optimization.
- `all --no-preopt` relaxed every structure except the first even when their frozen atoms already coincided.
- DMF: frozen atoms could move, which lowered the barrier.
- `scan2d` could start a point from a distant structure. `scan` did not cover a requested dihedral range, and its trajectory lacked the starting structure of a two-sided scan.
- `scan3d` treated dihedrals such as 179° and −179° as far apart when it chose the nearest starting structure.
- `--flatten` could remove the mode being followed when no reference mode was given.
- Dimer: the direction hardly rotated when many atoms were frozen.
- `redund` and `dlc` coordinates: molecules held together only by hydrogen bonds were reported as converged too early.
- Finite-difference Hessians in single precision lost accuracy far from the origin (six times larger errors at 50 Å).
- UMA tasks other than `omol` received a spin multiplicity.
- `dft` ignored the `nlc` setting.
- `freq` failed with movable four-point water, and `--active-dof-mode all` left out the frozen layer.
- `-l` with a residue inside a chain that the force field knows cut the chain in the topology.
- `extract`: waters that share a residue number were taken as one residue, atoms listed after other residues were lost, and an mmCIF file with rows out of order gave ML regions with missing residues.

## [0.10.2] — 2026-12-28

### Fixed

- `all -l` with one number (e.g. `-l -2`): the charge of the ligand was 0 in the MM topology. It is now applied; with several kinds of non-standard residues, give the charge of each (e.g. `-l 'SAM:1,GPP:-3'`).
- `all --freeze-atoms`: the IRC froze the wrong atoms, shifted by one.
- ff19SB (default): Lennard-Jones parameters of the alpha carbon, sulfur and thiol hydrogen were replaced by those of other force fields. Rebuild the topology to use the corrected values.

## [0.10.1] — 2026-12-27

### Fixed

- GSM regression fixed.

## [0.10.0] — 2026-12-25

### Breaking changes

- With `--dft` and without `--thermo`, `rate_limiting_step` and `overall_reaction_energy_kcal` in `summary.json` are now ML(DFT)/MM energies, also written to the new `post_segments[].dft_mlmm`, instead of DFT energies of the ML region without the MM contribution.
- With `--embedcharge`, the xTB correction of the MLIP backends now treats the MM charges as point charges. xTB had damped them, which prevented distant charges from canceling (error of 0.34 kcal/mol for a unit charge at 10 Å).
- With a MACE-POLAR model, `--embedcharge` now keeps the short-range ML–MM electrostatics at the force-field level. Leaving them out had weakened a hydrogen bond to water by about 10 kcal/mol at 1.8 Å.
- `irc`, Hessian-mode scans and path preoptimization, and Hessian-mode `opt` and `tsopt` without microiteration now stop with an error before the calculation when `--hessian-cutoff`, `calc.hess_cutoff` or `calc.hess_mm_atoms` excludes movable atoms from the Hessian. The excluded atoms had stayed in place while the run reported convergence.
- `all --resume` and `--resume-segment` no longer accept output directories from earlier versions, because energies may not be comparable.
- `all -s` now stops when the last structure of a scan stage has not converged, instead of continuing to the path search.

### Added

- MLIP weights can now be loaded from shared directories listed in the environment variable `MLMM_MODEL_DIR` (`:`-separated). For UMA, ORB, MACE and AIMNet2, a downloaded model file in `<dir>/<backend>/` or `<dir>/` is loaded from there, without a download or, for UMA, a Hugging Face login; other models are downloaded as before. The run prints `[backend] Using local weights: <path>`, and the model name in the output does not change.
- `opt`, `tsopt` and `all` have `--quadmac`: each macro step of microiteration moves the ML and movable MM atoms together, using analytical MM Hessian blocks (QuadMac, Vreven et al. 2006). It can remove imaginary modes that remain in the MM environment after the optimization of R, TS or P. It is off by default.
- With `--embedcharge`, a `--calc-file` calculator implementing the `embed()` method of ASE's QM/MM interface now uses its own electrostatic embedding. Other calculators keep the xTB correction.
- In `all`, `summary.log` now lists the ML(DFT)/MM energies, and `summary.json` records the scan outcome in `scan`.

### Fixed

Calculation:

- Gibbs energies of `all --thermo` with three or more inputs: R and P from the second segment on used other movable atoms than the TS.
- 12-6-4 ion parameters with `--mm-backend openmm`: C4 energy between a metal and its ligands in the ML region left in the MM energy, in addition to the ML energy (28 kcal/mol for one Mg2+ site).
- GSM: incorrect climbing-image tangent, and climbing started too early, when atoms are frozen.
- DMF: convergence reported without optimization with `--no-align` when the frozen atoms of the end structures differ; atoms swapped when the end structures list the elements in different orders (now an error).
- TS optimization: rotation of the whole structure followed when fewer than three atoms are frozen.
- Internal coordinates (`--coord-type dlc`, `redund` and `tric`) with frozen atoms: false convergence at structures that are not minima, or a stop with an error. The coordinates now include the Cartesian coordinates of the movable atoms (HDLC), and convergence is also checked on their Cartesian forces.
- `--coord-type tric`: undefined rotational coordinates for linear fragments.
- Thermochemistry: linear molecules such as CO2 treated as nonlinear, which changed their Gibbs energy. Molecules with all atoms within 0.01 Å of a single line are now treated as linear.
- DFT: missing effective core potentials (ECPs) with basis sets such as LANL2DZ, cc-pVTZ-PP and def2 (Ce to Lu), which produced meaningless energies. The matching ECPs are now applied, and the run stops when PySCF lacks the required ECP.
- `path-search`: segments reported as converged when the first path or the end structures had not converged.
- `sp` with `geom.coord_type: dlc`: forces and Hessian written in internal coordinates.

`all`:

- `--model-pdb`: ML region not passed to the scan and the path search, and ML charge taken from `-c` when both are given.
- Stop of `-c` with `--no-detect-layer`, and of `-s` after the scan when atoms are frozen.
- TS-only runs with an XYZ input and `--ref-pdb`: older XYZ file of the same name used, and MM atoms of R and P moved that are frozen in the TS.
- Energies of different conditions mixed after `--resume-segment` with another temperature, pressure or DFT setting.
- Zero barrier with `--tsopt` and `irc.forward: false` or `irc.backward: false` (now an error).
- Incorrect energies in the MEP energy diagram, and values of one segment reported for the full reaction in `summary.log`.
- DFT grid level or solvent given only in `dft.pyscf` rejected.
- Reason not printed when a stage rejects an option.

Structures and charges:

- Heme iron and hydrogens such as `HO5'` and `1HG2` read as other elements in PDB files without an element column. ML atoms whose element differs from the parm7 now stop the run.
- Error for PDB files whose atom count differs from the `MASTER` record, and for LEaP ions and halogens without an element column.
- Incorrect charge of N termini with hydrogens `H`, `H2` and `H3` (now +1), of residues that keep no atoms or only their main chain (now 0), and of `EU` (now +2; `EU3` is +3).
- `extract`: two overlapping link hydrogens on `AIB`; atoms swapped between mmCIF inputs whose names differ only after the fourth character (now an error).
- `mm-parm`: two ligands merged that differ only by insertion code. `define-layer`: an ion and an amino acid merged that share a residue number.
- `oniom-export --mode orca`: ORCA force-field file of another topology reused (now an error).

## [0.9.3] — 2026-12-18

### Fixed

- Previously, the intermediate MM relaxations of microiteration in `opt` and `tsopt` stopped once the MM forces met their criteria. TS optimizations could then stop early on an energy plateau or accept a structure without the reaction mode as the TS. Every MM relaxation now uses all criteria of `microiter.micro_thresh`, as in 0.7.0.
- Previously, the `extract` warning for a HIS, HID or HIE with both HD1 and HE2 suggested HIP or `-q`, although counting it as 0 gives the correct total when the His took a proton from the ligand and the ligand charge is the one before the transfer. The warning now says that the residue was counted as 0 by its name and that HIP counts +1.

## [0.9.2] — 2026-12-12

### Fixed

- Previously, a PDB with several MODELs was read with the atoms of every model, so `sp`, `opt` and the other commands stopped (for example, "model_pdb atom ... matches 2 input atoms"). The first model is now used, with a warning.
- Previously, `path-search` with an altLoc `--ref-pdb` and `--model-indices` silently shifted every index after the altLoc atom by one atom. The indices now select the intended atoms.
- Previously, `--model-pdb` failed for a pocket that `extract` wrote from an input with recurring chains (such as 1NEY) or repeated residue numbers, for the PDB or mmCIF that `extract` writes for mmCIF input, and for residue numbers of 10000 or more; `all -c` stopped at stage 1b when chains recur, and `-l` without `-q` failed with an mmCIF `--model-pdb`. These models are now accepted, and the atoms of `--model-pdb` may be in any order.
- Previously, `dft` could write renumbered residue numbers to its PDB outputs. They now keep the input's numbers.
- Previously, PDBs whose atom serials or residue numbers overflow their columns were read as alternate locations, so atoms were dropped or renamed, and `--ref-pdb` failed with an altLoc PDB. These inputs are now read correctly, and `fix-altloc` stops with an error on a file with overflowing columns instead of writing a wrong one.
- Previously, when the alternate locations of a residue were different residue types (such as CYS and CSO), the atoms of both were kept. Now only the chosen residue is kept.
- Previously, a PDB with non-UTF-8 bytes in its header stopped `fix-altloc` and the calculation commands. Such PDBs are now read.
- Previously, `extract` added a link hydrogen only at four fixed atom pairs, so carbons cut elsewhere (in ACE and NME caps, between HETATM residues, in residues such as AIB) were left uncapped. Every cut carbon now gets a link hydrogen.
- Previously, an ACE kept before a proline lost atoms, `--exclude-backbone` dropped a proline touched only through its ring, deuterium counted as a heteroatom for `--radius-het2het`, and `-r 0` did not turn off the radius expansion. These are fixed, and a GLY added with `--selected-resn` that ends up with no atoms is now warned about.
- Previously, with several inputs, `extract` could still cut the model at the ring N of a proline that followed another proline. This is now fixed for several inputs too.
- Previously, termini with the CHARMM names (HT1–HT3, HN1/HN2, OT1/OT2) were not counted as charged, the charge of the whole structure (as in `all` without `-c`) missed an OT2 C terminus that `extract` counted, and the methyl hydrogens of ACE, NME and CT3 caps were counted as a charged N terminus. These are now counted correctly.
- Previously, a HIS, HID or HIE with H on both ring nitrogens was counted as 0 without notice. It is still counted by its name, and a warning now names the residue (for a cationic His, name it HIP or set the total charge with `-q`).
- Previously, residues told apart only by segID were counted as one residue in the charges, `A:SER:60` also selected 60A, `-c 'SAM,A:3'` stopped with an error, and NHYP and mixed-case or long mmCIF residue names were misread. These selections and charges are now correct.
- Previously, mmCIF chains longer than 9999 residues lost peptide bonds, waters with the same chain and number as an altLoc residue were dropped, mmCIF without `auth_seq_id` split ligands into one residue per atom, residue −1000 and six-digit serials were misread, and elements were misread without the element column. These inputs are now read correctly.
- Previously, `extract -i x.cif -o x.pdb` wrote its `.cif` companion over the input, and `define-layer` could do the same; `-o model.cif` deleted its own output and unrelated `.cif` files, quoted `~` paths failed, a second `-o` for one input was ignored, inputs with the same file name stopped `extract`, and link-hydrogen serials above 99999 overflowed their column. Outputs that would overwrite an input are now rejected, other outputs are kept, inputs with the same file name get numbered outputs (`pocket_x_01.pdb`), and two `-o` paths for one input are an error.
- Previously, the installation guide did not say what to do when the system gcc is too old for C++20, and the hessian_ff build failed. It now gives the check and two remedies.

## [0.9.1] — 2026-12-11

### Fixed

- Previously, `extract`, `all` and the other commands renumbered the residues in the output PDB (including `ml_region.pdb`) from 1 in chain A when the input PDB had alternate locations (altLoc), so TRP 143 of 3BWM became TRP 142. The input is now read as `fix-altloc` writes it, so the output PDB keeps the input's chain IDs and residue numbers, and the extra `.cif` file is no longer written.
- `--model-pdb` failed with "absent from the input PDB" for mmCIF input and for PDB input with alternate locations unless the residues were numbered consecutively from 1 in chain A. It now accepts an ML-region PDB with the input's residue numbers.
- Previously, when the residue added before a selected proline or hydroxyproline was itself a proline or hydroxyproline, `extract` did not add the residue before it, so the model was cut at its ring N. That residue is now added.

## [0.9.0] — 2026-12-10

### Breaking changes

- UMA and ORB models are compiled only with `--compile` or `calc.compile_model: true`; 0.8.0 compiled them by default. With a 328-atom ML region the compiled runs were slower (127.6 s instead of 106.7 s for 60 optimization cycles, 167.1 s instead of 147.6 s for 40 IRC steps), mostly in the first finite-difference Hessian.
- IRC approximates the Hessian products of the EulerPC predictor and corrector in a Krylov basis (tolerance 1e-8) and falls back to the exact loops when the approximation does not converge; `PYSIS_IRC_KRYLOV=0` restores the exact loops. For an 8,070-coordinate Hessian, IRC took 142 s instead of 171 s, and in 12 test reactions the endpoint energies changed by less than 0.003 kcal/mol.
- RS-P-RFO solves both RFO subproblems with the secular equation in every step, including roots next to a pole, instead of falling back to a dense eigendecomposition. Steps agree with the dense solver to about 1e-11; one TS search with a 328-atom ML region converged in 261 cycles instead of 572 (488 s instead of 1,198 s), with TS energies 0.045 kcal/mol apart.
- GSM picks the climbing images from the energies of the last force evaluation instead of evaluating every image again after each reparametrization. Path optimization took 15–57 % less time in 15 test reactions; the chosen images, and with them the MEP, can change.
- `mm-parm` gives residues that tleap does not know ABCG2 charges (antechamber `-c abcg2`) instead of AM1-BCC. `--charge-method bcc` restores AM1-BCC. `all` builds its parm7 with the default; to use AM1-BCC there, build the parm7 with `mm-parm --charge-method bcc` and pass it with `--parm7`.
- With `--flatten`, `opt` and `tsopt` (RS-P-RFO, RS-I-RFO and TRIM) extend each displacement in 0.10 Å steps while the energy keeps falling, up to 0.5 Å. In `tsopt`, the `hessian_dimer` keys `flatten_line_search` (default true) and `flatten_line_search_max_amp_ang` (0.5) control it, and `flatten_line_search: false` restores the 0.8.0 flattening. Dimer mode keeps the fixed amplitude.

### Changed

- `hessian_ff` builds the nonbonded pair list and the pair coefficients in blocks. For a 21,972-atom enzyme the peak memory up to the force-field setup fell from 26.2 GiB to 11.7 GiB and the time from 26.6 s to 4.6 s; the pair order and values are unchanged.
- The real-system MM calculator, including the macro calculator of microiteration, evaluates only the terms that touch a movable atom and adds the terms among frozen atoms from a cache while the frozen coordinates stay the same. Energies and forces are unchanged within rounding.
- Faster steps with unchanged results: active-atom indices are found in O(N), the TS-BFGS update reuses the eigendecomposition of the previous step, frequency analysis builds one calculator instead of two and detects the point group while the Hessian runs, and trajectories and vibrational-mode files are written without being read back (same bytes; a mode file takes 0.8–1.1 s instead of 2.1–2.7 s).
- With `--compile`, a UMA model compiles once per run instead of again whenever the gradient mode or the number of structures in a finite-difference batch changes.
- The Colab notebook no longer pins the runtime and installs ORB into its own Python 3.12 environment on newer runtimes. The GUI follows Colab's light or dark theme, grows with the page, draws trajectory bonds per frame, and has a Cartoon toggle in Results.
- The agent skills use date-and-sequence job names, describe success as the final TS and endpoint optimizations plus the requested outputs (IRC convergence is diagnostic), and point to `reaction_mode_source` when n_imag ≥ 2.

### Fixed

- Load results in the Colab GUI shows the viewer again; after an example was loaded it reported a changed input order instead. The energy plots follow the light or dark theme.

## [0.8.0] — 2026-12-06

### Breaking changes

- The `hessian_ff` MM Hessian is analytical by default again (`calc.mm_fd: null`). Since v0.3.3 it had been a finite difference that evaluated the MM forces of the whole system six times per Hessian atom; for a 21,666-atom enzyme this took about 4,000 s per Hessian instead of about 5 s. `calc.mm_fd: true` keeps finite differences, and `openmm` still uses them.
- TS optimization stops on an energy plateau by default once both force criteria are met (energy range below 1e-4 hartree over 50 cycles). The exact Hessian then counts the imaginary modes: with exactly one, the TS is reported as converged with `stopped_on_energy_plateau: true` and `all` continues to IRC. While a force criterion is unmet, a flat energy does not stop the run. `--no-stop-plateau` restores the previous behavior.
- Microiteration MM relaxations stop once the maximum and RMS force criteria are met. When the macro step meets its convergence criteria, the MM is relaxed with the full criteria and convergence is checked again, so the final geometry meets the same criteria as before.
- The IRC endpoint Hessian seeds endpoint optimization again, including directions that stopped when the predictor was exhausted. It is matched on the macro coordinates, which the MM relaxation does not move; the IRC status of those directions is still reported as not converged.
- UMA and ORB models are compiled by default in every command except `sp`. `--no-compile` turns this off; analytical Hessians stay uncompiled, and without a C++ compiler the default warns and continues uncompiled.
- The finite-difference ML Hessian evaluates the displacements in batches sized from GPU memory (from total memory under `--deterministic`). Results change only by rounding.
- A Hessian read with `--read-hess` only seeds the TS search. The final saddle check uses a Hessian computed at the final geometry, so a minimum is no longer reported as a first-order saddle.
- Configuration YAML with duplicate keys, or whose root is not a mapping, is rejected.
- `--deterministic` with multi-worker UMA prediction is rejected.
- Four-point water with `--mm-backend openmm` and `--embedcharge` is rejected, because the embedding charges would use stale virtual-site positions.
- `define-layer` rejects an atom specification that matches more than one atom, and `oniom-export` rejects coordinates whose atom order differs from the model.

### Added

- `tsopt`, `opt` and `all` accept `--hess-device` for Hessian storage and matrix operations, as `irc` and `freq` already did. `all` forwards it to TS optimization, IRC, the R/TS/P frequency calculations and RFO endpoint optimization.
- When the optimized IRC reactant or product does not have the bonds of the corresponding MEP endpoint, `all` writes a warning with the differing bonds to `run.log` and `summary.log` and records them under `endpoint_opt.connectivity` in `summary.json`; the status and exit code do not change.

### Changed

- IRC keeps one dense working Hessian on the GPU between evaluations. The backward TS seed is saved on the CPU, and Bofill update factors recover the Hessian products needed by the corrector.
- TS optimization and flattening release Hessians and eigenvectors after their last use.
- The TS-BFGS update in `opt --opt-mode hess` uses fewer dense temporary matrices.
- Optional Bofill updates in Dimer flattening process triangular indices in bounded row blocks.
- Vibrational analysis keeps the PHVA eigenvectors in active coordinates and expands only the modes that are written (about 6.4 GiB less for a 22,000-atom system).
- RS-I-RFO, RS-P-RFO and TRIM avoid a second diagonalisation and GPU-to-CPU copies in every step; restraint Hessians are added on the active block only; the IRC initial displacement back-transforms only the chosen mode; the EulerPC corrector computes the Hessian–displacement product once.
- GSM keeps only the latest perpendicular forces, skips the highest-image search when climbing is off, interpolates only the Cartesian components that change, and reuses the gradient at the Lanczos base point.
- AIMNet2 evaluates forces once per point; the layer and embedding cutoffs use a nearest-neighbour search; ONIOM model coordinates are copied with index arrays.
- `scan3d` evaluates the interpolation in chunks and frees used start candidates; `--no-plot` skips figure-only work, and the combined IRC plot is drawn without a temporary XYZ file.
- Help, warnings and docs separate the optimizer's saddle check from the post-convergence frequency analysis of `--skip-final-freq`.

### Fixed

- `--flatten` runs after an energy-plateau stop with two or more imaginary modes. It had stopped with "target mode sign never determined" because the plateau stop never identified the reaction mode.
- Microiteration TS optimization with `--flatten` no longer stops with an error when the initial MM relaxation of a flatten branch does not converge; the branch is scored as not converged (since v0.3.3).
- `mlmm all -b dft` writes only calculator keys to the child `calc.dft`, so the child stages no longer stop on unknown keys.
- MM-only micro steps evaluate the MM system once per step instead of twice (a regression since v0.3.3).
- The `hessian_ff` native kernels release the Python GIL, so the ML (GPU) and MM (CPU) evaluations run in parallel as documented.
- Microiteration TS optimization prints the `[hessian] Completed` lines of the verification Hessian again; they had been buffered and never printed since v0.3.3.
- Microiteration TS optimization reuses the ML high-level Hessian of the verification step in the final frequency analysis at the same geometry instead of computing it again (a duplicate since v0.3.5). Results are unchanged.
- With fairchem-core 2.26, the opt-in analytical UMA Hessian returned an all-zero ML block without an error. It now keeps the autograd graph; if the predictor still returns an energy without one, the run stops and suggests `--hessian-calc-mode FiniteDifference`. The default finite-difference Hessian was not affected.
- The ORB analytical Hessian stops with the same message when the energy has no autograd graph, instead of returning zeros.
- Four-point water (OPC) with `--mm-backend openmm` no longer stops at the first Hessian; virtual sites are left out of the ML/MM Hessian bookkeeping.
- MACE shifts all atoms together when it centres the structure, so fixed atoms no longer distort the input; MACE model paths and URLs keep their case.
- DFT/MM uses the resolved CUDA device; a failed SCF resets the DFT cache; a failed deterministic setup restores the PyTorch state; the xTB embedding correction splits the cores between its two runs.
- The Dimer starting direction from a file is accepted when the rotation is biased; Dimer direction files are written only with `write_orientations: true`; `--no-convert-files` also skips the imaginary-mode PDB.
- QRRHO free energies stay finite for tiny positive frequencies, and `energy-diagram` rejects non-finite energies.
- `opt` no longer deletes an input that has the name of an output, and the IRC dump name is checked for collisions with the inputs.
- GSM refinement no longer updates the original endpoints, so bond changes at the ends are detected; `scan2d` uses the periodic dihedral distance to choose start structures; IRC options are type- and range-checked; optimizer trajectories end with the final geometry at the cycle limit, without duplicate frames between Dimer segments.
- Resume checks the PDBs used to assign the IRC ends, combines DFT diagrams only across segments with the same DFT settings, and writes its checkpoint before deleting outputs; the legacy `mep.pdb` is removed only after the output directory is locked; `all --dry-run` reports conflicting threshold settings; the log follows `all.out_dir` from YAML.
- `extract` keeps duplicate atom names within a residue, reads Gaussian input with `Units=Bohr`, keeps modified-residue charges per call, and validates charges before writing; `mm-parm` writes its three outputs together; `hessian_ff` reads headerless XYZ files whose coordinates are integers.
- Colab uses a source checkout only for debug installs, caches examples per release, and no longer reuses a partly downloaded example.
- The wheel no longer ships the `hessian_ff` tests.

## [0.7.0] — 2026-11-09

### Breaking changes

- With MACE-POLAR, `--embedcharge` uses the model's native electrostatic response instead of an xTB correction. Energies, forces, and Hessians can therefore change for this combination.

### Added

- Native embedding includes forces on both ML atoms and MM point charges, link-H force projection, and a correction Hessian from finite differences of forces.
- Install the native embedding dependencies in the MACE environment: `pip install 'mace-torch[polar]>=0.3.17' 'graph-longrange>=0.4.4'`.
- `--plot/--no-plot` on workflows that produce figures. Plots remain on by default; `--no-plot` retains numerical and structural outputs.
- MACE-POLAR citations in the existing method reference list.
- Updated English and Japanese setup and backend documentation.

## [0.6.1] — 2026-11-08

### Breaking changes

- Select the highest-energy internal local peak in each trajectory interval as the HEI, even when an endpoint has higher energy.
- Calculate MEP barriers relative to the preceding local minimum (basin), using the starting structure when no preceding minimum exists. Paths without an internal peak report a `null` barrier and do not proceed to TS optimization.

### Fixed

- Reduce interpolation overshoot in fully grown GSM strings with `--gsm-param energy` using centripetal Catmull–Rom interpolation.

### Added

- Suggest rerunning MEP searches with `--max-nodes 50` or higher when TS optimization ends with `n_imag=0`.
- Recommend `search.refine_mode: minima` with `--refine-path` and `--gsm-param energy`, and warn that combining these options with `peak` may cause endpoint optimization during refinement to fail.
- Report IRC endpoint optimization time separately.

## [0.6.0] — 2026-11-06

### Breaking changes

- Remove the `[orb]` extras due to conflict with `fairchem-core`. **The ORB backend itself is still available.** Install `orb-models` directly in a separate environment. If `fairchem-core` is already installed in that environment, uninstall it first.
- For atom pairs that include a metal, bond formation or cleavage now requires a larger change in interatomic distance. With the default `bond.metal_delta_fraction` of 0.40, the required change is about 1.0 Å for Mg–O. All bond detection, including the IRC endpoint matching of `all` and `irc`, reads the YAML `bond` section.
- Input alignment relaxations use the package L-BFGS defaults with the `gau` preset; the `--thresh` of `path-opt`, `path-search` and `all` no longer applies to them.
- If a segment stops before IRC, `all` continues with the remaining segments. If an MEP is available, the command exits with code 0, and `summary.json` reports `"execution_status": "completed"` and `"scientific_status": "partial"`; `pipeline_stop` keeps the first stop and `stopped_segments` lists every stop.
- When `all` runs without `--refine-path`, it skips segment creation and TS optimization for any interval whose highest-energy image is an endpoint, matching the behavior of `path-search` (`endpoint_hei`).

### Added

- `all --resume` continues after a process stop from the first unfinished segment, keeping the completed segments and their aggregate results.
- `all --precision-post tf32|fp32|fp64` sets the MLIP precision of TS optimization, IRC, the endpoint optimizations and freq; unset, they use `--precision`.
- `--compile/--no-compile` on every command that has `--precision` runs the UMA or ORB model of the ML region through torch.compile; it pays off only in long runs.
- Python 3.13 is supported (`>=3.12,<3.14`); ORB still needs Python 3.12.
- A run that finds no compiler or CUDA build tools, or cannot start Chrome prints `Missing system prerequisite: ...` with the install commands instead of a traceback.
- Colab notebook: an `install_xtb` check box in Installation installs xTB.

### Changed

- UMA and ORB are no longer compiled by default, and UMA fp64 uses the fast-path settings (about 1.8x faster on a 632-atom cluster).
- `run.log` is written while the command runs, also records C libraries and child processes, and a rerun into the same `-o` appends to it.
- Without `-v 3`, FAIR-Chem's inference-settings line and choreographer's `Resorting to unclean kill browser.` are no longer shown.
- MM Hessian calculations now use less memory and produce the same numerical results.
- Colab notebook: the GUI fits the visible pane from 721 px wide. Clicking in the Mol* viewer now preserves the current view.
- Docs, skills and error messages use existing compilers; for a missing compiler or CUDA, they suggest loading gcc and CUDA with `module load` or installing `cuda-nvcc` with conda.
- Docs, skills and CLI help: wrong statements are corrected, unclear passages reworded, ORB is installed in its own environment after removing `fairchem-core`, and `--mm-backend` says that `hessian_ff` is the MM engine bundled with mlmm-toolkit.
- For a TS with more than one imaginary mode, the hint suggests `--flatten` or a rerun in fp64 (`--precision-post fp64` for `all`, `--precision fp64` for `tsopt`, when the backend runs below fp64); `--refine-path` is suggested only when no imaginary mode is found.

### Fixed

- `all --resume-segment` continues a run that stopped during post-processing, reuses the saved parm7, and stops with an error when the post-processing precision differs from the saved run.
- `all --resume` and `--resume-segment` show the saved ML-region files in the output directory instead of temporary copies that are deleted at the end.
- `all`: an unconverged endpoint, including an early optimizer stop, keeps its last structure and skips that segment's freq and DFT; later segments continue and the result is `partial` with exit 0.
- `mm-parm --add-h` names each histidine from the hydrogens PDBFixer adds; before, tleap stopped on proteins with histidine.
- Multi-segment `all` runs: the TS labels follow the segment numbers, the `summary.log` table covers every segment, and kink intervals are excluded from TS post-processing.
- `opt` and `tsopt`: final forces, steps and `convergence_thresholds` are recorded for every optimizer; forces match the final geometry. `opt --mm-only` names the MM engine instead of UMA.
- RS-P-RFO no longer stops when a step exceeds the trust radius only by rounding (at most 1e-9 relative), and GPU DFT loads the environment's libcusolver on nodes without a system CUDA toolkit.

## [0.5.0] — 2026-10-24

### Breaking changes

- Require Python 3.12 (`>=3.12,<3.13`): Python 3.11 and 3.13 are no longer supported, and the `[orb]` extra installs orb-models >= 0.7.0, the release with orbmol-v2.
- The default UMA model is `uma-s-1p2p1` and the default ORB model is `orbmol-v2`, the models the backends recommend; `--backend-model uma-s-1p2` or `orb_v3_conservative_omol` selects the previous defaults.
- `--precision fp32` (and `calc.precision: float32` for ORB) is IEEE FP32 on every backend: ORB uses `float32-highest` instead of `float32-high` (TF32), and a TF32 run records `mlip_precision: tf32`.
- ORB accepts only conservative models (forces from the energy gradient).

### Added

- Add `--precision tf32`: TF32 matrix multiplications for UMA (UMA Nitro where fairchem-core provides it) and ORB (`float32-high`), for screening; MACE, AIMNet2 and `--calc-file` reject it.
- Support the `uma-s-1p2p1-ft-d4rev` UMA fine-tune (ωB97M-D4rev; fairchem-core >= 2.24), the ORB `orbmol-v2` model (conservative, with learnable long-range electrostatics; orb-models >= 0.7.0), and `MACE-POLAR-1-S`/`-M`/`-L` (mace-torch 0.3.16 with graph-longrange 0.4.0); document the AIMNet2 `aimnet2-2025`, `aimnet2-nse` and `aimnet2-pd` models.

### Fixed

- UMA `fp32` no longer follows fairchem-core's default inference preset, which fairchem-core 2.24 made a TF32 mode; every UMA route passes explicit settings, and a predictor loaded in the other matmul mode stops the run.

## [0.4.2] — 2026-10-22

### Changed

- Compute the Hessian of the `--embedcharge` xTB correction far more efficiently: only the ML atoms and link hydrogens are displaced, the ML–MM block comes from the point-charge forces and the MM–MM block from the xTB charges of the ML region, so `freq`, `tsopt` and `irc` with an MLIP no longer grow with the number of MM atoms (the coupling of two MM charges through the polarized ML region is left out).

### Fixed

- `--embedcharge-cutoff` is measured once on the `--ref-pdb` structure (else the `-i` PDB), and `all` uses one structure for all its stages, so dimer segments, restarts and R, TS and P keep the same point charges; MM atoms one or two bonds from the ML region stay out at any cutoff, so `--embedcharge-cutoff 12` does not restore the 0.4.0 selection as the 0.4.1 entry says.
- `dft`, `path-opt` and `path-search` apply `--ref-pdb` to a PDB input, as the other commands do.
- The MM host of a manual `link_mlmm` pair is never a point charge, even without a parm7 bond.
- MLIP backends stop with an error, as DFT does, when `--embedcharge` selects no point charges.

## [0.4.1] — 2026-10-21

### Fixed

- Count the ML–MM electrostatics of `--embedcharge` once in `-b dft`, `mlmm dft`, and the xTB correction of the MLIP backends, following ONIOM-EE as in Gaussian ([#18](https://github.com/t-0hmura/mlmm_toolkit/issues/18), [#19](https://github.com/t-0hmura/mlmm_toolkit/pull/19)); the xTB correction now includes the link hydrogens.

### Changed

- `--embedcharge-cutoff` has no default: every MM atom except those one or two bonds from the ML region is a point charge (`--embedcharge-cutoff 12` restores the previous selection).
- Place the scaled link hydrogen with an H radius of 0.31 Å (C–H 1.077 Å for a cut C–C bond); ML/MM results with a cut bond change slightly.

## [0.4.0] — 2026-10-12

### Breaking changes

- The MCP server (`mlmm-mcp`) and the `[mcp]` extra are removed; AI agents run the CLI directly with the bundled skills.
- Result JSON keeps `execution_status` and `scientific_status` and drops the generic `status` and duplicate reason fields (JSON schema 4.0); exit codes are 0 for success or a usable partial result, 1 for failure, 2 for invalid input, and 130 for interruption.
- `--dump-hess` and `--read-hess` files are one plain NumPy `.npy` array instead of `.npz`; convert an older file with `numpy.save("hessian.npy", numpy.load("old.npz")["hessian"])`.
- TS-only `all` names the IRC endpoints reactant and product (the higher-energy endpoint is the reactant), and `tsopt` records the optimizer that ran in `opt_mode`.
- `scan2d` and `scan3d` name grid points by the target distances, and `surface.csv` holds the measured values, with the targets in new `target_*` columns.
- `add-elem-info` keeps valid element columns unless `--overwrite-elem` is given, and `--overwrite` replaces the input file when `-o` is omitted.
- `-b/--backend` is case-sensitive; unknown `dmf` keys, non-mapping YAML sections, and `rsirfo.root` are errors; `path-opt --ref-pdb` takes one template; `--print-parsed` is removed from `scan`, `scan2d`, and `scan3d`.
- The v0.1.x calculator aliases and `mlmm_ase()`, `irc --allow-unverified-hess-state`, and the `tsopt` statuses `unverified` and `energy_missing` are removed.

### Added

- Add a stateful PySCF/GPU4PySCF DFT/MM backend to calculator-consuming workflows, with point-charge embedding, SCF reuse between steps, analytical Hessians, and opt-in checkpoints.
- Add `--scf-stepwise-grid` to `dft`, `all --dft`, and `-b dft` (on by default; `--no-scf-stepwise-grid` turns it off): the first SCF converges on a coarse grid and passes its density to the SCF on the requested grid.
- Add distance, angle, and dihedral coordinates to `scan`, `scan2d`, `scan3d`, and `all`, and `all --resume-segment N` to restart post-processing from a saved MEP.
- Add `--opt-mode grad|hess` to `scan`, `scan2d`, `scan3d`, `path-opt`, and `path-search` to relax with RFO started from the ML/MM Hessian; `all --opt-mode` is passed to them.
- Add `--read-hess` to `freq` and `tsopt` and `--dump-hess` to `tsopt`, so one Hessian file can be passed between `freq`, `tsopt`, and `irc`.

### Changed

- Reorganize the English and Japanese documentation for first-time users and merge the agent skills into seven.
- Use the low-memory direct-JK GPU route for closed-shell DFT/MM, the current FAIR-Chem/Torch stack, and native CUDA 13 DFT/OpenMM wheels; retain CUDA 12 DFT through the `dft-cuda12` extra.
- Install `pydmf>=1.2` with the package, as pdb2reaction does; DMF needs only cyipopt from conda-forge.
- Classify imaginary modes with the strict ν < −5.00 cm⁻¹ criterion, use TS-BFGS updates for RFO minimizations, and run terminal PHVA in `tsopt` and continue `--flatten` after an energy-plateau stop.
- Use common CLI names with compatibility aliases and `--flag/--no-flag` toggles, reject conflicting explicit CLI and YAML values, and name the MEP trajectory `mep_trj.pdb`.
- Read `opt:` in `path-opt` and `path-search` for endpoint pre-optimization and other single-structure optimizations; string-optimizer settings belong under `stopt:`.

### Fixed

- Import the UMA, ORB, MACE, and AIMNet2 packages only when that backend is built, so a broken install of one backend (for example `warp-lang` needing a newer glibc) no longer stops `dft` and the other backends.
- Read an `-s` stage literal longer than the operating-system path limit as a literal instead of stopping with `File name too long`.
- Cut amino-acid centers in `extract` at the pocket boundary like other residues and read Amber terminal names such as `NPRO` as the standard residue (an N-terminal proline counts +1); a cut outside the link-hydrogen positions gives a warning.
- Infer PDB elements correctly for LEaP chlorine and bromine names (` CL1`), four-character ligand hydrogens (`HG11`), and blank element columns, and stop reading PDB files with ASE, which made a blank-column `CA` calcium in the ML region and the `--ref-pdb` check; `freq` and `irc` use the right masses, and `mm-parm` fills blank columns from the parm7 topology.
- Reuse the TS Hessian in the `irc` and TS `freq` steps of `all` instead of recomputing it, and finalize `all` summaries after a non-converged TS optimization.
- Apply nested YAML optimizer sections instead of failing with `TypeError`, reject multiplicities below 1 in every command, and write `result.json` with the usual file permissions.
- Keep RS-P-RFO TS optimizations going when a second negative mode couples only weakly to the gradient; the restricted-step update of alpha could turn negative or stall and stop the run.
- Write the R/TS/P of `all --tsopt` in `segments/seg_NN/` in the input format (XYZ input gave PDB text; mmCIF input after an MEP or `--resume-segment` gave no `.cif`), name the `mm_parm` topology after the input, and stop when `--no-convert-files` is combined with `--tsopt`, `--thermo`, or `--dft`.
- Include every movable MM atom in the default Hessian of `MLMMCore` and `sp --hess`, as the CLI did (a layered PDB gave an ML-only Hessian), and show the CLI `--freeze-atoms` in `sp --show-config`.
- Stop `tsopt --opt-mode hess` before the optimization, not after it, when `--active-dof-mode` needs atoms outside the `--hess-cutoff` Hessian.
- Write only the macro-step (ML/MM) frames to `optimization_trj.xyz` and `optimization_all_trj.xyz` when `opt` and `tsopt` run microiterations with `--dump`; MM-only relaxation frames were mixed in.
- In the Colab notebook, reset the Mol* view when a structure with another atom count is loaded (an example loaded after another showed an empty viewer; switching between Reactant and Product keeps the view), and install orb-models 0.7 on Python 3.13 runtimes (pip fell back to 0.5, so ORB runs stopped with a backend error).

## [0.3.7] — 2026-09-19

### Changed

- Report execution and scientific status separately; classify a valid TS1 with one unsuccessful endpoint and a converged higher-order saddle point as `partial`.
- Use wB97M-V/def2-SVP as the default DFT method.

### Fixed

- Preserve peptide continuity for amino-acid extraction centers and warn about non-C–C covalent model boundaries.
- Stream XYZ trajectories during PDB/CIF conversion to reduce peak memory.
- Synchronize Colab ML-region extraction and effective-charge controls.
- Document the verified AmberTools 24.8 installation and align the English and Japanese guides.

## [0.3.6] — 2026-09-16

Replaces the withdrawn v0.3.5 release.

### Breaking changes

- JSON schema 3.0 removes IRC directional success fields and the `energy_reactant_hartree` / `energy_product_hartree` aliases; diagnostics are reported separately from numerical convergence.

### Changed

- Replace the 5 cm⁻¹ cutoff with the pysis imaginary-mode criterion; retain signed frequencies and soft positive modes.
- Set the DMF iteration cap to 3000; `--max-depth` now counts subdivision levels (`0`: no subdivision).

### Fixed

- Correct RFO/Hessian updates, TS mode mapping and frequency caches.
- Fix UMA initialization and analytical Hessians ([#298](https://github.com/t-0hmura/pdb2reaction/pull/298)).
- Fix AIMNet2, embedding forces, scan/endpoint status handling and plot export.
- Fix ORB installation with Python 3.12 Colab runtimes, result previews and scan display.

## [0.3.5] — 2026-09-16

> Withdrawn due to extra Hessian evaluations and optimizer changes. Use [v0.3.6](https://github.com/t-0hmura/mlmm_toolkit/releases/tag/v0.3.6) instead.

## [0.3.4] — 2026-09-02

### Added

- Add full-system COMT and refined-path BezA Endpoint examples to the Colab GUI.

### Changed

- Improve the Colab workflow guidance, built-in example walkthroughs, and
  linked setup and runtime help.

## [0.3.3] — 2026-08-29

> Upgrade warning: unchanged inputs can produce different geometries, energies/barriers,
> vibrational classifications, thermochemistry, and scientific/terminal status. Users of
> `result.json`/`summary.json` must review the Breaking changes and output-schema updates below.

### Breaking changes

- Remove the public `--tr-projection` option and the `legacy-active` treatment.
  Frozen-boundary PHVA now always uses the constrained treatment; stale YAML
  values fail explicitly.
- Restrict `path-opt` / `path-search` / `all` `--thresh` to single-structure
  optimizations. It no longer sets the GSM string-optimizer preset, which now
  has its own `--thresh-gsm`. A command that relied on `--thresh` to tighten or
  loosen the string optimizer must pass `--thresh-gsm` as well.
- **CMAP now defaults to the force-field-faithful policy in both MM layers.**
  Parm7 CMAP terms are preserved in both REAL and MODEL calculations, so complete
  model-internal terms cancel in `E_real_low + E_high - E_model_low` while boundary
  terms remain part of the low-level coupling. `--no-cmap` is an explicit
  modified-force-field opt-out and removes CMAP from both layers. Earlier releases
  removed CMAP only from MODEL by default, which mixed two low-level Hamiltonians.
- **`add-elem-info` no longer overwrites its input by default.** Omitting `-o`
  now writes `<input>_add_elem.pdb`. Pass `--inplace` to replace the input;
  `--overwrite` continues to mean re-infer existing element fields.
- **JSON schema 2.0 (breaking).** UMA-specific summary keys became backend-neutral MLIP keys
  (`post_segments[].uma` → `.mlip`, `gibbs_uma` → `gibbs_mlip`, `gibbs_dft_uma` → `gibbs_dft_mlip`);
  the old keys were removed. This is `schema_version: "2.0"`. Update parsers before upgrading.
- **Removed the `add_uma_precision_option` Python alias** (`mlmm.cli.common_options`). It previously
  aliased `add_precision_option`; external scripts importing the old name break with `ImportError`.
  Migration: import `add_precision_option`.
- **MCP tools now reject `extra_args` that override a managed output option.** Passing `-o`/`--out-dir`
  (or another MCP-managed output switch) through `extra_args` now raises `ValueError` instead of being
  forwarded verbatim. Migration: use the tool's own output parameters.
- **MCP `search_paths` now requires `product_pdb` (keyword-only).** The tool previously
  sent one structure to a CLI that requires at least two. Migration: pass the product
  endpoint explicitly; optional `intermediate_pdbs` are inserted in reaction order.
- **Hessian handoffs now verify electronic state.** `freq --dump-hess` writes
  schema 2 with model charge and multiplicity. `irc --read-hess` rejects a
  state mismatch; schema-1 files require explicit
  `--allow-unverified-hess-state` after independent verification.
- **ONIOM reference imports now verify atom order.** Exported inputs carry an
  atom-order digest. `oniom-import --ref-pdb` rejects malformed or mismatched
  markers; markerless files with repeated elements require
  `--allow-unverified-ref-order`, which cannot bypass a known mismatch.
- **The energy-plateau stop is now opt-in and off by default**
  (`opt.energy_plateau: false`), and it never applies to the MM micro
  iterations of a `--microiter` run. A flat energy is not evidence of a
  stationary point, so a run that stopped there reported `stalled` while
  leaving the geometry unconverged; in the micro step a flat MM energy with
  forces still above threshold ended the macro/micro alternation with the
  environment unrelaxed, which left extra imaginary modes in the TS search.
  `--max-cycles` (macro) and `microiter.micro_max_cycles` (micro) remain the
  real bounds. Turn the macro stop back on with `--stop-plateau` (see Added);
  YAML `opt.energy_plateau: true` also still enables it.

### Added

- Add `--gsm-param {equi,energy}` to `all`, `path-opt`, and `path-search` as an advanced GSM node-parameterization control; `equi` remains the default.
- Add `--stop-plateau/--no-stop-plateau`, `--stop-plateau-thresh`, and
  `--stop-plateau-window` to `opt`, `tsopt`, and `all`, exposing the
  energy-plateau stop and its two tuning values on the command line.
- Add `--thresh-gsm` and `--thresh-dmf` to `all`, `path-opt`, and
  `path-search`. The former selects the GSM string-optimizer preset; the latter
  selects the DMF IPOPT dual-infeasibility tolerance (`tight`, `middle`,
  `loose`, or a positive float).
- Add `all --tsopt-from-mep-tan/--no-tsopt-from-mep-tan`. The MEP tangent guides the
  initial TS root by default; when disabled, TSOPT selects from the initial-structure
  Hessian modes.
- Add a runnable full-system BezA example with reactant, intermediate, and
  product structures plus endpoint-MEP and staged-scan workflows.
- Report citations for the methods actually used at the end of `summary.log`
  and final stdout, and expose the same `{method, citation, doi}` records as
  `summary.json.references`.
- Write directly inspectable ML-region structures both before and after link
  hydrogens generated from parm7 ML/MM boundary bonds, including PDB companions
  for PDB input.
- Install AmberTools in the Colab notebook through an isolated Miniforge, so
  `mm-parm` and the DMF path mode run there; the Colab Python environment is
  left untouched.
- Cancel a running Colab job from the interface, and send an occupied output
  directory to `result(1)`, `result(2)`, … instead of writing into it.
- Add an mmCIF/large-PDB bridge (atom-identity–preserving; multi-model input keeps the first model,
  with a warning), exact selectors, safe duplicate atom names, and root/segment CIF companions with
  original identifiers.
- Add `tsopt --ref-mode`, opt-in IRC never-stop traversal, and analytical
  Hessians for ORB, MACE, and AIMNet2.
- Add a release-pinned, keyboard-accessible Colab GUI that preserves full-system
  coordinate/topology identity, accepts a separately prepared model, builds workflow-aware
  commands, reaps interrupted jobs, and limits result views/downloads to the current run.
  Its compact Input, Viewer, Options, and Results workspace co-locates workflow
  selection with a 4:3 molecular view. Exact 3D picks use Mol*'s native focus and
  selection behavior without rebuilding the viewer. The GUI keeps primary-input
  selections separate from view-only secondary structures and rolls back failed structure
  switches. Center selectors retain chain and insertion-code identity;
  incompatible secondary views suppress primary selection and measurement overlays.
  Validation follows the exact command and content hashes for every existing-file input
  declared by the selected Click command, while its transcript remains separate from
  current-run diagnostics. Private runtime files avoid upload collisions; Results links one
  trajectory control to the 3D frame and energy-profile cursor, while keeping structures,
  diagrams, SVG, HTML, CSV, PDF, and other generated files in a separate preview. Missing
  energies, failures, cancellations, and diagnostic bundles remain explicit.
  The input queue appends uploads as removable rows, keeps water visible on request,
  and derives searchable per-option controls and click-to-open help from the selected
  live CLI. Key and advanced controls remain collapsed until needed, while the
  generated command line stays visible.
- Add `opt`/`all --reject-uphill/--no-reject-uphill` (default off). On `all`,
  it is forwarded to the post-IRC endpoint re-optimization child only.
- Add `all --irc-step-size` so the end-to-end workflow can forward a smaller
  EulerPC step to every post-TS IRC branch.
- Detect the molecular point group and external rotational symmetry number for
  every `freq` structure and include the rotational `1/sigma` correction
  automatically. `thermo.symmetry_number` remains an advanced YAML override.
- Add selectable UMA/ORB/MACE/AIMNet2 frame rescoring to `trj2fig`, with model,
  precision, and provenance controls. Comment-energy mode remains
  calculator-free, and rescoring is a pure MLIP calculation rather than ONIOM.
- Announce the first load of each ML backend model with
  `[backend] Preparing MLIP model (...)...` and `[backend] Done.`.

### Changed

- Remove the repeated status/image-count/backend footer from the Colab summary table; the compact run context owns status and artifact details.
- Remove the redundant `Path with N moving images.` startup line; tagged GSM sections and `String=...` records identify progress.
- Rename the prepared Toy inputs to `r_toy.pdb`, `p_toy.pdb`, and `p_toy.parm7` and label the notebook route as MEP mode.
- Enable repeated trajectory playback by default, select stitched `finished_irc_trj` for IRC profiles, and place the trajectory/energy view before result status and generated-file details in Colab.
- Show Hessian cache-reuse notices at `-v 2`; cache identity and rejection details remain at `-v 3`.
- Map the `hess` TS-optimizer preset to RS-P-RFO. Standalone `tsopt` retains RS-I-RFO through `--opt-mode rsirfo`.
- Remove the legacy `light` and `heavy` optimizer aliases; use `grad`/`hess` or the algorithm names exposed by each subcommand.
- Keep finite product cycle defaults: 100000 for ordinary optimization,
  300 for GSM/DMF, 125 for IRC, 100000 for ML/MM microiterations, and 100 for
  DFT SCF. An explicit YAML `null` remains the uncapped engine value.
- Detect B-factor ML/MM layers by default and expose
  `--detect-layer/--no-detect-layer` consistently across commands and `all`
  child stages. Explicit `--model-pdb` / `--model-indices` membership remains
  supported.
- Treat `--embedcharge` as an experimental, opt-in, computationally expensive
  feature. MLIP/MM commands apply the xTB point-charge delta correction; `dft`
  adds MM point charges directly to the PySCF QM Hamiltonian.
- Report every option's effective default. Options whose real default lives in
  a config block are declared `None` so an explicit value stays distinguishable
  from an omission; each now carries that default as a display string, so
  `--help`, `--help-advanced`, the generated reference and the Colab Options
  pane stop reading as unset. The Colab controls -- dropdowns included -- label
  and select `default: <value>`, or `default: None` when there genuinely is none.
- Drop the notice that replaced the preparation panel for workflows that
  extract internally; the panel is simply hidden.
- Name the custom-calculator entry point `--calc-file-func-name`. It names a
  callable inside `--calc-file`, which the previous spelling `--calc-factory`
  left unsaid. `--calc-factory` is removed rather than aliased.
- Head the stdout citation block `====== Citations & References ======` like
  every other console section. `summary.log` keeps its numbered
  `[6] Methods and citations`; the two share one renderer, so the log file's
  section index was leaking into the console. Each method and its numbered
  reference are now printed on separate lines.
- Reconcile a completed Colab run from the browser heartbeat when its final
  widget update is lost, restoring the controls and Results without rerunning
  the GUI cell.
- Keep one execution path in the Colab GUI. An unreachable async twin of the
  whole run path (`_start_async_task`, `_do_validate_async`, `_do_run_guarded`,
  `_do_run_async`, `_stream_async`, `_stop_async_process`,
  `_validate_command_async`, `_async_task_done`) was never called, so a reader
  had two implementations to reason about and only one ever ran. Removed with
  three unreferenced one-liners; the notebook cell is 264 lines shorter.
- Correct the `baker` description in the `opt` skill page: convergence requires
  all four force/step thresholds AND the energy change, not the published
  force-and-either form. The contract gate pinned the stale sentence.
- Rename the Colab preparation button to "Extract ML region & use it", and put a
  one-line hint where the panel used to vanish: `all` extracts internally and
  `extract` is itself the extraction command, so the panel is hidden for both
  and the hint names the route to a standalone `--model-pdb`.
- Make uphill-trial rejection opt-in for L-BFGS and RFO minimization. When
  explicitly enabled, its energy tolerance is `1e-4` Hartree. TS optimization
  always leaves the rejection disabled.
- Restore ordinary IRC's strict energy-rise stop: any positive one-step rise
  stops that direction. `--irc-never-stop` bypasses this and the other physical
  endpoint criteria until the cycle cap.
- Derive the ML-region charge in the Colab notebook from `--ligand-charge`
  instead of requiring a confirmed `-q`; a ticked charge box is now an explicit
  override.
- Install the DFT extra by default in the Colab notebook and verify plot export
  by rendering a PNG. A first run takes several minutes and needs a GPU
  runtime.
- Label thermochemistry as `E + G_corr = G`, force uphill rejection off for
  transition-state optimization, and keep its toggle limited to minimum and
  post-IRC endpoint optimization.
- Apply the `baker` preset as a deliberately tightened variant of the published
  criterion (Bakken and Helgaker, J. Chem. Phys. 117, 9160 (2002)): maximum
  force, RMS force, maximum step, RMS step and the energy change must all hold,
  including the final check of a retained lower-energy geometry at the
  uphill-rejection trust floor. A zero-length step settles the energy criterion,
  because the geometry cannot move.
- Stop forcing one reparametrization pass per growing-string cycle. An image
  already inside the parametrization tolerance is no longer displaced, and
  coincident parameter densities are rejected instead of divided.
- Pin backend setup recipes to the official PyTorch 2.8 wheel matrix, install
  dedicated-environment MACE only after removing `fairchem-core`, and make HPC
  templates fail fast unless the `hessian_ff` JIT compiler prerequisites are
  present.
- Remove the unused internal `AllContext` parameter mirror and break the product
  import cycles (`core.utils`↔`extract`, `freq`↔`opt`) by relocating the shared
  charge/spin preparation and layer helpers; the relocation itself makes no CLI or
  JSON contract change (see the `sp` ML-region resolution change below, which does
  move numbers).
- Reject explicit analytical Hessians with `workers > 1`.
- Project only rigid modes that are an actual null space of the frozen system for
  PHVA, IRC, Dimer, and TS validation, and record the effective mode. The former
  active-fragment projection could hide a real imaginary mode, so `n_imag`, ZPE
  and ΔG‡ move on frozen-boundary systems. The superseded public
  `--tr-projection` option and `legacy-active` treatment are removed.
- Require `n_imag = 1` for TS success, preserve rejected optimizer state, and
  report resolved backend/model/precision and the highest common rate-limiting method.
- Keep the default Hessian TS search on standard restricted-step root
  following. Trial mode-loss rejection, intermediate eigenvalue-structure
  gating, automatic saddle recovery, and automatic displaced multistarts are
  disabled by default. Exact PHVA remains the terminal authority and requires
  `n_imag = 1`; explicit `--flatten` remains available for extra modes.
- Double the default segment path resolution (`max_nodes_segment` 10 → 20), which
  changes the MEP, its highest-energy image, and therefore the reported barrier.
- Unify the residue/ion/water catalog so charge inference recognizes the same
  ions as element inference; charge summaries now include monatomic ions that
  were previously unrecognized.
- Populate missing element columns in the topology-matched PDB exported by
  `mm-parm`, preserving LEaP atom records and order; extraction recovery text
  now names the non-destructive output or explicit `--inplace` route.
- Keep finite-difference Hessian assembly, low-rank Bofill updates, and mass
  scaling device-resident on GPU runs, avoiding per-step host round-trips.
- Make the `tsopt` Hessian-radius contract explicit: an omitted
  `--radius-hessian` includes the movable MM atoms required by the default
  `partial` final-frequency basis, while an explicit narrower cutoff is rejected
  before optimization unless `--active-dof-mode` requests only evaluated atoms.
- Make periodic IRC HDF5 trajectory checkpointing opt-in
  (`irc.dump_every: null` by default). Enabled checkpoints contain coordinates,
  energies, and gradients, but never a dense Hessian.
- Honor YAML `opt.thresh`, the `dft` method, and `--func-basis` in `all`: these are
  forwarded to the post-MEP TSOPT and R/P endpoint-optimization children only when set
  explicitly, so a YAML value is no longer clobbered by a hardcoded default. Endpoint
  geometry/energy and DFT numbers change when configured.
- Build the align/refine and `--no-tsopt` HEI-probe calculators from the resolved
  calculator template, so `uma_precision`/`uma_model`/`workers`/`cutoff` and
  supported YAML `calc` settings now reach them; aligned geometry and HEI
  energy/barrier move when these are set.
- Skip the BFGS Hessian update when the curvature `s·y ≤ 0` (was applied), and force
  `use_active=False` on internal-coordinate frequency analysis, fixing a partial-Hessian
  index mismatch reachable via `--coord-type` with frozen atoms.
- Decide IRC endpoint minimality on an exact Cartesian Hessian under the opt-in
  `--irc-pos-def`, replacing the integrator's quasi-Newton Hessian.
- Mask the harmonic-restraint Hessian on a separate `hessian_constrained_atoms` set
  from the forces, changing frequencies where restraints and frozen atoms interact.
- Seed `scan2d`/`scan3d` grid points only from explicitly converged relaxations,
  reference relative and minimum energies to seed-eligible points only, and honor YAML
  `opt.thresh`/`opt.max_cycles` (previously clobbered by the CLI default); relative
  energies shift when any grid point fails.
- Isolate Direct-Max-Flux configuration per invocation (`fresh_dmf_config` deep-copy).
- Load `path-opt --ref-pdb` geometry from the original unrounded `.xyz` (was: a PDB
  rounded to 0.001 Å, then reloaded), removing a coordinate round-trip.
- Resolve the `sp` ML region through the shared validator instead of a bare
  `except`-and-use-the-whole-system fallback: a resolution failure now raises rather
  than silently treating the full input as the ML layer (which changed the ONIOM energy).
- Take `dft` QM-region atom indices from the one-based file ordinal (was the deposited
  PDB serial and `name[0]` element), so the QM region and link-hydrogen pairs shift on
  gapped serials or two-letter elements.
- Drop the ±1 terminal-charge correction for Amber-capped C-/N-terminal residues in the
  `extract` charge summary, changing the net protein/active-site charge for capped termini.
- Attach the built wheel and source distribution to each GitHub Release before
  trusted PyPI publication.
- `result.json`/`summary.json` gained additive field families — a `run_id` (from
  `MLMM_RUN_ID`; a conflicting id raises `RunIdentityError`); `execution_status` and
  `scientific_status` with reasons and item/expected/observed ids; per-stage and
  per-point outcomes; per-segment `converged`, `irc`, `endpoint_opt`, `ts_imag`, and
  `dft_status`; scan `energy_reference`/`n_points_usable`; a serialized
  `microiteration` object in `opt`/`tsopt` output; a `thermo_policy` block in the
  frequency YAML/`result.json`; and resolved provenance. These are additive for
  consumers that tolerate unknown fields. `scientific_status` also participates in
  usability/promotion decisions, not only provenance. Aggregate success requires
  every applicable producer convergence signal; direct-TS segments do not invent
  an MEP gate.
- `key_output_files` now lists only the artifacts claimed by the current
  invocation's run manifest rather than files discovered under the output tree, so a
  reused `-o/--out-dir` no longer reports stale files from an earlier run.
- Frequency JSON/YAML records `symmetry_number` and
  `symmetry_number_source`; `all` copies complete child provenance into each
  post-segment's `thermo_symmetry` map for R/TS/P. IRC result JSON records
  `electronic_state_verified` for a reused frequency Hessian.
- The MCP tool-return envelope moved from `schema_version` `1.0` to `1.1`, adding a
  per-invocation `run_id`, a `summary_run_mismatch` status, and a run-id byte check
  (distinct from the summary `schema_version: "2.0"`).
- Commit `result.json`/`summary.json` and converted structures by staged atomic
  replace and raise on a write failure that was previously swallowed; the mmCIF/PDB
  bridge hard-fails on out-of-range or non-finite coordinates and unresolved elements
  rather than emitting a corrupted fixed-column record. Valid-input output bytes are
  unchanged.

### Fixed

- Route the first Colab `Load results` action through the native browser bridge.
- Organize Colab Results into `Energy profile & Trajectory` and
  `Imaginary frequency`, with a contextual `View` or `Mode` selector.
- Install declared wheel dependencies during release validation and allow a
  published release tag to be retried safely after a workflow failure.
- Restore the intended Mol* expanded-view defaults, clear the manual-command
  notice on Rebuild, and keep combined-IRC endpoint labels below their markers.
- Initialize generated Colab numeric controls from each option's effective CLI
  default instead of its Click range minimum, and omit the flag again when the
  control is restored to that default.
- Keep energy-weighted GSM parametrization finite across minimum-energy and flat intervals while rejecting invalid energies.
- Correct CLI/YAML/default documentation, runnable output recipes, TS-only guidance, and canonical toggle names.
- Pin Torch 2.8.0 in every minimal no-deps CI lane and match the primary citation title.
- Bound Plotly/Kaleido static-image export to ten minutes in an isolated
  renderer process so a stalled Chrome startup or shutdown cannot block a
  scientific workflow indefinitely.
- Disable polynomial line search inside the Hessian Dimer and reject attempts
  to enable it, because the effective Dimer force is not conjugate to the
  reported physical energy.
- Keep IRC branches diagnostic when energy-based displacement cannot find a
  downhill departure; later small-gradient termination can no longer certify
  or cache such a branch.
- Preserve distance-derived frozen atoms when a calculator is attached, and
  constrain default Hessian targets to atoms inside `movable_cutoff`.
- Propagate requested endpoint-preoptimization convergence into standalone and
  `all` path scientific status while retaining diagnostic path continuation.
- Make `all --dry-run` validate extraction/scan syntax and the ML-region
  charge/multiplicity state before reporting success.
- Forward the resolved embedding state and cutoff together when YAML enables
  embedding and CLI overrides only the cutoff.
- Add `all --freeze-atoms`, merge it with YAML `geom.freeze_atoms` and the
  Frozen-MM layer across every child stage, expose it in Colab `all`, and keep
  the unsupported selection hidden only for `dft`.
- Honor an explicit `all --opt-mode` for both TSOPT and post-IRC endpoint
  optimization when `--opt-mode-post` is omitted.
- Separate the Colab workspace-path and example actions, restore `opt --dump`
  trajectories from the `[command]` entry in `run.log`, and persist `run.log`
  for ordinary output-directory CLI runs.
- Keep `dft --embedcharge` as direct PySCF electrostatic embedding and do not
  add the optional MLIP/xTB point-charge correction to the embedded DFT energy.
- Number TS candidates, validated TS structures, and intermediates across linked
  Colab MEP/IRC trajectories, and label combined IRC endpoints by direction.
- Label the Colab advanced-control disclosure as `Show All options`.
- Load an existing Colab-workspace file through the validated input queue and
  restore `./result_all/` whenever a built-in example is loaded.
- Show workflow warnings from `scientific_status_reasons` above Colab result tables while
  keeping Run details limited to execution metadata.
- Keep the complete MEP summary visible at default pipeline verbosity,
  including no-change results and every segment's barrier and reaction energy.
- Reconcile reported frequency modes against active DOF, rigid modes, and the
  near-zero window, and render reproduced commands shell-safely.
- Give generated text and log previews a bounded, visible scroll region in the
  Colab Results panel.
- Report `all` summary modes as `MEP` / `Scan` / `TS-only` and show absolute
  root and internal path-module output directories in `summary.log`.
- Match the interactive Colab energy-level segment and connector proportions
  to the CLI diagram and shrink overlong level annotations to fit their bars.
- Keep the scan2d/scan3d starting reference as the `-1` row in `surface.csv`
  while excluding it from energy baselines, interpolation, and plots.
- Compact the Colab run/output and Results status surfaces and enlarge
  scan-grid pick markers while retaining the scan3d color scale.
- Offset the scan2d coloured base plane above the z-axis floor to prevent
  coplanar rendering flicker.
- Activate the Colab Results tab before rendering completed results, keep the
  result selectors reusable, and reserve plot space for MEP/IRC labels.
- Keep cancelled Colab runs on the active tab and out of completed-result views.
- Report the exact MLIP model and UMA task in logs, JSON, and Colab Results, and
  include model-specific UMA, Orb-v3, MACE, and OMol25 citations.
- Use pause semantics for Colab trajectory playback.
- Restore the reviewed Colab selection UI: persistent removable chips, concise
  workflow labels and center summaries, explicit frozen-atom completion, and a
  compact staged-scan editor. The upload panel now treats parm7 as optional for
  `all`, which generates it when omitted.
- Fail closed on unknown execution, failed segment DFT, and non-converged path bridges, and clear stale scientific-status reasons.
- Preserve internal result identity while presenting aggregate structure-linked MEP/IRC profiles, reset prior result state before reload, and recover only declared or current-run artifacts.
- Preserve the TSOPT stop cause, restrict the output tree to current-run artifacts, and report the resolved frequency zero cutoff in `summary.log`.
- Label subtractive energies as ML/MM in human output and include compact three-layer counts.
- Keep optimizer verbosity monotonic and show Hessian cache reuse at `-v 2` without exposing raw DFT child diagnostics below `-v 3`.
- Translate internal partial-result codes into concise, actionable warnings in `summary.log` and final stdout.
- Preserve the blank line before the first MLIP model-load announcement even when an stderr warning immediately precedes it.
- Preserve the MM micro-optimizer until its non-convergence diagnostics have been collected, preventing a post-macro microiteration failure from raising `UnboundLocalError`.
- Record terminal PHVA as `skipped`, rather than `unavailable`, when a non-converged Hessian TS optimizer does not authorize the analysis.
- Print a section heading before each tagged recursive GSM segment and before standalone Growing String optimization.
- Bound the complete minimum-RFO line-search/GDIIS displacement by scaling it
  to the trust radius while preserving its accelerated direction.
- Enforce the same trust radius on hard-case Newton and reference RFO steps,
  preventing near-degenerate solvers from returning oversized displacements.
- Keep an explicit finite cycle cap when resuming a checkpoint written by an
  uncapped optimizer.
- Retain endpoint-optimization diagnostics when `--dump` is enabled.
- Gate MEP `--ref-mode` handoff to Hessian TS optimizers; Dimer records the handoff as not applicable instead of receiving an option it rejects.
- Preserve a non-converged or stalled TS final structure and stop before terminal PHVA.
- Use the configurable `freq.zero_cutoff_cm` value for standalone frequency analysis, flattening, and TS saddle classification.
- Restrict reference-aligned reaction-mode selection to negative exact-PHVA modes and validate the selected frequency before IRC. Invalid or missing selections use an explicit lowest-imaginary root-0 fallback with unverified reaction identity.
- Keep `--skip-final-freq` artifact-preserving but stop composite `all` before IRC because the negative reaction direction was not validated.
- Separate numerical optimization status from saddle order. A converged higher-order stationary point is not a first-order TS, but `all` may perform warning-labelled diagnostic IRC when a valid negative root exists.
- Synchronize EN/JA docs, skills, live help, generated command references, and checked-in contract tests with the current behavior.
- Remove the replaced path-tangent/single-mode helpers and one unreferenced mass-weighted-frequency wrapper; larger workflow and Notebook refactors remain deferred.
- Keep Hessian status and timing lines adjacent to the surrounding optimizer
  cycle rows instead of inserting blank lines before and after each Hessian
  evaluation.
- Run exact PHVA after every configured Hessian-TS convergence criterion passes
  for the proposed step, or after an opt-in energy-plateau stop. A run that
  instead exhausts `max_cycles` skips final PHVA and mode export, reports both
  imaginary-mode fields as `null`, and remains `not_converged`. A plateau runs
  PHVA but retains `stalled`.
- Keep RS-P-RFO line searches off by default while honoring explicit YAML
  values. RS-I-RFO and TRIM discard these unused kwargs, and Hessian TS searches
  require exactly one root.
- Apply the shared `opt` block to the `tsopt` macro optimizer. `rms_force`,
  `rms_force_only`, `max_force_only`, `force_only`, `overachieve_factor`,
  `min_step_norm`, `assert_min_step`, `converge_to_geom_rms_thresh`,
  `check_eigval_structure` and `line_search` were read from `opt` and then
  dropped, so a YAML convergence control was silently ignored by TS
  optimization while `opt` honored it. Both the microiteration and ordinary
  paths now build their macro kwargs through the same helper, and only values
  you changed are forwarded, so `rsirfo.*` stays authoritative for untouched
  keys and a default configuration is byte-identical to before.
- Read the `lbfgs` section in `tsopt`, so the microiteration MM relaxation's
  L-BFGS controls (`keep_last`, `max_step`, `line_search`, ...) are reachable
  from YAML. They were settable from neither YAML nor CLI.
- Report why a micro relaxation stopped. The micro runs with its stdout
  redirected, so the log said only `status=not_converged`; it now names the
  executed cycles against the bound, the last max force and step, and — when
  the bound is what ended it — `microiter.micro_max_cycles` as the setting to
  raise.
- Raise `microiter.micro_max_cycles` from 10000 to 100000 so the MM relaxation
  is bounded by its convergence criterion rather than by the cycle cap. The
  micro step is held to the same preset as the macro step, and under `baker`
  the few transient relaxations that follow a large rearrangement need more
  than 10000 L-BFGS cycles: measured on the release-smoke ML/MM TS lane, 791
  relaxations with a median of 56 cycles and three transients at 16815 / 13167
  / 10624. At the old cap those three reported `not_converged`, whose
  fail-closed handling aborted the TS search after 45 of 791 macro steps and
  left four imaginary modes; with the new bound every relaxation converges and
  the search reaches a certified first-order saddle. No convergence threshold
  changed, and the 788 relaxations that already converged are unaffected.
- Apply the whole shared `opt` block to the macro step of an `opt --microiter`
  run. It previously forwarded only `thresh`, `max_cycles`, `dump` and
  `out_dir`, so YAML convergence controls (`rms_force`, `rms_force_only`,
  `max_force_only`, `force_only`, `overachieve_factor`, `min_step_norm`,
  `assert_min_step`, `converge_to_geom_rms_thresh`, `check_eigval_structure`)
  and `line_search` / `print_every` were silently ignored in the default `hess`
  path while `--no-microiter` honored them. The macro step now uses the same
  merge rule as an ordinary run, so only values you actually changed are passed
  and a default configuration reaches the optimizer unchanged.
- Reject single-class B-factor metadata such as an all-zero PDB as an ML/MM
  layer partition instead of silently treating the full system as ML.
- Preserve valid B-factor movable/frozen MM layers when `sp` uses an explicit
  `--model-pdb` or `--model-indices`; invalid layer metadata no longer remains enabled.
- Honor `dmf.ipopt_options.dual_inf_tol` when it is set in YAML instead of
  replacing it with a fixed preset.
- Reject dependent Amber virtual sites before allocating the `hessian_ff`
  backend, and direct users to OpenMM or a three-point-water topology.
- Apply the inclusive B-factor tolerance consistently when reading ML,
  movable-MM, and frozen-MM layers; leave missing or malformed B-factors
  unassigned.
- Resolve the legacy `MACE-OFF23_small`, `_medium`, and `_large` aliases to the
  corresponding upstream MACE-OFF model sizes.
- Preserve selected-root diagnostics in non-Cartesian coordinates and convert
  torch eigenvectors explicitly for reference-mode overlap checks.
- Apply the tightened `baker` criterion on every evaluable cycle, including the
  first retained geometry.
- Convert Cartesian coordinates from Bohr to Angstrom before the
  thermochemistry hand-off; the moments of inertia, rotational entropy and
  absolute Gibbs energies were computed from Bohr values in an Angstrom contract.
- Require every internal-coordinate component to satisfy the back-transformation
  tolerance before the iteration is accepted; a single converged component used
  to end it.
- Apply the thermochemistry policy's `zpe_scale` (passed on as
  `zpe_scale_factor`) exactly once to the reported zero-point energy and to the
  vibrational internal energy. Values other than the default `1.0` were scaled
  twice.
- Collect invalid primitive indices from the actual dihedral and bend index
  lists instead of assuming contiguous ranges, keeping both sets.
- Correct the diagnostic QRRHO free-rotor partition function (frequency instead
  of wavenumber, plus the missing factor of pi); reported QRRHO entropy and Gibbs
  energy come from the Grimme interpolation and are unchanged.
- Evaluate the vibrational heat capacity through a series expansion for small
  exponents and `expm1` elsewhere, removing the cancellation error near zero.
- Accept equivalent leading-digit PDB and trailing-digit Amber hydrogen names
  while preserving strict atom-order checks for non-hydrogen atoms.
- Route `dft` through `MLMMCore` for topology preparation, MM calculators, and
  subtractive recombination. DFT now replaces only the high-level model energy
  and requests no forces; there is no separate model-parm7 builder or MM path.
- Keep the IRC running when the EulerPC corrector oscillates. The corrector
  descends the two-point interpolated surface rather than the real potential,
  so a reversal there is an interpolation artifact; it now warns and keeps the
  last non-oscillating point instead of aborting the whole run.
- Stop `scan2d` after writing `surface.csv` with a clear diagnostic when fewer
  than three non-collinear converged grid points remain, instead of passing an
  underdetermined data set to SciPy's RBF interpolator.
- Read the bundled pysisyphus optimizer's legacy comma-delimited Hartree XYZ comments in
  `trj2fig` and other strict trajectory consumers without treating unrelated
  numeric comments as energies.
- Expose the shared `--allow-charge-mult-mismatch` escape hatch on `tsopt`,
  matching the other ML/MM compute commands that run the same ML-region
  electron-parity validation.
- Require `scan2d --scan-lists` during Click parsing, reject unknown
  `energy-diagram` options instead of silently accepting them, and keep
  detail-only pipeline messages out of verbosity level 1.
- Reject unknown options and orphan arguments in legacy grouped-value commands,
  while accepting grouped or repeated path-search inputs and topology references
  consistently in shell and in-process Click invocations.
- Reject `all --scan-lists` with multiple inputs instead of silently selecting
  the endpoint-path route and ignoring the staged scan.
- Honor `tsopt --dump` when the initial microiteration MM relaxation fails closed
  before the first macro step; the combined trajectory now contains that executed
  micro relaxation instead of being absent.
- Write `thermoanalysis.yaml` from the `all` pipeline's `freq` stages by default, so
  `--thermo` actually yields thermochemistry. The child `freq` inherited its own
  `--dump` default (off), so `all --thermo` computed and printed the thermochemistry
  but never persisted the file the Gibbs assembly reads — every run reported
  `thermochemistry result is missing` and produced no Gibbs diagram. An explicit
  `--no-dump` still suppresses the file.
- Keep Hessian-Dimer orientations and off-center images on the frozen Cartesian
  constraint manifold, refreshing constraint-compatible rigid null modes at
  each central image.
- Keep scan energies on the unbiased PES and prevent stale Hessian reuse across
  TS, IRC, frequency, and endpoint optimization.
- Roll back rejected RFO/L-BFGS state, recover TS searches from `n_imag=0`, and
  keep path-guided flattening explicitly opt-in and mode-safe.
- Keep interpolated/GDIIS RFO displacements on the reference step's tensor
  device, preventing a CUDA-to-NumPy conversion failure during Hessian scans.
- Report a microiterated optimization's real terminal convergence. The macro
  loop's verdict was computed and then dropped, so a converged TS — including one
  whose exact-PHVA validation found a single imaginary mode — was written as
  `not_converged`, and `all` refused to start its IRC.
- Release the transition-state probe calculator before returning, so the IRC
  phase's leased core is the only heavy ML/MM core alive across the handoff.
- Run the `opt --flatten` loop when the optimizer stalls on an energy plateau.
  The loop rebuilds the Hessian and displaces along the remaining imaginary
  modes, so a stall is exactly when it is wanted; only a flatten *retry* that
  stalls again stops the loop.
- Keep optimizing when `opt.dump_restart` is set on an optimizer class whose
  restart state is not declared: the unsupported checkpoint is refused once,
  further dumping is disabled, and the run continues instead of aborting.
- Resolve the rigid-mode default from one place, so the `freq`/IRC/TS-optimizer
  fallbacks can no longer drift apart from the documented default.
- Correct IRC endpoint labels, `all` worker propagation, YAML custom-factory
  provenance, and CIF publication at pipeline root and segment level.
- Keep custom `--calc-file` selection consistent across child and in-process
  `all` stages when `--backend` is also supplied.
- Select one coherent altLoc per residue and identity-check frequency-to-IRC
  Hessian handoff against geometry, atom order, and active-DOF basis.
- Honor EulerPC's normalized IRC filename prefix in conversion, endpoint checks,
  and JSON; ship the third-party/OpenMM CMAP notices in built distributions.
- Apply the ZPE scale factor exactly once in thermochemistry, so a non-unity
  factor no longer enters the reported ZPE and `U`/`H`/`G` quadratically.
- Isolate each Dimer's random state from the process-global NumPy RNG, and raise
  a clear error for an invalid rotation method.
- Fingerprint the native `hessian_ff` build and runtime identity before loading a
  prebuilt extension, refusing a stale or host-incompatible binary.
- Stop reporting an electronic energy as a Gibbs free energy: `all` builds the
  per-segment MLIP and DFT//MLIP/MM Gibbs diagrams only when every state's frequency
  free energy (and DFT thermal correction) is finite, otherwise it skips the diagram
  and warns, instead of substituting the MLIP/DFT electronic energy or a `0.0`
  thermal correction. Reported ΔG changes wherever a thermochemistry value was
  missing.
- Compare the full per-atom signature when guarding `extract`'s multi-input atom
  order, so a swapped mid-chain atom now raises instead of passing a first/last-atom
  spot check.

### Documentation

- Rebuild the CLI references and skills for the current ML/MM input contract,
  validate required parm7 and XYZ topology references in runnable skill examples,
  and document JSON 2.0 truth/provenance plus the Colab workflow.
- Clarify that recognized monatomic ions use the internal charge table and that
  `-l` entries such as `MG:3` are ignored rather than overriding that table.

## [0.3.2] — 2026-07-10

### Added

- **`--dry-run` on `scan2d` and `scan3d`.** Validates options and prints the execution
  plan without running the scan, pairing with `scan` and pdb2reaction.
- **`--workers` / `--workers-per-node` on every MLIP subcommand** (`sp`, `opt`, `tsopt`, `freq`,
  `irc`, `scan` / `scan2d` / `scan3d`, `path-opt`, `path-search`, `all`), pairing with pdb2reaction.
  `--workers > 1` routes the UMA backend through fairchem's `ParallelMLIPPredictUnit` (needs
  `fairchem-core[extras]`); the parallel predictor exposes no autograd model, so analytical Hessians
  are unavailable and an `Analytical` request is rejected with an error. The default
  `--workers 1` keeps the in-process predictor and is byte-for-byte the previous behavior.
- **Microiteration now works with every Hessian TS optimizer.** `--microiter` (default on)
  previously engaged only with RS-I-RFO (`--opt-mode hess` / `rsirfo`); it now also drives the
  RS-P-RFO (`--opt-mode rsprfo`) and TRIM (`--opt-mode trim`) macro step, alternating a 1-step
  macro TS move with MM-only L-BFGS relaxation. All three are `TSHessianOptimizer` subclasses that
  share the `optimize()`/`prepare_opt()`/Bofill-update contract the macro loop drives. The default
  TS optimizer (RS-I-RFO) is unchanged.

### Changed

- **`--precision` now defaults per backend instead of globally to fp32: ORB runs fp64
  when no precision is given (MACE already did), UMA keeps fp32.** ORB's fp32 is the
  reduced `float32-high` (TF32) matmul mode. Pass `--precision fp32`
  explicitly to select the reduced-precision screening configuration.
- **Behavior change (default): the default UMA model is now `uma-s-1p2`** (was
  `uma-s-1p1`). Other models (`uma-s-1p1`,
  `uma-m-1p1`, MACE-OMOL, Orb-v3-omol) remain selectable via `-b` / `--backend-model` / config.
- **Centralized the default UMA model** in a single constant `DEFAULT_UMA_MODEL`
  (`mlmm/core/defaults.py`); the `uma-s-1p1` defaults previously hardcoded across backends and
  `io/trj2fig.py` now all reference it. CLI help and docs were updated for consistency.

### Fixed

- **MACE backend could not load its own default model.** The `MACE-OMOL-0` default was
  routed to `mace_off()`, which treats any non-preset, non-URL string as a local file
  path (raising `FileNotFoundError`). It now uses the dedicated `mace_omol` factory.
- **An analytical-Hessian request the backend cannot honour now raises instead of
  degrading silently.** A backend build without an autograd model rejects
  `--hessian-calc-mode analytical` with an error naming `FiniteDifference`, rather than
  quietly changing the Hessian method.
- **`make_is_param_explicit` logs on a failed parameter-source query.** Behaviour is
  unchanged (still treats the param as not explicit); the debug log makes a genuine
  typo diagnosable, matching pdb2reaction's `cli_param_overridden`.
- **A `--config` YAML `calc.precision` is now dispatched on every subcommand.** The
  per-subcommand call sites guarded the dispatch helper on the CLI value being
  non-`None`, so a YAML-only precision was never applied (ORB silently ran at its
  default precision); `all` was already correct. The guard is dropped on all 9
  subcommands, re-enabling the helper's YAML path and its invalid-token / aimnet2-fp64
  validators.
- **`--backend-model` supplied via a `--config` YAML is now honoured** on every
  subcommand (same guard as above; only `all` was correct).
- **The deterministic-compute comparison now reuses one MM topology.** Topology
  generation is outside `--deterministic`; pass a fixed `--parm` when comparing
  exact artifacts.
- **Run summary recorded the default UMA model and `mlip_backend: "unknown"`, ignoring `--backend-model` / `-b`.**
  The `all` workflow's summary payload never populated `uma_model`, so `summary.py` fell back to the default
  `MLMM_CALC_KW` model (now `uma-s-1p2`): a run launched with e.g. `--backend-model uma-s-1p1` recorded
  `UMA model: uma-s-1p2` in `summary.log` and `"uma_model": null` / `"mlip_backend": "unknown"` in `summary.json`.
  The computation honored `--backend-model`; the summary now records the
  resolved model (`--backend-model` or `DEFAULT_UMA_MODEL`) and backend (`-b`
  or the `uma` default).

## [0.3.1] — 2026-07-05

### Changed

- Documentation corrections to match the code (`--precision` per-backend default; `pdbfixer`
  is optional; backend/architecture notes).

### Fixed

- **Charge/spin were silently dropped on the UMA MLIP path.** `AtomicData.from_ase` was
  called without `r_data_keys`, so fairchem-core ≥2.x ran the UMA/ORB/MACE backends at
  charge=0/spin=0 regardless of the requested charge/multiplicity. Now passes
  `r_data_keys=["spin","charge"]`, and `atoms.info["spin"]` is the spin multiplicity (2S+1)
  for the OMol backends — it previously used the unpaired-electron count (`mult-1`), which sent
  closed-shell singlets to the null spin token.
- `mm-parm` used a local copy of the residue/ion charge tables that had drifted from
  `mlmm.core.residue_data` (it lacked the phosphorylated S1P/T1P/Y1P and several His tautomers,
  assigning them charge 0, and used a different disulfide cutoff). It now imports the canonical
  tables.

## [0.3.0] — 2026-06-28

### Added

- `--calc-file PATH` (with `--calc-factory NAME`): drive the ML region with an
  arbitrary ASE Calculator loaded from a user Python file (a `custom` backend) —
  usable on every subcommand and forwarded through the `all` pipeline. Couple
  GFN-xTB, DFTB+, ORCA, or any ASE-compatible engine without modifying the
  package; the MM side and ONIOM coupling are unchanged and Hessians use the
  finite-difference path. See `docs/backends.md`.
- `--backend-model NAME` flag on every backend-using subcommand (`opt`,
  `tsopt`, `freq`, `irc`, `scan` / `scan2d` / `scan3d`, `path-opt`,
  `path-search`, `sp`, `all`) to override the model variant for the selected
  `--backend` (e.g. `--backend uma --backend-model uma-m-1p1`), routed to the
  backend's model kwarg via `apply_backend_model_to_calc_cfg`. Previously the
  model variant was settable only through `--config` YAML.
- `--deterministic` flag on every compute subcommand (`opt`, `tsopt`,
  `freq`, `irc`, `scan`, `scan2d`, `scan3d`, `path-opt`, `path-search`,
  `all`, `sp`) requests deterministic algorithms and an `index_reduce_` shim.
  `MLMM_STRICT_DETERMINISTIC=1` is the environment-variable equivalent;
  backend/model/SDK and target-stack repeatability must be verified.
- `docs/reproducibility.md` documents backend support and verification guidance.
- `tests/test_help_grouping.py` locks the four-bucket `--help` section
  rendering + order.
- `MLMMCore.compute` / `mlmm` Calculator class / MLMMCore.__init__
  workspace setup all gained docstrings (previously empty).
- `result.json` / `summary.json` envelope now carries
  `schema_version: "1.0"` (bumped when the structure changes) and
  `write_result_json` mirrors every per-stage `result.json` payload to
  a sibling `summary.json` so MCP clients and agents can converge on a
  single filename across every subcommand. `result.json` is preserved
  for back-compat. `RESULT_JSON_STATUS_VALUES` enumerates the allowed
  `status` strings (`success` / `partial` / `error` / `unknown`).
- Structured error envelope when a subcommand fails: the JSON envelope
  now carries `error_class_chain` (MRO names so agents can match the
  exception hierarchy without parsing text), `error_module`, and
  `error_label` alongside the legacy `error` / `error_type` / `status`
  keys.
- `mlmm.mcp._runner` exposes `SubcmdResultDict` (TypedDict matching the
  runtime tool payload), `MCP_SUBCMD_RESULT_SCHEMA_VERSION = "1.0"`,
  and `MCP_SUBCMD_RESULT_STATUSES` enum. `SubcmdResult.to_dict` now
  emits `schema_version` so MCP clients can pin the contract.
- `docs/output-layout.md` (new): single-page reference for the filename
  conventions per subcommand + agent recipe for reading `summary.json`
  with class-chain pattern matching. `docs/json-output.md` and
  `docs/mcp_server.md` updated with the schema_version, summary.json
  mirror, and error envelope semantics.
- `tests/test_write_result_json.py`, `tests/test_error_envelope.py`,
  `tests/test_mcp_runner.py` (~9 tier-1 assertions) lock in the new
  envelope contracts so regressions show up at pytest time.
- `mlmm.workflows._all_helpers` (new module) hosts module-level helpers
  extracted from `workflows/all.py:cli()`:
    - `AllContext` (frozen dataclass) bundling the 72 `mlmm all` CLI
      parameters in declaration order.
    - `copy_path_outputs_to_root` / `promote_diag_for_root` (replace
      nested closures).
    - `build_energy_level_dict` factors the 5-way R/TS/P energy-level
      dict pattern (UMA / Gibbs / DFT / Gibbs-DFT) into one helper.
    - `build_pipeline_summary_payload` factors the summary-log payload
      assembly so the dict construction is unit-testable separately
      from the I/O wrapper.
    - `build_tsopt_overrides` / `build_freq_overrides` /
      `build_dft_overrides` factor the inline override-dict assembly
      (`if x is not None: cfg[k] = ...` ladder) for the post-MEP
      TSOPT / FREQ / DFT stage calls.
    - `append_backend_forwarding_args` consolidates the 8 copies of
      the backend / charge-embedding / link / mm / cmap / args-yaml
      argv-build ladder shared by every cli()-internal subcommand
      forwarder. Preserves the "only emit `--no-embedcharge` when
      the user explicitly typed it" subtlety so a YAML
      `calc.embedcharge: true` is not silently overridden.
- `mlmm.core.utils.resolve_ml_layer_assignment` (new helper) collapses
  the ~30-LOC layer-resolution block that was duplicated verbatim
  across `scan.py`, `scan2d.py`, and `scan3d.py` (movable_cutoff
  gating, detect_layer fallback to explicit ML region, model_pdb /
  model_indices resolution, calc_cfg mutation). Single source of
  truth for the layer-assignment behavior.
- `tests/test_all_helpers.py` (9 cases) pins the extracted helper
  contracts (copy-outputs no-op, copy-outputs canonical artefact set,
  promote-diag none/rewrite, energy-level kcal projection +
  no-input-mutation, AllContext frozen + 72 fields, pipeline summary
  payload shape, AllContext signature drift guard).
- TS-opt microiteration now supports internal coordinate macro steps
  (`--coord-type dlc|redund|tric`) by running the MM-only micro relax
  on a fresh cart twin Geometry and projecting the converged positions
  back onto the macro geometry via `Geometry.reset_coords()`. Cart-only
  macro path is byte-equivalent to the previous behaviour. Removes the
  pre-existing pysisyphus cart<->internal roundtrip drift that aborted
  microiter runs with `assert_allclose` after a few macro cycles.
- Smoke `tests/smoke/run.sh` expanded with per-stage `--coord-type
  {dlc,redund,tric}` + `--precision fp64` + `--mm-backend openmm` +
  `--link-atom-method fixed` test coverage (test50a/d/g/j/k/m/n/o);
  test50 itself capped at `--max-cycles 5 --no-tsopt/thermo/dft` so
  the DLC code path is exercised without the multi-hour GSM
  convergence the uncapped run requires.
- `--precision fp32|fp64` accepted on every calculator-constructing
  subcommand. The flag was previously available only on `tsopt / freq /
  irc / sp`; it now also covers `opt / all / path-opt / path-search /
  scan / scan2d / scan3d`. For `all`, the value propagates to every
  child stage through the shared args YAML, so a single top-level
  switch covers the full pipeline.
- `--irc-pos-def` (IRC convergence guard requiring PSD mass-weighted
  Hessian) is opt-in on `irc`; blocks the IRC "shoulder" false
  convergence where the rms-only criterion calls success before
  reaching the local minimum.
- `mlmm.core.residue_data` (new module) hosts the `AMINO_ACIDS` / `ION`
  / `WATER_RES` tables shared between `workflows/extract` and
  `domain/add_elem_info`; removes the L3 -> L2 import inversion that
  previously had `domain/add_elem_info` reaching back into
  `workflows/extract`. The legacy `from mlmm.workflows.extract import
  AMINO_ACIDS, ...` form is preserved via re-export.

### Changed

- **Behavior change (default):** `all --refine-path/--no-refine-path` now
  defaults to `--no-refine-path`. The `all` pipeline's MEP stage runs a
  single-pass `path-opt` by default; pass `--refine-path` to run the recursive
  `path-search` (automatic multi-step bond-change segmentation), which was the
  previous default. The default MEP work directory is now `_work/path_opt/`
  (was `_work/path_search/`). The standalone `path-search` subcommand is
  unchanged. Docs/skills updated throughout.
- `--dft-func-basis` is now surfaced in the primary `mlmm <subcmd> --help`
  (previously only under `--help-advanced`), so the DFT//MLIP/MM functional/basis
  is discoverable without the advanced listing.
- Standalone `path-opt` / `path-search` now default to `--preopt` (each MEP
  endpoint is pre-optimized before the search); the previous default was
  `--no-preopt`. The `all` pipeline forwards the flag explicitly and is
  unaffected.
- `--precision fp64` now also forces the Hessian to fp64 (`H_double`) so the
  optimiser / eigen linear algebra cannot silently run in a lower precision
  than the model; a config that set `H_double=False` under fp64 is overridden
  with a warning.
- AIMNet2 now rejects both `--precision fp64` (its model inputs are cast to
  float32 upstream) and `--deterministic` (its forces come from a custom CUDA
  kernel outside torch's deterministic-algorithms control), with clear errors
  instead of running misleadingly.
- The `all`-pipeline determinism comparison uses a fixed smoke stack and input;
  exact repeatability for other stacks requires separate verification.
- `--help` of `mlmm` now groups subcommands under semantic sections
  ("Pipelines" / "Pipeline stages" / "Inputs & topology" / "Analysis")
  in a configurable, deterministic order; subcommands not listed in any
  section fall through to a trailing "Other" bucket so we never hide an
  entry silently.
- CLI exception renderer appends `Try 'mlmm <subcmd> -h' for help.` to
  every user-input-style error so first-time users see a recovery path,
  and routes the full traceback through `logging.getLogger(...).exception`
  so log scrapers / `-v` users get the structured record alongside the
  terminal echo.
- `_calc_energy` deduplicated into `mlmm.core.calc_eval`; both
  `workflows/opt.py` and `workflows/tsopt.py` now re-export the helper.
- Repo-wide ruff `F401` sweep: removed 66 unused imports and two
  orphaned helpers (`_get_masses`, `_build_tr_basis`) in
  `mlmm/io/hessian_calc.py`.
- 4 mis-typed parameters annotated `Optional[...]` where the default is
  `None` (`MLMMCore.__init__: input_pdb / real_parm7 / model_pdb` and
  `build_model_pdb_from_bfactors: tolerance`).
- `docs/cli-conventions.md` now spells out the four permanent boolean
  forms (`--flag` / `--no-flag` / `--flag True/yes/1/on` /
  `--flag False/no/0/off`) and adds a "Contributing a new bool flag"
  section pointing at the `add_*_option` factory + `_COMMAND_BOOL_*`
  registries.

### Removed

- **BREAKING:** `mlmm pysis` subcommand and the `mlmm.pysis_runner` module.
  This was a thin wrapper that registered the `mlmm` calculator into
  pysisyphus's `CALC_DICT` and shelled out to the pysisyphus YAML runner,
  providing v0.1.x YAML-workflow compatibility (`mlmm opt.yaml`). That
  compatibility surface is dropped: drive runs through the `mlmm`
  subcommands (with `--config` for YAML-supplied defaults) instead. Using
  the `mlmm` calculator directly from Python (`from mlmm import mlmm`)
  is unaffected.
- **BREAKING:** Flat-top compatibility shim layer removed. The package now
  lives under 6 layer directories (`cli/`, `workflows/`, `domain/`,
  `backends/`, `io/`, `core/`); the shims at `mlmm/<file>.py` that
  re-exported the new locations have been deleted in this release. External
  code must migrate dotted imports to the layered paths:

  | Old (removed)              | New                                |
  |----------------------------|------------------------------------|
  | `mlmm.{all,opt,tsopt,freq,irc,scan,scan2d,scan3d,path_opt,path_search,extract,dft,mm_parm,oniom_export,oniom_import,define_layer}` | `mlmm.workflows.<same>` |
  | `mlmm.align_freeze_atoms`  | `mlmm.workflows.align_freeze`      |
  | `mlmm.scan_common`         | `mlmm.workflows.scan_common`       |
  | `mlmm.{defaults,utils}`    | `mlmm.core.<same>`                 |
  | `mlmm.{mlmm_calc,xtb_embedcharge_correction}` | `mlmm.backends.<same>` |
  | `mlmm.{bond_changes,bond_summary,add_elem_info}` | `mlmm.domain.<same>` |
  | `mlmm.{energy_diagram,trj2fig,hessian_cache,hessian_calc}` | `mlmm.io.<same>` |
  | `mlmm.harmonic_constraints` | `mlmm.workflows.restraints`       |
  | `mlmm.fix_altloc`          | `mlmm.io.pdb_fix`                  |
  | `mlmm.summary_log`         | `mlmm.io.summary`                  |
  | `mlmm.cli_utils`           | `mlmm.cli.decorators`              |
  | `mlmm.{bool_compat,default_group,preflight}` | `mlmm.cli.<same>`   |
  | `mlmm.advanced_help`       | `mlmm.cli.help_pages`              |

  All console-script subcommands are preserved across this move **except**
  `mlmm pysis` (removed, see below); `mlmm sp` was added. Other Python
  imports change as tabulated above.
- `--trust-band` / `--hessian-window` / `--weighted-trust` CLI flags
  (and their `add_*_option` factories). The vendored
  pysisyphus `HessianOptimizer` kwargs are left dormant; no
  behaviour change since defaults were always legacy.

### Fixed

- Bond-change detection (`domain/bond_changes.compare_structures`) is now
  row-chunked instead of building dense N×N distance matrices, removing a CUDA
  out-of-memory failure on large solvated clusters (~20k+ atoms) during
  `path-search` / `scan` kink detection on 16–24 GB GPUs.
- mlmm-toolkit's default MM backend now declares `ninja` as a dependency. Its C++ kernels are
  JIT-compiled through `torch.utils.cpp_extension`, which on modern torch requires
  Ninja and no longer has a distutils fallback, so a clean-env install (e.g. a
  fresh HPC conda env) could fail at runtime with "native bonded extension is
  unavailable". Ninja ships as a pip wheel on every platform (incl. linux-aarch64),
  so the extensions now build out of the box; the dead `use_ninja=False` fallback
  was removed.
- The `hessian_ff` native extensions now build into a local-filesystem
  directory by default (system temp dir, or `TORCH_EXTENSIONS_DIR`), since
  `torch`'s cpp_extension build lock deadlocks on network filesystems and
  previously hung the first build on NFS/Lustre. Requires GCC ≥ 9
  (`conda install -c conda-forge gxx_linux-64`).
- Dropped `torch_geometric` / `torch_scatter` from the package dependencies:
  neither is imported by mlmm and current `fairchem-core` does not require them,
  while `torch_scatter` (sdist only) broke a clean `pip install mlmm-toolkit`
  under PEP 517 build isolation.
- OPC / TIP4P 4-point water with a virtual site (Amber `EPW`, element `EP`) is
  now read and parameterised correctly through the PDB/ASE input layer and the
  OpenMM MM backend (`computeVirtualSites`), instead of mishandling the massless
  extra point. (mlmm-toolkit's default MM backend still needs a 3-point model —
  see `docs/mm-parm.md`.)
- `orb_precision` now reaches `_OrbBackend` (the kwarg was being silently
  dropped via `**_kwargs`, so `--precision fp64` on the ORB backend
  always ran at the default `float32-high`). The legacy alias
  `"float32"` is rewritten to `"float32-high"` for backward compatibility.
- Degenerate ML/MM link distances (|r(MM) − r(ML)| < 1e-6 Å) now raise
  `ValueError` instead of silently dropping the link H. The previous
  `continue` left the link slot at its template (0,0,0) position,
  corrupting every downstream energy / force / Hessian. Same fix
  applied in `dft._append_link_hydrogens` for the ONIOM export path.
- `uma_precision` is now hidden from the echoed config for non-`uma`
  backends (it was missing from `_BACKEND_KEY_PREFIXES`).
- `_COMMAND_BOOL_SINGLE_FLAG_OPTIONS` is now wired through to the
  DefaultGroup, so `--auto-mm-keep-temp` is correctly classified as a
  single-flag bool by the `bool_compat` shim.
- `dataset_list` log filter is scoped to the `fairchem` logger subtree
  instead of the root logger (the previous code silently suppressed any
  log record across the process whose message contained `dataset_list`).
- `workflows/tsopt.py` heavy- / light-mode fallback no longer swallows
  energy + imaginary-mode failures with `except Exception: pass`. Narrow
  to the actual classes raised by `_calc_energy` /
  `_frequencies_cm_and_modes`, log via `logger.warning`, and emit a NaN
  sentinel for energy so downstream consumers can distinguish a missing
  value from a zero.
- `convert_and_annotate_xyz_to_pdb` docstring corrected: defaults are
  0 / 10 / 20 (ML / movable / frozen) per `annotate_pdb_bfactors_inplace`,
  not the 100 / 50 / 150 values the docstring previously claimed.
- ML-region charge/spin parity check hoisted to `MLMMCore.__init__`
  preflight, with a corrected off-by-one in `selection_indices` (the
  hoist initially treated them as 1-based, but `_mk_model_parm7`
  returns parmed 0-based atom indices; the off-by-one produced sum_Z
  values for a shifted atom slice, so e.g. `-q -1 -m 1` for a layered
  ARG-bearing pocket was rejected even though the actual ML electron
  parity was valid). A bad `--charge` / `--multiplicity` combination
  now fails in O(ms) instead of after the multi-second ML model load.

### Documentation

- Documented that the `[orb]` extra's `torch_scatter` has no PyPI binary wheel
  (sdist only, fails under PEP517 build isolation): install from PyG's
  prebuilt-wheel index, e.g.
  `pip install "mlmm-toolkit[orb]" -f https://data.pyg.org/whl/torch-2.8.0+cu129.html`.
- Documented automatic vs manual ML-region definition (concepts) and clarified
  that `extract --add-linkh` is distance-based and unnecessary when preparing a
  `--model-pdb` for mlmm (the ML/MM calculator caps the boundary from the `--parm`
  topology). Genericized the `json-output` environment example to placeholders,
  and switched the README overview image to an absolute URL so it renders on PyPI.
- Documented the default MM backend's 4-point-water (OPC/TIP4P) limitation and the
  3-point (OPC3/TIP3P) / `--mm-backend openmm` workarounds in `mm-parm.md`.

## [0.2.9] — Unreleased

Consolidated changes since v0.2.4, pending the `v0.2.9` tag. Highlights: end-to-end
JSON output, MM-only optimization mode, GPU memory headroom for 16 GB
consumer cards via Hessian-update CPU offload, 1-based atom indices in
all user-facing I/O, energy-plateau convergence fallback, and a
comprehensive documentation overhaul (EN/JA).

### Added

#### CLI features

- `mlmm bond-summary`: detect bond changes between two structures
  (positional args supported, R/P sanity check companion to `mlmm all`).
- `mlmm opt --mm-only`: skip the MLIP component and minimize on the MM
  force field only. Layers are still honored; `--opt-mode hess` rejected
  (MM-only calculator does not provide a Hessian); microiteration is
  auto-disabled. Useful as a cheap MM pre-relaxation before ML/MM
  ONIOM optimization.
- `--out-json` across all MLIP subcommands (`opt`, `tsopt`, `freq`,
  `irc`, `scan`, `scan2d`, `scan3d`, `path-opt`, `dft`): emits a
  `result.json` record per run, including backend, charge,
  spin, and timing. `mlmm all` migrates `summary.yaml` → `summary.json`.
- `--link-atom-method scaled|fixed` on all computation subcommands.
- `--cmap / --no-cmap` to control one CMAP policy across both MM layers.
- `--hess-device`, `--read-hess`, `--dump-hess`, `--skip-final-freq`
  for explicit Hessian device control and serialization.
- `--engine gpu|cpu` for `mlmm dft`; `--lowmem` selects
  `gpu4pyscf.rks_lowmem.RKS` as the closed-shell default.
- `--modified-residue` for `mlmm extract` / `mlmm all` (non-standard
  amino acid handling).
- `--freeze-atoms` for `mlmm irc`.
- ML-region charge/multiplicity sanity validator that runs before the
  first MLIP evaluation, surfacing wavefunction-charge mismatches early.

#### Convergence and stability

- Energy-plateau convergence fallback for optimizers (range-based,
  `1e-4 au` threshold; skipped for chain-of-states optimizers).
- Pre-MEP global alignment of reactant / product structures.
- Auto ECP for def2 basis sets in `mlmm dft`.

#### Documentation & infrastructure

- Agent skill set under `skills/` covering install, structure
  I/O, CLI subcommands, workflows / outputs, and HPC submission.
- ChemRxiv preprint added as `preferred-citation` in `CITATION.cff`
  (DOI placeholder until Zenodo release).
- xTB install documentation and improved not-found error message.
- JSON Output Reference page (EN + JA).
- GPU4PySCF Blackwell-class OOM workaround note in `dft.md` (EN + JA).
- `mm-parm` antechamber sqm odd-electron pitfall.

### Changed

- Atom indices unified to **1-based** for all user-facing I/O
  (`--freeze-atoms`, layer atoms, scan target display, etc.) with
  corresponding EN/JA documentation updates.
- `--refine-path` introduced (default `True`, recursive `path-search`; the
  default was later flipped to `--no-refine-path` / single-pass `path-opt` in 0.3.0).
- `--exclude-backbone` default `False`.
- RFO / RS-I-RFO `trust_max` reduced from `0.20` to `0.10` for MLIP
  stability.
- `--max-nodes` default `20` for `path-search` / `path-opt`.
- `--thresh` default `gau_loose` (was `gau`).
- Unified `ml_hessian_mode` and `hessian_calc_mode` under a single
  `hessian_calc_mode` setting.
- Imaginary mode filenames shortened (`final_imag_mode` → `imag`).
- Shorter / cleaner CLI logging with deduplicated blank lines, relative
  paths in echo, and suppressed empty config blocks.

### Fixed

#### GPU memory

- `pysisyphus/optimizers/hessian_updates.py`: `bofill_update` runs on
  CPU for `torch.Tensor` input, avoiding a ~5 GB GPU peak (sr1 / psb /
  mix temporaries each ~1.35 GB for ~4000-atom active DOF). Result is
  transferred back to the Hessian's device. Pairs with the IRC fix
  below; together they bring active-DOF 4000–5000 IRC into the 16 GB
  consumer-GPU envelope.
- `pysisyphus/irc/IRC.py`: stash `forward_mw_hessian` on CPU during
  backward integration (consumer transfers it back to numpy at the end
  anyway). Frees ~`N_dof² × 8 B` of VRAM for the entire backward run.
- All workflow CLIs (`opt`, `tsopt`, `freq`, `irc`, `scan`,
  `path-search`): explicit `del` of heavy locals (`calc`, `optimizer`,
  `H_t`, `modes`) in `finally` before `gc.collect()` and
  `torch.cuda.empty_cache()`. Fixes the post-tsopt → freq OOM observed
  in `mlmm all` on bezA-class systems with 16 GB GPU (cyclic-gc could
  not break torch.nn.Module hook / closure cycles).

#### Correctness

- ML-region `model_charge` / `model_mult` now follow the CLI-resolved
  value (`-q` or `-l` derivation) across `opt`, `tsopt`, `freq`,
  `irc`, `scan`, `path-search`, `path-opt`. Previously the
  `MLMM_CALC_KW` default `0` silently overrode user input because
  `dict.get(key, fallback)` returned the present default rather than
  the CLI value; wavefunctions were computed against charge 0
  regardless of `--ligand-charge` (UMA's robustness masked downstream
  symptoms). Single-line fix replaces the get-with-fallback dance with
  direct assignment from CLI-resolved `charge` / `spin`.
- `mlmm/all.py`: honor input PDB B-factor layers when active-site
  extraction is skipped (`-c` not supplied with pre-layered input).
- `mlmm/mlmm_calc.py`: use 1-based ATOM/HETATM file position as `idx`,
  not raw PDB serial. PDBs with serial gaps (e.g. 3411→3418) no longer
  trigger `IndexError` in `_mk_model_parm7`. Regression test:
  `tests/test_mlmm_calc_serial_gap.py`.
- Microiteration oscillation with scaled link atoms.
- IRC initial-displacement bisection (in-place mutation + missing
  numpy import).
- EulerPC corrector Euler integration safety guards (zero / NaN
  gradient norms).
- Tangent normalization and SVD alignment NaN / zero guards.
- DFT failure path: graceful skip of energy diagrams + status in
  summary; error `result.json` written on subcommand failure for all
  CLI commands.
- `bond-summary` PDB loading (`geom_from_pdb_str` → `geom_from_pdb`).
- `_resolve_device`: handle `'auto'` → `cuda` / `cpu`.
- PDB element inference: text-based coord replacement + robust atom
  name parsing for protein hydrogens.
- `mlmm/all.py` modified-residue handling: `AMINO_ACIDS` restore
  wrapped in `try / finally`.
- MODEL / ENDMDL missing on first frame in PDB trajectory conversion.

#### Documentation hygiene

- `skills/`: factual cleanup of trajectory file names
  (`opt_trj.xyz` → `optimization_trj.xyz`), default-dict references
  (`UMA_CALC_KW` → `MLMM_CALC_KW`), TS Hessian flag (`--hessian-init`
  → `--hessian-calc-mode`), output-tree paths, status enum values, and
  removal of phantom `.log` rows. Cosmetic-only changes to the AI-side
  cheatsheets; the docs/source are the canonical references.

### Documentation

- Bilingual documentation overhaul (EN/JA) covering terminology,
  accuracy, and consistency: net charge (not total), pocket → ML
  region determination, total → net charge wording, link-atom and
  microiteration concepts, EN/JA alignment for 1-based atom indices.
- "At a glance" 5-bullet block (Use when / Method / Outputs
  / Defaults / Next step) added to the 10 core subcommand pages
  (`opt`, `tsopt`, `freq`, `irc`, `scan`, `scan2d`, `scan3d`,
  `path-opt`, `path-search`, `dft`).
- `docs/yaml-reference.md` (EN+JA): document `mlmm:` block as alias
  for `calc:` (10 callsites verified); add `dft.engine`, `dft.ecp`,
  `freq.active_dof_mode`; correct lbfgs/rfo Used-by columns; drop
  dead `stopt.rfo` example.
- `docs/cli-conventions.md` (EN+JA): drop `< override-yaml` from
  precedence chain (slot kept in `cli_utils.py` for legacy compat but
  no CLI subcommand exposes the flag); `--opt-mode` alias coverage
  (`grad / hess / light / heavy / lbfgs / rfo`); em-dash convention.
- `docs/json-output.md` (EN+JA): replace "every MLIP-based subcommand"
  `--out-json` claim with explicit list (excludes `path-search`,
  `all`, `bond-summary`, `define-layer`, `mm-parm`); enumerate the
  6-alias `opt_mode` Choice; add `n_segments_reactive` field for
  `mlmm all`.
- Reference docs regenerated from current CLI; markdown filenames
  normalized from underscores to hyphens; theme toggle simplified to
  light ↔ dark.

## [0.2.4] — 2026-03-18

### Added

- GitHub Pages deployment and PyPI release workflows.
- Bidirectional scan (4-tuple) documentation (EN/JA).

### Fixed

- Regenerated CLI reference docs to match current `--help` output.
- Documentation accuracy: defaults, YAML examples, EN/JA alignment.
- Generalized UMA-specific wording to MLIP where applicable.
- Improved hessian_ff JIT build error message.

## [0.2.0] — 2026-03-16

**Complete rewrite from `mlmm` (v0.1.1) to `mlmm-toolkit` (v0.2.0).**
This release replaces the previous pysisyphus-wrapper architecture with a unified Click-based CLI toolkit. The package name, CLI interface, dependency stack, and internal architecture have all changed.

### Breaking changes

- **Package name**: `mlmm-toolkit` on PyPI. Install with `pip install mlmm-toolkit`.
- **CLI completely redesigned**: The old entry points (`mlmm`, `def_ml_region`, `bond_scan`, `ts_search`, `energy_summary`, `trj2fig`, `add_elem_info`, `get_freeze_indices`, `xyz_geom2pdb`) are replaced by a single `mlmm <subcommand>` interface with 21 subcommands.
- **OpenMM removed**: MM calculations now use `hessian_ff`, a bundled C++ native extension for Amber force fields. OpenMM and OpenMM-CUDA-12 are no longer dependencies.
- **RDKit removed**: No longer required.
- **pysisyphus bundled**: No longer installed from a separate git repository; a modified fork is included in the package.
- **fairchem-core from PyPI**: No longer installed from a custom git fork.
- **numpy constraint relaxed**: `numpy<2.0` → `numpy>=1.24` (NumPy 2.x compatible).
- **Configuration**: Shared runtime defaults were centralized in `defaults.py`; command-local CLI defaults remain with their Click options.

### Added

#### CLI & Workflow

- **`mlmm all`**: End-to-end workflow command. Given PDB files (R → P), automatically extracts active-site pockets, generates MM parameters, assigns ONIOM layers, runs MEP search, and optionally performs TS optimization, IRC, vibrational analysis, and single-point DFT — all in one invocation.
- **`mlmm opt`**: Single-structure geometry optimization with LBFGS (grad mode) or RFO (hess mode) with microiteration support.
- **`mlmm scan` / `scan2d` / `scan3d`**: 1D, 2D, and 3D constrained distance scans along user-specified atom pairs.
- **`mlmm path-search`**: Recursive minimum-energy path search with GSM (Growing String Method) and DMF (Direct Max Flux).
- **`mlmm path-opt`**: Single-pass MEP optimization (GSM or DMF).
- **`mlmm tsopt`**: Transition-state optimization (dimer method with partial Hessian, or RS-I-RFO with full Hessian).
- **`mlmm irc`**: Intrinsic reaction coordinate calculation from a TS geometry. Outputs `forward_last.pdb` and `backward_last.pdb` endpoint structures.
- **`mlmm freq`**: Vibrational analysis and thermochemistry (partial or full Hessian).
- **`mlmm dft`**: GPU-accelerated single-point DFT via PySCF / gpu4pyscf (`pip install "mlmm-toolkit[dft]"`).
- **`mlmm extract`**: Active-site pocket extraction from full protein-ligand PDB structures.
- **`mlmm mm-parm`**: Automatic Amber parm7/rst7 generation via AmberTools (tleap + GAFF2/AM1-BCC).
- **`mlmm define-layer`**: Assign 3-layer ML/MM partitioning via B-factor encoding (ML=0, MovableMM=10, FrozenMM=20).
- **`mlmm oniom-export` / `oniom-import`**: Gaussian/ORCA ONIOM input/output interoperability.
- **`mlmm add-elem-info`**: Fix missing or incorrect PDB element columns.
- **`mlmm fix-altloc`**: Resolve alternate location indicators in PDB files.
- **`mlmm energy-diagram`**: Plot energy profiles with Plotly (interactive HTML + static PNG).
- **`mlmm trj2fig`**: Trajectory visualization (PNG snapshots from XYZ trajectories).

#### Core Features

- **Multi-backend MLIP support**: UMA (default), ORB, MACE, AIMNet2 — selectable via `-b/--backend` on all subcommands.
- **ONIOM-like ML/MM decomposition**: `E = E_MM_real + E_ML_model − E_MM_model` with link-atom Jacobian transformation.
- **hessian_ff**: Bundled C++ native extension for analytical Amber force field energies, forces, and Hessians (replaces OpenMM).
- **Microiteration scheme**: Efficient optimization of large ML/MM systems (~10,000 atoms) by separating ML and MM degrees of freedom.
- **xTB embed-charge correction**: Optional point-charge embedding for the ML region (`--embedcharge`).
- **Partial Hessian approach**: Compute Hessians only for the ML region + boundary atoms, enabling TS optimization and frequency analysis on large systems.
- **Automatic versioning**: setuptools-scm replaces hard-coded `__version__`.
- **Progressive help**: `--help` shows primary options; `--help-advanced` shows the full option set.
- **DefaultGroup**: Lazy-loading Click subcommand architecture with automatic boolean normalization (`--flag/--no-flag` and `--flag True/False` both supported).

#### Dependencies & Extras

- **Optional backends**: `pip install "mlmm-toolkit[orb]"`, `"mlmm-toolkit[aimnet]"`. MACE (`mace-torch`) conflicts with `fairchem-core` (UMA) due to incompatible `e3nn` versions; use separate conda environments if both are needed.
- **Optional DFT**: `pip install "mlmm-toolkit[dft]"` for PySCF + gpu4pyscf-cuda12x + CuPy.
- **Optional PDBFixer**: `pip install "mlmm-toolkit[pdbfixer]"` for hydrogen addition.
- **New core dependencies**: `click`, `torch_geometric`, `torch_scatter`, `pyparsing`, `tabulate`.
- **Bundled packages**: `pysisyphus` (modified fork), `thermoanalysis`, `hessian_ff`.

#### Documentation & Testing

- Bilingual documentation (English + Japanese) under `docs/` and `docs/ja/`.
- Per-subcommand reference docs with CLI tables and YAML configuration examples.
- `CONTRIBUTING.md` with contributor guidelines.
- GitHub Actions CI: `pytest.yml`, `smoke_test.yml`, `docs_quality.yml`.
- 198 unit tests with `pytest --timeout=120`.
- Smoke test suite: 34 end-to-end tests covering all subcommands.
- Working examples in `examples/toy_system/` and `examples/methyltransferase/`.

### Changed

#### Architecture — v0.1.1 → v0.2.0

| Aspect | v0.1.1 (`mlmm`) | v0.2.0 (`mlmm-toolkit`) |
|--------|------------------|--------------------------|
| Package name | `mlmm` | `mlmm-toolkit` |
| Codebase size | ~3,700 lines (13 files) | ~35,000 lines (40+ files) |
| CLI framework | 8 separate entry points (argparse) | 1 entry point, 21 Click subcommands |
| MM backend | OpenMM (finite difference) | hessian_ff (analytical C++) |
| ML backends | UMA, AIMNet2 | UMA, ORB, MACE, AIMNet2 |
| pysisyphus | Git dependency | Bundled (modified fork) |
| fairchem-core | Git fork | PyPI release |
| Configuration | Inline kwargs | Centralized `defaults.py` |
| ONIOM support | Basic link atoms | Full Jacobian + 3-layer B-factor |
| Documentation | README only | Full bilingual docs (EN/JA) |
| CI/CD | None | GitHub Actions (3 workflows) |
| Tests | None | 198 unit + 34 smoke tests |

### Fixed

#### (relative to v0.1.1)

- IRC energy-based initial displacement: Added `step_length` clamp (max 0.5 au) to prevent divergence when `min_eigval ≈ 0`.
- Hessian cache: Fixed `set_calculator()` clearing `within_partial_hessian` before `cart_hessian` assignment.
- HessianOptimizer: Fixed GPU/CPU device mismatch in `hessian_recalc`.
- Frequency analysis: Added float64 enforcement and explicit `(H+Hᵀ)/2` symmetrization.
- PDB element inference: Fixed `_infer_element_from_pdb_atom_name()` misidentifying protein hydrogens (e.g., `HG2` → `Hg`). Now uses residue-context-aware `guess_element()`.
- Silent `except Exception: pass` blocks converted to `logger.debug(...)` across all modules.
- Charge derivation: Uses `--model-pdb` instead of full input when provided.
- TypeError in `_pseudo_irc_and_match` when mapping value is `None`.
