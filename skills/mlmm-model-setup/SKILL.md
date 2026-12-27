---
name: mlmm-model-setup
description: "Input structures, the ML region, and layers for mlmm-toolkit: PDB, mmCIF, XYZ, Gaussian gjf, Amber parm7/rst7 with residue selectors, layer encoding (B-factor 0/10/20 and `model.pdb`), PDB/parm7 atom-order checks, and charge/multiplicity; what extract puts in the ML region (-c centers, --max-atoms, waters, backbone, --selected-resn), a hand-built link-H-free `model.pdb` with --model-pdb, --parm7, and -q, how define-layer splits movable and frozen MM by distance, cutting cost (smaller ML region, shorter movable cutoff, ML-only Hessian), enlarging (added residues, longer movable cutoff), and atom-set rules for R/IM/P and WT/mutant models. `formats.md` holds per-format details. TRIGGER on reading or editing a structure, choosing -q / -l / -m, B-factor layers, a coordinate/topology mismatch, choosing the ML region or layers, a slow or out-of-memory run, a missing residue/water, or building `model.pdb`. SKIP for subcommand flag syntax (mlmm-cli), outputs and TS strategy (mlmm-overview), install, or HPC."
---

# Structures, the ML region, and layers

Give `-i` the whole system as PDB (or XYZ with `--ref-pdb`), `--parm7` from `mm-parm`, the ML region by B-factor or `--model-pdb`, and the ML-region charge with `-q` or `-l`.

```bash
mlmm opt -i complex_layered.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -l 'SAM:1,GPP:-3' -m 1 -o result_opt
```

A structure is ready when a calculation starts without an atom-count or
`Atom-order mismatch` error and the ML-region charge, given with `-q` or
derived from `-l`, matches your own count. Byte-level layouts are in
[formats.md](formats.md).

Let `all -c` choose the ML region (by rules, at most 500 atoms) and the layers (`define-layer`, 8.0 Å movable cutoff), or pass a hand-built `--model-pdb` with `--parm7` and `-q`; trim with a smaller ML region, a shorter `--movable-cutoff`, or an ML-only Hessian, and enlarge with a larger `--max-atoms`, `--selected-resn`, or a longer cutoff.

```bash
mlmm all -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3'
```

Before a long run, check: `[all] define-layer [i]: … (ML=…, MovableMM=…, FrozenMM=…)` for each input, `[all] ML structure with link H (N + M; …)`, and `Total active site model charge`. Color by B-factor: the reacting residues should be in the ML region.

## Which format

| Format | Carries | Use for |
|---|---|---|
| PDB | Atom and residue names, chain, occupancy, B-factor (layer), element | The normal input; the B-factor holds the ML, Movable-MM, and Frozen-MM layers |
| mmCIF | The same, without the one-character chain and four-digit residue limits | Long chain IDs, residue numbers of 10,000 or more, oversized structures |
| XYZ | Element and Cartesian coordinates only | Trajectories, single TS candidates, exchange between subcommands |
| GJF | Coordinates with charge, spin, and route line | Gaussian ONIOM exchange through `oniom-export` and `oniom-import` |
| parm7 / rst7 | Amber topology and coordinates | MM parameters of the full system, written by `mm-parm` |

PDB, mmCIF, XYZ, and GJF use Å and ordinary element symbols.

```text
Full enzyme you will run ML/MM on?
  └── PDB or mmCIF with B-factor layers + parm7
      → opt / tsopt / scans / path commands / freq / irc / dft / all

A single TS candidate to validate?
  └── XYZ + --ref-pdb (full-system PDB/mmCIF) + --parm7
      → tsopt / freq / irc / all (TS-only mode)

A Gaussian or ORCA ONIOM input to bring in?
  └── GJF/INP → mlmm oniom-import → XYZ + layer-encoded PDB

A raw enzyme PDB that needs a parm7?
  └── mlmm mm-parm → parm7 + rst7 (AmberTools tleap)
```

## Before `mm-parm`: a raw PDB entry

`mm-parm --add-h` adds hydrogens only (PDBFixer, at `--ph`). Prepare the rest
first, with PDBFixer or a modeling program:

- Fill in missing heavy atoms and residues.
- Decide each His as HID, HIE, or HIP, or let `--add-h` choose at `--ph`. When you
  decide by hand and use `--add-h`, place its HD1/HE2 too and keep `--ph` above 6.5;
  otherwise the His is renamed by PDBFixer's choice.
- Decide which crystal waters and ions to keep.
- From an MD snapshot, cut the solvent you do not need first and build the
  `parm7` from that same PDB, so that the atoms and their order match.

## Which subcommand reads which format

| Subcommand | PDB/mmCIF | XYZ | GJF | parm7 |
|---|---|---|---|---|
| `extract` | ✓ in/out | — | — | — |
| `mm-parm` | PDB in | — | — | ✓ out |
| `define-layer` | ✓ in/out | — | — | — |
| `path-search` / `path-opt` | ✓ | ✓ with `--ref-pdb` | — | required |
| `sp` / `opt` / `tsopt` / `freq` / `irc` / `dft` | ✓ | ✓ with `--ref-pdb` | — | required |
| `scan` / `scan2d` / `scan3d` | ✓ | ✓ with `--ref-pdb` | — | required |
| `oniom-export` | PDB in | — | ✓ out | required |
| `oniom-import` | PDB out | XYZ out | ✓ in | — |

For an mmCIF input, `extract` and `define-layer` also write `.cif` files with
the original chain IDs and residue numbers. `extract` also writes a companion
for PDB input beyond the format's size or field limits or with repeated atom
names within a residue. Use a `.cif` or `.mmcif` extract output path for mmCIF.

## Selecting residues and atoms

`-c/--center` on `extract` and `all` names the residues at the center of the
model. Write the chain first:

```bash
mlmm extract -i complex.pdb -c 'A:SAM:44' -o cluster.pdb     # chain + name + number: one residue
mlmm extract -i complex.pdb -c 'A:44' -o cluster.pdb         # chain + number (a trailing letter is the insertion code)
mlmm extract -i complex.pdb -c 'SAM,GPP,MG' -o cluster.pdb   # names: every residue with that name
mlmm extract -i complex.pdb -c substrate.pdb -o cluster.pdb  # residues matching a separate PDB
```

`A:SAM` selects every SAM in chain A and logs a warning when more than one
matches; add the number (`A:SAM:44`) when the match must be unique. Names or
numbers without a chain can match several residues, so use the exact forms
for production runs. A PDB with an empty chain column, such as the bundled
examples, takes only the name or number forms (`-c 'SAM,GPP,MG'`).

Long chain IDs and residue numbers of 10,000 or more use the same forms through
mmCIF, for example `enzyme_A:SAM:10001B`
([mmCIF](formats.md#mmcif-and-very-large-structures)).

Single atoms, as in scan lists, take four fields
`CHAIN:RESNAME:RESSEQ[ICODE]:ATOM` (`A:SAM:320:CS1`). On a PDB with an empty
chain column, use three fields without the chain (`SAM,320,CS1`).

## ML region and layers

The B-factor column carries the layers:

| B-factor | Layer |
|---|---|
| 0 | ML |
| 10 | Movable-MM |
| 20 | Frozen-MM |

Values within ±1.0 count. Each command takes the ML region from the first of:

1. `--model-pdb FILE`
2. `--model-indices '1-50,75,100-110'`
3. the B-factor-0 atoms of the input PDB under `--detect-layer` (on by default)

With an explicit ML region, `--detect-layer` still reads the Movable-MM and
Frozen-MM layers from the B-factors. The B-factors count as layers only when at
least one atom is ML, at least one is MM, and at least 80% of the atoms carry
0, 10, or 20; an all-zero PDB is not a layer assignment. `--movable-cutoff`
turns off `--detect-layer` and sets the MM layers by distance instead.

The parm7 carries only MM parameters, never the layers. A command reads the
layered structure from `-i` and the topology from `--parm7`:

```bash
mlmm opt -i complex.pdb --parm7 complex.parm7 -q 0 -m 1 -b uma -o result_opt
```

When `-i` is XYZ, also pass the full-system PDB or mmCIF to `--ref-pdb`; it
supplies the atom order, the residue context, and the B-factor layers. To change
layers, run `mlmm define-layer` ([define-layer](../mlmm-cli/define-layer.md));
a one-residue edit is in [formats.md](formats.md#amber-parm7-and-rst7). Which
atoms belong in the ML region and in each layer is in
[Build the ML region](#build-the-ml-region) and [Set the layers](#set-the-layers).

## Charge and multiplicity

`-q` is the charge of the ML region, not of the whole system. A wrong charge or
multiplicity can silently give a chemically wrong trajectory.

For PDB/mmCIF input, give `-l 'RES:Q'` for unknown or non-standard residues
only and let mlmm sum the ML-region total. Standard amino acids and recognized
ions come from internal tables; waters and link atoms are neutral. Recheck the
reported breakdown whenever the ML region, residue naming, protonation state,
or oxidation state changes.

The charge is taken from the first of:

1. `-q/--charge`
2. with `-l/--ligand-charge`, the sum of standard residues, ions, and your ligand charges in the ML region
3. `calc.model_charge` from `--config`
4. otherwise, the run stops with an error

Use `-q` when the input has no residue metadata or to override the derived
value; in `mlmm all`, `-q` wins and the workflow reports the value it would
have derived. With `--model-indices`, `-l` cannot derive the charge: give `-q`,
or define the ML region with `--model-pdb` or B-factor layers. With B-factor
layers, `-l` counts only whole residues: when the ML layer cuts through a
residue, as a main-chain cut at `CA` does, the run stops with
`B-factor ML selection splits residue …; provide -q/--charge`. Give the
verified ML-region charge with `-q`, or pass the ML region with `--model-pdb`
(such as the `ml_region.pdb` that `all` writes) and keep `-l`. XYZ input gets
its residue context from `--ref-pdb` and follows the same rules.

Recognized monatomic ions keep their table value. Listing one in `-l` with the
same value is accepted (`MG:2`); a different value (`MG:3`) is ignored with a
warning. For another oxidation state, use the matching residue name in the
model or give the verified total with `-q`. To see the tables:

```bash
python -c "from mlmm.core.residue_data import AMINO_ACIDS, ION; print(dict(AMINO_ACIDS)); print(dict(ION))"
```

Without `-m`, mlmm uses `calc.model_mult` and then 1. The default 1 is an input
default, not a scientific assignment: use it only when the modeled electron
count and state are known to be closed-shell, not merely because the system is
biological or metal-bound. Determine the multiplicity from composition,
oxidation states, experiment, or explicit state comparisons; metals and
radicals need particular care.

| `-m` | Examples |
|---|---|
| 1 | Closed shell |
| 2 | Radicals, unpaired-electron TSs (radical SAM enzymes, low-spin Fe(III)) |
| 3 | O₂, some carbenes, high-spin Ni(II) (d⁸) in tetrahedral or weak-field octahedral sites |
| 4 | High-spin Co²⁺ (d⁷), Cr³⁺ / V²⁺ (d³) |
| 5 | Mn(III), high-spin Fe(II) |
| 6 | High-spin Mn(II), S=5/2 ferric |

These are examples, not a spin-state calculator. For metals, radicals,
antiferromagnetically coupled centers, or uncertain protonation or oxidation
states, derive charge and multiplicity from the modeled mechanism and primary
literature. Common ligand, ion, and metal values are in
[formats.md](formats.md#ligand-ion-and-metal-charges).

If a run stops with `ML region electron count inconsistent`, recount the
ML-region charge before touching `-m`: often one residue charge is off by one,
such as a [terminus](formats.md#per-residue-charge--l), a cofactor mapping, or
a metal-bound oxo, hydroxide, or water given the wrong charge. Change `-m` only
when the mechanism or literature gives that spin state, and do not pass
`--allow-charge-mult-mismatch` to get past the check.

## Unknown substrate charge

When a ligand's formal charge is unknown:

1. Check the primary paper. Most mechanism papers state the substrate charge
   state in the Methods; the PDB entry page links to the reference.
2. Look it up. [PubChem](https://pubchem.ncbi.nlm.nih.gov) lists `Formal Charge`
   under Computed Properties (search by three-letter code or name);
   [ChEBI](https://www.ebi.ac.uk/chebi) often has the state used in published
   mechanisms; the RCSB ligand page (`https://www.rcsb.org/ligand/SAM`) shows
   the SMILES and charge of the deposited model.
3. Derive it from the SMILES:

   ```python
   from rdkit import Chem
   mol = Chem.MolFromSmiles("CC(=O)[O-]")     # acetate
   print(sum(a.GetFormalCharge() for a in mol.GetAtoms()))    # → -1
   ```

4. Check the protonation state. For a substrate, cofactor, or non-standard
   residue, count the H atoms the input has on each ionizable group and set the
   charge from them (SAM with two H on its amine N is 0, with three H +1).
   Standard amino acids take their charge from the residue name. The table
   gives typical values at pH 7:

   | Group | At pH 7 | Charge |
   |---|---|---|
   | Carboxylate | deprotonated | −1 each |
   | Phosphate monoester | mostly `-OPO₃²⁻` | −2 |
   | Phosphate diester | mostly `-OPO₂⁻` | −1 |
   | Triphosphate (ATP) | fully deprotonated | −4 |
   | Sulfonium (SAM) | quaternary | +1 |
   | Lys / Arg side chain | protonated | +1 |
   | Asp / Glu side chain | deprotonated | −1 |
   | His | mostly neutral | 0 or +1 |

   Mechanisms sometimes invoke an unusual protonation state; check the
   literature for the model you build.

5. Check the total that mlmm reads. `extract --out-json` writes `result.json`
   next to the output PDB with `total_charge` and its breakdown
   (`protein_charge`, `ligand_total_charge`, `ion_total_charge`); the terminal
   prints `Total active site model charge`.

   ```bash
   mlmm extract -i complex.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' -o cluster.pdb --out-json
   python -c "import json; print(json.load(open('result.json'))['total_charge'])"
   ```

   For a layered full system, a one-cycle optimization records the charge it
   used:

   ```bash
   mlmm opt -i complex_layered.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -l 'SAM:1,GPP:-3' -m 1 --max-cycles 1 -o check_opt --out-json
   python -c "import json; print(json.load(open('check_opt/result.json'))['charge'])"
   ```

Use sources in this order: the mechanism's primary paper or deposited structure
documentation, then PubChem, ChEBI, or the RCSB CCD. Cite the source and state
the modeled protonation and oxidation state. Unless the user gave the charge,
confirm it with the user before running the calculation, listing the candidates
if the sources do not settle one state. If the workflow names someone else to
confirm, such as a reviewing agent, follow the workflow. Never default a metal
or radical model to `-q 0 -m 1` without checking.

## Three layers and what they cost

- ML runs on the MLIP. Movable-MM and Frozen-MM run on the Amber force field; Frozen-MM atoms stay fixed but still count in the MM energy. B-factor encoding: [ML region and layers](#ml-region-and-layers).
- `freq` and `tsopt` build the Hessian only over moving atoms (PHVA); frozen atoms are left out.
- Cost falls with a smaller ML region, fewer Movable-MM atoms, and fewer MM atoms in the Hessian.

## Build the ML region

- Give `-c` the substrate, cofactors, and metals; with chain IDs, write `A:SAM:44`. The bundled examples lack chain IDs and use names.
- The default `--selection rule` takes residues with a heavy atom within 3.5 Å of a center and waters bound to it, then their salt-bridge, metal, and hydrogen-bond partners; it keeps side chains and only the peptide units in contact, and moves the least important units to MM above `--max-atoms` (500; link H is counted only with `--add-linkh`). `-r`, `--radius-het2het`, or `--exclude-backbone` switches to `--selection radius`: every residue with an atom within `-r` (2.6 Å) joins, consecutive ones with their main chain, and there is no atom limit; `--exclude-backbone` moves the main chain of amino acids to MM, except between peptide-bonded centers. `--selected-resn` adds residues without the residues around them, and `--max-atoms` never removes them.
- Putting the catalytic residues in `-c` is reasonable, but residues are chosen around every `-c` residue, so the ML region tends to grow; fix the residue choice with `--selected-resn` instead. `--selected-resn` keeps only the side chain in the ML region unless a peptide neighbor is also in, so also select the neighbor of a residue whose main chain takes part.
- `all` writes the ML region to `<out-dir>/ml_region.pdb`; reuse it with `--model-pdb`.
- By hand: cut a link-H-free `model.pdb` from the PDB that `mm-parm` writes (order in [cli/extract.md](../mlmm-cli/extract.md)) and pass `--model-pdb`, `--parm7`, and `-q`. `--model-pdb` overrides `-c` and input B-factors; `--parm7` skips `mm-parm`.
- Automatic extraction derives the charge from residue names, `-l`, and `--modified-residue`; after hand edits to atoms, protonation, or the cut, give `-q`.
- A structure taken from MD carries neutralizing ions such as Na⁺ and Cl⁻. `extract` has no ion filter, so such an ion near a center joins the ML region, adds its table charge to the ML-region charge, and can differ between snapshots. Unless the mechanism needs one, keep these ions in MM: delete them from `ml_region.pdb`, pass that file with `--model-pdb`, and give the recounted ML-region charge with `-q`.
- When building ML regions from many MD snapshots, keep the selected residues the same in every snapshot: use `-r 0` with `--selected-resn` so that the ML regions share the same atoms except waters and atoms that cannot be avoided. With the residues and molecules fixed, the ML-region charge is the same in every snapshot; if it is not, look for a counter-ion or a residue that was chosen differently. When the protonation or a bound molecule really differs between snapshots, keep that charge for that snapshot instead of editing residues or H to make the charges match.
- Pitfalls: `--add-linkh` is only for a standalone pocket; the calculator adds link H on `parm7` boundary bonds. A resumed `all` writes `ml_region.pdb` to a temporary directory; keep the first run's copy.

## Check the boundary and the charge

- `model.pdb` selects atoms from the full PDB/`parm7`: keep atom order, names, numbers, and chain IDs; do not renumber or add link H.
- Include every atom in bond or proton transfer, plus covalent partners whose bonding changes.
- Residues are chosen around the `-c` residues, not around `--selected-resn` residues, and `--max-atoms` can remove chosen ones, so a water or residue that touches a catalytic base but no center atom can stay out of the ML region. Before a campaign, extract one representative structure and confirm in a viewer or its residue list that the proton acceptor and every bridging water of each hypothesis are in; add a missing one with `--selected-resn` instead of enlarging the whole ML region, then recheck the charge.
- End retained backbone fragments at `CA` on both ends; put other cuts on aliphatic C–C single bonds (`CA–CB` or farther). Never cut peptide C–N, polar C–N/C–O, aromatic, disulfide, or metal-coordination bonds; move the boundary instead.
- Check boundary valences and the ML-region charge and multiplicity; `define-layer` cannot fix a bad selection.
- A boundary bond other than C–C, C–N, or N–C stops with `Unsupported ML/MM boundary bond in parm7`; move the cut.

## Set the layers

- `define-layer` puts MM atoms within `--movable-cutoff` (8.0 Å) of the ML region in Movable-MM and the rest in Frozen-MM. It is a freezing threshold: raise it to free more, lower it to lock more.
- With `-c`, `all` runs `define-layer` at 8.0 Å on each input; without `-c`, it keeps the input B-factor layers (`--detect-layer`, on by default).
- For another cutoff, run `define-layer --movable-cutoff` on the `mm-parm` PDB and pass the result to `all` without `-c`, with `--parm7` and `--model-pdb`.
- Pitfalls: `extract` does not assign layers. With `--detect-layer`, `--model-pdb` sets only the ML region; the MM layers come from the PDB B-factors, never from `parm7`. Rerun `define-layer` instead of editing them. `all` without `-c` under `--no-detect-layer` needs `--model-pdb`.

## Trim to lower cost

- Smaller ML region: a smaller `--max-atoms`, `--exclude-backbone` (radius selection), `--no-include-h2o`, `-r 0` with `--selected-resn`, or a trimmed `model.pdb`. Recheck the charge.
- `--exclude-backbone` also changes which residues join the ML region: an amino acid enters only through a side-chain atom within `-r` (or `--radius-het2het`), so a residue that touches a center only through its backbone N–H or C=O, such as an oxyanion hole, is left out of the ML region. An amino-acid center not peptide-bonded to another center keeps only its side chain in the ML region, cut at CB (Pro and Hyp keep the ring), and a lone Gly center keeps no atoms (`[extract] Center residue(s) … keep no atoms`). Put such a residue in `-c` with its peptide-bonded neighbor, or drop `--exclude-backbone`.
- Fewer Movable-MM atoms: a shorter `--movable-cutoff`.
- ML-only Hessian in `freq` and `tsopt`: `--hessian-cutoff 0.0 --active-dof-mode ml-only`. Their analysis covers ML and all Movable-MM by default (`partial`), so a narrower `--hessian-cutoff` alone stops the run. `all` has no `--hessian-cutoff`.
- Microiteration, on by default in `tsopt` and `opt --opt-mode hess`, relaxes MM on the force field alone between ML steps, saving MLIP calls.
- Pitfalls: `--movable-cutoff` replaces the B-factor MM layers; in every calculation command that takes it, it also turns off `--detect-layer`, so pass `--model-pdb`.

## Enlarge when the model is too small

- Raise `--max-atoms` to bring back residues listed as `removed`, add residues with `--selected-resn` or `-c`, use `--min-atoms` to go beyond the rules, select by radius with a larger `-r`, or add atoms to `model.pdb`. Lengthen `--movable-cutoff` to relax more of the environment.
- The size is a convergence test: a larger region costs more and is not always better, so compare energies, forces, and barriers over a few sensible regions.
- MLIP TS optimization builds a dense MLIP Hessian of the ML region, so its cost grows quickly with the ML-region atom count. Keep the ML region to about 400–500 atoms when the reaction allows; this finishes fastest even on a large GPU. A large active site may need about 800–1,000 atoms, which works but runs noticeably slower, so plan the walltime for it.

## Same atoms across states and variants

- R/IM/P: every full-system PDB has identical atoms and order, and one `model.pdb` serves all. `all` builds one ML region for all inputs and layers every input with it.
- Across runs: with several inputs and `-c`, extraction uses the union of the residues chosen in each input, so runs given different input sets (Scan-list mode from R alone, Endpoint mode from R and P, another snapshot) can produce ML regions with different atoms and charge, and their barriers then come from different models. To compare barriers across runs, build the ML region once and pass the same `ml_region.pdb` with `--model-pdb` and the same `--parm7` to every run; then confirm that `charge` in each `summary.json` and the ML-region atom counts (`[all] ML structure with link H (N + M; …)`) agree.
- WT/mutant: build and parameterize each system separately, use corresponding ML and movable regions, transfer layer labels only for atoms with a clear match, assign added or deleted atoms explicitly, and set charge and multiplicity per system. Comparing barriers: [Controlled comparisons](../mlmm-overview/ts-strategy.md#8-controlled-comparisons).

## Editing approach

When you edit a structure file:

1. Read it first: residues, atom counts, B-factor layers, and any charge or
   multiplicity.
2. Confirm the change keeps the format: PDB column widths, the XYZ atom-count
   line, the parm7 layout.
3. For an unknown charge or multiplicity, confirm with the user or follow
   [Unknown substrate charge](#unknown-substrate-charge) before guessing.
4. For layer changes, prefer `mlmm define-layer` over editing B-factors by hand.

## Next step

- [extract](../mlmm-cli/extract.md), [mm-parm](../mlmm-cli/mm-parm.md), and
  [define-layer](../mlmm-cli/define-layer.md): the preparation commands.
- [formats.md](formats.md): per-format layouts, edits, and checks.
- [Pick an all mode](../mlmm-overview/SKILL.md#pick-an-all-mode): which `all` mode.
- [Outputs](../mlmm-overview/outputs.md): the XYZ, PDB, and CIF files a run writes.
- [`docs/model-setup.md`](../../docs/model-setup.md): freezing atoms and distance restraints.
