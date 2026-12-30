# `extract` (cut out the ML region)

`extract` cuts the residues around a substrate out of a protein–ligand PDB/mmCIF file, cuts the main chain by fixed rules, and counts the charge of the cut-out region. In mlmm-toolkit this region becomes the ML region; the rest of the protein stays in the calculation as MM.

---

## What it is for

* **Defining the ML region**: write the atom selection that `define-layer` and the calculation commands take as `--model-pdb`.
* **Checking the ML region before a run**: see which residues fall in the region, how many atoms it has, and its charge.
* **Cutting several states the same way**: give reactant and product structures with the same atom order in one run, and every output gets the same residues.
* **Handling non-standard residues**: register residue names from MCPB.py or similar tools as amino acids with `--modified-residue`.

`all` runs `extract` for you when you pass `-c`. To choose how large the ML region should be, see [Building the ML region and layers](model-setup.md).

---

## Examples

### 1. Select by residue ID with a total ligand charge

Give the substrate as chain:name:number and its total charge as one number.

```bash
mlmm extract -i complex.pdb -c 'A:GPP:301' -o pocket.pdb -l -3 --out-json
```

The console prints `[extract] Atoms after truncation: N`; the region has N atoms. The charge is on the line `[extract] Total active site model charge`. `result.json` has the same numbers in `n_atoms_extracted` and `total_charge`. Open `pocket.pdb` in a viewer and check that the residues involved in the reaction are in the region.

### 2. Substrate given as a PDB file

Pass a PDB file of the substrate as the center, with a charge for each residue name.

```bash
mlmm extract -i complex.pdb -c substrate.pdb -o pocket.pdb -l 'GPP:-3,SAM:1'
```

The substrate file must have the same coordinates as the complex (within 0.001 Å).

### 3. Select by residue name

Name the residues; every residue with that name is a center.

```bash
mlmm extract -i complex.pdb -c 'GPP,SAM' -o pocket.pdb -l 'GPP:-3,SAM:1'
```

### 4. Several structures in one run

List the reactant and product after one `-i`; both get the same residues, written as one multi-MODEL PDB.

```bash
mlmm extract -i complex_R.pdb complex_P.pdb -c 'A:GPP:301,A:SAM:302' \
    -o pocket_multi.pdb -l 'GPP:-3,SAM:1'
```

(extract-modified-residue)=
### 5. Non-standard residues (`--modified-residue`)

Tools such as Amber's MCPB.py give metal-coordinating residues non-standard names (`HD1`, `HE1`, `CM1`, `AP1`). `extract` does not know these names, so it does not cut their main chain, and it prints:

```text
[extract] WARNING: Residue HD1 83 may be an amino acid (has N, CA, C, O) but is not recognized as a standard residue name. Backbone truncation was not applied. Consider preparing the active site model manually.
```

Register the names as amino acids with their charges as `NAME:charge`.

```bash
mlmm extract -i complex.pdb -c 'A:SUB:301' -o pocket.pdb \
    --modified-residue 'HD1:0,HE1:0,CM1:0,AP1:0'
```

---

## How it works

1. **Centers**: `-c` lists the substrate, cofactors, and metals. Each entry is a [residue selector](cli-conventions.md#residue-selectors); the recommended form is `A:TYR:44` (chain:name:number), and `A:SAM`, a name such as `SAM`, a number, or a PDB/mmCIF file of the substrate also work. `--selected-resn` adds residues in the same forms without starting a distance search. A warning names any of these residues left without atoms after truncation.
2. **Selection**: `--selection rule` (default) chooses the residues that touch the centers, then their salt-bridge, metal, and hydrogen-bond partners, and keeps the region within `--max-atoms` (default 500). `--selection radius` takes every residue with an atom within `-r` of a center atom; giving `-r`, `--radius-het2het`, or `--exclude-backbone` also selects it. The rules are in [How residues are chosen](#how-residues-are-chosen).
3. **Main-chain cuts**: `rule` keeps the side chain of each amino acid, and the main chain only as the peptide units that touch a center or bind to the selection. `radius` keeps the main chain between consecutive selected residues. Kept main chains end at CA, and side chains without a main chain are cut at CB. Waters and non-amino-acid residues are never cut.
4. **Charge**: amino acids and ions take their charges from built-in tables, waters are 0, and other residues are 0 unless `-l` gives them a charge (see below).
5. **Cap hydrogens (only with `--add-linkh`)**: each cut bond from a retained carbon to a removed heavy atom gets a hydrogen 1.09 Å from the carbon along the old bond. The caps are written after a `TER` record as `HETATM` atoms `HL` in residue `LKH`, chain `L`. A `--model-pdb` file must not contain them: the ML/MM calculator adds its own link hydrogens on the `parm7` bonds that cross the ML/MM boundary, so leave `--add-linkh` off unless you want a capped pocket on its own.

To decide the boundary yourself and check it, see {ref}`How to construct a reliable model.pdb <model-pdb-selection>`.

### How residues are chosen

`-r`, `--radius-het2het`, and `--exclude-backbone/--no-exclude-backbone` belong to `--selection radius`, and giving one of them without `--selection` selects it. `--max-atoms` and `--min-atoms` belong to `--selection rule`. An option that does not belong to the selection in use stops the run with an error.

(extract-selection-rule)=
#### Selection by rule (`--selection rule`, default)

Distances are between heavy atoms.

1. **First sphere**: residues within 3.5 Å of a center, and waters whose O lies within 3.2 Å of an N or O of a center or coordinates a center metal.
2. **Second sphere**: partners of the centers and the first sphere, added in this order:
   - **Salt bridges**: a charged group within 4.0 Å of an oppositely charged side chain of the first sphere. The charged groups are the side chains of Asp, Glu, Lys, and Arg (L and D), CYM, TYM, SEP, TPO, PTR, CSD, OCS, KCX, CGU, and MLY, of His (L and D) with H on both ring N (or with no H atoms), and, for the partner, a C-terminal carboxylate.
   - **Metal coordination**: an N, O, or S within 2.8 Å of a selected metal ion (3.0 Å for Sr and Pb, 3.2 Å for K, Ba, and Ra, 3.5 Å for Rb, Cs, and Tl).
   - **Hydrogen bonds**: an N, O, or S within 3.2 Å of an N or O of the centers, or of the side chains and waters chosen so far.
3. **Main chain**: an amino acid keeps its side chain from CB on. Its main chain is kept only as peptide units, each made of CA, C, and O of one residue and N, H, and CA of the next. A main-chain atom that meets a condition above brings its peptide unit: N the unit with the residue before, C and O the unit with the residue after, and CA the unit on the side of its N or C, whichever is nearer to the centers. At a chain end the residue keeps its terminal group instead, and an ACE, NME, or NHE cap is kept whole. A residue present only in a peptide unit has no side chain and, apart from a kept terminal group, counts as neutral. Amino acids in `-c` keep their main chain through the peptide units of their neighbors; if `--max-atoms` removes those units, the console names the center whose main chain was cut.
4. **Largest size**: the region has at most `--max-atoms` atoms (default 500). The count includes the link hydrogens at the cut bonds, which the calculation adds, whether or not `--add-linkh` writes them. Above that, residues, waters, and peptide units are removed group by group, in each group the farthest from the centers first: second-sphere nonpolar, second-sphere polar, first-sphere nonpolar, second-sphere chargeable, first-sphere polar, and first-sphere chargeable.
   - **Chargeable**: Asp, Glu, Lys, Arg, and His (L and D) in any protonation state, other amino acids with a nonzero charge in the [appendix](#amino-acids), charged ions, and a C-terminal group in a salt bridge.
   - **Polar**: waters, the other second-sphere residues and peptide units, and first-sphere ones whose kept N, O, or S lies within 3.2 Å of an N or O of a center or coordinates a center metal.
   - **Nonpolar**: the rest.

   The centers and the `--selected-resn` residues are never removed; when they alone exceed `--max-atoms`, the run stops with an error.
5. **Smallest size**: with `--min-atoms` (default 0), residues and waters are added until the region reaches that size, without exceeding `--max-atoms`: hydrogen-bond partners of the region first, then the residues nearest to the centers. Adding stops at the first one that would exceed `--max-atoms`.

The console lists each residue, water, or peptide unit that is removed or added.

(extract-selection-radius)=
#### Selection by radius (`--selection radius`)

A residue joins the region when one of its atoms lies within `-r` (default 2.6 Å) of a center atom, or within `--radius-het2het` when neither atom is C, H, or D. With `--exclude-backbone`, contacts through amino-acid main-chain atoms are skipped except at proline ring atoms and their hydrogens. Without it, the two residues peptide-bonded to an amino acid whose main-chain atom touches a center also join.

A run of consecutive amino acids keeps its internal main chain and is cut at both ends so that each end stops at CA; a residue whose neighbors are not in the region is cut at CB and keeps only its side chain. Amino acids in `-c` follow the same rule; at the default `-r` the residues peptide-bonded to them join, so the centers keep all their atoms. With `--exclude-backbone`, the main chain is removed outside the peptide bonds between `-c` residues and the groups that keep proline rings and ACE caps intact.

#### In both selections

* Waters are included unless `--no-include-h2o` is given.
* The disulfide partner of a selected cysteine joins (S–S ≤ 2.5 Å).
* The residue before a selected PRO, HYP, or DPR joins; `rule` keeps its CA, C, and O, and `radius` also its side chain.
* PRO, HYP, and DPR keep their rings, ACE retains its carbonyl, and AIB also keeps CA, which joins its two methyl groups.

### Charge summary

`-l` takes either a mapping such as `'GPP:-3,SAM:1'` or one number. Unknown residues are those that the appendix does not list as amino acids, ions, or waters. A number is split evenly over the unknown residues in `-c`, or over all unknown residues when `-c` has none; `-l -3` over two residues gives −1.5 each, and the total stays −3. With a mapping, unknown residues that are not listed stay 0. At the default verbosity the console prints the protein, ligand, and ion charges and then `Total active site model charge`. With several inputs, the summary is for the first one.

### Several structures

With several inputs, each structure selects its residues, and the union of the selections is applied to every structure, so all outputs have the same atoms. With `--selection rule`, `--max-atoms` and `--min-atoms` apply to the union. Each output keeps its own coordinates. The console prints `[extract:multi] Atoms after truncation (model k): N` for each model.

---

## Output files

```text
./
├─ pocket.pdb    # the cut-out region (cap hydrogens after a TER record only with --add-linkh)
├─ pocket.cif    # mmCIF companion when applicable
├─ result.json   # with --out-json, next to the first output file
└─ summary.json  # Same content as result.json (with --out-json)
```

| Inputs | `-o` | Output |
| --- | --- | --- |
| One | not given | `pocket.pdb` |
| Several | not given | `pocket_<input name>.pdb` for each input, with suffixes such as `_01` and `_02` when names repeat |
| Several | one path | one multi-model file |
| Several | one path per input | one file per input |

Use a `.cif` or `.mmcif` output path for an mmCIF file. For a nonempty PDB model, `extract` also writes a `.cif` with the original identifiers for {ref}`mmCIF input <mmcif-input>` or for a PDB that has 10,000 or more residues, 99,999 or more atoms, values beyond the PDB field widths, repeated atom names within a residue, or residue IDs that differ only by segment ID (segID). For a PDB with alternate locations or several models, the same rules apply to the chosen conformers of the first model. The companion replaces a `.pdb` suffix with `.cif` or appends `.cif` to other PDB output names. An empty model written directly as mmCIF contains a data block without atom records.

Any other number of `-o` paths stops with an error. The output and any companion CIF must use different files from the inputs and any center or selected-residue structure. Missing parent directories are created. `result.json` holds the atom counts (`n_atoms_raw`, `n_atoms_extracted`, `n_link_hydrogens`), the charges (`total_charge`, `protein_charge`, `ligand_total_charge`, `ion_total_charge`), and the settings used; see [JSON Output Reference](json-output.md).

---

## Main options

| Option | Type | Default | Description |
| --- | --- | --- | --- |
| `-i, --input` | path(s) | (required) | Protein–ligand PDB/mmCIF files. List several after one `-i`, or repeat `-i`; they must have the same atoms in the same order |
| `-c, --center` | text | (required) | Center residues or a PDB/mmCIF file of the substrate (e.g. `'A:TYR:44,A:SAM:301'`) |
| `-o, --output` | path(s) | see [Output files](#output-files) | Output path(s) for PDB or mmCIF |
| `--selection` | `rule` / `radius` | `rule` | [How residues are chosen](#how-residues-are-chosen); `radius` when `-r`, `--radius-het2het`, or `--exclude-backbone` is given |
| `--max-atoms, --max` | integer | `500` | Largest region with `--selection rule`, the link hydrogens at the cut bonds included |
| `--min-atoms, --min` | integer | `0` | Smallest region with `--selection rule` |
| `-r, --radius` | float | `2.6` | Distance cutoff (Å) around center atoms with `--selection radius`. `0` adds no neighbors by distance (see [Notes](#notes)) |
| `--radius-het2het` | float | `0` (off) | Second cutoff (Å) with `--selection radius`, excluding C, H, and D on both sides |
| `--selected-resn` | text | `""` | Residues to add without a distance search, in the same forms as `-c` |
| `--include-h2o/--no-include-h2o` | flag | `True` | Include waters (HOH, WAT, H2O, DOD, TIP, TIP3, SOL) |
| `--exclude-backbone/--no-exclude-backbone` | flag | `False` | With `--selection radius`, remove main-chain atoms, retaining proline rings, ACE caps, and the main chain between peptide-bonded `-c` residues |
| `--add-linkh/--no-add-linkh` | flag | `False` | Add cap hydrogens on retained carbons at cut bonds. Leave off for a `--model-pdb` file |
| `--modified-residue` | text | `""` | Residue names to treat as amino acids, as `NAME:charge` (bare `NAME` only for names in the built-in table) |
| `-l, --ligand-charge` | text | `None` | Total charge of the unknown residues (ligands), or charge per residue name (e.g. `'GPP:-3,SAM:1'`) |
| `--out-json/--no-out-json` | flag | `False` | Write `result.json` and `summary.json` |

See the [generated CLI reference](reference/commands/extract.md) for every option.

---

## Notes

* **`-r 0`** disables the search around center atoms. `--radius-het2het` has its own cutoff, and the disulfide partners and N-side neighbors of prolines can still join the region.
* **Region size**: check for your system that the result does not change when the {ref}`ML region <model-setup-larger>` grows; a larger `--max-atoms` or `-r` costs more and does not always improve accuracy.
* **To build a reusable `--model-pdb` by hand**, extract from the PDB that `mm-parm` writes, so that the atoms match the `parm7`, as in [`mm-parm` example 4](mm-parm.md#examples).
* **Names match everywhere**: a name such as `TYR` selects every TYR in every chain, with a warning when there is more than one.
* **`TYR:44` means chain TYR**: with two fields the first is always the chain, and the second is a number (`TYR:44`) or a name (`A:SAM`), so write `A:TYR:44`. In a PDB with an empty chain column, such as the bundled examples, use the name or the number alone.
* **Mixing names and numbers**: residue names and residue IDs can be mixed in one list, such as `'SAM,44'`.
* **Boundary warnings**: `extract` warns when a cut bond between nonmetal atoms has no cap position. Check the boundary, the charge, and the multiplicity before a calculation; how to choose the boundary is in [Building the ML region and layers](model-setup.md).
* **Same atoms in every input**: inputs with different atom counts or order stop with `[multi] Atom count mismatch` or `[multi] Atom order mismatch`; see [Troubleshooting](troubleshooting.md).
* **Multi-MODEL input** uses only the first MODEL and prints a warning.
* **Alternate locations (altLoc)**: `extract` keeps one altLoc per residue, the one with the highest mean occupancy; use [fix-altloc](fix-altloc.md) when you need the cleaned file itself.
* **`--modified-residue`**: a bare `NAME` is accepted only for names already in the built-in table (see the appendix) and keeps the table's charge, such as −2 for `SEP`; any other bare name stops with an error that asks for `NAME:charge`. `NAME:charge` also overrides a built-in charge for this run (`LYS:0` for a neutral lysine). When `--modified-residue` is not enough, select the ML atoms by hand.
* **Built-in residue names** follow Amber/CHARMM. If a PDB residue shares a name with a different chemical component, give the intended charge with `--modified-residue NAME:charge`.

---

## See also

* [Building the ML region and layers](model-setup.md) — make the ML region smaller or larger, set the MM layers, and freeze atoms
* [all](all.md) — the full workflow; runs `extract` with `-c`
* [mm-parm](mm-parm.md) — build the Amber topology and the matching PDB to extract from
* [define-layer](define-layer.md) — assign the ML, Movable-MM, and Frozen-MM layers from the extracted region
* [fix-altloc](fix-altloc.md) — write a PDB with one alternate location per residue
* [add-elem-info](add-elem-info.md) — write element symbols to a PDB file
* [Common options and selectors](cli-conventions.md) — residue selectors and charge
* [Troubleshooting](troubleshooting.md) — extraction errors
* [Glossary](glossary.md) — ML region, link atom

## Appendix: PDB naming requirements and reference lists

Use this appendix when `extract` classifies a residue or assigns a charge wrongly because of non-standard residue or atom names. With standard PDB names you can skip it.

```{important}
`extract` recognizes amino acids, ions, waters, and main-chain atoms by their PDB residue and atom names. Inputs must follow the standard PDB chemical-component names; other names can misclassify residues or give wrong charges.
```

### Amino acids

Residue names treated as amino acids, with their nominal charges. Only these residues get main-chain cuts and amino-acid charges.

**Standard 20** (charges reflect physiological pH):

- Neutral: `ALA`, `ASN`, `CYS`, `GLN`, `GLY`, `HIS`, `ILE`, `LEU`, `MET`, `PHE`, `PRO`, `SER`, `THR`, `TRP`, `TYR`, `VAL`
- Positive (+1): `ARG`, `LYS`
- Negative (−1): `ASP`, `GLU`

**Canonical extras:** `SEC` (selenocysteine, 0), `PYL` (pyrrolysine, 0).

**Protonation / tautomer variants** (Amber / CHARMM style): `HIP` (+1, fully protonated His), `HID` (0, Nδ-protonated His), `HIE` (0, Nε-protonated His), `ASH` (0, neutral Asp), `GLH` (0, neutral Glu), `LYN` (0, neutral Lys), `ARN` (0, neutral Arg), `TYM` (−1, deprotonated Tyr phenolate).

Charges follow residue names, so `HIS`, `HID`, and `HIE` count as 0 even when both ring nitrogens carry H. `HIP` counts +1.

**Phosphorylated:** dianionic (−2) `SEP`, `TPO`, `PTR`; monoanionic (−1) `S1P`, `T1P`, `Y1P`; phospho-His (phosaa19SB) `H1D` (0), `H2D` (−1), `H1E` (0), `H2E` (−1).

**Cysteine variants:** `CYX` (0, disulfide), `CSO` (0, sulfenic acid), `CSD` (−1, sulfinic acid), `CSX` (0, generic), `OCS` (−1, cysteic acid), `CYM` (−1, deprotonated Cys).

**Lysine variants / carboxylation:** `MLY` (+1), `LLP` (0), `KCX` (−1, Nz-carboxylic acid).

**D-amino acids** (19): `DAL`, `DAR`, `DSG`, `DAS`, `DCY`, `DGN`, `DGL`, `DHI`, `DIL`, `DLE`, `DLY`, `MED`, `DPN`, `DPR`, `DSN`, `DTH`, `DTR`, `DTY`, `DVA`. `DAR` and `DLY` are +1, `DAS` and `DGL` are −1, and the other 15 are 0.

**Other modified:** `CGU` (−2, γ-carboxy-glutamate), `CGA` (−1), `PCA` (0, pyroglutamate), `MSE` (0, selenomethionine), `OMT` (0, methionine sulfone), `HYP` (0, hydroxyproline); also `ASA`, `CIR`, `FOR`, `MVA`, `IIL`, `AIB`, `HTN`, `SAR`, `NMC`, `PFF`, `NFA`, `ALY`, `AZF`, `CNX`, `CYF` (all 0).

**N-terminal variants** (`N` prefix): `NALA` (+1), `NARG` (+2), `NASP` (0), `NGLU` (0), `NLYS` (+2), … plus `ACE` (0), `NTER` (+1, generic).
**C-terminal variants** (`C` prefix): `CALA` (−1), `CARG` (0), `CASP` (−2), `CGLU` (−2), `CLYS` (0), … plus `NHE` (0), `NME` (0), `CTER` (−1, generic).

Amber terminal names such as `NALA` are treated as the standard residue for extraction and kept in the output PDB. A retained N terminus with `H1`–`H3` (`H`, `H2`, `H3` from OpenMM and PDBFixer, `HT1`–`HT3` in CHARMM) adds +1. For proline and hydroxyproline (`HYP`, `NHYP`), two terminal hydrogens suffice, for example `H2` and `H3` or `HN1` and `HN2`. A retained C terminus with `OXT` or `OT2` adds −1.

### Main-chain atoms

Atom names treated as the main chain of an amino acid. {ref}`Selection by radius <extract-selection-radius>` describes which of these atoms `--exclude-backbone` retains:

```
N, C, O, CA, OXT, OT1, OT2, H, H1, H2, H3, HT1, HT2, HT3, HN, HN1, HN2, HA, HA2, HA3
```

### Ions

Ion residue names and their formal charges:

| Charge | Residue names |
|---|---|
| +1 | `LI`, `NA`, `K`, `RB`, `CS`, `TL`, `AG`, `CU1`, `K+`, `NA+`, `NH4`, `H3O+`, `H3O`, `HE+`, `HZ+` |
| +2 | `MG`, `CA`, `SR`, `BA`, `MN`, `FE2`, `CO`, `NI`, `CU`, `ZN`, `CD`, `HG`, `PB`, `BE`, `PD`, `PT`, `SN`, `RA`, `EU`, `YB2`, `V2+` |
| +3 | `FE`, `AU3`, `AL`, `GA`, `IN`, `CE`, `CR`, `DY`, `EU3`, `ER`, `GD3`, `LA`, `LU`, `ND`, `PR`, `SM`, `TB`, `TM`, `Y`, `PU` |
| +4 | `U4+`, `TH`, `HF`, `ZR` |
| −1 | `F`, `CL`, `BR`, `I`, `CL-`, `IOD` |

### Waters

Water residue names (included by default with `--include-h2o`, charge 0):

```
HOH, WAT, H2O, DOD, TIP, TIP3, SOL
```
