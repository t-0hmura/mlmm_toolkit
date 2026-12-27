# `mlmm extract`

Cuts a binding pocket around the `-c` residues out of a protein-substrate
complex, with residue-aware truncation and optional carbon-only link H. Run
`mlmm extract -i complex.pdb -c 'A:SAM:44' -l 'SAM:1' -o pocket.pdb`. Success
is `pocket.pdb` and a `Total active site model charge` line with the charge
you expect.

## When to use

- Build the active-site model, or check what `all -c` would put in the ML
  region, before a long run.
- Several inputs with the same atoms give one pocket per file (or one
  multi-MODEL PDB) with the same atoms, for `path-search`-style runs.
- `extract` writes no B-factor layers; assign them with
  [define-layer.md](define-layer.md).

## Minimal run

```bash
mlmm extract -i 1abc.pdb -c 'SAM,GPP' -l 'SAM:1,GPP:-3' -r 4.0 -o pocket.pdb
```

`-c` takes a PDB/mmCIF path or a list that can mix residue IDs and names,
as in `SAM,A:44`. A number without an insertion code matches only residues
with a blank insertion code. `-l` takes the total charge of
the unknown residues (ligands) as one number, or a per-residue mapping. With
link H and `result.json`:

```bash
mlmm extract -i complex.pdb -c 'A:123,A:124' -l 'GPP:-3' -r 3.5 \
    --add-linkh --out-json -o pocket.pdb
```

Several inputs (same atom count and order):

```bash
mlmm extract -i 1.R.pdb 3.P.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' \
    -o 1.R_pocket.pdb 3.P_pocket.pdb
```

## Judge success

- The console prints `[extract] Atoms after truncation: N` and
  `Total active site model charge: …`. N excludes the link H. With several
  inputs, the line is `[extract:multi] Atoms after truncation (model k): N`
  for each model.
- `pocket.pdb` exists (default name; `pocket_<filename>.pdb` for several
  inputs without `-o`).
- With `--out-json`, `result.json` has `total_charge`, `n_atoms_extracted`
  (N, without link H), and `n_link_hydrogens` (M). The extracted pocket
  contains N + M atoms.

```python
import json
d = json.load(open("result.json"))
print(d["total_charge"], d["n_atoms_extracted"], d["n_link_hydrogens"])
```

## Pitfalls and recovery

- Defaults: `--selection rule` (the residues that touch a center and their
  salt-bridge, metal, and hydrogen-bond partners, up to `--max-atoms` 500;
  `-r`, `--radius-het2het`, or `--exclude-backbone` switches to
  `--selection radius`), `--add-linkh` off, `--include-h2o` on (`--no-include-h2o` for a
  dry pocket), `--exclude-backbone` off (on for cluster-style truncated
  backbones).
- For a reusable standalone ML/MM workflow, follow `mm-parm → extract →
  define-layer → opt/tsopt/...`. Have `mm-parm` write its PDB under a distinct
  prefix, for example `mlmm mm-parm -i input.pdb --out-prefix system`, then run `extract`
  and `define-layer` on `system.pdb`. LEaP may change hydrogens; the exported PDB has
  the same atom identity/order as `system.parm7`, and `mm-parm` fills missing
  element columns.
- When `-c` is a PDB path, its atom names must match the complex exactly
  (case-sensitive). `extract` infers elements when PDB columns 77–78 are
  blank and keeps one altLoc per residue. To save a PDB with the element
  columns filled, use `mlmm add-elem-info`. To save the chosen locations, use
  `fix-altloc`.
- `--add-linkh` is for standalone pockets, not for an mlmm `--model-pdb`. The
  calculator caps the ML/MM boundary with link H from the `--parm7`
  topology; extract's link H is distance-based and can misfire on unusual
  topologies.
- Automatic extraction versus a hand-built ML region, and which charge
  options apply to each: [Build the ML region](../mlmm-model-setup/SKILL.md#build-the-ml-region).

## Next step

- [define-layer.md](define-layer.md): assign ML, Movable-MM, and Frozen-MM.
- [mm-parm.md](mm-parm.md): the topology and the matching PDB to extract from.
- [mlmm-model-setup](../mlmm-model-setup/SKILL.md): grow or trim the ML region.
- [Selecting residues and atoms](../mlmm-model-setup/SKILL.md#selecting-residues-and-atoms)
  and [PDB](../mlmm-model-setup/formats.md#pdb).
- [add-elem-info](utilities.md#add-elem-info) and
  [fix-altloc](utilities.md#fix-altloc): pre-clean a raw PDB.
