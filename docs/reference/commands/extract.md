# `mlmm extract`

```text
Usage: mlmm extract [OPTIONS]

  Extract an active site model around extraction centers (from PDB/mmCIF or
  residue IDs/names), with biochemically aware truncation and optional link-H.
  For mmCIF input, nonempty models also get mmCIF output.

Options:
  -v, --verbose LEVEL             Console verbosity 0-3 (default 2). 0=silent;
                                  1=milestones only; 2=+detailed step logging
                                  and output paths; 3=everything (full config
                                  blocks, per-file paths, DEBUG logging).
                                  [0<=x<=3]
  --help-advanced                 Show all options (including advanced settings)
                                  and exit.
  -i, --input TEXT                Protein-substrate complex PDB/mmCIF file(s).
                                  Multiple files may be given space-separated
                                  after one -i or by repeating -i. PDBs whose
                                  residue or atom numbers overflow the fixed PDB
                                  columns are also accepted. Multiple inputs
                                  must have identical atom counts and ordering.
                                  [required]
  -c, --center TEXT               Centers (normally substrate + catalytic
                                  residues): a PDB/mmCIF path or a comma/space-
                                  separated list mixing numbers and names, such
                                  as 'SAM,A:123'. A number without an insertion
                                  code matches only residues with a blank
                                  insertion code. Chain-qualified forms include
                                  'A:SAM' (all matches in chain A) / 'A:SAM:123'
                                  (one residue). The model is built around all
                                  matches.  [required]
  -o, --output TEXT               Output path(s). Use .cif or .mmcif for mmCIF
                                  output. Nonempty PDB outputs get a .cif
                                  companion with original IDs for mmCIF input or
                                  PDB input that reaches PDB size limits,
                                  overflows its fields, has repeated atom names
                                  within a residue, or has residue IDs that
                                  differ only by segment ID (segID). These rules
                                  apply after choosing alternate locations and
                                  the first MODEL of a PDB. For several inputs,
                                  one path writes a multi-model file, and one
                                  path per input writes separate files.
  --selection [rule|radius]       How residues are chosen. 'radius': residues
                                  with an atom within -r/--radius of a center
                                  atom. 'rule': residues with a heavy atom
                                  within 3.5 Å of a center heavy atom and waters
                                  bound to a center (first sphere), then their
                                  salt-bridge, metal-coordination and hydrogen-
                                  bond partners (second sphere). 'rule' keeps
                                  the main chain only as peptide units (CA, C
                                  and O of one residue with N, H and CA of the
                                  next) on the side in contact, and fits the
                                  model to --min-atoms and --max-atoms.
                                  [default: (rule; radius when -r, --radius-
                                  het2het or --exclude-backbone is given)]
  --max-atoms, --max INTEGER RANGE
                                  Largest model for --selection rule (all output
                                  atoms, link H included with --add-linkh).
                                  Above it, residues, waters and peptide units
                                  are removed in this order: second-sphere
                                  nonpolar, second-sphere polar, first-sphere
                                  nonpolar, second-sphere chargeable (Asp, Glu,
                                  Lys, Arg, His, other charged amino acids and
                                  ions), first-sphere polar, first-sphere
                                  chargeable; within each group the farthest
                                  from the centers goes first.  [default: 500;
                                  x>=1]
  --min-atoms, --min INTEGER RANGE
                                  Smallest model for --selection rule. Below it,
                                  hydrogen-bond partners of the model and then
                                  the residues nearest to the centers are added,
                                  up to --max-atoms.  [default: 0; x>=0]
  -r, --radius FLOAT RANGE        Cutoff (Å) around center atoms for active-site
                                  inclusion. 0 disables radius-based expansion.
                                  [default: 2.6; x>=0.0]
  --radius-het2het FLOAT RANGE    Cutoff (Å) for center heteroatom (excluding C,
                                  H, and D) to neighbor heteroatom proximity. 0
                                  is treated as 0.001 Å (effectively off).
                                  [default: 0; x>=0.0]
  --include-h2o / --no-include-h2o
                                  Include waters (HOH/WAT/H2O/DOD/TIP/TIP3/SOL).
                                  [default: include-h2o]
  --exclude-backbone / --no-exclude-backbone
                                  Delete main-chain atoms from amino acids.
                                  Retain proline rings, ACE caps, and the main
                                  chain between peptide-bonded extraction
                                  centers.  [default: no-exclude-backbone]
  --add-linkh / --no-add-linkh    Add link hydrogens (carbon boundaries only) at
                                  1.09 Å along cut-bond directions.  [default:
                                  no-add-linkh]
  --selected-resn TEXT            Force-include residues without radius
                                  expansion using IDs ('123', 'A:123A'), names
                                  ('SAM'), or chain-qualified names ('A:SAM',
                                  'A:SAM:123'); comma/space separated.
                                  [default: ""]
  --modified-residue TEXT         Comma-separated residue names with charges to
                                  treat as amino acids for backbone truncation
                                  and charge assignment. A recognized residue
                                  may omit its charge. Example: 'HD1:0,SEP'.
  -l, --ligand-charge TEXT        Total ligand charge (number) or per-resname
                                  mapping like 'GPP:-3,SAM:1'.
  --out-json / --no-out-json      Write result.json next to the first output
                                  file.  [default: no-out-json]
  -h, --help                      Show this message and exit.
```
