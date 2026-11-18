---
name: pdb-reference
description: Download an experimental PDB entry as mmCIF and list every pair of protein chains in contact, optionally after expanding a biological assembly. Use to prepare the ground-truth structure before comparing a predicted complex with experiment.
---

# Fetch a PDB reference

## Command
```bash
python scripts/dimerdx.py reference 9uet <dir>
python scripts/dimerdx.py reference 1abc <dir> --assembly 1     # interface across a symmetry operator
```

## Output
`reference.cif` and `reference.json`: `method`, `resolution`, `protein_chains` (name to length), `contacting_pairs` (chain pair and CB-CB contact count, largest first).

## Things to know
- Chain names are author chain IDs (`auth_asym_id`).
- All contacting pairs are listed on purpose. A crystal can hold several different interfaces between copies of one protein; which one the prediction matches is a result, not an input.
- If `contacting_pairs` is empty, the partner is probably a symmetry mate: rerun with `--assembly 1`.
- This skill does not choose the PDB entry. That comes from a structure search (Foldseek-Multimer hits) or a curated table.
- Needs `requests` and `gemmi`. Independent of the prediction-side skills.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
