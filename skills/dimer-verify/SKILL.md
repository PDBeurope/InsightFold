---
name: dimer-verify
description: Check that an AFDB model is a well-formed two-chain dimer whose structure and PAE files agree, and report chain lengths, names and whether it is a homodimer. Use before scoring any model whose origin you do not control.
---

# Verify a dimer model

## What it does
The notebook's Section 1 gates: exactly two chains, and the mmCIF and PAE describe the same chains with the same lengths. Chains are never matched by position.

## Command
```bash
python scripts/dimerdx.py verify <dir>                      # reads <dir>/model.cif and <dir>/pae.json
python scripts/dimerdx.py verify <dir> --cif x.cif --pae y.json --out verify.json
```

## Output
`verify.json`: `chains` (id, residues, name, mean pLDDT), `kind` (`homodimer` if the two residue sequences are identical, else `heterodimer`), `max_pae`.

## Things to know
- A non-zero exit and a message naming the disagreement is the expected result for a monomer, a trimer, or mismatched files. Do not work around it.
- Needs `numpy`.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
