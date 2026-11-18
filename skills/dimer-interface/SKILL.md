---
name: dimer-interface
description: Detect the interface of a predicted dimer (CB-CB contacts within 8 A) and report its size and how confident the model is at it: interface pLDDT and PAE at the contacts. Use to answer how big and how well-supported a predicted interface is.
---

# Detect the interface

## Command
```bash
python scripts/dimerdx.py interface <dir>
```

## Output
`interface.json`:
- `n_contact_pairs`, `n_interface_residues` (per chain), `interface_residues` (ranges, `label_seq_id`), `interface_fraction_of_chain`
- `interface_plddt_mean`, `interface_plddt_below_70`
- `contact_pae_mean / median / max`: PAE at the contacting residue pairs, both directions
- `interchain_pae_fraction_below_10 / 12`: how much of the whole inter-chain PAE block is confident. These are the inputs ipSAE (10 A) and LIS (12 A) see.

## Things to know
- CB is used, CA for glycine. This is the definition pDockQ and pDockQ2 use, so the contact count here is the one in those scores.
- Zero contacts is a valid result, not an error: pDockQ and pDockQ2 are then 0 by definition.
- The contact definition differs from DockQ's (any heavy atom within 5 A), so counts here and `native_contacts` in `dimer-accuracy` are not comparable.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
