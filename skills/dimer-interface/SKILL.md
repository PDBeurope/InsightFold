---
name: dimer-interface
description: Detect the interface of a predicted dimer (CB-CB contacts within 8 A) and report its size, how confident the model is at it (interface pLDDT and PAE at the contacts), and its steric clashes, split into between-chain and within-chain, with AFDB's published N_clash_backbone and N_clash_heavyAtom alongside. Use to answer how big and how well-supported a predicted interface is, and whether the chains overlap.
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
- `clashes`: steric clashes, atom pairs closer than 0.6 x the sum of their van der Waals radii (about 2 A for two carbons).
  - `n_backbone_interchain`, `n_heavy_atom_interchain`: clashes **between the two chains**. This is the part that says the chains overlap.
  - `n_disulfides_excluded_interchain`: between-chain CYS SG-SG pairs at 1.8-2.5 A, set aside as disulfides rather than counted as overlap. Every other sulfur pair between the chains is counted.
  - `n_backbone`, `n_heavy_atom`: whole-model counts under AFDB's own rules, the same quantity as `N_clash_backbone` / `N_clash_heavyAtom`.
  - `n_backbone_intrachain`, `n_heavy_atom_intrachain`: of those, the pairs within one chain.
  - `published_n_backbone`, `published_n_heavy_atom`: AFDB's own values from the mmCIF, or `null` when the file carries none.
  - `interchain_residues`: residue ranges per chain with an atom in a between-chain clash.
  - `chains_overlap`: `n_backbone_interchain >= overlap_min_clashes` (10, provisional).

## Things to know
- CB is used, CA for glycine. This is the definition pDockQ and pDockQ2 use, so the contact count here is the one in those scores.
- Zero contacts is a valid result, not an error: pDockQ and pDockQ2 are then 0 by definition.
- The contact definition differs from DockQ's (any heavy atom within 5 A), so counts here and `native_contacts` in `dimer-accuracy` are not comparable. The same goes for clashes: `clashes` in `accuracy.json` is DockQ's own count, a different definition.
- **AFDB's clash counts are mostly within one chain.** On released dimers with hundreds of backbone clashes, nearly all are within a chain and say nothing about the interface. Quote `n_backbone_interchain` when the question is whether the chains overlap; quote `n_backbone` only when comparing with AFDB.
- The whole-model counts follow the AFDB Integration Kit (PDBeurope/AFDB-Integration-Kit, commit 03549af), the code AFDB ran, and reproduce all 46 published values checked on 23 dimers (`specs/homodimer_diagnostic/clash-reference.md`). The toolkit keeps at most 128 neighbours per atom in its search, so on a very densely packed model `published_*` could in principle be lower than ours; no validation model showed it.
- The between-chain counts are **this project's definition, not AFDB's**: every between-chain pair that passes the distance rule, with no sequence-separation filter. AFDB's rules leave out the few pairs where one chain ends and the next begins; ours keep them.
- **Sulfur differs on purpose.** AFDB's heavy-atom count sets aside any two sulfur atoms within 2.5 A, so it can never contain a sulfur-sulfur clash (AF-0000000066040060 has a CYS SG to MET SD overlap at 0.655 A that it does not count). The backbone count is unaffected. Our between-chain count sets aside only true disulfide geometry (both CYS SG, 1.8-2.5 A).
- `overlap_min_clashes` (10) is this project's own provisional line, not an AFDB threshold. AFDB does **not** filter releases on clashes: tens of thousands of released dimers have more than 10.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
