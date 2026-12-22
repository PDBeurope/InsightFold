---
name: dimer-diagnose
description: Explain a predicted dimer's confidence scores: band each score, apply the AlphaFold DB release rule (ipSAE >= 0.6 and pDockQ2 >= 0.23), name the quadrant, and say where and why the scores disagree. Use when asked why a dimer passed or failed, or why its metrics conflict.
---

# Diagnose the scores

## Command
```bash
python scripts/dimerdx.py diagnose <dir>      # writes diagnosis.json and report.txt
```

## Output
`diagnosis.json`: `quadrant` (`both_pass`, `ipsae_only`, `pdockq2_only`, `both_fail`), `afdb_high_confidence`, `bands` per score, `overall`, `divergences` (one paragraph per disagreeing pair of scores), and the `interface` block. `report.txt` is the notebook's full printed walkthrough.

## Which residues drive it (`localisation` block)
`diagnosis.json` also carries `localisation`, the notebook's Section 7.5:
- `n_core_pairs` / `n_low_plddt_pairs`: contacts with both residues at pLDDT >= 70, and the rest.
- `pdockq2_core`: pDockQ2 on the confident core only, from the same validated function.
- `segments`: interface stretches per chain, each with `mean_plddt`, `mean_contact_pae`, and pDockQ2 with its contacts removed (`pdockq2_without`, and `pdockq2_without_both_copies` for homodimers).
- `driver`: the stretch whose removal raises pDockQ2 most, if by at least 0.05.
- `reading`: `pdockq2_passes`, `one_segment` (the driver alone explains the failure), `low_plddt_contacts_spread` (the core passes, no single stretch does), `no_confident_core`, or `not_localised`.
- `ipsae_footprint`: how many inter-chain PAE cells ipSAE reads and how few are interface contacts.
- `lis_sparse_support`: `true` when LIS is averaged over less than 2% of the inter-chain block (mean of the two directions), including none. Then say what LIS is averaging over, with the counts from `scores.json` (`ingredients.lis_support_*`): LIS describes that small confident patch, not the interface. This was the commonest reason the localisation could not explain a disagreement. 2% is this project's line, set by the cohort rerun, not a published one.
- `pdockq_inflated_by_overlap`: `true` when pDockQ is green, ipSAE_d0res and LIS are both red, and the chains clash at 5 or more backbone atom pairs (`interface.clashes.n_backbone_interchain`). Then the contact count pDockQ is built on is inflated by overlapping chains: say so, and do not treat pDockQ as evidence for an interface. It can only be `true` below AFDB's release thresholds, because every released dimer has ipSAE >= 0.6.

Name the driver's residue range and say what it is (low pLDDT, or confident residues with high PAE against the partner). Do not say whether it belongs at the interface: the scores cannot tell.

On the 23 benchmark homodimers that pass ipSAE but fail pDockQ2, every one got a reading other than `not_localised`; where a driver was named, a median of 98% of its residues are unresolved in the experimental structure, against 15% of other interface residues.

## Why the scores disagree (`readings` block)
`diagnosis.json` carries `readings`, Section 7.5's plain-word explanations. They are explanations, not verdicts; several can be `true` at once.
- `reading_overlap`: the chains clash at 5 or more backbone atom pairs between them (ours). pDockQ counts those contacts as if they were an interface.
- `reading_low_confidence_interface`: 90% or more of contact pairs touch a residue below pLDDT 70 (`fraction_low_plddt_contacts`). Scores that average over contacts describe a region AlphaFold did not build confidently.
- `reading_uncertain_placement`: ipSAE < 0.60, interface pLDDT >= 70, no overlap, and either `contact_pae_median` from 5 up to 10 A with low-pLDDT contacts < 50% (rule E2), or `contact_pae_median` >= 10 A with pDockQ not red, >= 0.12 (rule E, no low-pLDDT condition). Both chains are confident; their relative placement is not. pDockQ follows the contact count (`n_contact_pairs`) because it reads no PAE.
- `reading_no_pattern`: at least one of the five scores is green and one is red, and nothing explains it (none of the above, no sparse LIS support, no pDockQ2 localisation cause). Say so plainly; do not invent a cause.
- `ipsae_top`, `iptm_top`: the residue that sets each score (`residue` as chain:number:name, `direction`), `at_interface`, `partner_distance` (CB, A), `patch_size` (residues within 0.05 of the top value) and `patch_interface_fraction`; for ipTM, `row_fraction_pae_ge10`, the share of that residue's row ipTM averages over and ipSAE leaves out. `n_pairs` / `n_partner`: the top residue's partner pairs with PAE below 10 A, out of the partner chain; `few_pairs: true` for ipSAE when `n_pairs` < 27, where d0 sits at its floor of 1.0 and the value rests on very few pairs, so ipSAE says little about how confidently the chains are placed. `defined: false` when the score is 0. `profile_flat: true` when the patch covers more than 80% of the chain: no residue stands out, and `patch_size` / `patch_interface_fraction` are `null`.

All cutoffs are this project's own, derived from the 2026-12-21 analysis and its cohort rerun of about 820 disagreeing dimers (`threshold-reference.md` §11).

## How to read a disagreement
Each score looks at something different, so a disagreement is information:

| Score | Sees | Blind to |
|---|---|---|
| ipSAE_d0res | inter-chain PAE below 10 A, normalised by the residues that pass | interface size, pLDDT, geometry |
| LIS | inter-chain PAE below 12 A, averaged over the whole block | geometry; rewards broad confident regions |
| ipTM_d0chn | the whole inter-chain PAE block, normalised by full chain length | which part is the interface |
| pDockQ | interface pLDDT x log10(number of contacts) | PAE entirely |
| pDockQ2 | interface pLDDT x PAE at the contacts only | anything away from the contacts |

Typical patterns:
- **ipSAE passes, pDockQ2 fails**: the chains are confidently placed relative to each other, but the contacting residues themselves have middling pLDDT or PAE. Check `interface_plddt_mean` and `contact_pae_median`. pDockQ2 needs roughly `pLDDT x ptm >= 64` to reach 0.23, for example pLDDT 85 with contact PAE under about 6 A.
- **pDockQ2 passes, ipSAE fails**: a small, sharp contact patch inside a pair whose overall relative placement is uncertain, for example a flexible or multi-domain chain. Check `interchain_pae_fraction_below_10`.
- **Both fail but the structure looks docked**: check `n_contact_pairs`; a handful of contacts with low pLDDT is usually a tail, not an interface.
- **pDockQ high, ipSAE and LIS near 0**: check `interface.clashes.n_backbone_interchain`. In AFDB's most extreme cases of this pattern every model has backbone clashes; the chains pass through each other, each overlapping residue counts as a contact, and pDockQ reads no PAE to notice. `pdockq_inflated_by_overlap` names it. With no clashes between the chains the pattern has other causes, so do not name overlap.

## Things to know
- Quote numbers from the JSON. Never infer a band from a value yourself: thresholds live in the code.
- A FAIL means "not selected for release", not "not an interaction".
- If an experimental comparison exists (`accuracy.json`), say what it shows next to the diagnosis; confidence is a prediction about accuracy, not accuracy.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
