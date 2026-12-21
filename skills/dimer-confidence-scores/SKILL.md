---
name: dimer-confidence-scores
description: Compute the seven interface confidence values for a predicted dimer (ipSAE d0res/d0chn/d0dom, ipTM_d0chn, pDockQ, pDockQ2, LIS) with both chain directions and the ingredients of each, and cross-check them against the values published in the mmCIF. Use whenever confidence scores are needed or must be reproduced.
---

# Compute confidence scores

## Command
```bash
python scripts/dimerdx.py scores <dir>
```

## Output
`scores.json`:
- `scores`: the seven reported values. ipSAE, ipTM and pDockQ2 report the **max** of the two directions; LIS the **mean**; pDockQ is symmetric.
- `directional`: each score A->B and B->A.
- `ingredients`: what the sigmoids were fed. `pdockq_x = mean interface pLDDT x log10(contact pairs)`; `pdockq2_x = mean interface pLDDT x mean ptm`, where ptm is `1 / (1 + (PAE/10)^2)` at the contacts.
- `ingredients.lis_support_pairs` / `lis_support_fraction` (`forward`, `reverse`, `mean`) and `lis_block_pairs`: how many inter-chain pairs LIS is averaged over (PAE below 12 A) and what share of the block that is. LIS ignores every other pair, so a moderate LIS can rest on a fraction of a percent of the block; quote these beside it.
- `agreement_with_published`, `max_abs_diff_vs_published`: comparison with the mmCIF's own `_ma_qa_metric_global` values, when the file has them.

## Things to know
- The arithmetic is `insightfold.complex_interface_utils`, the validated transcription of `ipsae.py`. Do not recompute a score by hand or from memory.
- `max_abs_diff_vs_published` above about 0.001 means the files are not the ones the published scores came from. Stop and report it.
- pDockQ2 is bounded on [0.005, 1.315]; it is not a probability.
- Every value is stored at full precision. Compare those against cutoffs, never a rounded copy: rounding to 4 decimals once moved 0.229999 to 0.23 and turned a band green. The command's printed summary is rounded for reading only.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
