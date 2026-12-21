---
name: dimer-collate
description: Merge the per-step JSON outputs for one dimer into a single flat record, and many dimers into one TSV table. Use after running any combination of the dimer skills, to get one row per dimer for analysis.
---

# Collate results

## Commands
```bash
python scripts/dimerdx.py collate <dir>          # writes <dir>/record.json
python scripts/dimerdx.py cohort <run_dir>       # writes <run_dir>/cohort.tsv, one row per dimer
```

## Output
One row with: identity and quadrant, the seven scores, interface size and confidence, steric clashes (`n_clash_backbone_interchain`, `n_clash_heavy_atom_interchain`, the whole-model `n_clash_backbone` / `n_clash_heavy_atom`, AFDB's `published_n_clash_*`, `n_clash_disulfides_excluded_interchain`, `chains_overlap`, `pdockq_inflated_by_overlap`), LIS support (`lis_support_pairs_forward` / `_reverse` / mean `lis_support_pairs`, the same for `lis_support_fraction`, and `lis_sparse_support`), and, when present, the experimental comparison (`dockq`, `fnat`, `irmsd`, `interface_lddt_ca`, `complex_tm_score`, coverage). `errors` lists any step that failed.

## Things to know
- Missing steps give empty cells, not errors. The skill never recomputes anything.
- Every number is full precision, as the step files store it. Band against these, not a rounded copy.
- The quadrant is derived from `ipsae_d0res` and `pdockq2` with the release cutoffs 0.6 and 0.23.
- Needs only the standard library and `numpy`.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
