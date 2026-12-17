---
name: dimer-views
description: Render the diagnostic figures for a predicted dimer as PNG files: PAE matrix, interface contact map, which PAE cells each score uses, per-residue score profiles, and margins to each threshold. Use only when a person will look at a specific dimer; it is not needed for batch scoring.
---

# Render diagnostic figures

## Command
```bash
python scripts/dimerdx.py views <dir>      # writes <dir>/figures/*.png and figures/views.json
```

## Output
`pae_matrix.png`, `contact_map.png`, `score_masks.png`, `residue_profiles.png`, `threshold_margins.png`, `localisation.png` (interface stretches by effect on pDockQ2, and pDockQ2 on all contacts against the confident core). `views.json` lists what was written and any figure that failed; one failure does not stop the others.

## Things to know
- This is the slowest prediction-side step and the only one that needs `matplotlib` and `seaborn`. Leave it out of bulk runs (`--steps` in `dimer-workflows`).
- `score_masks.png` is the figure that explains a disagreement: it shows the cells ipSAE, LIS and pDockQ2 each read.
- 3D Mol* views stay in the notebook; they need a browser.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
