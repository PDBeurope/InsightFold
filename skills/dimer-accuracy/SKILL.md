---
name: dimer-accuracy
description: Score a predicted dimer against an experimental structure with DockQ v2 (DockQ, fnat, iRMSD, LRMSD), plus CA-lDDT, interface lDDT and TM-score, over every candidate native chain pair. Use to establish whether a predicted interface is actually correct.
---

# Score against experiment

## Command
```bash
python scripts/dimerdx.py accuracy <dir>                       # <dir>/model.cif vs <dir>/reference.cif
python scripts/dimerdx.py accuracy <dir> --pair A,B            # restrict to one native pair
python scripts/dimerdx.py accuracy <dir> --cif m.cif --reference n.cif --out accuracy.json
```
Run `pdb-reference` first, or pass any two-or-more-chain mmCIF as `--reference`.

## Output
`accuracy.json`: `best` (the native pair with the highest DockQ) and `pairs` (every pair scored). Per pair:
- `dockq` and `dockq_class`: incorrect < 0.23 <= acceptable < 0.49 <= medium < 0.80 <= high
- `fnat` (native contacts reproduced), `fnonnat`, `irmsd`, `lrmsd`, `native_contacts`, `model_contacts`, `clashes`
- `interface_lddt_ca`, `lddt_ca`, `complex_tm_score`, per-chain `tm_score`
- `min_model_coverage`, `min_sequence_identity` of the chain alignments

## How to read it
- **High chain TM-score, low DockQ**: the folds are right and the docking is wrong.
- **Low chain TM-score**: the monomer is wrong or the reference is a different construct; DockQ is then not about the interface.
- **`best` far above the other pairs**: the prediction reproduces one of several interfaces in the entry. Report which.
- **Low `min_model_coverage`**: the experiment resolved only part of the modelled chain. Predicted contacts outside the resolved region cannot be confirmed or refuted; `fnonnat` will overstate errors.
- **Low `min_sequence_identity`**: the reference is a homologue. Treat DockQ as indicative only.

## Things to know
- lDDT and TM-score here are CA-only, on sequence-aligned residues with the chain mapping DockQ chose. They are not all-atom OpenStructure lDDT or USalign values, and should be named as CA-lDDT when reported.
- DockQ contacts are any heavy atom within 5 A; not the CB 8 A definition of `dimer-interface`.
- Needs `DockQ`, `gemmi`, `biopython`, `numpy`. Independent of the confidence-scoring skills: it needs only two structure files.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
