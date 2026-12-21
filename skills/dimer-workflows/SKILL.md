---
name: dimer-workflows
description: Recipes that chain the dimer skills for common jobs: explain one prediction, check one prediction against experiment, or run a whole manifest unattended and summarise it. Use when a request needs more than one dimer skill, or a batch of dimers.
---

# Dimer diagnostic workflows

## The contract between the skills
There are no adapters. Every skill reads standard files and writes one JSON file into the same dimer directory, so the directory is the interface:

```
<run>/<model_id>/  model.cif  pae.json  source.json  verify.json  interface.json  scores.json
                   diagnosis.json  report.txt  figures/  reference.cif  reference.json
                   accuracy.json  record.json
```
Any skill can be run alone on files from anywhere. No skill reads another skill's JSON, except `dimer-accuracy` (reads the pair list in `reference.json` if present) and `dimer-collate` (reads everything).

## Recipes
| Job | Skills, in order |
|---|---|
| Why does this dimer have these scores? | dimer-fetch, dimer-confidence-scores, dimer-diagnose (add dimer-views for a person) |
| Is this predicted interface right? | dimer-fetch, pdb-reference, dimer-accuracy |
| Full case study | all of the above, then dimer-collate |
| Scores only, at scale | `run --steps fetch,verify,scores,diagnose` |
| Threshold study against experiment | `run` with a manifest that has `pdb_id`, then read `cohort.tsv` |

## Batch run (no LLM needed)
```bash
python scripts/dimerdx.py run manifest.tsv runs/pilot --workers 6
python scripts/dimerdx.py run manifest.tsv runs/bulk --steps fetch,verify,interface,scores,diagnose
```
`manifest.tsv` is tab-separated with a `model_id` column and optional `pdb_id`, `tar`, `kind` (`homodimers` or `heterodimers`), `assembly`, `tar_path` (a local or mounted tar to read instead of the network). Other columns are ignored.

On a cluster where the tars are visible only on some nodes (codon: data-mover nodes), run in two stages: `--steps fetch` there, then the remaining steps on compute nodes. Finished steps are skipped, so the second stage picks up the fetched files. The run is resumable: finished steps are skipped, failed steps are recorded in the step's JSON and in the `errors` column, and the run carries on. It ends by writing `cohort.tsv`.

## Where an agent adds value
Run the batch as a plain command and wait for it. Then read `cohort.tsv`, and open `diagnosis.json`, `accuracy.json` and `report.txt` only for the dimers worth reading:
- confidence and accuracy disagree (passes the rule but DockQ < 0.23, or fails it but DockQ >= 0.49);
- `errors` is not empty;
- `max_abs_diff_vs_published` > 0.001;
- `min_model_coverage` < 0.5 or `min_sequence_identity` < 0.9 (the comparison itself is weak).

Do not spend agent turns on steps the command already does deterministically.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
