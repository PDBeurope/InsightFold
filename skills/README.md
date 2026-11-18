# Dimer diagnostic skills

The Complex Confidence Metric Diagnostic notebook (`notebooks/homodimer_diagnostic.ipynb`),
taken apart into skills an LLM agent or a person can run one at a time, plus skills that
compare a predicted dimer with an experimental structure.

One command-line tool sits underneath: `python -m insightfold.dimer_pipeline`
(`src/insightfold/dimer_pipeline.py`). Each skill is one of its subcommands with the
knowledge needed to use it and read its output.

| Skill | Subcommand | Notebook section | Reads | Writes |
|---|---|---|---|---|
| `dimer-fetch` | `fetch`, `locate` | 0 | model ID | `model.cif`, `pae.json`, `source.json` |
| `dimer-verify` | `verify` | 1 | mmCIF, PAE | `verify.json` |
| `dimer-interface` | `interface` | 2 | mmCIF, PAE | `interface.json` |
| `dimer-confidence-scores` | `scores` | 3, 4 | mmCIF, PAE | `scores.json` |
| `dimer-diagnose` | `diagnose` | 5, 7 | mmCIF, PAE | `diagnosis.json`, `report.txt` |
| `dimer-views` | `views` | 6 | mmCIF, PAE | `figures/*.png` |
| `pdb-reference` | `reference` | new | PDB ID | `reference.cif`, `reference.json` |
| `dimer-accuracy` | `accuracy` | new | two mmCIF files | `accuracy.json` |
| `dimer-collate` | `collate`, `cohort` | new | the JSON files | `record.json`, `cohort.tsv` |
| `dimer-workflows` | `run` | all | manifest TSV | everything |

## Why there are no adapters

Skills do not pass objects to each other. Each reads standard files (an AFDB mmCIF, an
AFDB PAE JSON, a PDB mmCIF) and writes one flat JSON file. The dimer directory is the
only interface between them, so:

- any skill runs alone, on files from anywhere (`--cif`, `--pae`, `--out`);
- skills can be combined in any order that makes sense, by an agent or by `run`;
- a skill can be copied out of this repository with its `scripts/dimerdx.py` launcher and
  still work, given a checkout of `insightfold` to import.

The price is that the mmCIF and PAE are parsed again by each step. That costs well under
a second per dimer and buys independence.

Every JSON file starts with `step`, `schema`, `model_id` and `status`. A step that fails
writes `status: "failed"` and the error into its own file rather than stopping a batch.

## Requirements

`numpy` and `requests` for the prediction-side skills; `matplotlib` and `seaborn` for
`dimer-views`; `zstandard` for FTP models; `gemmi`, `DockQ` and `biopython` for the
experimental comparison. See `requirements.txt`. These are deliberately not added to
`pyproject.toml`: `complex_interface_utils.py` keeps its own, smaller dependency rule
and is not modified by this work.

## Bulk runs

Scoring is deterministic, so bulk work is a plain batch job, not an agent task:

```bash
python -m insightfold.dimer_pipeline run manifest.tsv runs/name --workers 16 \
    --steps fetch,verify,interface,scores,diagnose,reference,accuracy
```

An agent is useful afterwards, reading `cohort.tsv` and opening only the dimers where
confidence and accuracy disagree. `dimer-workflows` says which ones.
