---
name: dimer-fetch
description: Download the mmCIF and PAE files for one AlphaFold DB predicted dimer, from the AFDB API or, for dimers below the release thresholds, from the EBI FTP tars. Use when a task starts from an AFDB dimer model ID (AF-0000000...) and needs its files on disk.
---

# Fetch a predicted dimer

## What it does
Writes `model.cif`, `pae.json` and `source.json` into a dimer directory.

- **Released dimers** (ipSAE >= 0.6 and pDockQ2 >= 0.23) come from the AFDB API.
- **Everything else** returns 404 from the API and lives in FTP tars of about 8 GB. The tars are sorted by model ID, so one model is pulled with about 100 small range requests (roughly a minute) instead of downloading the tar. This needs the tar name.

## Commands
```bash
python scripts/dimerdx.py fetch AF-0000000066067523 runs/pilot/AF-0000000066067523
python scripts/dimerdx.py fetch AF-0000000065825939 runs/pilot/AF-0000000065825939 --tar chunk_2747
python scripts/dimerdx.py fetch <id> <dir> --tar shard_254_batch_0 --kind heterodimers
```
Where the FTP area is mounted (on EBI's codon cluster, the data-mover nodes see
`/nfs/ftp/public/databases/alphafold/collaborations/nvda/`), read the tar directly and skip the network:
```bash
python scripts/dimerdx.py fetch <id> <dir> --tar-path /nfs/ftp/public/databases/alphafold/collaborations/nvda/homodimers/chunk_2747.tar
```
Sorted homodimer tars are binary-searched with seeks; unsorted heterodimer tars are scanned, which is quick on a local disk.

Find tar names (and every published score) for a list of IDs:
```bash
python scripts/dimerdx.py locate ids.txt --kind homodimers --out meta.tsv   # column local_tar_name
```
`locate` scans the 5.6 GB metadata table once with parallel range requests (a few minutes). Do it once per batch, not per model.

## Output
`source.json`: `source` (`afdb_api` or `ftp`), `released_in_afdb`, the URLs or tar used.

## Things to know
- No pLDDT file is fetched. Downstream steps read pLDDT from the mmCIF B-factor column, which is identical and exists for both sources.
- FTP mmCIF files carry 34 published scores in `_ma_qa_metric_global`; API files may not. `dimer-confidence-scores` reads them when present.
- Needs `requests`, and `zstandard` for the FTP route.
- For millions of models use the GCP bucket, not this.

## Running it
Runs anywhere `python scripts/dimerdx.py --help` works. See `scripts/dimerdx.py` for how it finds the code.
