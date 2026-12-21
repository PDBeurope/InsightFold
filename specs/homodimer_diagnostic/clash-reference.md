# Steric clash reference: `N_clash_backbone` and `N_clash_heavyAtom`

**Owns:** the definition of the two clash counts AlphaFold DB publishes for every predicted
dimer, the evidence for that definition, and its validation. `complex_interface_utils.py`
(section "Steric clashes") is the executable transcription. The *threshold* used to call
inter-chain clashes "high" lives in `threshold-reference.md` §9, not here.

Measured 2026-12-21.

---

## 1. Where AFDB publishes the counts

| Place | Field names |
|---|---|
| AFDB mmCIF, API and FTP alike | `_ma_qa_metric` ids named `N_clash_backbone`, `N_clash_heavyAtom`, values in `_ma_qa_metric_global` |
| Search API (`/api/search`) | `complexPredictionAccuracy_N_clash_backbone`, `complexPredictionAccuracy_N_clash_heavyAtom` |
| FTP metadata CSVs (`collaborations/nvda/*_metadata.csv`) | `N_clash_backbone`, `N_clash_heavyAtom` |

## 2. What AFDB states about them, verbatim, and what it leaves out

- **FTP `README.txt`:** "Number of backbone atom clashes in the complex." / "Number of
  heavy-atom clashes in the complex."
- **Preprint (bioRxiv 10.64898/2026.03.27.714458v2, p. 3 and Methods; the Research Square
  version rs-9890026 v1 has identical wording):** "the number of backbone (clash_backbone) and
  heavy atom (clash_heavy-atom) clashes", and "Backbone and heavy-atom clash counts ... were
  identified via GPU-accelerated scripts that pack batches of up to 512 structures into
  GPU-resident tensors and dispatch atomic distance kernels with `torch_cluster.radius_graph`."
- **mmCIF:** `_ma_qa_metric` carries no description field. The two ids are attributed to
  software group 1 (ColabFold / MMseqs2 / AlphaFold-Multimer), which reads as a default, not a
  statement of provenance.

**No source states a distance cutoff, which atoms count as backbone, or whether pairs within a
chain count.** The production clash script is not public. The definition below was therefore
recovered empirically, as the task that introduced it asked.

## 3. The definition that reproduces the published counts

An **atom pair** is a clash when

```
distance < 0.6 * (r_vdw(a) + r_vdw(b))
```

with Bondi (1964) van der Waals radii **C 1.70, N 1.55, O 1.52, S 1.80 Å**, over

- every pair of heavy atoms (`group_PDB == ATOM`, hydrogens excluded, model 1) in the model,
- that are in **different chains**, or in the **same chain at least 3 residues apart**
  (`|Δ label_seq_id| >= 3`),
- **except CYS SG to CYS SG**, so a disulfide (about 2.05 Å, under the 2.16 Å threshold) is not
  a clash.

Each unordered pair counts once. `N_clash_backbone` restricts both atoms to `N`, `CA`, `C`,
`O`; `N_clash_heavyAtom` uses every heavy atom. The thresholds this produces are 1.82 Å (O–O)
to 2.16 Å (S–S); C–C is 2.04 Å.

**Both counts are whole-model counts. They are not inter-chain counts.** On the released
dimers below, most clashes are within one chain. The module reports the inter-chain part
separately because that, not the total, is what says two chains overlap.

### How it was found, and why it is not a tuned fit

1. Inter-chain-only counting fails outright. `AF-0000000210839694` publishes 8 backbone
   clashes and has no inter-chain backbone pair within 4 Å; `AF-0000000066252634` publishes 88
   heavy-atom clashes, all of which turn out to be intra-chain.
2. A grid search over atom sets (N/CA/C/O, N/CA/C, plus CB, CA only, all heavy), intra-chain
   exclusions (none, `|Δ| >= 1..4`, peptide bond, disulfide), counting units (atom pairs,
   atoms, residue pairs, residues) and thresholds (uniform 1.0–3.2 Å; `r_a + r_b - t`;
   `s * (r_a + r_b)`) was run on 9 released dimers, 18 published values.
3. Exactly one rule matched all 18: `s = 0.6`, `|Δ| >= 3`, atom pairs. Its neighbours fail:
   `s = 0.595` misses 4 of the 18 and `s = 0.605` misses 7, and the best uniform cutoff
   (1.86 Å) matches only 8 of 9 backbone and at most 3 of 9 heavy-atom values. A uniform
   backbone cutoff would also need two O–N pairs at 1.851 Å (`AF-0000000210839694`) and
   1.852 Å (`AF-0000000204760449`) to fall on opposite sides of it, 0.001 Å apart.
4. The rule was then applied **unchanged** to held-out dimers it had not seen (§4). The
   disulfide exclusion was the one addition, and it was forced by the data: two held-out
   models contain SG–SG pairs at disulfide distance that AFDB does not count.

`0.6 * (sum of vdW radii)` with a 3-residue exclusion is a conventional clash rule in its own
right, not a curve fitted to these numbers; the constants were chosen from a grid, not
interpolated.

## 4. Validation

Computed with `count_clashes()` from the module, not with the exploration script. Published
values are AFDB's own, read from each mmCIF's `_ma_qa_metric_global`; for released dimers they
equal the search API's `complexPredictionAccuracy_N_clash_*`. "fit" rows chose the rule;
"held out" rows were run after it was fixed; "FTP" rows are below AFDB's release thresholds and
were fetched with `python -m insightfold.dimer_pipeline fetch <id> <dir> --tar <tar>`.

| Model | Set | Kind | Published bb | Computed bb | Published heavy | Computed heavy | Inter-chain bb | Inter-chain heavy |
|---|---|---|---:|---:|---:|---:|---:|---:|
| AF-0000000065772787 | fit | homo | 4 | 4 | 20 | 20 | 0 | 0 |
| AF-0000000065889468 (FX-001) | fit | homo | 1 | 1 | 1 | 1 | 1 | 1 |
| AF-0000000065895426 | fit | homo | 0 | 0 | 6 | 6 | 0 | 0 |
| AF-0000000065912499 | fit | homo | 3 | 3 | 12 | 12 | 0 | 0 |
| AF-0000000066252634 | fit | homo | 8 | 8 | 88 | 88 | 0 | 0 |
| AF-0000000066280185 | fit | homo | 10 | 10 | 29 | 29 | 10 | 29 |
| AF-0000000204760449 | fit | hetero | 10 | 10 | 19 | 19 | 0 | 4 |
| AF-0000000210839694 | fit | hetero | 8 | 8 | 30 | 30 | 0 | 3 |
| AF-0000000211157965 (FX-009) | fit | hetero | 9 | 9 | 62 | 62 | 1 | 18 |
| AF-0000000066040060 | held out | homo | 162 | 162 | 1123 | **1124** | 0 | 1 |
| AF-0000000066638351 | held out | homo | 388 | 388 | 851 | 851 | 0 | 0 |
| AF-0000000070176159 | held out | homo | 373 | 373 | 1585 | 1585 | 5 | 50 |
| AF-0000000204466612 | held out | hetero | 167 | 167 | 545 | 545 | 0 | 5 |
| AF-0000000205111076 | held out | hetero | 39 | 39 | 249 | 249 | 0 | 4 |
| AF-0000000210410419 | held out | hetero | 425 | 425 | 762 | 762 | 0 | 1 |
| AF-0000000210452015 | held out | hetero | 399 | 399 | 1286 | 1286 | 0 | 0 |
| AF-0000000211018007 | held out | hetero | 145 | 145 | 302 | 302 | 0 | 3 |
| AF-0000000211047168 | held out | hetero | 241 | 241 | 755 | 755 | 0 | 5 |
| AF-0000000212295307 | held out | homo | 45 | 45 | 175 | 175 | 0 | 10 |
| AF-0000000065760001 | FTP, held out | homo | 97 | 97 | 561 | 561 | 88 | 402 |
| AF-0000000065760035 | FTP, held out | homo | 295 | 295 | 1457 | 1457 | 103 | 369 |
| AF-0000000065760002 | FTP, held out | homo | 77 | 77 | 190 | 190 | 77 | 162 |
| AF-0000000065809625 | FTP | homo | 851 | 851 | 3537 | 3537 | 851 | 3533 |

**45 of 46 published values reproduced exactly; the 46th is off by one.** Backbone: 23 of 23.

A fourth FTP model, `AF-0000000065760006` (published 0 / 34), could not be fetched: the FTP host
refused the connection on two attempts. It is not in the table.

- **The disulfide exclusion** was added after the held-out run: without it,
  `AF-0000000066638351` and `AF-0000000211047168` count 853 and 761, each SG–SG pair at disulfide
  distance being the whole difference. `AF-0000000065809625` was 3553 without it.
- **The one miss**, `AF-0000000066040060` heavy 1124 against 1123: the pair closest to its
  threshold is B176 O to B565 CG at 1.9319 Å against 1.9320 Å, 0.0001 Å inside. The mmCIF stores
  3 decimals, so the distance AFDB computed can differ by up to about 0.0017 Å. This is the
  expected size of disagreement for one pair in about 1,100, and it was **not** tuned away.
- **`AF-0000000065809625`** is the case that motivated the work: pDockQ 0.742 with ipSAE and LIS
  exactly 0. All 851 of its backbone clashes are between the chains. Contrast the released
  dimers with hundreds of clashes, where almost none are.
- **Run time** is under 2 s per model on a laptop, numpy only.

## 5. What is not resolved

- **Strict `<` versus `<=`** cannot be decided from published integers; the module uses `<`.
- **Coordinate precision.** AFDB mmCIFs carry 3 decimals, so a recomputed distance can differ
  from the production one by up to about 0.0017 Å. A pair that close to its threshold can flip.
  One held-out model is off by one heavy-atom clash for exactly this reason (§4).
- **Elements other than C, N, O, S** never occur in AFDB models. The module carries Bondi's Se
  (1.90 Å) for local selenomethionine files and refuses any other element rather than guessing a
  radius.
- **Disulfide exclusion scope.** The data show SG–SG pairs are excluded; whether AFDB excludes
  every SG–SG pair or only those it recognises as bonded cannot be told apart, because no
  non-bonded SG–SG pair under 2.16 Å occurs in the validation set. The module excludes every
  CYS SG–SG pair.
