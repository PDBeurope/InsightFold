# Steric clash reference: `N_clash_backbone` and `N_clash_heavyAtom`

**Owns:** the definition of the two clash counts AlphaFold DB publishes for every predicted
dimer, where it comes from, and its validation; and the definition of this project's own
between-chain clash count. `complex_interface_utils.py` (section "Steric clashes") is the
executable transcription. The *threshold* used to call between-chain clashes "high" lives in
`threshold-reference.md` §9, not here.

Measured 2026-12-21.

---

## 1. Ground truth: the AFDB Integration Kit

**`PDBeurope/AFDB-Integration-Kit`, commit `03549af`** (public), is the code AFDB's production
pipeline ran to compute both counts. It is the authority, as `ipsae.py` v4 is for the scores.
The clash kernel carries its own licence header: **Copyright 2026 Maciej Majewski, Apache
License 2.0** (`SPDX-License-Identifier: Apache-2.0`). The repository's top-level `LICENSE` is
CC0 1.0; the per-file Apache-2.0 header is the one that applies to the kernel, and the module
keeps that attribution. The module is a NumPy transcription of the logic, not a copy of the
code.

The production path, every file at `03549af`:

| Step | File and lines | What it fixes |
|---|---|---|
| settings | `scripts/production_pipeline.py:395` | `clash_cutoff = 0.4`. Stage 13 (`:1930-1942`) passes only `clash_cutoff`, `interface_cutoff`, batch size, workers, device and `analyses`, so `min_seq_sep = 3`, `max_num_neighbors = 128`, `exclude_disulfides = True` are the defaults of `analyze_pdb_files_pipelined` (`gpu/analyze.py:683-693`) |
| input | `production_pipeline.py:1908` | the staged **PDB** files (`*-model_v1.pdb`), not the mmCIF; PDB format, like the mmCIF, stores 3 decimals |
| parse | `gpu/parse.py:101-217` `_parse_atomarray` | canonical residues and aliases only; altloc blank, `.` or `A`; hydrogens dropped; residues in file order, a new one at each change of chain, residue number or insertion code; an atom is kept only if its name has a slot |
| slots | `gpu/protein.py:27-57` | `AA_ORDER_HEAVY` (14 slots, backbone at 0-3) and `AA_ALIASES` |
| radii | `gpu/batch.py:64-161` `create_batch` | 1.70 everywhere, N 1.55 at slot 0, O 1.52 at slot 3, side-chain N, O, S from `_SIDECHAIN_HETEROATOMS` |
| calls | `gpu/analyze.py:236-307` `analyze_batch` | the kernel twice: `selection="backbone"` with `exclude_disulfides=False`; `selection="heavy"` with `exclude_disulfides=True` |
| kernel | `gpu/clashes.py:480-612` `compute_clashes_from_batch` | the rules below |

Two other functions in `clashes.py`, `count_clashes` and `_compute_clashes_batch`
(`:120-333`), implement the same rules with a 6.8 Å search radius and radii assigned from the
atom name's first character. **Production does not call them.**

## 2. The definition, from the code

An **atom pair** clashes when

```
distance < (vdw_i + vdw_j) * (1.0 - clash_cutoff)        clash_cutoff = 0.4
```

strictly (`clashes.py:586, 592`). With the radii **C 1.70, N 1.55, O 1.52, S 1.80 Å** that is
1.82 Å for O–O up to 2.16 Å for S–S; C–C is 2.04 Å. Further:

- **Atoms.** Only atoms with a slot in `AA_ORDER_HEAVY` for their residue: the 4 backbone atoms
  and the residue's side-chain heavy atoms. **OXT has no slot and never takes part.** Aliased
  residues (MSE, SEC, ...) keep only their canonical residue's atoms, so a selenium is dropped.
- **Radii.** By slot (`batch.py`). For all 20 residues this gives every atom exactly the radius
  of its name's first character, which is how the module writes it.
- **Backbone** is slots 0-3: N, CA, C, O.
- **Sequence separation.** The residue index is the residue's position in file order,
  **running straight through both chains, chain A then chain B** (`parse.py:169-177`,
  `clashes.py:530`), and a pair needs `|i - j| >= 3` (`clashes.py:589-591`). So the handful of
  between-chain pairs where the last residues of chain A meet the first residues of chain B
  are excluded, as within-chain neighbours are.
- **Sulfur.** Heavy-atom count only: a pair of atoms whose radius is exactly 1.80, i.e. CYS SG
  and MET SD in any combination, within 2.5 Å inclusive, is not counted
  (`clashes.py:598-602`, `DISULFIDE_MAX = 2.5`). The S–S clash threshold is 2.16 Å, so **no
  S–S pair can ever count as a clash**, whatever the residues. The backbone count has no such
  step (`analyze.py:279`) and contains no sulfur anyway.
- **Each pair once.** The radius graph returns both directions of every edge; the kernel keeps
  the one whose first residue index is lower (`clashes.py:590`).

**AFDB's published counts can never include a sulfur-sulfur clash.** The sulfur rule is meant
to set disulfide bonds aside, but it identifies sulfur by radius and accepts any distance up to
2.5 Å, which is above the 2.16 Å S–S clash threshold, so every S–S pair that passes the clash
test is also excluded. `AF-0000000066040060` is the example: A214 CYS SG and A516 MET SD sit
**0.655 Å** apart, a severe overlap, and AFDB's `N_clash_heavyAtom` (1123) does not include it.
This affects the **heavy-atom count only, never the backbone count**, which has no sulfur atoms
and no sulfur step. The module reproduces this behaviour exactly in AFDB's two counts, because
they must match what AFDB published. The fix in the toolkit is tracked separately as
**AFPDBE-1726**. Our between-chain count (§3) **differs from AFDB's here on purpose.**

### 2.1 Questions the earlier version left open, answered from the code

| Question | Answer | Where |
|---|---|---|
| `<` or `<=`? | strict `<` for the clash; `<=` for the 2.5 Å sulfur exclusion | `clashes.py:592, 601` |
| Which sulfur pairs are excluded? | every S–S pair (SG–SG, SG–SD, SD–SD) within 2.5 Å, identified by radius, not only bonded cysteines | `clashes.py:598-602` |
| Elements other than C, N, O, S? | radius 1.70 (`default`); but no such atom survives the slot filter | `batch.py:64-70`, `protein.py` |
| Within-chain pairs? | counted; both counts are whole-model | `clashes.py:589-594` |
| Between-chain pairs near the junction? | excluded when fewer than 3 positions apart on the running index | `clashes.py:589-591` |

### 2.2 Not transcribed: the 128-neighbour cap (AFPDBE-1730)

The kernel finds candidate pairs with `radius_graph(coords, r=7.2, max_num_neighbors=128)`
(`clashes.py:555-563`; `r = 2 * 1.80 * 2`). Where an atom has more than 128 other atoms within
7.2 Å, some of its edges are not returned, and because each pair survives through only one of
its two directions, a lost direction can mean a lost clash. **AFDB's published counts undercount
densely packed models, chains collapsed onto each other above all, and on such models they are
lower bounds, not counts.** The module counts every pair and does not emulate the cap. The
toolkit side is tracked as **AFPDBE-1730**.

**Observed and reproduced (2026-12-21/22).** The cohort rerun found 7 heavily overlapping
homodimers whose backbone count under this module exceeds AFDB's published value. Applying the
CUDA rule below to this module's uncapped pairs, with a cap of 128, **reproduces every published
count exactly: all 7 backbone values and all 7 heavy-atom values (14 of 14).** A cap of 129 (the
1.6.3 release's effective cap, below) misses 6 of the 7 backbone values.

| Model | Residues | Backbone, ours (whole model) | Backbone, AFDB | Cap 128 | Cap 129 | Between-chain backbone (ours) | Heavy, ours | Heavy, AFDB | Heavy, cap 128 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AF-0000000067294173 | 2,950 | 1,503,351 | 63,122 | **63,122** | 63,604 | 726,089 | 3,373,533 | 85,840 | **85,840** |
| AF-0000000066684819 | 2,300 | 808,406 | 39,175 | **39,175** | 39,567 | 394,629 | 1,968,947 | 68,789 | **68,789** |
| AF-0000000082837467 | 2,372 | 226,316 | 27,032 | **27,032** | 27,262 | 99,583 | 594,787 | 48,932 | **48,932** |
| AF-0000000086089928 | 2,220 | 5,297 | 5,114 | **5,114** | 5,123 | 480 | 19,664 | 16,347 | **16,347** |
| AF-0000000071178536 | 2,990 | 4,903 | 4,894 | **4,894** | 4,895 | 1,072 | 18,708 | 17,615 | **17,615** |
| AF-0000000077913196 | 2,246 | 2,763 | 2,373 | **2,373** | 2,384 | 432 | 8,783 | 6,219 | **6,219** |
| AF-0000000069151816 | 2,232 | 2,562 | 2,556 | **2,556** | **2,556** | 2,001 | 9,888 | 9,745 | **9,745** |

"Ours" values are `count_clashes()`; "Cap" columns are `tools/clash_cap_check.py`; AFDB values are
read from each model's mmCIF. Files: `local-data/notebook_bundle/homodimers/<model>/` (local only,
never committed).

**Cause: `torch_cluster` keeps the first neighbours it finds, not the nearest.** Read from the source
of `rusty1s/pytorch_cluster` (checked, not inferred), at the current HEAD `e9a855c` and at the last
release tag, **1.6.3 (2023-10-11)**:

| Path | Code | Which neighbours it keeps |
|---|---|---|
| CUDA, the production device (`production_pipeline.py`, `clash_device = "cuda"`) | `csrc/cuda/radius_cuda.cu`, `radius_kernel` | for each query atom, scans candidates **in atom-index order** and stops at `if (count >= max_num_neighbors) break;`, keeping those with `dist² < r²` (strict). Same loop in 1.6.3 and HEAD |
| torch_cluster CPU | `csrc/cpu/radius_cpu.cpp` | nanoflann `radiusSearch` with `params.sorted = false`: the first in **KD-tree traversal order**, so **not nearest-first either**. Same in 1.6.3 and HEAD |
| the kit's own fallback, used only when torch_cluster cannot load | `clashes.py:46-90`, `_radius_graph_pytorch` | sorts by distance and keeps the **nearest** 128 |

The Python wrapper's docstring says only that surplus neighbours are "picked randomly"; the kernels
above are what actually happens.

**Version detail.**

- Commit **`d16c692`** (2024-09-09, "Fix the number of neighbors bug in `radius_graph`") moved the
  self-exclusion into the kernel (`ignore_same_index`), so a query keeps 128 real neighbours.
  **No release tag contains it**: the newest tag, 1.6.3, predates it.
- In **1.6.3**, `radius_graph` asks the kernel for `max_num_neighbors + 1` = **129 including the
  atom itself** and removes the self edge afterwards. For a counted pair `(a, b)`, `b` itself is
  scanned after `a`, so all 129 slots are open to earlier atoms: the effective cap is 129.
- **Which build production ran is not recorded.** The kit pins no version; its README installs
  prebuilt wheels from `data.pyg.org`. The data decide it: **128 reproduces all 14 published values
  and 129 does not**, so production ran a kernel with the `d16c692` behaviour, whatever its version
  string said.

**Which clashes the CUDA path loses.** Both kernels return `[query, neighbour]`;
`radius_graph(..., flow="source_to_target")` turns that into `[neighbour, query]`
(`torch_cluster/radius.py:139-146`), so in the kit **`src` is the neighbour and `dst` the query**,
and an edge is kept only when `res(src) < res(dst)` (`clashes.py:590`). For a clash pair `(a, b)`
with `res(a) < res(b)` the only edge that can count is "a as a neighbour of query b", so on the CUDA
path the pair is counted **if and only if fewer than 128 atoms with a lower index than `a` lie
within 7.2 Å of `b`**. Atoms are indexed residue by residue through both chains (then by slot), so
the lost pairs are those whose query sits in a dense region with many earlier atoms around it.

**Why the 23 validation models lost nothing.** The same rule predicts **0 lost pairs on all 23,
backbone and heavy**, including `AF-0000000065809625` with 3,190 heavy atoms over the cap: an atom
there has at most 195 neighbours in all, and far fewer of them come before its clash partner. That
matches the 46 of 46 exact values. An earlier version of this section credited a nearest-first
search for the absence of losses; that was not the reason.

**What a count like 1.5 million means.** No search keeping 128 neighbours, nearest-first or not, can
count more than 128 clashes per query atom. `AF-0000000067294173` has 2,950 residues, 11,800
backbone atoms and 1,503,351 backbone clash pairs: about **255 clash partners per backbone atom**
(each pair has two). A real structure, or two merely interpenetrating chains, gives a handful; these
chains are collapsed onto each other. In that regime any capped search loses pairs, and on the CUDA
path the published value keeps about 4% of them (63,122 of 1,503,351).

**`tools/clash_cap_check.py`** (`specs/homodimer_diagnostic/tools/`) applies the CUDA rule to this
module's uncapped pairs and prints the count each cap leaves (`--cap`, default 128 and 129;
`--heavy` adds the heavy-atom count). It is validation code, not part of the module, which still
counts every pair.

## 3. This project's between-chain count (ours, not AFDB's)

AFDB's counts are whole-model, and on released dimers almost all of their clashes are within one
chain, so they cannot say whether two chains overlap. `ClashCounts.n_backbone_interchain` and
`n_heavy_interchain` are therefore **this project's own definition**: every pair of atoms in
different chains that passes the distance rule, **with no sequence-separation filter**, using
the same atoms and radii as AFDB's counts. The notebook labels it as its own.

**Sulfur, deliberately unlike AFDB.** A pair is set aside only when it is chemically a
disulfide: **both atoms cysteine SG, 1.8 to 2.5 Å apart inclusive** (`INTERCHAIN_DISULFIDE_RANGE`;
an S–S bond is about 2.04 Å). Two SG atoms closer than 1.8 Å overlap rather than bond and are
counted; SG–SD and SD–SD pairs are never bonds and are counted under the plain distance rule.
The number set aside is reported next to the count (`n_disulfides_excluded`), so a reader can see
when a disulfide was not counted as overlap. The backbone part is unaffected: it has no sulfur.

So the between-chain count differs from "AFDB's count restricted to between-chain pairs" in two
places, both reported: pairs at the chain junction (`n_*_junction`), and sulfur pairs AFDB's rule
excludes and ours counts. On the 23 validation models both are zero: no model has a between-chain
sulfur pair inside the clash threshold, and none has a between-chain disulfide. In particular the
SG–SD overlap in `AF-0000000066040060` is **within chain A**, so it does not appear in the
between-chain count either; within-chain counts follow AFDB's rules.

## 4. Validation

Computed with `count_clashes()` from the module. Published values are AFDB's own, read from each
mmCIF's `_ma_qa_metric_global`; for released dimers they equal the search API's
`complexPredictionAccuracy_N_clash_*`. "FTP" rows are below AFDB's release thresholds and were
fetched with `python -m insightfold.dimer_pipeline fetch <id> <dir> --tar <tar>`. The density
columns count, for the heavy-atom selection, atoms with more than 128 neighbours within 6.8 Å
and within 7.2 Å (the radius production uses), and the AFDB clash pairs that touch such an atom,
the only pairs the cap could remove. **For the backbone selection no atom in any model has more
than 128 neighbours (maximum 124)**, so those columns are omitted.

| Model | Set | Kind | Published bb | Computed bb | Published heavy | Computed heavy | Between bb (ours) | Between heavy (ours) | Heavy atoms >128 @6.8 | @7.2 | Clash pairs touching them |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AF-0000000065772787 | fit | homo | 4 | 4 | 20 | 20 | 0 | 0 | 0 | 0 | 0 |
| AF-0000000065889468 (FX-001) | fit | homo | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 |
| AF-0000000065895426 | fit | homo | 0 | 0 | 6 | 6 | 0 | 0 | 0 | 0 | 0 |
| AF-0000000065912499 | fit | homo | 3 | 3 | 12 | 12 | 0 | 0 | 0 | 0 | 0 |
| AF-0000000066252634 | fit | homo | 8 | 8 | 88 | 88 | 0 | 0 | 0 | 0 | 0 |
| AF-0000000066280185 | fit | homo | 10 | 10 | 29 | 29 | 10 | 29 | 0 | 0 | 0 |
| AF-0000000204760449 | fit | hetero | 10 | 10 | 19 | 19 | 0 | 4 | 0 | 0 | 0 |
| AF-0000000210839694 | fit | hetero | 8 | 8 | 30 | 30 | 0 | 3 | 0 | 0 | 0 |
| AF-0000000211157965 (FX-009) | fit | hetero | 9 | 9 | 62 | 62 | 1 | 18 | 0 | 0 | 0 |
| AF-0000000066040060 | held out | homo | 162 | 162 | 1123 | 1123 | 0 | 1 | 31 | 274 | 275 |
| AF-0000000066638351 | held out | homo | 388 | 388 | 851 | 851 | 0 | 0 | 0 | 10 | 16 |
| AF-0000000070176159 | held out | homo | 373 | 373 | 1585 | 1585 | 5 | 50 | 282 | 940 | 936 |
| AF-0000000204466612 | held out | hetero | 167 | 167 | 545 | 545 | 0 | 5 | 48 | 132 | 235 |
| AF-0000000205111076 | held out | hetero | 39 | 39 | 249 | 249 | 0 | 4 | 0 | 0 | 0 |
| AF-0000000210410419 | held out | hetero | 425 | 425 | 762 | 762 | 0 | 1 | 0 | 2 | 5 |
| AF-0000000210452015 | held out | hetero | 399 | 399 | 1286 | 1286 | 0 | 0 | 87 | 293 | 248 |
| AF-0000000211018007 | held out | hetero | 145 | 145 | 302 | 302 | 0 | 3 | 6 | 62 | 91 |
| AF-0000000211047168 | held out | hetero | 241 | 241 | 755 | 755 | 0 | 5 | 27 | 99 | 204 |
| AF-0000000212295307 | held out | homo | 45 | 45 | 175 | 175 | 0 | 10 | 0 | 0 | 0 |
| AF-0000000065760001 | FTP | homo | 97 | 97 | 561 | 561 | 88 | 402 | 32 | 150 | 175 |
| AF-0000000065760035 | FTP | homo | 295 | 295 | 1457 | 1457 | 103 | 369 | 62 | 244 | 312 |
| AF-0000000065760002 | FTP | homo | 77 | 77 | 190 | 190 | 77 | 162 | 0 | 0 | 0 |
| AF-0000000065809625 | FTP | homo | 851 | 851 | 3537 | 3537 | 851 | 3533 | 1624 | 3190 | 2840 |

("fit" and "held out" refer to the earlier empirical search, §5. The transcription involved no
fitting, so every row is a test of it.)

**46 of 46 published values reproduced exactly.** Junction pairs (§3): 0 on every model.

- **The earlier one-off miss is resolved, and its earlier explanation was wrong.**
  `AF-0000000066040060` heavy was 1124 against 1123 under the empirical rule, which excluded
  only CYS SG–SG pairs; the explanation given was coordinate rounding at a pair 0.0001 Å inside
  its threshold. The real cause is A214 CYS SG to A516 MET SD at **0.655 Å**, a severe overlap
  that the kit's sulfur rule (any two sulfurs within 2.5 Å) silently excludes. Under the
  kit's rules the count is 1123, as published.
- **The neighbour cap removed nothing on these 23 models.** 11 of 23 have heavy atoms over the
  cap at 7.2 Å, the most overlapping (`AF-0000000065809625`) 3,190 of them with 2,840 clash pairs
  touching them, and every published heavy-atom count still equals the uncapped count. The CUDA
  rule in §2.2 predicts exactly this: 0 lost pairs on every model. The undercount is **observed and
  reproduced** elsewhere: on 7 heavily overlapping homodimers from the cohort rerun the same rule
  gives all 14 published values exactly (§2.2, AFPDBE-1730); published counts on heavily
  overlapping models are lower bounds.
- **The narrower between-chain sulfur rule (§3)** changes no count in this table: none of the 23
  models has a between-chain sulfur pair inside the clash threshold (0 SG–SG disulfides set
  aside, 0 sulfur overlaps), so the "Between" columns are identical under either rule.
- **Between-chain counts** separate the groups `threshold-reference.md` §9 relies on: released
  dimers with up to 425 whole-model backbone clashes have 0 to 10 between the chains; the four
  unreleased ones have 77 to 851.
- `AF-0000000065760006` (published 0 / 34) could not be fetched: the FTP host refused the
  connection on two attempts.
- **Run time** is under 2 s per model on a laptop, numpy only.

## 5. Supporting evidence: the empirical search that preceded the transcription

Before the kit was identified, the definition was recovered from published values alone, because
no AFDB document states it: the FTP `README.txt` says only "Number of backbone atom clashes in
the complex" / "Number of heavy-atom clashes in the complex"; the preprint (bioRxiv
10.64898/2026.03.27.714458v2, and Research Square rs-9890026 v1) names the tool
(`torch_cluster.radius_graph`) and no cutoff; the mmCIF's `_ma_qa_metric` has no description.

A grid search over atom sets, within-chain exclusions, counting units and thresholds (uniform
1.0–3.2 Å; `r_a + r_b - t`; `s * (r_a + r_b)`) on the 9 "fit" dimers found exactly one rule
matching all 18 values: `s = 0.6`, residues at least 3 apart, atom pairs, which is the kit's
`1 - clash_cutoff = 0.6` and `min_seq_sep = 3`. Its neighbours `s = 0.595` and `0.605` missed 4
and 7 of the 18. Applied unchanged to the 14 held-out models, it then needed one addition (a
cysteine disulfide exclusion) and left the one miss above. The search therefore found the kit's
rule independently; it differed from the kit in three details, now settled by the code: the kit
excludes **every** sulfur pair within 2.5 Å, not only CYS SG–SG; it drops OXT; and its sequence
separation runs through both chains rather than applying within a chain only.
