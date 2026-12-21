"""
Usage: python specs/homodimer_diagnostic/tools/clash_cap_check.py <model dir> ...
(each directory holds model.cif, as `python -m insightfold.dimer_pipeline fetch` writes it)

Predict, per model, how many AFDB clash pairs torch_cluster's CUDA radius_graph
(first max_num_neighbors=128 neighbours in atom-index order, radius 7.2 A, strict)
would drop, given the kit's edge orientation
(see clash-reference.md section 2.2) (src = neighbour, dst = query; an edge is
kept only when res(src) < res(dst)). Validation analysis only, not module code.

A clash pair (a, b) with res(a) < res(b) survives iff fewer than 128 atoms with index
below a's lie strictly within 7.2 A of b (b excluded). Atom order is the kit's: residue
index (running through both chains), then AA_ORDER_HEAVY slot.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from insightfold import complex_interface_utils as ciu  # noqa: E402

CAP, R = 128, 7.2


def flatten(atoms):
    order = list(atoms)
    offsets = np.cumsum([0] + [atoms[c].n_residues for c in order])
    res = np.concatenate([atoms[c].res_index + offsets[k] for k, c in enumerate(order)])
    names = np.concatenate([atoms[c].atom_names for c in order])
    resn = np.concatenate([atoms[c].res_names for c in order])
    xyz = np.vstack([atoms[c].coords for c in order]).astype(np.float32)
    slot = np.array([ciu.CLASH_RESIDUE_ATOMS[r].index(n) for r, n in zip(resn, names)])
    key = np.lexsort((slot, res))          # kit order: residue, then slot
    return xyz[key], res[key], names[key]


def predicted_loss(xyz, res, names, heavy):
    radius = np.array([ciu.CLASH_VDW_RADII.get(n[0], 1.7) for n in names], dtype=np.float32)
    i, j, d = ciu._close_atom_pairs(xyz, R)
    d = d.astype(np.float32)
    within = d < np.float32(R)
    i, j, d = i[within], j[within], d[within]
    # neighbour lists (symmetric), sorted by index, for counting "below a"
    src = np.concatenate([i, j]); dst = np.concatenate([j, i])
    order = np.lexsort((src, dst))
    src, dst = src[order], dst[order]
    starts = np.searchsorted(dst, np.arange(len(xyz)))
    ends = np.searchsorted(dst, np.arange(len(xyz)), side="right")
    clash = (d < (radius[i] + radius[j]) * np.float32(0.6)) & (np.abs(res[i] - res[j]) >= 3)
    if heavy:
        s = radius == np.float32(1.8)
        clash &= ~(s[i] & s[j] & (d <= np.float32(2.5)))
    a = np.where(res[i] < res[j], i, j)[clash]    # lower residue index
    b = np.where(res[i] < res[j], j, i)[clash]    # the query
    lost = 0
    for aa, bb in zip(a, b):
        neigh = src[starts[bb]:ends[bb]]
        if np.searchsorted(neigh, aa) >= CAP:     # neighbours of b with index < a
            lost += 1
    return int(clash.sum()), lost


for d in map(Path, sys.argv[1:]):
    if not (d / "model.cif").exists():
        continue
    text = (d / "model.cif").read_text()
    pub = ciu.parse_global_qa_metrics(text)
    xyz, res, names = flatten(ciu.parse_heavy_atoms(text))
    bb = np.isin(names, ciu.CLASH_BACKBONE_ATOMS)
    nb, lb = predicted_loss(xyz[bb], res[bb], names[bb], heavy=False)
    nh, lh = predicted_loss(xyz, res, names, heavy=True)
    print(f"{d.name}  backbone {nb} (published {int(pub['N_clash_backbone'])}) predicted CUDA loss {lb}"
          f"  | heavy {nh} (published {int(pub['N_clash_heavyAtom'])}) predicted CUDA loss {lh}")
