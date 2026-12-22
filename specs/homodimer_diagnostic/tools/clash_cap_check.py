"""
Usage: python specs/homodimer_diagnostic/tools/clash_cap_check.py [--cap N ...] [--heavy] <model dir> ...
(each directory holds model.cif, as `python -m insightfold.dimer_pipeline fetch` writes it)

Predict, per model, the clash counts AFDB published, by applying the neighbour cap of
torch_cluster's CUDA radius_graph to this module's uncapped pairs (clash-reference.md
section 2.2). Validation analysis only, not module code.

The CUDA kernel keeps, for each query atom, the first neighbours it finds scanning atoms
in index order (radius 7.2 A, strict). The kit orients edges src = neighbour,
dst = query and keeps an edge only when res(src) < res(dst). So a clash pair (a, b)
with res(a) < res(b) is counted iff fewer than CAP atoms with index below a's lie
within 7.2 A of b (b excluded). CAP is 128 in torch_cluster HEAD (self excluded in the
kernel) and effectively 129 in release 1.6.3, which requests max_num_neighbors + 1
including self and drops the self edge afterwards; for a counted pair, b's self is
scanned after a, so all 129 slots are open to earlier atoms.

Atom order is the kit's: residue index running through both chains, then the
AA_ORDER_HEAVY slot. The backbone count uses backbone atoms only, as the kit's
backbone call does.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
from insightfold import complex_interface_utils as ciu  # noqa: E402

RADIUS = 7.2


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


def counts_under_caps(xyz, res, names, heavy, caps):
    """Uncapped AFDB-rule clash count, and the count each cap would leave."""
    n = len(xyz)
    radius = np.array([ciu.CLASH_VDW_RADII.get(nm[0], 1.7) for nm in names], dtype=np.float32)
    i, j, d = ciu._close_atom_pairs(xyz, RADIUS)
    d = d.astype(np.float32)
    keep = d < np.float32(RADIUS)
    i, j, d = i[keep], j[keep], d[keep]
    clash = (d < (radius[i] + radius[j]) * np.float32(0.6)) & (np.abs(res[i] - res[j]) >= 3)
    if heavy:
        s = radius == np.float32(1.8)
        clash &= ~(s[i] & s[j] & (d <= np.float32(2.5)))
    a = np.where(res[i] < res[j], i, j)[clash]          # earlier residue
    b = np.where(res[i] < res[j], j, i)[clash]          # the query
    # Directed neighbour lists keyed query * n + neighbour, sorted.
    keys = np.sort(np.concatenate([i.astype(np.int64) * n + j, j.astype(np.int64) * n + i]))
    first = np.searchsorted(keys, b.astype(np.int64) * n)            # start of b's list
    before = np.searchsorted(keys, b.astype(np.int64) * n + a) - first   # neighbours of b with index < a
    return int(clash.sum()), {cap: int((before < cap).sum()) for cap in caps}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("dirs", nargs="+", type=Path)
    parser.add_argument("--cap", type=int, action="append", help="neighbour cap(s); default 128 and 129")
    parser.add_argument("--heavy", action="store_true", help="also the heavy-atom count (slow on dense models)")
    args = parser.parse_args()
    caps = args.cap or [128, 129]
    for d in args.dirs:
        if not (d / "model.cif").exists():
            continue
        text = (d / "model.cif").read_text()
        pub = ciu.parse_global_qa_metrics(text)
        xyz, res, names = flatten(ciu.parse_heavy_atoms(text))
        bb = np.isin(names, ciu.CLASH_BACKBONE_ATOMS)
        selections = [("backbone", bb, False, "N_clash_backbone")]
        if args.heavy:
            selections.append(("heavy", np.ones(len(names), bool), True, "N_clash_heavyAtom"))
        for label, sel, heavy, field in selections:
            total, capped = counts_under_caps(xyz[sel], res[sel], names[sel], heavy, caps)
            published = pub.get(field)
            shown = "  ".join(f"cap {c}: {v}" + (" (= published)" if published is not None and v == int(published) else "")
                              for c, v in capped.items())
            print(f"{d.name}  {label}: uncapped {total}  published {None if published is None else int(published)}  {shown}",
                  flush=True)


if __name__ == "__main__":
    main()
