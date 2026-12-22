"""
Dimer diagnostic pipeline: the Complex Confidence Metric Diagnostic notebook as
file-in / file-out steps, plus comparison against an experimental structure.

Each step is one function and one CLI subcommand. A step reads standard files
(an AFDB mmCIF, an AFDB PAE JSON, a PDB mmCIF) and writes one flat JSON file.
No step imports another step's output object, so any step runs on its own from
the files alone. The whole chain for one dimer lives in one directory:

    <run>/<model_id>/
        model.cif  pae.json  source.json      fetch
        verify.json                           verify
        interface.json                        interface
        scores.json                           scores
        diagnosis.json  report.txt            diagnose
        figures/*.png                         views
        reference.cif  reference.json         reference
        accuracy.json                         accuracy
        record.json                           collate

Scoring is not reimplemented here. It calls `complex_interface_utils`, which is
the validated transcription of `ipsae.py`. This module is a separate consumer
with its own dependency rules: `zstandard` (FTP models), `gemmi`, `DockQ` and
`biopython` (experimental comparison) are imported lazily, inside the step that
needs them, so the prediction-only steps need only numpy and requests.

Every number in every step file, in `record.json` and in `cohort.tsv` is stored
at full precision: downstream code compares them with band cutoffs, and rounding
once moved values across them. Only the summary the command line prints is
rounded, for reading.

Run `python -m insightfold.dimer_pipeline --help`.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCHEMA_VERSION = 1

AFDB_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{model_id}"
FTP_BASE_URL = "https://ftp.ebi.ac.uk/pub/databases/alphafold/collaborations/nvda"
FTP_TAR_URL = FTP_BASE_URL + "/{kind}/{tar}.tar"
FTP_METADATA_URL = FTP_BASE_URL + "/{kind_singular}_metadata.csv"
PDBE_CIF_URL = "https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb_id}_updated.cif"
RCSB_CIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"

IPSAE_CUTOFF = 0.6        # AFDB release rule, preprint v2
PDOCKQ2_CUTOFF = 0.23     # AFDB release rule, preprint v2
REFERENCE_CONTACT_CUTOFF = 8.0   # CB-CB, the notebook's interface definition
MIN_IDENTITY = 0.5        # a native chain "is" a modelled chain above this
MIN_ALIGNED = 20
LDDT_RADIUS = 15.0
LDDT_THRESHOLDS = (0.5, 1.0, 2.0, 4.0)
TIMEOUT = 120
STREAM_LIMIT = 1 << 30   # largest FTP tar that may be read front to back

STEP_FILES = {
    "fetch": "source.json",
    "verify": "verify.json",
    "interface": "interface.json",
    "scores": "scores.json",
    "diagnose": "diagnosis.json",
    "reference": "reference.json",
    "accuracy": "accuracy.json",
}


# -- small shared helpers ----------------------------------------------------

def _ciu():
    """Import the scoring module with a headless matplotlib backend."""
    import matplotlib

    matplotlib.use("Agg")
    from insightfold import complex_interface_utils as ciu

    return ciu


def _write_json(path: Path, payload: Dict[str, Any]) -> Dict[str, Any]:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=1, default=_jsonable) + "\n")
    return payload


def _read_json(path: Path) -> Optional[Dict[str, Any]]:
    return json.loads(path.read_text()) if path.exists() else None


def _jsonable(value: Any) -> Any:
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    return str(value)


def _num(value: Any) -> Optional[float]:
    """
    A number for a step JSON, at **full precision**: a Python float, or `None` for
    a missing or NaN value. Nothing stored is ever rounded, because a stored
    value is compared against band cutoffs downstream, and rounding moved values
    across them (0.229999 stored as 0.23 turned pDockQ green). Round only when
    printing for a person (`_display`).

    A value just under a cutoff stays under it after a round trip through a
    step JSON:

    >>> import tempfile
    >>> path = Path(tempfile.mkdtemp()) / "scores.json"
    >>> value = _num(np.float64(0.2299999))
    >>> _ = _write_json(path, _envelope("scores", "AF-test", scores={"pdockq2": value}))
    >>> stored = _read_json(path)["scores"]["pdockq2"]
    >>> stored, stored < PDOCKQ2_CUTOFF, quadrant(0.61, stored)
    (0.2299999, True, 'ipsae_only')
    >>> _num(np.float32(0.1)) == float(np.float32(0.1)), _num(float("nan")), _num(None)
    (True, None, None)
    """
    if value is None:
        return None
    value = float(value)
    return None if np.isnan(value) else value


def _display(value: Any, digits: int = 4) -> Any:
    """Round floats for a person reading the command line's summary, recursively.
    Files are never written through this."""
    if isinstance(value, float):
        return round(value, digits)
    if isinstance(value, dict):
        return {k: _display(v, digits) for k, v in value.items()}
    if isinstance(value, list):
        return [_display(v, digits) for v in value]
    return value


def _envelope(step: str, model_id: str, **data: Any) -> Dict[str, Any]:
    return {"step": step, "schema": SCHEMA_VERSION, "model_id": model_id, "status": "ok", **data}


def _ranges(residue_ids: Sequence[int]) -> str:
    """`[3, 4, 5, 9]` to `'3-5,9'`."""
    ids = sorted(int(i) for i in residue_ids)
    if not ids:
        return ""
    out, start, prev = [], ids[0], ids[0]
    for i in ids[1:]:
        if i != prev + 1:
            out.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = i
        prev = i
    out.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ",".join(out)


def quadrant(ipsae: float, pdockq2: float) -> str:
    """Name the quadrant of the AFDB joint rule a dimer falls in."""
    a, b = ipsae >= IPSAE_CUTOFF, pdockq2 >= PDOCKQ2_CUTOFF
    if a and b:
        return "both_pass"
    if a:
        return "ipsae_only"
    if b:
        return "pdockq2_only"
    return "both_fail"


def model_paths(directory: Path) -> Tuple[Path, Path]:
    return directory / "model.cif", directory / "pae.json"


# -- step 1: fetch -----------------------------------------------------------

def _session():
    import requests

    session = requests.Session()
    session.headers["User-Agent"] = "insightfold-dimer-pipeline"
    return session


def _request(session, method: str, url: str, **kwargs):
    """GET or HEAD with retries on dropped connections and 5xx answers."""
    for attempt in range(5):
        try:
            response = session.request(method, url, timeout=TIMEOUT, **kwargs)
            if response.status_code < 500:
                return response
        except Exception:
            if attempt == 4:
                raise
        time.sleep(2 * (attempt + 1))
    return response


def _range(session, url: str, start: int, length: int) -> bytes:
    for attempt in range(4):
        try:
            response = session.get(url, headers={"Range": f"bytes={start}-{start + length - 1}"},
                                   timeout=TIMEOUT)
            response.raise_for_status()
            return response.content
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("unreachable")


def _tar_header(block: bytes) -> Tuple[str, int, str]:
    name = block[0:100].rstrip(b"\0").decode("utf8", "replace")
    size = int(block[124:136].rstrip(b"\0 ") or b"0", 8)
    return name, size, chr(block[156])


def _tar_resync(read: Callable[[int, int], bytes], offset: int, total: int):
    """Find the next regular-file header at or after `offset` in a tar read through `read`."""
    offset -= offset % 512
    while offset < total:
        length = min(8 << 20, total - offset)
        data = read(offset, length)
        for i in range(0, len(data) - 511, 512):
            if data[i + 257:i + 262] == b"ustar" and data[i + 156:i + 157] == b"0":
                return offset + i, _tar_header(data[i:i + 512])
        offset += length - 512
    return None, None


def _model_key(name: str) -> Optional[int]:
    match = re.search(r"AF-(\d+)", os.path.basename(name))
    return int(match.group(1)) if match else None


def _search_sorted_tar(read: Callable[[int, int], bytes], total: int, model_id: str,
                       directory: Path) -> Dict[str, str]:
    """
    Pull one model's mmCIF and PAE out of a tar whose members are sorted by model ID.

    The NVIDIA tars are uncompressed containers of individually zstd-compressed
    members. Sorting allows a binary search over byte offsets, so only a few
    hundred kilobytes of an 8 GB tar are read. `read(offset, length)` returns
    bytes, from a local file or over HTTP. Returns `{target: member}` for what
    was found, possibly incomplete when the tar is not sorted.
    """
    import zstandard

    key = int(model_id.split("-")[1])
    low, high, start = 0, total, 0
    while high - low > (48 << 20):
        middle = (low + high) // 2
        offset, header = _tar_resync(read, middle, total)
        this = _model_key(header[0]) if header else None
        if offset is None or offset >= high or this is None:
            high = middle
            continue
        if this < key:
            low = start = offset
        else:
            high = middle
    offset, found = start, {}
    while offset < total:
        block = read(offset, 512)
        if len(block) < 512 or block[257:262] != b"ustar":
            break
        name, size, kind_flag = _tar_header(block)
        if kind_flag == "0":
            this = _model_key(name)
            if this is not None and this > key:
                break
            if this == key and (name.endswith(".cif.zst") or name.endswith(".json.zst")):
                raw = read(offset + 512, size)
                data = zstandard.ZstdDecompressor().decompress(raw, max_output_size=1 << 31)
                target = "model.cif" if name.endswith(".cif.zst") else "pae.json"
                (directory / target).write_bytes(data)
                found[target] = os.path.basename(name)[:-4]
        offset += 512 + ((size + 511) // 512) * 512
    return found


def _scan_tar(fileobj, model_id: str, directory: Path) -> Dict[str, str]:
    """Read a tar front to back, keeping only one model's mmCIF and PAE."""
    import tarfile

    import zstandard

    found: Dict[str, str] = {}
    with tarfile.open(fileobj=fileobj, mode="r|") as archive:
        for member in archive:
            name = os.path.basename(member.name)
            if not name.startswith(model_id) or not name.endswith((".cif.zst", ".json.zst")):
                continue
            raw = archive.extractfile(member).read()
            data = zstandard.ZstdDecompressor().decompress(raw, max_output_size=1 << 31)
            target = "model.cif" if name.endswith(".cif.zst") else "pae.json"
            (directory / target).write_bytes(data)
            found[target] = name[:-4]
            if len(found) == 2:
                break
    return found


def fetch_from_local_tar(model_id: str, tar_path: Path, directory: Path) -> Dict[str, Any]:
    """
    Pull one model's mmCIF and PAE out of a tar on a local or mounted filesystem.

    Use this where the FTP area is mounted (on EBI's codon cluster, the data-mover
    nodes see /nfs/ftp/public/databases/alphafold/collaborations/nvda/). Sorted
    homodimer tars are binary-searched with seeks; heterodimer tars, which are
    not sorted, are scanned front to back, which is quick on a local disk.
    """
    tar_path = Path(tar_path)
    if not tar_path.is_file():
        raise FileNotFoundError(f"tar not found: {tar_path}")
    total = tar_path.stat().st_size
    with tar_path.open("rb") as handle:
        def read(offset: int, length: int) -> bytes:
            handle.seek(offset)
            return handle.read(length)

        found, method = _search_sorted_tar(read, total, model_id, directory), "binary_search"
        if set(found) != {"model.cif", "pae.json"}:
            handle.seek(0)
            found, method = _scan_tar(handle, model_id, directory), "scan"
    if set(found) != {"model.cif", "pae.json"}:
        raise FileNotFoundError(f"{model_id} not found in {tar_path} (got {sorted(found)})")
    return {"source": "local_tar", "tar_path": str(tar_path), "members": found, "ftp_method": method}


def fetch_from_ftp(model_id: str, tar: str, kind: str, directory: Path) -> Dict[str, Any]:
    """
    Pull one model's mmCIF and PAE out of an FTP tar without downloading the tar.

    The tars are about 8 GB each, uncompressed containers of individually
    zstd-compressed members, sorted by model ID. That ordering allows a binary
    search with HTTP range requests: about 100 small requests per model.
    """
    session = _session()
    url = FTP_TAR_URL.format(kind=kind, tar=tar.replace(".tar", ""))
    total = int(_request(session, "HEAD", url).headers["Content-Length"])
    found = _search_sorted_tar(lambda offset, length: _range(session, url, offset, length),
                               total, model_id, directory)
    method = "binary_search"
    if set(found) != {"model.cif", "pae.json"} and total <= STREAM_LIMIT:
        # Heterodimer tars are smaller (about 0.5 GB) and not sorted by ID, so
        # the search misses. Read the tar as a stream and stop at the model.
        # Never done for the 8 GB homodimer tars.
        found, method = _fetch_by_stream(session, url, model_id, directory), "stream"
    if set(found) != {"model.cif", "pae.json"}:
        raise FileNotFoundError(f"{model_id} not found in {url} (got {sorted(found)})")
    return {"source": "ftp", "tar": tar, "kind": kind, "url": url, "members": found, "ftp_method": method}


def _fetch_by_stream(session, url: str, model_id: str, directory: Path) -> Dict[str, str]:
    """Read a remote tar front to back, keeping only one model's mmCIF and PAE."""
    with session.get(url, stream=True, timeout=TIMEOUT) as response:
        response.raise_for_status()
        return _scan_tar(response.raw, model_id, directory)


def fetch_from_api(model_id: str, directory: Path) -> Optional[Dict[str, Any]]:
    """Download from the AFDB API. Returns `None` if AFDB does not serve the model."""
    session = _session()
    response = _request(session, "GET", AFDB_API_URL.format(model_id=model_id))
    if response.status_code in (400, 404):
        return None
    response.raise_for_status()
    entry = response.json()[0]
    for key, target in (("cifUrl", "model.cif"), ("paeDocUrl", "pae.json")):
        document = _request(session, "GET", entry[key])
        document.raise_for_status()
        (directory / target).write_bytes(document.content)
    return {"source": "afdb_api", "cif_url": entry["cifUrl"], "pae_url": entry["paeDocUrl"]}


def step_fetch(model_id: str, directory: Path, tar: Optional[str] = None,
               kind: str = "homodimers", tar_path: Optional[Path] = None) -> Dict[str, Any]:
    """
    Get `model.cif` and `pae.json` for one model.

    With `tar_path` (a tar on a local or mounted filesystem) the files are read
    from it and nothing goes over the network. Otherwise: AFDB API first, then
    the FTP tar named by `tar` over HTTP.
    """
    directory.mkdir(parents=True, exist_ok=True)
    info = fetch_from_local_tar(model_id, Path(tar_path), directory) if tar_path else \
        fetch_from_api(model_id, directory)
    if info is None:
        if not tar:
            raise FileNotFoundError(
                f"{model_id} is not served by the AFDB API (below the release thresholds). "
                "Give its FTP tar with --tar; `locate` finds it in the metadata table.")
        info = fetch_from_ftp(model_id, tar, kind, directory)
    cif, pae = model_paths(directory)
    return _write_json(directory / "source.json",
                       _envelope("fetch", model_id,
                                 released_in_afdb=True if info["source"] == "afdb_api" else None,
                                 cif_bytes=cif.stat().st_size, pae_bytes=pae.stat().st_size, **info))


def locate(model_ids: Sequence[str], kind: str = "homodimers", workers: int = 16) -> Dict[str, Dict[str, str]]:
    """
    Find metadata rows (and so the FTP tar) for model IDs in the remote CSV.

    The table is several GB and unsorted, so it is scanned once in parallel
    64 MB range requests rather than downloaded.
    """
    import concurrent.futures as futures

    session = _session()
    url = FTP_METADATA_URL.format(kind_singular=kind.rstrip("s"))
    total = int(session.head(url, timeout=TIMEOUT).headers["Content-Length"])
    header = _range(session, url, 0, 4096).split(b"\n")[0].decode().strip().split(",")
    wanted = {m.encode() for m in model_ids}
    chunk, overlap = 64 << 20, 16384

    def scan(start: int) -> List[bytes]:
        data = _range(_session(), url, start, min(chunk + overlap, total - start))
        return [line.rstrip(b"\r") for line in data.split(b"\n")
                if line[:19] in wanted and line.count(b",") >= len(header) - 1]

    rows: Dict[str, Dict[str, str]] = {}
    with futures.ThreadPoolExecutor(workers) as pool:
        for hits in pool.map(scan, range(0, total, chunk)):
            for line in hits:
                values = next(csv.reader([line.decode()]))
                if len(values) == len(header):
                    rows[values[0]] = dict(zip(header, values))
    return rows


# -- building the notebook session from files --------------------------------

def published_metrics(cif_text: str) -> Dict[str, float]:
    """The `_ma_qa_metric_global` values an AFDB mmCIF carries, by metric name.

    Moved into `complex_interface_utils.parse_global_qa_metrics` when the notebook
    became its second consumer (it prints AFDB's clash counts beside its own).
    """
    return _ciu().parse_global_qa_metrics(cif_text)


def build_session(model_id: str, cif_path: Path, pae_path: Path, upto: str = "scores"):
    """
    Rebuild the notebook's `DimerSession` from local files.

    pLDDT is taken from the mmCIF B-factor column, so the same code path serves
    API models and FTP models, which ship no pLDDT JSON.

    Returns `(session, printed_text)`. `upto` is one of `verify`, `interface`,
    `scores`, `diagnose`.
    """
    ciu = _ciu()
    text = io.StringIO()
    with contextlib.redirect_stdout(text):
        session = ciu.DimerSession(accession=model_id)
        cif_text = Path(cif_path).read_text()
        pae_raw = json.loads(Path(pae_path).read_text())
        records, col_idx = ciu.parse_mmcif_atoms(cif_text)
        session.chains = ciu.extract_chain_coords(records, col_idx)
        session.atoms = ciu.extract_heavy_atoms(records, col_idx)
        session.published_qa = ciu.parse_global_qa_metrics(cif_text)
        lengths = {chain: coords.n_residues for chain, coords in session.chains.items()}
        session.pae = ciu.parse_pae(pae_raw, fallback_lengths=lengths)
        document = pae_raw[0] if isinstance(pae_raw, list) else pae_raw
        spans = document.get("chains") or [
            {"label_asym_id": chain, "sequenceStart": 1, "sequenceEnd": n} for chain, n in lengths.items()]
        numbers: List[int] = []
        scores: List[float] = []
        for span in spans:
            chain = session.chains[span["label_asym_id"]]
            numbers += [int(x) for x in chain.res_ids]
            scores += [float(x) for x in chain.plddt]
        session.plddt = ciu.parse_plddt({"residueNumber": numbers, "confidenceScore": scores, "chains": spans})
        session.identity = ciu.verify_chain_identity(session.chains, session.pae, session.plddt, None)
        if len(session.pae.chain_ids) != 2:
            raise ValueError(f"expected 2 chains, found {len(session.pae.chain_ids)}")
        session.chain_x, session.chain_y = session.pae.chain_ids[0], session.pae.chain_ids[1]
        session.pair = session.pae.ordered_pair(session.chain_x, session.chain_y)
        session.plddt_x = session.plddt.for_chain(session.chain_x)
        session.plddt_y = session.plddt.for_chain(session.chain_y)
        for side, chain in (("x", session.chain_x), ("y", session.chain_y)):
            label = session.identity.label(chain)
            setattr(session, f"short_{side}", label.short)
            setattr(session, f"full_{side}", label.full)
        if upto == "verify":
            return session, text.getvalue()
        ciu.report_interface(session)
        session.plddt_stats = ciu.interface_plddt_stats(session.contacts, session.plddt_x, session.plddt_y)
        if upto == "interface":
            return session, text.getvalue()
        ciu.report_iptm(session)
        ciu.report_ipsae(session)
        ciu.report_pdockq(session)
        ciu.report_pdockq2(session)
        ciu.report_lis(session)
        ciu.report_all_scores(session)
        if upto == "scores":
            return session, text.getvalue()
        ciu.report_directional(session, "both")
        ciu.report_verdict(session)
        print(ciu.format_diagnostic_report(session.summary))
        print(ciu.format_interface_statistics(session.contacts, session.plddt_stats,
                                              label_x=session.short_x, label_y=session.short_y,
                                              clashes=session.clashes))
        ciu.report_localisation(session)
    return session, text.getvalue()


# -- step 2: verify ----------------------------------------------------------

def step_verify(model_id: str, cif: Path, pae: Path, out: Path) -> Dict[str, Any]:
    """Section 1 gates: two chains, and structure, PAE and pLDDT agree on them."""
    session, _ = build_session(model_id, cif, pae, upto="verify")
    chains = []
    for chain_id in (session.chain_x, session.chain_y):
        coords = session.chains[chain_id]
        label = session.identity.label(chain_id)
        chains.append({"chain": chain_id, "n_residues": coords.n_residues, "name": label.full,
                       "short_name": label.short, "mean_plddt": _num(coords.plddt.mean()),
                       "sequence_key": "".join(coords.res_names.tolist())})
    same = chains[0]["sequence_key"] == chains[1]["sequence_key"]
    for chain in chains:
        del chain["sequence_key"]
    return _write_json(out, _envelope(
        "verify", model_id, chains=chains, n_chains=2, same_sequence=same,
        kind="homodimer" if same else "heterodimer",
        max_pae=_num(session.pae.max_pae), notes=list(getattr(session.identity, "notes", []) or [])))


# -- step 3: interface -------------------------------------------------------

def _interface_payload(session) -> Dict[str, Any]:
    contacts, pair = session.contacts, session.pair
    chain_x, chain_y = session.chains[session.chain_x], session.chains[session.chain_y]
    # Residues of x that touch y are flagged along the x axis of the contact mask.
    in_x = contacts.contact_mask.any(axis=1)
    in_y = contacts.contact_mask.any(axis=0)
    mask = contacts.contact_mask
    n_pairs = int(mask.sum())
    pae_xy, pae_yx = np.asarray(pair.block_xy), np.asarray(pair.block_yx)
    contact_pae = np.concatenate([pae_xy[mask], pae_yx.T[mask]]) if n_pairs else np.array([])
    interface_plddt = np.concatenate([session.plddt_x[in_x], session.plddt_y[in_y]])
    both = np.concatenate([pae_xy.ravel(), pae_yx.ravel()])
    return {
        "dist_cutoff": float(contacts.dist_cutoff),
        "n_contact_pairs": n_pairs,
        "n_interface_residues": [int(in_x.sum()), int(in_y.sum())],
        "interface_fraction_of_chain": [_num(in_x.mean()), _num(in_y.mean())],
        "interface_residues": [_ranges(chain_x.res_ids[in_x]), _ranges(chain_y.res_ids[in_y])],
        "min_distance": _num(contacts.dist_matrix.min()),
        "interface_plddt_mean": _num(interface_plddt.mean()) if interface_plddt.size else None,
        "interface_plddt_below_70": int((interface_plddt < 70).sum()),
        "contact_pae_mean": _num(contact_pae.mean()) if n_pairs else None,
        "contact_pae_median": _num(np.median(contact_pae)) if n_pairs else None,
        "contact_pae_max": _num(contact_pae.max()) if n_pairs else None,
        "interchain_pae_median": _num(np.median(both)),
        "interchain_pae_fraction_below_10": _num((both < 10).mean()),
        "interchain_pae_fraction_below_12": _num((both < 12).mean()),
        "clashes": _clash_payload(session),
    }


def _clash_payload(session) -> Optional[Dict[str, Any]]:
    """Steric clashes (`count_clashes`): AFDB's whole-model counts under the AFDB
    Integration Kit's rules, AFDB's own values from the mmCIF beside them when it
    carries them, and this project's between-chain counts."""
    clashes = session.clashes
    if clashes is None:
        return None
    published = session.published_qa or {}
    ciu = _ciu()
    return {
        "n_backbone_interchain": clashes.n_backbone_interchain,
        "n_heavy_atom_interchain": clashes.n_heavy_interchain,
        "n_disulfides_excluded_interchain": clashes.n_disulfides_excluded,
        "n_backbone": clashes.n_backbone,
        "n_heavy_atom": clashes.n_heavy,
        "n_backbone_intrachain": clashes.n_backbone_intrachain,
        "n_heavy_atom_intrachain": clashes.n_heavy_intrachain,
        "published_n_backbone": _int_or_none(published.get("N_clash_backbone")),
        "published_n_heavy_atom": _int_or_none(published.get("N_clash_heavyAtom")),
        "interchain_residues": [_ranges(clashes.residues_x), _ranges(clashes.residues_y)],
        "chains_overlap": clashes.n_backbone_interchain >= ciu.OVERLAP_MIN_CLASHES,
        "overlap_min_clashes": ciu.OVERLAP_MIN_CLASHES,
    }


def _int_or_none(value: Any) -> Optional[int]:
    return None if value is None else int(round(float(value)))


def step_interface(model_id: str, cif: Path, pae: Path, out: Path) -> Dict[str, Any]:
    """Section 2: CB-CB contacts within 8 A, and how confident the model is there."""
    session, _ = build_session(model_id, cif, pae, upto="interface")
    return _write_json(out, _envelope("interface", model_id,
                                      chains=[session.chain_x, session.chain_y],
                                      **_interface_payload(session)))


# -- step 4: scores ----------------------------------------------------------

PUBLISHED_NAMES = {
    "ipsae_d0res": ("ipsae_AB", "ipsae_BA"),
    "ipsae_d0chn": ("ipsae_d0chn_AB", "ipsae_d0chn_BA"),
    "iptm_d0chn": ("ipsae_iptm_d0chn_AB", "ipsae_iptm_d0chn_BA"),
    "pdockq2": ("pDockQ2_AB", "pDockQ2_BA"),
    "pdockq": ("pDockQ", "pDockQ"),
}


def _directional(result) -> Dict[str, Optional[float]]:
    out = {}
    for side in ("forward", "reverse"):
        part = getattr(result, side, None)
        value = getattr(part, "score", None)
        if value is None:
            value = getattr(part, "value", None)
        out[side] = _num(value) if value is not None else None
    return out


def _scores_payload(session, cif_text: str) -> Dict[str, Any]:
    results = session.results
    scores = {name: _num(value) for name, value in session.scores.items()}
    pdockq2, pdockq, lis, ipsae = results["pdockq2"], results["pdockq"], results["lis"], results["ipsae"]
    best = pdockq2.forward if pdockq2.forward.score >= pdockq2.reverse.score else pdockq2.reverse
    ingredients = {
        "pdockq_n_contact_pairs": int(pdockq.n_contact_pairs),
        "pdockq_mean_interface_plddt": _num(pdockq.mean_plddt),
        "pdockq_x": _num(pdockq.x),
        "pdockq2_mean_interface_plddt": _num(best.mean_plddt),
        "pdockq2_mean_ptm": _num(best.mean_ptm),
        "pdockq2_x": _num(best.x),
        "ipsae_n0dom": [int(ipsae.n0dom_xy), int(ipsae.n0dom_yx)],
        "ipsae_pae_cutoff": float(ipsae.pae_cutoff),
        "lis_cutoff": float(lis.lis_cutoff),
        # What LIS is averaged over: inter-chain pairs with PAE below the cutoff.
        "lis_block_pairs": int(lis.n_block_pairs),
        "lis_support_pairs": {"forward": int(lis.forward.n_valid_pairs),
                              "reverse": int(lis.reverse.n_valid_pairs),
                              "mean": _num(lis.support_pairs)},
        "lis_support_fraction": {"forward": _num(lis.forward.fraction_valid),
                                 "reverse": _num(lis.reverse.fraction_valid),
                                 "mean": _num(lis.support_fraction)},
    }
    directional = {
        "ipsae_d0res": _directional(ipsae.d0res), "ipsae_d0chn": _directional(ipsae.d0chn),
        "ipsae_d0dom": _directional(ipsae.d0dom), "iptm_d0chn": _directional(results["iptm"]),
        "pdockq2": _directional(pdockq2), "lis": _directional(lis),
    }
    published = published_metrics(cif_text)
    check = {}
    for name, (ab, ba) in PUBLISHED_NAMES.items():
        if ab in published and ba in published and scores.get(name) is not None:
            reference = max(published[ab], published[ba])
            check[name] = {"published": _num(reference), "computed": scores[name],
                           "abs_diff": _num(abs(reference - scores[name]))}
    if "LIS_AB" in published and "LIS_BA" in published:
        reference = (published["LIS_AB"] + published["LIS_BA"]) / 2
        check["lis"] = {"published": _num(reference), "computed": scores["lis"],
                        "abs_diff": _num(abs(reference - scores["lis"]))}
    return {
        "scores": scores, "directional": directional, "ingredients": ingredients,
        "published_in_mmcif": {k: published[k] for k in sorted(published)},
        "agreement_with_published": check,
        "max_abs_diff_vs_published": max((v["abs_diff"] for v in check.values()), default=None),
    }


def step_scores(model_id: str, cif: Path, pae: Path, out: Path) -> Dict[str, Any]:
    """Sections 3 and 4: the seven values, both directions, and what went into them."""
    session, _ = build_session(model_id, cif, pae, upto="scores")
    return _write_json(out, _envelope("scores", model_id, **_scores_payload(session, Path(cif).read_text())))


# -- step 5: diagnose --------------------------------------------------------

def _localisation_payload(session) -> Dict[str, Any]:
    """Section 7.5 as flat JSON: which residues drive pDockQ2, and what ipSAE reads."""
    loc = session.localisation
    labels = {session.chain_x: session.short_x, session.chain_y: session.short_y}

    def segment(seg) -> Dict[str, Any]:
        return {"chain": seg.chain, "residues": seg.residue_range, "first": seg.first, "last": seg.last,
                "n_residues": seg.n_residues, "n_contact_pairs": seg.n_contact_pairs,
                "mean_plddt": _num(seg.mean_plddt), "min_plddt": _num(seg.min_plddt),
                "mean_contact_pae": _num(seg.mean_contact_pae), "low_plddt": bool(seg.low_confidence),
                "pdockq2_without": _num(seg.pdockq2_without),
                "pdockq2_without_both_copies": _num(seg.pdockq2_without_both),
                "effect": _num(seg.effect)}

    def footprint(fp) -> Dict[str, Any]:
        return {"pae_cutoff": fp.pae_cutoff, "n_cells": fp.n_cells,
                "fraction_of_block": _num(fp.fraction_of_block),
                "n_contact_cells": fp.n_contact_cells,
                "fraction_at_interface": _num(fp.fraction_at_interface),
                "contact_coverage": _num(fp.contact_coverage)}

    reading = _ciu().localisation_reading(loc)
    driver = loc.driver
    ciu = _ciu()
    return {
        "pdockq_inflated_by_overlap": bool(ciu.contacts_inflated_by_overlap(session.scores, session.clashes))
        if session.scores else None,
        "lis_sparse_support": bool(ciu.lis_support_is_sparse(session.results["lis"]))
        if "lis" in session.results else None,
        "plddt_cutoff": loc.plddt_cutoff,
        "n_contact_pairs": loc.n_contact_pairs, "n_core_pairs": loc.n_core_pairs,
        "n_low_plddt_pairs": loc.n_low_pairs, "fraction_low_plddt_pairs": _num(loc.fraction_low),
        "pdockq2": _num(loc.pdockq2.score), "pdockq2_core": _num(loc.pdockq2_core.score),
        "pdockq": _num(loc.pdockq.score), "pdockq_core": _num(loc.pdockq_core.score),
        "reading": reading,
        "driver": None if driver is None else {**segment(driver), "label": labels.get(driver.chain, driver.chain)},
        "segments": [segment(seg) for seg in sorted(loc.segments, key=lambda seg: -seg.effect)],
        "ipsae_footprint": footprint(loc.ipsae_footprint),
        "lis_footprint": footprint(loc.lis_footprint),
    }


def _top_residue_payload(top) -> Optional[Dict[str, Any]]:
    """One score's residue-level reading (`ciu.top_residue`) as flat JSON."""
    if top is None:
        return None
    if not top.defined:
        return {"defined": False, "value": _num(top.value)}
    return {"defined": True, "value": _num(top.value),
            "residue": f"{top.chain}:{top.res_id}:{top.res_name}", "chain": top.chain,
            "res_id": top.res_id, "res_name": top.res_name,
            "direction": f"{top.chain}->{top.partner}",
            "at_interface": top.at_interface, "partner_distance": _num(top.partner_distance),
            "profile_flat": top.flat,
            "patch_size": None if top.flat else top.patch_size,
            "patch_interface_fraction": None if top.flat else _num(top.patch_interface_fraction),
            "row_fraction_pae_ge10": _num(top.row_fraction_pae_ge_cutoff),
            "n_pairs": top.n_pairs, "n_partner": top.n_partner,
            "few_pairs": top.few_pairs}


def _readings_payload(session) -> Optional[Dict[str, Any]]:
    """Section 7.5's score readings (`ciu.score_readings`) and the residue that sets
    ipSAE and ipTM. Explanations, not verdicts."""
    r = session.readings
    if r is None:
        return None
    return {
        "reading_overlap": r.overlap,
        "reading_low_confidence_interface": r.low_confidence_interface,
        "reading_uncertain_placement": r.uncertain_placement,
        "reading_no_pattern": r.no_pattern,
        "scores_disagree": r.scores_disagree,
        "lis_sparse_support": r.lis_sparse,
        "pdockq2_explained": r.pdockq2_explained,
        "n_backbone_interchain": r.n_backbone_interchain,
        "fraction_low_plddt_contacts": _num(r.fraction_low_contacts),
        "n_contact_pairs": r.n_contact_pairs,
        "contact_pae_median": _num(r.contact_pae_median),
        "interface_plddt_mean": _num(r.interface_plddt_mean),
        "ipsae_top": _top_residue_payload(session.top_residues.get("ipsae_d0res")),
        "iptm_top": _top_residue_payload(session.top_residues.get("iptm_d0chn")),
    }


def ciu_pdockq2_cutoff() -> float:
    return _ciu().AFDB_PDOCKQ2_MIN


def step_diagnose(model_id: str, cif: Path, pae: Path, out: Path,
                  report: Optional[Path] = None) -> Dict[str, Any]:
    """Sections 5 and 7: bands, the AFDB joint rule, and where the scores disagree."""
    session, text = build_session(model_id, cif, pae, upto="diagnose")
    summary = session.summary
    rows = [{"name": row.name, "value": _num(row.value), "band": str(row.label),
             "colour": str(getattr(row.colour, "name", row.colour)).lower(),
             "green_at": _num(row.green), "amber_at": _num(row.amber),
             "provenance": str(getattr(row.provenance, "name", row.provenance)),
             "independent": bool(row.independent)} for row in summary.rows]
    afdb = summary.afdb
    payload = _envelope(
        "diagnose", model_id,
        quadrant=quadrant(afdb.ipsae_d0res, afdb.pdockq2),
        afdb_high_confidence={"passed": bool(afdb.passed), "ipsae_d0res_pass": bool(afdb.ipsae_d0res_pass),
                              "pdockq2_pass": bool(afdb.pdockq2_pass), "failed": list(afdb.failed)},
        bands=rows, n_green=int(summary.n_green), n_amber=int(summary.n_amber), n_red=int(summary.n_red),
        overall=summary.overall, divergences=list(summary.divergences),
        interface=_interface_payload(session),
        localisation=_localisation_payload(session),
        readings=_readings_payload(session))
    if report is not None:
        report.write_text(text)
        payload["report"] = report.name
    return _write_json(out, payload)


# -- step 6: views -----------------------------------------------------------

def step_views(model_id: str, cif: Path, pae: Path, out_dir: Path) -> Dict[str, Any]:
    """Section 6 figures, saved as PNG. Each figure is attempted on its own."""
    ciu = _ciu()
    session, _ = build_session(model_id, cif, pae, upto="diagnose")
    results = session.results
    builders: Dict[str, Callable[[], Any]] = {
        "pae_matrix": lambda: ciu.plot_pae_matrix(session.pae, session.chain_x, session.chain_y,
                                                  accession=session.accession, labels=session.identity.labels),
        "contact_map": lambda: ciu.plot_interface_contact_map(session.contacts, session.short_x, session.short_y),
        "score_masks": lambda: ciu.plot_pae_score_masks(session.pair, session.contacts,
                                                        max_pae=session.pae.max_pae,
                                                        label_x=session.short_x, label_y=session.short_y),
        "residue_profiles": lambda: ciu.plot_residue_score_profiles(
            results["iptm"], results["ipsae"], session.contacts, session.plddt_x, session.plddt_y,
            label_x=session.short_x, label_y=session.short_y, direction=session.direction,
            res_ids_x=session.chains[session.chain_x].res_ids,
            res_ids_y=session.chains[session.chain_y].res_ids),
        "threshold_margins": lambda: ciu.plot_threshold_margins(session.scores),
        "localisation": lambda: ciu.plot_interface_localisation(
            session.localisation, label_x=session.short_x, label_y=session.short_y),
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    written, failed = {}, {}
    for name, build in builders.items():
        try:
            figure = build()
            figure.savefig(out_dir / f"{name}.png", dpi=110, bbox_inches="tight")
            written[name] = f"{out_dir.name}/{name}.png"
        except Exception as error:  # one failed figure must not cost the others
            failed[name] = f"{type(error).__name__}: {error}"
    return _write_json(out_dir / "views.json", _envelope("views", model_id, figures=written, failed=failed))


# -- step 7: reference -------------------------------------------------------

def _download_pdb(pdb_id: str, target: Path) -> str:
    session = _session()
    for template in (PDBE_CIF_URL, RCSB_CIF_URL):
        url = template.format(pdb_id=pdb_id.lower() if "pdbe" in template else pdb_id.upper())
        response = _request(session, "GET", url)
        if response.status_code == 200 and response.content[:5] == b"data_":
            target.write_bytes(response.content)
            return url
    raise FileNotFoundError(f"could not download PDB entry {pdb_id}")


def _protein_chains(structure) -> Dict[str, Any]:
    import gemmi

    chains = {}
    for chain in structure[0]:
        polymer = chain.get_polymer()
        if len(polymer) and polymer.check_polymer_type() in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
            chains[chain.name] = polymer
    return chains


def _cb_coordinates(polymer) -> np.ndarray:
    points = []
    for residue in polymer:
        atom = residue.find_atom("CB", "*") or residue.find_atom("CA", "*")
        if atom is not None:
            points.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return np.array(points, dtype=np.float32).reshape(-1, 3)


def step_reference(model_id: str, pdb_id: str, directory: Path, assembly: Optional[str] = None,
                   min_length: int = 20) -> Dict[str, Any]:
    """
    Download an experimental entry and list every protein chain pair in contact.

    All contacting pairs are listed, not one, because a predicted homodimer can
    match one interface of a crystal and miss another, and choosing the pair in
    advance would hide that. `assembly` expands a biological assembly first, for
    interfaces that only exist across a crystallographic symmetry operator.
    """
    import gemmi

    directory.mkdir(parents=True, exist_ok=True)
    target = directory / "reference.cif"
    url = _download_pdb(pdb_id, target)
    structure = gemmi.read_structure(str(target))
    structure.setup_entities()
    method = structure.info["_exptl.method"] if "_exptl.method" in structure.info else ""
    if assembly:
        structure.transform_to_assembly(str(assembly), gemmi.HowToNameCopiedChain.Short)
        structure.setup_entities()
        document = structure.make_mmcif_document()
        document.write_file(str(target))
    chains = {name: polymer for name, polymer in _protein_chains(structure).items() if len(polymer) >= min_length}
    coordinates = {name: _cb_coordinates(polymer) for name, polymer in chains.items()}
    names = sorted(chains)
    pairs = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if not len(coordinates[a]) or not len(coordinates[b]):
                continue
            distances = np.linalg.norm(coordinates[a][:, None, :] - coordinates[b][None, :, :], axis=-1)
            n = int((distances < REFERENCE_CONTACT_CUTOFF).sum())
            if n:
                pairs.append({"chains": [a, b], "n_contact_pairs": n})
    pairs.sort(key=lambda pair: -pair["n_contact_pairs"])
    return _write_json(directory / "reference.json", _envelope(
        "reference", model_id, pdb_id=pdb_id.lower(), url=url, method=method,
        resolution=_num(structure.resolution) if structure.resolution else None,
        assembly=assembly, protein_chains={name: len(chains[name]) for name in names},
        contacting_pairs=pairs))


# -- step 8: accuracy --------------------------------------------------------

def _write_pair(reference: Path, pair: Sequence[str], target: Path) -> None:
    import gemmi

    structure = gemmi.read_structure(str(reference))
    structure.setup_entities()
    structure.remove_ligands_and_waters()
    model = structure[0]
    for name in [chain.name for chain in model if chain.name not in pair]:
        model.remove_chain(name)
    while len(structure) > 1:
        del structure[1]
    structure.make_mmcif_document().write_file(str(target))


def _run_dockq(model: Path, native: Path) -> Optional[Dict[str, Any]]:
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as handle:
        out = handle.name
    try:
        done = subprocess.run([sys.executable, "-m", "DockQ.DockQ", str(model), str(native), "--json", out,
                               "--allowed_mismatches", "100000"],
                              capture_output=True, text=True, timeout=1800)
        if done.returncode != 0 or not os.path.getsize(out):
            return {"error": (done.stderr or done.stdout).strip().splitlines()[-1:] or ["DockQ failed"]}
        return json.loads(Path(out).read_text())
    finally:
        with contextlib.suppress(OSError):
            os.unlink(out)


THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "C", "PYL": "K",
}


def _ca_trace(path: Path, chain_name: str) -> Tuple[str, np.ndarray]:
    import gemmi

    structure = gemmi.read_structure(str(path))
    structure.setup_entities()
    sequence, points = [], []
    for residue in structure[0][chain_name].get_polymer():
        atom = residue.find_atom("CA", "*")
        if atom is not None:
            sequence.append(THREE_TO_ONE.get(residue.name, "X"))
            points.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return "".join(sequence), np.array(points, dtype=np.float64).reshape(-1, 3)


def _aligned_pairs(seq_a: str, seq_b: str) -> Tuple[np.ndarray, np.ndarray]:
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score, aligner.mismatch_score = 2, -1
    aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5
    aligner.end_gap_score = 0
    alignment = aligner.align(seq_a, seq_b)[0]
    index_a, index_b = [], []
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        index_a += range(a0, a1)
        index_b += range(b0, b1)
    return np.array(index_a, dtype=int), np.array(index_b, dtype=int)


def _kabsch(mobile: np.ndarray, target: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    centre_m, centre_t = mobile.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - centre_m).T @ (target - centre_t))
    sign = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, sign]) @ vt
    return rotation, centre_t - centre_m @ rotation


def tm_score_fixed(model: np.ndarray, native: np.ndarray, normalise_by: int) -> float:
    """
    TM-score for a fixed residue correspondence, normalised by `normalise_by`.

    The rotation is searched the way the TMscore program does it: seeded from
    fragments of several lengths, then iterated on the pairs that already
    superpose well. It is a lower bound on the optimum and in practice within
    about 0.01 of it.
    """
    n = len(model)
    if n < 3:
        return 0.0
    d0 = max(0.5, 1.24 * (max(normalise_by, 19) - 15) ** (1 / 3) - 1.8)
    best = 0.0
    lengths = sorted({n, max(n // 2, 4), max(n // 4, 4), 4}, reverse=True)
    for length in lengths:
        if length > n:
            continue
        step = max(1, (n - length) // 6 or 1)
        for start in range(0, n - length + 1, step):
            selected = np.arange(start, start + length)
            for _ in range(20):
                rotation, shift = _kabsch(model[selected], native[selected])
                distance = np.linalg.norm(model @ rotation + shift - native, axis=1)
                best = max(best, float((1 / (1 + (distance / d0) ** 2)).sum() / normalise_by))
                cutoff = d0
                new = np.where(distance < cutoff)[0]
                while len(new) < 3 and cutoff < 50:
                    cutoff += 0.5
                    new = np.where(distance < cutoff)[0]
                if len(new) == len(selected) and (new == selected).all():
                    break
                selected = new
    return best


def lddt_ca(model: np.ndarray, native: np.ndarray, chain_of: np.ndarray, scope: str = "all") -> Optional[float]:
    """
    Superposition-free CA-lDDT over a fixed residue correspondence.

    `scope='all'` uses every residue pair within 15 A in the native structure;
    `scope='interface'` keeps only pairs that span the two chains.
    """
    native_d = np.linalg.norm(native[:, None] - native[None, :], axis=-1)
    model_d = np.linalg.norm(model[:, None] - model[None, :], axis=-1)
    keep = (native_d < LDDT_RADIUS) & ~np.eye(len(native), dtype=bool)
    if scope == "interface":
        keep &= chain_of[:, None] != chain_of[None, :]
    if not keep.any():
        return None
    delta = np.abs(native_d - model_d)[keep]
    return float(np.mean([(delta < t).mean() for t in LDDT_THRESHOLDS]))


def _global_metrics(model_cif: Path, native_cif: Path, mapping: Dict[str, str]) -> Dict[str, Any]:
    model_xyz, native_xyz, chain_of, per_chain = [], [], [], {}
    native_length = 0
    for index, (native_chain, model_chain) in enumerate(mapping.items()):
        seq_m, xyz_m = _ca_trace(model_cif, model_chain)
        seq_n, xyz_n = _ca_trace(native_cif, native_chain)
        i_m, i_n = _aligned_pairs(seq_m, seq_n)
        identical = sum(seq_m[a] == seq_n[b] for a, b in zip(i_m, i_n))
        native_length += len(seq_n)
        per_chain[f"{model_chain}:{native_chain}"] = {
            "aligned": int(len(i_m)), "model_length": len(seq_m), "native_length": len(seq_n),
            "sequence_identity": _num(identical / max(len(i_m), 1)),
            "model_coverage": _num(len(i_m) / max(len(seq_m), 1)),
            "tm_score": _num(tm_score_fixed(xyz_m[i_m], xyz_n[i_n], len(seq_n))),
        }
        model_xyz.append(xyz_m[i_m])
        native_xyz.append(xyz_n[i_n])
        chain_of.append(np.full(len(i_m), index))
    model_all, native_all, chains = np.vstack(model_xyz), np.vstack(native_xyz), np.concatenate(chain_of)
    return {
        "complex_tm_score": _num(tm_score_fixed(model_all, native_all, native_length)),
        "lddt_ca": _num(lddt_ca(model_all, native_all, chains, "all")),
        "interface_lddt_ca": _num(lddt_ca(model_all, native_all, chains, "interface")),
        "chains": per_chain,
        "min_model_coverage": min(c["model_coverage"] for c in per_chain.values()),
        "min_sequence_identity": min(c["sequence_identity"] for c in per_chain.values()),
    }


def dockq_class(value: float) -> str:
    return "high" if value >= 0.80 else "medium" if value >= 0.49 else "acceptable" if value >= 0.23 else "incorrect"


def step_accuracy(model_id: str, model_cif: Path, reference_cif: Path, out: Path,
                  pairs: Optional[Sequence[Sequence[str]]] = None, max_pairs: int = 12) -> Dict[str, Any]:
    """
    Score a predicted dimer against experiment: DockQ v2, lDDT and TM-score.

    Every candidate native chain pair is scored and the best one is reported, so
    "the prediction built a different interface from this pair" and "the
    prediction built none of the interfaces in this entry" can be told apart.
    """
    reference_json = _read_json(reference_cif.parent / "reference.json") or {}
    if pairs is None:
        pairs = [pair["chains"] for pair in reference_json.get("contacting_pairs", [])]
    if not pairs:
        return _write_json(out, {**_envelope("accuracy", model_id), "status": "no_reference_interface",
                                 "note": "no protein chain pair in contact in the reference"})
    # DockQ is told to accept any chain correspondence (experimental chains carry
    # mutations and tags), so pairs that are not the modelled proteins are
    # screened out here instead, by sequence identity.
    import gemmi

    model_structure = gemmi.read_structure(str(model_cif))
    model_chains = [chain.name for chain in model_structure[0]][:2]
    model_seqs = [_ca_trace(model_cif, name)[0] for name in model_chains]
    native_seqs: Dict[str, str] = {}

    def matches(native_chain: str, model_seq: str) -> bool:
        if native_chain not in native_seqs:
            native_seqs[native_chain] = _ca_trace(reference_cif, native_chain)[0]
        native_seq = native_seqs[native_chain]
        i_m, i_n = _aligned_pairs(model_seq, native_seq)
        same = sum(model_seq[a] == native_seq[b] for a, b in zip(i_m, i_n))
        return len(i_m) >= MIN_ALIGNED and same / len(i_m) >= MIN_IDENTITY

    eligible, skipped = [], []
    for pair in pairs:
        a, b = pair
        if (matches(a, model_seqs[0]) and matches(b, model_seqs[1])) or \
                (matches(a, model_seqs[1]) and matches(b, model_seqs[0])):
            eligible.append(list(pair))
        else:
            skipped.append(list(pair))
    if not eligible:
        return _write_json(out, {**_envelope("accuracy", model_id), "status": "no_matching_chains",
                                 "note": "no contacting native pair matches the modelled chains by sequence",
                                 "skipped_pairs": skipped})
    results = []
    with tempfile.TemporaryDirectory() as scratch:
        for pair in eligible[:max_pairs]:
            native = Path(scratch) / f"native_{'_'.join(pair)}.cif"
            _write_pair(reference_cif, pair, native)
            raw = _run_dockq(model_cif, native)
            entry: Dict[str, Any] = {"native_chains": list(pair)}
            if not raw or "error" in raw or not raw.get("best_result"):
                entry["error"] = (raw or {}).get("error", "no result")
                results.append(entry)
                continue
            interface = next(iter(raw["best_result"].values()))
            mapping = {str(k): str(v) for k, v in raw["best_mapping"].items()}  # native -> model
            entry.update({
                "mapping_native_to_model": mapping,
                "dockq": _num(interface["DockQ"]), "dockq_class": dockq_class(interface["DockQ"]),
                "fnat": _num(interface["fnat"]), "fnonnat": _num(interface["fnonnat"]),
                "irmsd": _num(interface["iRMSD"]), "lrmsd": _num(interface["LRMSD"]),
                "f1": _num(interface["F1"]), "native_contacts": int(interface["nat_total"]),
                "model_contacts": int(interface["model_total"]), "clashes": int(interface["clashes"]),
            })
            try:
                entry.update(_global_metrics(model_cif, native, mapping))
            except Exception as error:
                entry["global_metrics_error"] = f"{type(error).__name__}: {error}"
            results.append(entry)
    scored = [r for r in results if "dockq" in r]
    if not scored:
        return _write_json(out, {**_envelope("accuracy", model_id), "status": "failed",
                                 "error": "DockQ produced no result for any pair", "pairs": results})
    best = max(scored, key=lambda r: r["dockq"])
    return _write_json(out, _envelope(
        "accuracy", model_id, pdb_id=reference_json.get("pdb_id"), n_pairs_scored=len(scored),
        n_pairs_other_proteins=len(skipped), best=best, pairs=results,
        note="lDDT and TM-score are CA-only, over the sequence-aligned residues of the mapped chains."))


# -- step 9: collate ---------------------------------------------------------

RECORD_COLUMNS = [
    "model_id", "kind", "quadrant", "afdb_pass", "source",
    "n_res_a", "n_res_b", "mean_plddt",
    "ipsae_d0res", "pdockq2", "pdockq", "lis", "iptm_d0chn", "ipsae_d0chn", "ipsae_d0dom",
    "n_contact_pairs", "n_interface_res_a", "n_interface_res_b", "interface_plddt_mean",
    "interface_plddt_below_70", "contact_pae_median", "pdockq2_mean_ptm", "pdockq2_x",
    "interchain_pae_fraction_below_10", "n_clash_backbone_interchain", "n_clash_heavy_atom_interchain",
    "n_clash_backbone", "n_clash_heavy_atom", "published_n_clash_backbone", "published_n_clash_heavy_atom",
    "n_clash_disulfides_excluded_interchain", "chains_overlap", "pdockq_inflated_by_overlap",
    "lis_support_pairs_forward", "lis_support_pairs_reverse", "lis_support_pairs",
    "lis_support_fraction_forward", "lis_support_fraction_reverse", "lis_support_fraction",
    "lis_sparse_support", "reading_overlap", "reading_low_confidence_interface",
    "reading_uncertain_placement", "reading_no_pattern",
    "ipsae_top_residue", "ipsae_top_direction", "ipsae_top_at_interface", "ipsae_top_partner_distance",
    "ipsae_top_n_pairs", "ipsae_profile_flat", "ipsae_patch_size", "ipsae_patch_interface_fraction",
    "iptm_top_residue", "iptm_top_direction", "iptm_top_at_interface", "iptm_top_partner_distance",
    "iptm_top_n_pairs", "iptm_profile_flat", "iptm_patch_size", "iptm_patch_interface_fraction", "iptm_top_row_fraction_pae_ge10",
    "n_green", "max_abs_diff_vs_published",
    "fraction_low_plddt_pairs", "pdockq2_core", "localisation_reading", "driver_segment",
    "driver_effect", "driver_mean_plddt", "driver_mean_contact_pae",
    "pdb_id", "native_chains", "dockq", "dockq_class", "fnat", "irmsd", "lrmsd",
    "interface_lddt_ca", "lddt_ca", "complex_tm_score", "min_chain_tm_score",
    "min_model_coverage", "min_sequence_identity", "n_pairs_scored", "errors",
]


def step_collate(directory: Path) -> Dict[str, Any]:
    """Flatten every step's JSON for one dimer into one record."""
    files = {step: _read_json(directory / name) for step, name in STEP_FILES.items()}
    record: Dict[str, Any] = {"model_id": directory.name}
    errors = [f"{step}: {data.get('error', data['status'])}" for step, data in files.items()
              if data and data.get("status") != "ok"]
    ok = {step: data for step, data in files.items() if data and data.get("status") == "ok"}
    if "fetch" in ok:
        record["source"] = ok["fetch"]["source"]
    if "verify" in ok:
        chains = ok["verify"]["chains"]
        record.update(kind=ok["verify"]["kind"], n_res_a=chains[0]["n_residues"], n_res_b=chains[1]["n_residues"],
                      mean_plddt=_num(sum(c["mean_plddt"] * c["n_residues"] for c in chains)
                                      / sum(c["n_residues"] for c in chains)))
    interface = (ok.get("diagnose") or {}).get("interface") or ok.get("interface")
    if interface:
        record.update(
            n_contact_pairs=interface["n_contact_pairs"],
            n_interface_res_a=interface["n_interface_residues"][0],
            n_interface_res_b=interface["n_interface_residues"][1],
            **{k: interface[k] for k in ("interface_plddt_mean", "interface_plddt_below_70",
                                         "contact_pae_median", "interchain_pae_fraction_below_10")})
        clashes = interface.get("clashes")
        if clashes:
            record.update(n_clash_backbone_interchain=clashes["n_backbone_interchain"],
                          n_clash_heavy_atom_interchain=clashes["n_heavy_atom_interchain"],
                          n_clash_backbone=clashes["n_backbone"], n_clash_heavy_atom=clashes["n_heavy_atom"],
                          published_n_clash_backbone=clashes["published_n_backbone"],
                          published_n_clash_heavy_atom=clashes["published_n_heavy_atom"],
                          n_clash_disulfides_excluded_interchain=clashes.get("n_disulfides_excluded_interchain"),
                          chains_overlap=clashes["chains_overlap"])
    if "scores" in ok:
        record.update(ok["scores"]["scores"])
        ingredients = ok["scores"]["ingredients"]
        for key in ("lis_support_pairs", "lis_support_fraction"):
            if key in ingredients:
                record.update({f"{key}_forward": ingredients[key]["forward"],
                               f"{key}_reverse": ingredients[key]["reverse"],
                               key: ingredients[key]["mean"]})
        record.update(pdockq2_mean_ptm=ok["scores"]["ingredients"]["pdockq2_mean_ptm"],
                      pdockq2_x=ok["scores"]["ingredients"]["pdockq2_x"],
                      max_abs_diff_vs_published=ok["scores"]["max_abs_diff_vs_published"])
        record["quadrant"] = quadrant(record["ipsae_d0res"], record["pdockq2"])
        record["afdb_pass"] = record["quadrant"] == "both_pass"
    if "diagnose" in ok:
        record["n_green"] = ok["diagnose"]["n_green"]
        if record.get("quadrant") is None:
            record["quadrant"] = ok["diagnose"]["quadrant"]
            record["afdb_pass"] = record["quadrant"] == "both_pass"
        loc = ok["diagnose"].get("localisation")
        if loc:
            record.update(fraction_low_plddt_pairs=loc["fraction_low_plddt_pairs"],
                          pdockq2_core=loc["pdockq2_core"], localisation_reading=loc["reading"],
                          pdockq_inflated_by_overlap=loc.get("pdockq_inflated_by_overlap"),
                          lis_sparse_support=loc.get("lis_sparse_support"))
        readings = ok["diagnose"].get("readings")
        if readings:
            record.update({k: readings[k] for k in ("reading_overlap", "reading_low_confidence_interface",
                                                    "reading_uncertain_placement", "reading_no_pattern")})
            if record.get("contact_pae_median") is None:
                record["contact_pae_median"] = readings["contact_pae_median"]
            for prefix in ("ipsae", "iptm"):
                top = readings.get(f"{prefix}_top") or {}
                if top.get("defined"):
                    record.update({f"{prefix}_top_residue": top["residue"],
                                   f"{prefix}_top_direction": top["direction"],
                                   f"{prefix}_top_at_interface": top["at_interface"],
                                   f"{prefix}_top_partner_distance": top["partner_distance"],
                                   f"{prefix}_profile_flat": top.get("profile_flat"),
                                   f"{prefix}_top_n_pairs": top.get("n_pairs"),
                                   f"{prefix}_patch_size": top["patch_size"],
                                   f"{prefix}_patch_interface_fraction": top["patch_interface_fraction"]})
                    if prefix == "iptm":
                        record["iptm_top_row_fraction_pae_ge10"] = top["row_fraction_pae_ge10"]
            if loc["driver"]:
                d = loc["driver"]
                record.update(driver_segment=f"{d['chain']}:{d['residues']}", driver_effect=d["effect"],
                              driver_mean_plddt=d["mean_plddt"], driver_mean_contact_pae=d["mean_contact_pae"])
    if "reference" in ok:
        record["pdb_id"] = ok["reference"]["pdb_id"]
    if "accuracy" in ok:
        best = ok["accuracy"]["best"]
        record.update(native_chains="".join(best["native_chains"]), n_pairs_scored=ok["accuracy"]["n_pairs_scored"],
                      **{k: best.get(k) for k in ("dockq", "dockq_class", "fnat", "irmsd", "lrmsd",
                                                  "interface_lddt_ca", "lddt_ca", "complex_tm_score",
                                                  "min_model_coverage", "min_sequence_identity")})
        if best.get("chains"):
            record["min_chain_tm_score"] = min(c["tm_score"] for c in best["chains"].values())
    record["errors"] = "; ".join(errors)
    record = {column: record.get(column) for column in RECORD_COLUMNS}
    _write_json(directory / "record.json", record)
    return record


def write_cohort(run_dir: Path, out: Optional[Path] = None) -> Path:
    """One TSV row per dimer directory under `run_dir`."""
    out = out or run_dir / "cohort.tsv"
    records = [step_collate(d) for d in sorted(run_dir.iterdir()) if d.is_dir() and (d / "model.cif").exists()]
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RECORD_COLUMNS, delimiter="\t")
        writer.writeheader()
        for record in records:
            writer.writerow({k: ("" if v is None else v) for k, v in record.items()})
    return out


# -- the whole chain for one dimer, and for a manifest -----------------------

ALL_STEPS = ("fetch", "verify", "interface", "scores", "diagnose", "views", "reference", "accuracy")


def run_one(row: Dict[str, str], run_dir: Path, steps: Sequence[str] = ALL_STEPS,
            force: bool = False) -> Dict[str, Any]:
    """Run the chain for one manifest row. Finished steps are skipped, failed ones recorded."""
    model_id = row["model_id"]
    directory = run_dir / model_id
    directory.mkdir(parents=True, exist_ok=True)
    cif, pae = model_paths(directory)
    pdb_id = (row.get("pdb_id") or "").strip()

    def done(name: str) -> bool:
        data = _read_json(directory / name)
        return not force and bool(data) and data.get("status") == "ok"

    actions: Dict[str, Tuple[str, Callable[[], Any]]] = {
        "fetch": ("source.json", lambda: step_fetch(model_id, directory, row.get("tar") or None,
                                                    row.get("kind") or "homodimers",
                                                    row.get("tar_path") or None)),
        "verify": ("verify.json", lambda: step_verify(model_id, cif, pae, directory / "verify.json")),
        "interface": ("interface.json", lambda: step_interface(model_id, cif, pae, directory / "interface.json")),
        "scores": ("scores.json", lambda: step_scores(model_id, cif, pae, directory / "scores.json")),
        "diagnose": ("diagnosis.json", lambda: step_diagnose(model_id, cif, pae, directory / "diagnosis.json",
                                                             directory / "report.txt")),
        "views": ("figures/views.json", lambda: step_views(model_id, cif, pae, directory / "figures")),
        "reference": ("reference.json", lambda: step_reference(model_id, pdb_id, directory,
                                                               row.get("assembly") or None)),
        "accuracy": ("accuracy.json", lambda: step_accuracy(model_id, cif, directory / "reference.cif",
                                                            directory / "accuracy.json")),
    }
    for step in steps:
        target, action = actions[step]
        if step in ("reference", "accuracy") and not pdb_id:
            continue
        if done(target):
            continue
        if step != "fetch" and not (cif.exists() and pae.exists()):
            break
        try:
            action()
        except Exception as error:
            _write_json(directory / target, {
                "step": step, "schema": SCHEMA_VERSION, "model_id": model_id, "status": "failed",
                "error": f"{type(error).__name__}: {error}",
                "traceback": traceback.format_exc(limit=4)})
            if step in ("fetch", "verify"):
                break
    return step_collate(directory)


def read_manifest(path: Path) -> List[Dict[str, str]]:
    """TSV with a `model_id` column and optional `pdb_id`, `tar`, `kind`, `assembly`,
    `tar_path` (a local tar to read instead of the network). Other columns are ignored."""
    with path.open() as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t") if row.get("model_id")]


def run_manifest(manifest: Path, run_dir: Path, steps: Sequence[str] = ALL_STEPS,
                 workers: int = 4, force: bool = False) -> Path:
    import concurrent.futures as futures

    rows = read_manifest(manifest)
    run_dir.mkdir(parents=True, exist_ok=True)
    with futures.ProcessPoolExecutor(workers) as pool:
        jobs = {pool.submit(run_one, row, run_dir, steps, force): row["model_id"] for row in rows}
        for n, job in enumerate(futures.as_completed(jobs), 1):
            record = job.result()
            print(f"[{n}/{len(rows)}] {jobs[job]} {record.get('quadrant') or '-'} "
                  f"dockq={record.get('dockq')} {record.get('errors') or ''}", flush=True)
    return write_cohort(run_dir)


# -- command line ------------------------------------------------------------

def _model_args(parser: argparse.ArgumentParser, out_name: str) -> None:
    parser.add_argument("dir", type=Path, help="dimer directory holding model.cif and pae.json")
    parser.add_argument("--cif", type=Path, help="mmCIF path (default: DIR/model.cif)")
    parser.add_argument("--pae", type=Path, help="PAE JSON path (default: DIR/pae.json)")
    parser.add_argument("--out", type=Path, help=f"output path (default: DIR/{out_name})")
    parser.add_argument("--model-id", help="model ID (default: the directory name)")


def _resolve(args, out_name: str) -> Tuple[str, Path, Path, Path]:
    cif, pae = model_paths(args.dir)
    return (args.model_id or args.dir.name, args.cif or cif, args.pae or pae, args.out or args.dir / out_name)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="dimerdx", description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("fetch", help="get model.cif and pae.json (AFDB API, then FTP)")
    p.add_argument("model_id")
    p.add_argument("dir", type=Path)
    p.add_argument("--tar", help="FTP tar name, e.g. chunk_2747 (needed for unreleased models)")
    p.add_argument("--kind", default="homodimers", choices=("homodimers", "heterodimers"))
    p.add_argument("--tar-path", type=Path,
                   help="full path of the tar on a local or mounted filesystem; skips the network")

    p = sub.add_parser("locate", help="find FTP metadata rows (tar names, scores) for model IDs")
    p.add_argument("ids", type=Path, help="text file, one model ID per line")
    p.add_argument("--kind", default="homodimers", choices=("homodimers", "heterodimers"))
    p.add_argument("--out", type=Path, required=True, help="TSV to write")

    for name, out_name, text in (("verify", "verify.json", "check the model is a consistent dimer"),
                                 ("interface", "interface.json", "detect the interface"),
                                 ("scores", "scores.json", "compute the seven confidence values"),
                                 ("diagnose", "diagnosis.json", "bands, AFDB rule, disagreements")):
        _model_args(sub.add_parser(name, help=text), out_name)

    p = sub.add_parser("views", help="save the notebook figures as PNG")
    _model_args(p, "figures/")

    p = sub.add_parser("reference", help="download a PDB entry and list contacting chain pairs")
    p.add_argument("pdb_id")
    p.add_argument("dir", type=Path)
    p.add_argument("--assembly", help="expand this biological assembly first, e.g. 1")
    p.add_argument("--model-id")

    p = sub.add_parser("accuracy", help="DockQ v2, lDDT and TM-score against the reference")
    p.add_argument("dir", type=Path)
    p.add_argument("--cif", type=Path)
    p.add_argument("--reference", type=Path, help="reference mmCIF (default: DIR/reference.cif)")
    p.add_argument("--pair", action="append", help="native chain pair such as A,B; repeatable")
    p.add_argument("--out", type=Path)
    p.add_argument("--model-id")

    p = sub.add_parser("collate", help="merge one dimer's step outputs into record.json")
    p.add_argument("dir", type=Path)

    p = sub.add_parser("cohort", help="write one TSV row per dimer directory in a run")
    p.add_argument("run_dir", type=Path)
    p.add_argument("--out", type=Path)

    p = sub.add_parser("run", help="run the chain for every row of a manifest TSV")
    p.add_argument("manifest", type=Path)
    p.add_argument("run_dir", type=Path)
    p.add_argument("--steps", default=",".join(ALL_STEPS))
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--force", action="store_true", help="redo steps that already succeeded")

    args = parser.parse_args(argv)
    command = args.command
    if command == "fetch":
        result = step_fetch(args.model_id, args.dir, args.tar, args.kind, args.tar_path)
    elif command == "locate":
        ids = [line.strip() for line in args.ids.read_text().splitlines() if line.strip()]
        rows = locate(ids, args.kind)
        columns = list(next(iter(rows.values()))) if rows else ["modelEntityId"]
        with args.out.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows.values())
        result = {"found": len(rows), "asked": len(ids), "out": str(args.out)}
    elif command == "verify":
        model_id, cif, pae, out = _resolve(args, "verify.json")
        result = step_verify(model_id, cif, pae, out)
    elif command == "interface":
        model_id, cif, pae, out = _resolve(args, "interface.json")
        result = step_interface(model_id, cif, pae, out)
    elif command == "scores":
        model_id, cif, pae, out = _resolve(args, "scores.json")
        result = step_scores(model_id, cif, pae, out)
    elif command == "diagnose":
        model_id, cif, pae, out = _resolve(args, "diagnosis.json")
        result = step_diagnose(model_id, cif, pae, out, out.parent / "report.txt")
    elif command == "views":
        model_id, cif, pae, out = _resolve(args, "figures")
        result = step_views(model_id, cif, pae, out)
    elif command == "reference":
        result = step_reference(args.model_id or args.dir.name, args.pdb_id, args.dir, args.assembly)
    elif command == "accuracy":
        pairs = [pair.split(",") for pair in args.pair] if args.pair else None
        result = step_accuracy(args.model_id or args.dir.name, args.cif or args.dir / "model.cif",
                               args.reference or args.dir / "reference.cif",
                               args.out or args.dir / "accuracy.json", pairs)
    elif command == "collate":
        result = step_collate(args.dir)
    elif command == "cohort":
        result = {"out": str(write_cohort(args.run_dir, args.out))}
    else:
        result = {"out": str(run_manifest(args.manifest, args.run_dir, args.steps.split(","),
                                          args.workers, args.force))}
    summary = {k: v for k, v in result.items()
               if k not in ("pairs", "bands", "published_in_mmcif", "traceback", "directional")}
    # For a person at a terminal: rounded. The files it summarises are full precision.
    print(json.dumps(_display(json.loads(json.dumps(summary, default=_jsonable))), indent=1))
    return 0 if result.get("status", "ok") == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
