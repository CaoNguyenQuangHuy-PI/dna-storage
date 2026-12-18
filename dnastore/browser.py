"""Bridge between the static web page (Pyodide) and the dnastore codec.

Every function takes plain bytes/str/numbers from JavaScript and returns a JSON
string plus, where needed, output files kept in OUT for the page to download.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import zipfile

from .codec import (DATA_TYPES, DecodeFailure, Params, decode, encode, manifest_json,
                    parse_reads, write_csv, write_fasta)
from .simulate import simulate_reads, to_fastq

OUT: dict[str, bytes] = {}


def _bytes(x) -> bytes:
    return bytes(x.to_py()) if hasattr(x, "to_py") else bytes(x)


def _maybe_gunzip(data: bytes) -> bytes:
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def options() -> str:
    lengths = []
    for nuss in range(3, 25, 3):
        p = Params(nuss=nuss)
        p.check()
        lengths.append({"nuss": nuss, "payload_nt": p.payload_nt, "oligo_nt": p.oligo_nt})
    return json.dumps({"data_types": DATA_TYPES, "lengths": lengths})


def api_encode(data, name: str, data_type: str, nuss: int, inner_red: int, outer_red: float) -> str:
    data = _bytes(data)
    name = os.path.basename(name or "file.bin")
    try:
        res = encode(data, name, data_type, Params(nuss=int(nuss), inner_red=int(inner_red), outer_red=float(outer_red)))
    except ValueError as exc:
        return json.dumps({"error": str(exc)})
    manifest = manifest_json(res, data, name, data_type)
    fasta = write_fasta(res)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("oligos.fasta", fasta)
        z.writestr("oligos.csv", write_csv(res))
        z.writestr("manifest.json", manifest)
    base = os.path.splitext(name)[0]
    OUT.clear()
    OUT.update({f"{base}_dna.zip": buf.getvalue(), f"{base}_oligos.fasta": fasta.encode(),
                f"{base}_manifest.json": manifest.encode()})
    return json.dumps({"stats": res.stats, "params": res.params.to_dict(), "preview": res.oligos[:5],
                       "files": list(OUT), "manifest": json.loads(manifest)}, default=str)


def api_simulate(data, coverage, dropout, p_sub, p_ins, p_del, seed=0) -> str:
    seqs = parse_reads(_maybe_gunzip(_bytes(data)).decode("utf-8", "replace"))
    if not seqs:
        return json.dumps({"error": "Không tìm thấy sequence nào trong tệp"})
    reads, st = simulate_reads(seqs, float(coverage), float(dropout), p_sub=float(p_sub),
                               p_ins=float(p_ins), p_del=float(p_del), seed=int(seed))
    OUT.clear()
    OUT["simulated_reads.fastq.gz"] = gzip.compress(to_fastq(reads).encode(), compresslevel=3)
    return json.dumps({"stats": st, "files": list(OUT)}, default=str)


def api_decode(reads, manifest) -> str:
    try:
        man = json.loads(_maybe_gunzip(_bytes(manifest)).decode("utf-8"))
        params = Params.from_dict(man["params"])
    except Exception:
        return json.dumps({"ok": False, "error": "manifest.json không hợp lệ", "stats": {}})
    seqs = parse_reads(_maybe_gunzip(_bytes(reads)).decode("utf-8", "replace"))
    try:
        out = decode(seqs, params)
    except DecodeFailure as exc:
        return json.dumps({"ok": False, "error": str(exc), "stats": exc.stats}, default=str)
    except ValueError as exc:
        return json.dumps({"ok": False, "error": str(exc), "stats": {}})
    name = os.path.basename(out["filename"]) or "recovered.bin"
    OUT.clear()
    OUT[name] = out["data"]
    return json.dumps({"ok": out["sha256_ok"], "filename": name, "data_type": out["data_type"], "size": out["size"],
                       "sha256": hashlib.sha256(out["data"]).hexdigest(), "stats": out["stats"], "files": [name]},
                      default=str)


def get_file(name: str) -> bytes:
    return OUT[name]
