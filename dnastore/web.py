"""FastAPI backend for the drag-and-drop website."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import tempfile
import uuid
import zipfile

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse

from .codec import (DATA_TYPES, DecodeFailure, Params, decode, encode, manifest_json,
                    parse_reads, write_csv, write_fasta)
from .simulate import simulate_reads, to_fastq

app = FastAPI(title="DNA data storage encoder/decoder")
STORE = os.path.join(tempfile.gettempdir(), "dnastore_results")
os.makedirs(STORE, exist_ok=True)
STATIC = os.path.join(os.path.dirname(__file__), "static")
from fastapi.staticfiles import StaticFiles  # noqa: E402
app.mount("/static", StaticFiles(directory=STATIC), name="static")
MAX_UPLOAD = int(os.environ.get("DNASTORE_MAX_MB", "20")) * 1024 * 1024


def _save(name: str, data: bytes) -> str:
    rid = uuid.uuid4().hex
    d = os.path.join(STORE, rid)
    os.makedirs(d)
    with open(os.path.join(d, os.path.basename(name)), "wb") as f:
        f.write(data)
    return f"/api/download/{rid}/{os.path.basename(name)}"


async def _read(upload: UploadFile) -> bytes:
    data = await upload.read()
    if len(data) > MAX_UPLOAD:
        raise HTTPException(413, f"file larger than {MAX_UPLOAD // 1024 // 1024} MB")
    if upload.filename and upload.filename.endswith(".gz"):
        data = gzip.decompress(data)
    return data


@app.get("/", response_class=HTMLResponse)
def index():
    with open(os.path.join(STATIC, "index.html"), encoding="utf-8") as f:
        return f.read()


@app.get("/api/options")
def options():
    lengths = []
    for nuss in range(3, 25, 3):
        p = Params(nuss=nuss)
        p.check()
        lengths.append({"nuss": nuss, "payload_nt": p.payload_nt, "oligo_nt": p.oligo_nt})
    return {"data_types": DATA_TYPES, "lengths": lengths}


@app.post("/api/encode")
async def api_encode(file: UploadFile = File(...), data_type: str = Form("binary"),
                     nuss: int = Form(12), inner_red: int = Form(2), outer_red: float = Form(0.30)):
    data = await file.read()
    if len(data) > MAX_UPLOAD:
        raise HTTPException(413, "file too large")
    name = file.filename or "file.bin"
    try:
        res = encode(data, name, data_type, Params(nuss=nuss, inner_red=inner_red, outer_red=outer_red))
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    manifest = manifest_json(res, data, name, data_type)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("oligos.fasta", write_fasta(res))
        z.writestr("oligos.csv", write_csv(res))
        z.writestr("manifest.json", manifest)
    base = os.path.splitext(name)[0]
    return {
        "stats": res.stats, "params": res.params.to_dict(),
        "preview": res.oligos[:5],
        "zip_url": _save(f"{base}_dna.zip", buf.getvalue()),
        "fasta_url": _save(f"{base}_oligos.fasta", write_fasta(res).encode()),
        "manifest_url": _save(f"{base}_manifest.json", manifest.encode()),
        "manifest": json.loads(manifest),
    }


@app.post("/api/simulate")
async def api_simulate(oligos: UploadFile = File(...), coverage: float = Form(30), dropout: float = Form(0.02),
                       p_sub: float = Form(0.005), p_ins: float = Form(0.0005), p_del: float = Form(0.001),
                       seed: int = Form(0)):
    seqs = parse_reads((await _read(oligos)).decode("utf-8", "replace"))
    if not seqs:
        raise HTTPException(400, "no sequences found")
    reads, st = simulate_reads(seqs, coverage, dropout, p_sub=p_sub, p_ins=p_ins, p_del=p_del, seed=seed)
    data = gzip.compress(to_fastq(reads).encode(), compresslevel=3)
    return {"stats": st, "fastq_url": _save("simulated_reads.fastq.gz", data)}


@app.post("/api/decode")
async def api_decode(reads: UploadFile = File(...), manifest: UploadFile = File(...)):
    try:
        man = json.loads((await _read(manifest)).decode("utf-8"))
        params = Params.from_dict(man["params"])
    except Exception:
        raise HTTPException(400, "manifest.json is not valid")
    seqs = parse_reads((await _read(reads)).decode("utf-8", "replace"))
    try:
        out = decode(seqs, params)
    except DecodeFailure as exc:
        return JSONResponse({"ok": False, "error": str(exc), "stats": exc.stats})
    except ValueError as exc:
        return JSONResponse({"ok": False, "error": str(exc), "stats": {}})
    name = os.path.basename(out["filename"]) or "recovered.bin"
    return {"ok": out["sha256_ok"], "filename": name, "data_type": out["data_type"], "size": out["size"],
            "sha256": hashlib.sha256(out["data"]).hexdigest(), "stats": out["stats"],
            "file_url": _save(name, out["data"])}


@app.get("/api/download/{rid}/{name}")
def download(rid: str, name: str):
    if not rid.isalnum():
        raise HTTPException(404)
    path = os.path.join(STORE, rid, os.path.basename(name))
    if not os.path.isfile(path):
        raise HTTPException(404)
    return FileResponse(path, filename=os.path.basename(name))
