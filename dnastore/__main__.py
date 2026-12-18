"""Command line interface.

  python -m dnastore encode  <file> --type image --out outdir
  python -m dnastore simulate <outdir>/oligos.fasta --manifest <outdir>/manifest.json --out reads.fastq
  python -m dnastore decode  reads.fastq --manifest <outdir>/manifest.json --out outdir
  python -m dnastore web     [--port 8000]
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys

from .codec import (DATA_TYPES, DecodeFailure, Params, decode, encode, manifest_json,
                    parse_reads, write_csv, write_fasta)
from .simulate import simulate_reads, to_fastq


def read_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return f.read()


def main(argv=None):
    ap = argparse.ArgumentParser(prog="dnastore")
    sub = ap.add_subparsers(dest="cmd", required=True)

    e = sub.add_parser("encode", help="file -> DNA oligos")
    e.add_argument("input")
    e.add_argument("--type", default="binary", choices=DATA_TYPES)
    e.add_argument("--out", default="encoded")
    e.add_argument("--nuss", type=int, default=12, help="14-bit symbols per oligo (multiple of 3); 12 -> 102 nt payload")
    e.add_argument("--inner-red", type=int, default=2, help="inner RS redundancy N-K")
    e.add_argument("--outer-red", type=float, default=0.30, help="outer RS redundancy (n-k)/n")
    e.add_argument("--index-len", type=int, default=4, help="index length in 6-bit symbols")
    e.add_argument("--seed", type=int, default=1)

    s = sub.add_parser("simulate", help="oligos -> simulated sequencing reads")
    s.add_argument("oligos")
    s.add_argument("--out", default="reads.fastq")
    s.add_argument("--coverage", type=float, default=30)
    s.add_argument("--dropout", type=float, default=0.02)
    s.add_argument("--sub", type=float, default=0.005)
    s.add_argument("--ins", type=float, default=0.0005)
    s.add_argument("--dele", type=float, default=0.001)
    s.add_argument("--seed", type=int, default=0)

    d = sub.add_parser("decode", help="reads -> original file")
    d.add_argument("reads")
    d.add_argument("--manifest", required=True)
    d.add_argument("--out", default="decoded")

    w = sub.add_parser("web", help="start the drag-and-drop website")
    w.add_argument("--host", default="127.0.0.1")
    w.add_argument("--port", type=int, default=8000)

    a = ap.parse_args(argv)
    if a.cmd == "encode":
        with open(a.input, "rb") as f:
            data = f.read()
        name = os.path.basename(a.input)
        p = Params(nuss=a.nuss, l=a.index_len, inner_red=a.inner_red, outer_red=a.outer_red, seed=a.seed)
        res = encode(data, name, a.type, p)
        os.makedirs(a.out, exist_ok=True)
        for fn, txt in [("oligos.fasta", write_fasta(res)), ("oligos.csv", write_csv(res)),
                        ("manifest.json", manifest_json(res, data, name, a.type))]:
            with open(os.path.join(a.out, fn), "w") as f:
                f.write(txt)
        print(json.dumps(res.stats, indent=2))
    elif a.cmd == "simulate":
        oligos = parse_reads(read_text(a.oligos))
        reads, st = simulate_reads(oligos, a.coverage, a.dropout, p_sub=a.sub, p_ins=a.ins, p_del=a.dele, seed=a.seed)
        with open(a.out, "w") as f:
            f.write(to_fastq(reads))
        print(json.dumps(st, indent=2))
    elif a.cmd == "decode":
        man = json.loads(read_text(a.manifest))
        try:
            out = decode(parse_reads(read_text(a.reads)), Params.from_dict(man["params"]))
        except DecodeFailure as exc:
            print("DECODING FAILED:", exc, file=sys.stderr)
            print(json.dumps(exc.stats, indent=2), file=sys.stderr)
            return 1
        os.makedirs(a.out, exist_ok=True)
        path = os.path.join(a.out, os.path.basename(out["filename"]) or "recovered.bin")
        with open(path, "wb") as f:
            f.write(out["data"])
        print(json.dumps(out["stats"], indent=2))
        print("written:", path, "| sha256 ok:", out["sha256_ok"])
    elif a.cmd == "web":
        import uvicorn
        print(f"Open http://{a.host}:{a.port} in your browser")
        uvicorn.run("dnastore.web:app", host=a.host, port=a.port)
    return 0


if __name__ == "__main__":
    sys.exit(main())
