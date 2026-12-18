"""Encoder and decoder following Meiser et al., "Reading and writing digital data
in DNA", Nature Protocols 15, 86-101 (2020), doi:10.1038/s41596-019-0244-5.

Encoding steps (Fig. 2a of the paper):
  1. randomise the data by XOR with a pseudorandom sequence
  2. fragment the data into k pieces per block (nuss outer symbols of mo=14 bit)
  3. add n-k outer Reed-Solomon redundancy sequences per block (GF(2^14))
  4. prepend an index of l symbols of mi=6 bit (default 24 bit)
  5. add N-K inner Reed-Solomon symbols to each sequence (GF(2^6))
  6. map 2 bits to one nucleotide (00 A, 01 C, 10 G, 11 T) and add primers 0F / 0R'
Decoding reverses these steps, choosing the most frequent inner-decoded
candidate for each index and then correcting lost sequences with the outer code.
"""
from __future__ import annotations

import hashlib
import json
import math
import struct
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field

import numpy as np

from .gf import GF6, GF14, ReedSolomon, RSDecodeError

MI, MO = 6, 14
MAX_OUTER_N = (1 << MO) - 1  # 16383
MAX_INNER_N = (1 << MI) - 1  # 63

# Table 1 of the paper (5'->3'). The oligo is 0F + payload + reverse complement of 0R.
PRIMER_0F = "ACACGACGCTCTTCCGATCT"
PRIMER_0R = "AGACGTGTGCTCTTCCGATCT"

NT = np.array(list("ACGT"))
_NT_LUT = np.full(256, -1, dtype=np.int64)
for _i, _c in enumerate(b"ACGT"):
    _NT_LUT[_c] = _i

DATA_TYPES = ["text", "image", "audio", "video", "document", "archive", "binary"]
MAGIC = b"DNAS"
HEADER_VERSION = 1


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


PRIMER_0R_RC = revcomp(PRIMER_0R)


# ---------------------------------------------------------------- bit helpers
def to_bits(vals: np.ndarray, width: int) -> np.ndarray:
    vals = np.asarray(vals, dtype=np.int64)
    shifts = np.arange(width - 1, -1, -1)
    return ((vals[..., None] >> shifts) & 1).reshape(*vals.shape[:-1], -1)


def from_bits(bits: np.ndarray, width: int) -> np.ndarray:
    bits = np.asarray(bits, dtype=np.int64)
    b = bits.reshape(*bits.shape[:-1], -1, width)
    return b @ (1 << np.arange(width - 1, -1, -1))


# ---------------------------------------------------------------- parameters
@dataclass
class Params:
    nuss: int = 12          # outer-code symbols (14 bit) per sequence
    l: int = 4              # index length in 6-bit symbols (24 bit)
    inner_red: int = 2      # N - K
    outer_red: float = 0.30  # (n - k) / n, fraction of sequences that may be lost
    seed: int = 1           # seed of the pseudorandom randomisation sequence
    # derived
    K: int = 0
    N: int = 0
    n: int = 0
    k: int = 0
    numblocks: int = 0
    payload_bytes: int = 0

    @property
    def payload_nt(self) -> int:
        return self.N * MI // 2

    @property
    def oligo_nt(self) -> int:
        return self.payload_nt + len(PRIMER_0F) + len(PRIMER_0R)

    @property
    def data_bits_per_seq(self) -> int:
        return self.nuss * MO

    def check(self):
        if self.nuss <= 0 or (self.nuss * MO) % MI:
            raise ValueError("nuss must be a positive multiple of 3 so that nuss*14 is a multiple of 6")
        self.K = self.nuss * MO // MI + self.l  # constraint K*mi = nuss*mo + l*mi
        self.N = self.K + self.inner_red
        if self.N > MAX_INNER_N:
            raise ValueError(f"inner code length N={self.N} exceeds {MAX_INNER_N}; use a smaller nuss")
        if self.inner_red < 1:
            raise ValueError("inner redundancy N-K must be at least 1")
        if not 0 < self.outer_red < 1:
            raise ValueError("outer redundancy must be between 0 and 1")

    def plan(self, payload_bytes: int) -> "Params":
        self.check()
        self.payload_bytes = payload_bytes
        info_seqs = max(1, math.ceil(payload_bytes * 8 / self.data_bits_per_seq))
        k_max = math.floor(MAX_OUTER_N * (1 - self.outer_red))
        self.numblocks = math.ceil(info_seqs / k_max)
        self.k = math.ceil(info_seqs / self.numblocks)
        self.n = min(MAX_OUTER_N, max(self.k + 1, math.ceil(self.k / (1 - self.outer_red))))
        if self.numblocks * self.n > (1 << (MI * self.l)):
            raise ValueError("index too short for this many sequences; increase l")
        return self

    def to_dict(self):
        d = asdict(self)
        d.update(payload_nt=self.payload_nt, oligo_nt=self.oligo_nt, mi=MI, mo=MO)
        return d

    @classmethod
    def from_dict(cls, d):
        p = cls(**{k: d[k] for k in cls.__dataclass_fields__ if k in d})
        p.check()
        return p


def _random_mask(p: Params):
    rng = np.random.default_rng(p.seed)
    data_mask = rng.integers(0, 1 << MO, size=(p.numblocks, p.k, p.nuss))
    index_mask = rng.integers(0, 1 << MI, size=p.l)
    return data_mask, index_mask


# ---------------------------------------------------------------- header
def pack_payload(data: bytes, filename: str, data_type: str) -> bytes:
    name = filename.encode("utf-8")[:255]
    dtype = data_type.encode("utf-8")[:255]
    header = (MAGIC + bytes([HEADER_VERSION, len(dtype)]) + dtype + bytes([len(name)]) + name
              + struct.pack(">Q", len(data)) + hashlib.sha256(data).digest())
    return header + data


def unpack_payload(buf: bytes):
    if buf[:4] != MAGIC:
        raise ValueError("payload header not found (decoding produced wrong data)")
    pos = 5
    dl = buf[pos]; dtype = buf[pos + 1: pos + 1 + dl].decode("utf-8", "replace"); pos += 1 + dl
    nl = buf[pos]; name = buf[pos + 1: pos + 1 + nl].decode("utf-8", "replace"); pos += 1 + nl
    (size,) = struct.unpack(">Q", buf[pos: pos + 8]); pos += 8
    digest = buf[pos: pos + 32]; pos += 32
    data = buf[pos: pos + size]
    return {"data": data, "filename": name, "data_type": dtype, "size": size,
            "sha256_ok": len(data) == size and hashlib.sha256(data).digest() == digest}


# ---------------------------------------------------------------- encoding
@dataclass
class EncodeResult:
    params: Params
    payloads: list          # DNA payload per sequence (without primers), by index
    oligos: list            # full oligos with primers
    is_parity: np.ndarray   # True for outer-code redundancy sequences
    stats: dict = field(default_factory=dict)

    def manifest(self, filename: str, data_type: str, file_size: int, sha256: str) -> dict:
        p = self.params
        return {
            "scheme": "Meiser et al. 2020 Nature Protocols (RS inner/outer code)",
            "file": {"name": filename, "data_type": data_type, "size_bytes": file_size, "sha256": sha256},
            "params": p.to_dict(),
            "primers": {"0F": PRIMER_0F, "0R": PRIMER_0R, "0R_revcomp_in_oligo": PRIMER_0R_RC},
            "layout": "5'-[0F 20nt][index l*6 bit | data nuss*14 bit | inner RS (N-K)*6 bit][revcomp 0R 21nt]-3'",
            "stats": self.stats,
        }


def encode(data: bytes, filename: str = "file.bin", data_type: str = "binary", params: Params | None = None) -> EncodeResult:
    p = params or Params()
    payload = pack_payload(data, filename, data_type)
    p.plan(len(payload))

    # 1-2: bits -> 14-bit symbols -> (blocks, k, nuss), then XOR randomisation
    total_syms = p.numblocks * p.k * p.nuss
    bits = np.unpackbits(np.frombuffer(payload, dtype=np.uint8)).astype(np.int64)
    bits = np.concatenate([bits, np.zeros(total_syms * MO - len(bits), dtype=np.int64)])
    syms = from_bits(bits, MO).reshape(p.numblocks, p.k, p.nuss)
    data_mask, index_mask = _random_mask(p)
    syms ^= data_mask

    # 3: outer RS code across sequences, one codeword per symbol row
    outer = ReedSolomon(GF14, p.n, p.k)
    blocks = np.stack([outer.encode(syms[b].T).T for b in range(p.numblocks)])  # (B, n, nuss)
    seqs = blocks.reshape(-1, p.nuss)

    # 4: index (l symbols of 6 bit), masked to avoid long homopolymers in low indices
    idx = np.arange(len(seqs))
    idx_syms = from_bits(to_bits(idx[:, None], MI * p.l), MI) ^ index_mask
    data6 = from_bits(to_bits(seqs, MO), MI)

    # 5: inner RS code within each sequence
    inner = ReedSolomon(GF6, p.N, p.K)
    cws = inner.encode(np.concatenate([idx_syms, data6], axis=1))

    # 6: 2 bits per nucleotide, add primers
    nts = from_bits(to_bits(cws, MI), 2)
    payloads = ["".join(r) for r in NT[nts]]
    oligos = [PRIMER_0F + s + PRIMER_0R_RC for s in payloads]
    is_parity = np.tile(np.arange(p.n) >= p.k, p.numblocks)

    res = EncodeResult(p, payloads, oligos, is_parity)
    res.stats = sequence_stats(oligos, payloads, p, len(data))
    return res


def max_homopolymer(s: str) -> int:
    best = run = 1
    for a, b in zip(s, s[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best


def sequence_stats(oligos, payloads, p: Params, file_bytes: int) -> dict:
    gc = np.array([(s.count("G") + s.count("C")) / len(s) for s in payloads])
    hp = np.array([max_homopolymer(s) for s in payloads])
    total_nt = len(oligos) * p.oligo_nt
    return {
        "num_oligos": len(oligos),
        "num_data_oligos": p.numblocks * p.k,
        "num_outer_redundancy_oligos": p.numblocks * (p.n - p.k),
        "oligo_length_nt": p.oligo_nt,
        "payload_length_nt": p.payload_nt,
        "primer_lengths_nt": [len(PRIMER_0F), len(PRIMER_0R)],
        "index_bits": MI * p.l,
        "inner_ecc_symbols_per_oligo": p.N - p.K,
        "outer_ecc_oligos_per_block": p.n - p.k,
        "max_lost_oligos_per_block": p.n - p.k,
        "max_substitutions_per_oligo": (p.N - p.K) // 2,
        "total_synthesised_nt": total_nt,
        "bits_per_payload_nt": round(file_bytes * 8 / (len(oligos) * p.payload_nt), 4),
        "code_rate_bits_per_nt": round(2 * p.k / p.n * (p.K - p.l) / p.N, 4),
        "gc_content_mean": round(float(gc.mean()), 4),
        "gc_content_min": round(float(gc.min()), 4),
        "gc_content_max": round(float(gc.max()), 4),
        "max_homopolymer": int(hp.max()),
    }


# ---------------------------------------------------------------- reads
def parse_reads(text: str) -> list[str]:
    """Reads from FASTQ, FASTA, CSV (sequence column) or one sequence per line."""
    lines = [ln.strip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln]
    if not lines:
        return []
    if lines[0].startswith("@"):
        return [lines[i].upper() for i in range(1, len(lines), 4)]
    if lines[0].startswith(">"):
        out, cur = [], []
        for ln in lines:
            if ln.startswith(">"):
                if cur:
                    out.append("".join(cur).upper())
                cur = []
            else:
                cur.append(ln)
        if cur:
            out.append("".join(cur).upper())
        return out
    if "," in lines[0]:
        head = lines[0].lower().split(",")
        col = head.index("sequence") if "sequence" in head else None
        rows = lines[1:] if col is not None else lines
        col = col if col is not None else max(range(len(head)), key=lambda i: len(lines[0].split(",")[i]))
        return [r.split(",")[col].upper() for r in rows]
    return [ln.upper() for ln in lines]


def extract_payload(read: str, L: int, anchor: int = 12):
    """Cut the payload of length L out of a read, trying both orientations."""
    f_anchor, r_anchor = PRIMER_0F[-anchor:], PRIMER_0R_RC[:anchor]
    for r in (read, revcomp(read)):
        i = r.find(f_anchor, 0, len(PRIMER_0F) + 10)
        if i >= 0:
            start = i + anchor
            j = r.find(r_anchor, start + L - 5)
            if j >= 0:
                return r[start:j] if j - start == L else None  # indel: wrong length
            return r[start: start + L] if len(r) - start >= L else None
    if len(read) == L:
        return read
    if len(read) == L + len(PRIMER_0F) + len(PRIMER_0R):
        return read[len(PRIMER_0F): len(PRIMER_0F) + L]
    return None


# ---------------------------------------------------------------- decoding
def decode(reads: list[str], params: Params) -> dict:
    p = params
    p.check()
    L = p.payload_nt
    stats = {"reads_total": len(reads)}

    counts = Counter()
    for r in reads:
        s = extract_payload(r, L)
        if s is not None and set(s) <= set("ACGT"):
            counts[s] += 1
    stats["reads_with_payload"] = int(sum(counts.values()))
    stats["unique_payloads"] = len(counts)
    if not counts:
        raise ValueError("no read contained a payload of the expected length; check the parameters")

    uniq = list(counts.keys())
    weights = np.array([counts[s] for s in uniq])
    nts = _NT_LUT[np.frombuffer("".join(uniq).encode(), dtype=np.uint8)].reshape(len(uniq), L)
    cws = from_bits(to_bits(nts, 2), MI)  # (u, N)

    # inner decoding
    inner = ReedSolomon(GF6, p.N, p.K)
    synd = inner.syndromes(cws)
    ok = ~synd.any(axis=1)
    corrected = 0
    bad = np.nonzero(~ok)[0]
    if inner.nsym == 2 and len(bad):
        # vectorised single-error correction: S0 = Y, S1 = Y * alpha^p
        s0, s1 = synd[bad, 0], synd[bad, 1]
        cand = (s0 != 0) & (s1 != 0)
        pw = (GF6.log[s1] - GF6.log[s0]) % GF6.order
        cand &= pw < p.N
        rows, cols = bad[cand], p.N - 1 - pw[cand]
        trial = cws[rows].copy()
        trial[np.arange(len(rows)), cols] ^= s0[cand]
        good = ~inner.syndromes(trial).any(axis=1)
        cws[rows[good]] = trial[good]
        ok[rows[good]] = True
        corrected = int(weights[rows[good]].sum())
        bad = np.empty(0, dtype=np.int64)
    for i in bad:
        try:
            fixed, _ = inner.decode(cws[i], synd=synd[i])
            if not inner.syndromes(fixed).any():
                cws[i] = fixed
                ok[i] = True
                corrected += int(weights[i])
        except RSDecodeError:
            pass
    stats["reads_inner_ok_without_errors"] = int(weights[~synd.any(axis=1)].sum())
    stats["reads_inner_corrected"] = corrected
    stats["reads_inner_failed"] = int(weights[~ok].sum())

    # index and majority vote per index
    data_mask, index_mask = _random_mask(p)
    msgs = cws[ok, : p.K]
    w = weights[ok]
    idx = from_bits(to_bits(msgs[:, : p.l] ^ index_mask, MI), MI * p.l)[:, 0]
    total = p.numblocks * p.n
    votes = defaultdict(Counter)
    for i, row in enumerate(msgs[:, p.l:]):
        if idx[i] < total:
            votes[int(idx[i])][row.tobytes()] += int(w[i])
    stats["indices_recovered"] = len(votes)
    stats["indices_expected"] = total
    stats["indices_with_conflicting_candidates"] = sum(1 for v in votes.values() if len(v) > 1)

    seqs = np.zeros((total, p.nuss), dtype=np.int64)
    present = np.zeros(total, dtype=bool)
    for i, c in votes.items():
        row = np.frombuffer(c.most_common(1)[0][0], dtype=np.int64)
        seqs[i] = from_bits(to_bits(row, MI), MO)
        present[i] = True

    # outer decoding, block by block
    outer = ReedSolomon(GF14, p.n, p.k)
    seqs = seqs.reshape(p.numblocks, p.n, p.nuss)
    present = present.reshape(p.numblocks, p.n)
    info = np.zeros((p.numblocks, p.k, p.nuss), dtype=np.int64)
    block_stats = []
    for b in range(p.numblocks):
        erase = np.nonzero(~present[b])[0]
        bs = {"block": b, "lost_sequences": int(len(erase)), "max_correctable": p.n - p.k}
        if len(erase) > p.n - p.k:
            bs["status"] = "failed: too many lost sequences"
            block_stats.append(bs)
            stats["blocks"] = block_stats
            raise DecodeFailure(f"block {b}: {len(erase)} sequences lost, only {p.n - p.k} can be recovered", stats)
        rows = seqs[b].T.copy()  # (nuss, n)
        synd = outer.syndromes(rows)
        gamma = outer.erasure_locator(erase)
        errs = 0
        for r in range(p.nuss):
            try:
                fixed, nu = outer.decode(rows[r], erase, synd=synd[r], erase_loc=gamma)
            except RSDecodeError as exc:
                bs["status"] = f"failed: {exc}"
                block_stats.append(bs)
                stats["blocks"] = block_stats
                raise DecodeFailure(f"block {b}: outer code could not correct the errors", stats)
            rows[r] = fixed
            errs += nu
        bs["outer_symbol_errors_corrected"] = errs
        bs["status"] = "ok"
        block_stats.append(bs)
        info[b] = rows[:, : p.k].T
    stats["blocks"] = block_stats

    info ^= data_mask
    bits = to_bits(info.reshape(-1, 1), MO).reshape(-1)
    buf = np.packbits(bits[: (len(bits) // 8) * 8].astype(np.uint8)).tobytes()
    out = unpack_payload(buf)
    stats["sha256_ok"] = out["sha256_ok"]
    out["stats"] = stats
    return out


class DecodeFailure(Exception):
    def __init__(self, msg, stats):
        super().__init__(msg)
        self.stats = stats


# ---------------------------------------------------------------- file outputs
def write_fasta(res: EncodeResult) -> str:
    lines = []
    for i, s in enumerate(res.oligos):
        kind = "outer_ecc" if res.is_parity[i] else "data"
        lines.append(f">oligo_{i:07d} index={i} block={i // res.params.n} type={kind} len={len(s)}")
        lines.append(s)
    return "\n".join(lines) + "\n"


def write_csv(res: EncodeResult) -> str:
    p = res.params
    rows = ["name,index,block,type,length_nt,gc,sequence"]
    for i, s in enumerate(res.oligos):
        pl = res.payloads[i]
        gc = (pl.count("G") + pl.count("C")) / len(pl)
        kind = "outer_ecc" if res.is_parity[i] else "data"
        rows.append(f"oligo_{i:07d},{i},{i // p.n},{kind},{len(s)},{gc:.3f},{s}")
    return "\n".join(rows) + "\n"


def manifest_json(res: EncodeResult, data: bytes, filename: str, data_type: str) -> str:
    return json.dumps(res.manifest(filename, data_type, len(data), hashlib.sha256(data).hexdigest()), indent=2)
