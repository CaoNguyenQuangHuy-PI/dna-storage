"""DNA storage channel simulator: synthesis dropout, uneven PCR/sequencing
coverage and substitution / insertion / deletion errors, written as FASTQ."""
from __future__ import annotations

import numpy as np

from .codec import revcomp

BASES = np.array(list("ACGT"))


def simulate_reads(oligos, coverage=30.0, dropout=0.02, coverage_sigma=0.5,
                   p_sub=0.005, p_ins=0.0005, p_del=0.001, revcomp_frac=0.0, seed=0):
    """Return a list of reads sampled from the oligo pool.

    coverage: mean reads per oligo; coverage_sigma: log-normal spread of copy
    numbers; dropout: fraction of oligos lost entirely; p_*: per-nucleotide
    error rates.
    """
    rng = np.random.default_rng(seed)
    m = len(oligos)
    lam = coverage * rng.lognormal(-coverage_sigma ** 2 / 2, coverage_sigma, m)
    lam[rng.random(m) < dropout] = 0
    n_reads = rng.poisson(lam).astype(np.intp)  # intp: np.repeat needs native ints (32-bit in the browser)
    src = np.repeat(np.arange(m), n_reads)
    rng.shuffle(src)
    reads = []
    p_any = p_sub + p_ins + p_del
    for i in src:
        s = oligos[i]
        events = rng.random(len(s)) < p_any
        if events.any():
            out = []
            kinds = rng.random(len(s))
            for j, c in enumerate(s):
                if not events[j]:
                    out.append(c)
                    continue
                u = kinds[j] * p_any
                if u < p_sub:
                    out.append(BASES[(("ACGT".index(c)) + rng.integers(1, 4)) % 4])
                elif u < p_sub + p_ins:
                    out.append(c + BASES[rng.integers(0, 4)])
                # else: deletion
            s = "".join(out)
        if revcomp_frac and rng.random() < revcomp_frac:
            s = revcomp(s)
        reads.append(s)
    return reads, {"oligos": m, "oligos_dropped": int((lam == 0).sum()),
                   "oligos_never_read": int((n_reads == 0).sum()), "reads": len(reads)}


def to_fastq(reads) -> str:
    out = []
    for i, r in enumerate(reads):
        out.append(f"@sim_read_{i}\n{r}\n+\n{'I' * len(r)}")
    return "\n".join(out) + "\n"
