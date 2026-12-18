import os, time, numpy as np
from dnastore.codec import encode, decode, Params, parse_reads, write_fasta, DecodeFailure
from dnastore.simulate import simulate_reads, to_fastq

def run(size, params, sim, seed=0):
    data = np.random.default_rng(seed).bytes(size)
    t = time.time()
    res = encode(data, "test.bin", "binary", params)
    te = time.time() - t
    reads, ss = simulate_reads(res.oligos, seed=seed, **sim)
    reads = parse_reads(to_fastq(reads))
    t = time.time()
    out = decode(reads, Params.from_dict(res.params.to_dict()))
    td = time.time() - t
    assert out["data"] == data and out["sha256_ok"]
    return res, out, te, td, ss

def test_small_clean():
    run(2000, Params(), dict(coverage=10, dropout=0, p_sub=0, p_ins=0, p_del=0))

def test_small_noisy_rc():
    run(5000, Params(), dict(coverage=20, dropout=0.05, p_sub=0.005, p_ins=0.0005, p_del=0.001, revcomp_frac=0.5), seed=3)

def test_short_oligos():
    run(3000, Params(nuss=6, inner_red=3, outer_red=0.4), dict(coverage=15, dropout=0.1, p_sub=0.01), seed=4)

def test_too_much_loss_fails():
    try:
        run(3000, Params(outer_red=0.1), dict(coverage=10, dropout=0.4), seed=5)
    except DecodeFailure:
        return
    raise AssertionError("expected failure")

if __name__ == "__main__":
    for f in [test_small_clean, test_small_noisy_rc, test_short_oligos, test_too_much_loss_fails]:
        t = time.time(); f(); print(f.__name__, "ok", round(time.time()-t, 2))
    res, out, te, td, ss = run(200_000, Params(), dict(coverage=30, dropout=0.02, p_sub=0.005, p_ins=0.0005, p_del=0.001), seed=7)
    print("200kB:", res.stats, ss, "encode s", round(te,1), "decode s", round(td,1))
    print({k: v for k, v in out["stats"].items() if k != "blocks"}, out["stats"]["blocks"])
