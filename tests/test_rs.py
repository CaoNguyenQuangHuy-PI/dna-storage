import numpy as np, time
from dnastore.gf import GF6, GF14, ReedSolomon, RSDecodeError

def roundtrip(gf, n, k, trials, rng):
    rs = ReedSolomon(gf, n, k)
    for _ in range(trials):
        msg = rng.integers(0, gf.q, size=(1, k))
        cw = rs.encode(msg)[0]
        assert not rs.syndromes(cw).any()
        e = rng.integers(0, rs.nsym + 1)
        nerr = rng.integers(0, (rs.nsym - e) // 2 + 1)
        pos = rng.permutation(n)
        er, ep = pos[:e], pos[e:e + nerr]
        bad = cw.copy()
        bad[er] = rng.integers(0, gf.q, size=e)
        bad[ep] ^= rng.integers(1, gf.q, size=nerr)
        fixed, nu = rs.decode(bad, er)
        assert np.array_equal(fixed, cw), (n, k, e, nerr)
        assert nu == nerr

def test_inner():
    rng = np.random.default_rng(0)
    for n, k in [(34, 32), (35, 32), (40, 30), (63, 50)]:
        roundtrip(GF6, n, k, 200, rng)

def test_outer_small():
    rng = np.random.default_rng(1)
    roundtrip(GF14, 300, 200, 30, rng)

def test_too_many_errors_detected():
    rng = np.random.default_rng(2)
    rs = ReedSolomon(GF6, 34, 32)
    fails = 0
    for _ in range(200):
        cw = rs.encode(rng.integers(0, 64, (1, 32)))[0]
        bad = cw.copy(); p = rng.permutation(34)[:2]; bad[p] ^= rng.integers(1, 64, 2)
        try:
            fixed, _ = rs.decode(bad)
            assert not np.array_equal(fixed, cw) or False
        except RSDecodeError:
            fails += 1
    assert fails > 0

if __name__ == "__main__":
    t = time.time(); test_inner(); test_outer_small(); test_too_many_errors_detected(); print("ok", time.time() - t)
