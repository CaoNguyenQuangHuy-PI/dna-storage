"""Galois field GF(2^m) arithmetic and Reed-Solomon codes, vectorised with numpy.

The scheme of Meiser et al. (2020, Nature Protocols) uses two Reed-Solomon codes:
an outer code over GF(2^14) (mo = 14 bit symbols) across sequences and an inner
code over GF(2^6) (mi = 6 bit symbols) within each sequence.
"""
from __future__ import annotations

import numpy as np

# Primitive polynomials (including the x^m term).
PRIMITIVE_POLY = {
    6: 0b1000011,            # x^6 + x + 1
    14: 0b100010001000011,   # x^14 + x^10 + x^6 + x + 1
}


class GF:
    """Arithmetic in GF(2^m) using log/antilog tables."""

    def __init__(self, m: int, prim: int | None = None):
        self.m = m
        self.q = 1 << m
        self.order = self.q - 1
        prim = prim or PRIMITIVE_POLY[m]
        exp = np.zeros(2 * self.order, dtype=np.int64)
        log = np.zeros(self.q, dtype=np.int64)
        x = 1
        for i in range(self.order):
            exp[i] = x
            log[x] = i
            x <<= 1
            if x & self.q:
                x ^= prim
        if x != 1 or len(set(exp[: self.order].tolist())) != self.order:
            raise ValueError(f"polynomial {prim:#x} is not primitive for m={m}")
        exp[self.order:] = exp[: self.order]
        self.exp = exp
        self.log = log

    # element-wise operations on ints or arrays
    def mul(self, a, b):
        a = np.asarray(a, dtype=np.int64)
        b = np.asarray(b, dtype=np.int64)
        r = self.exp[self.log[a] + self.log[b]]
        return np.where((a == 0) | (b == 0), 0, r)

    def div(self, a, b):
        a = np.asarray(a, dtype=np.int64)
        b = np.asarray(b, dtype=np.int64)
        if np.any(b == 0):
            raise ZeroDivisionError("division by zero in GF")
        r = self.exp[(self.log[a] - self.log[b]) % self.order]
        return np.where(a == 0, 0, r)

    def alpha_pow(self, e):
        return self.exp[np.mod(np.asarray(e, dtype=np.int64), self.order)]

    # polynomials: int64 arrays in ascending order (p[i] is the coefficient of x^i)
    def poly_mul(self, a, b):
        a = np.asarray(a, dtype=np.int64)
        b = np.asarray(b, dtype=np.int64)
        if len(a) > len(b):
            a, b = b, a
        res = np.zeros(len(a) + len(b) - 1, dtype=np.int64)
        for i, ai in enumerate(a):
            if ai:
                res[i: i + len(b)] ^= self.mul(ai, b)
        return res

    def poly_eval(self, p, xs):
        xs = np.asarray(xs, dtype=np.int64)
        r = np.zeros_like(xs)
        for c in np.asarray(p)[::-1]:
            r = self.mul(r, xs) ^ c
        return r


class RSDecodeError(Exception):
    pass


class ReedSolomon:
    """Systematic Reed-Solomon code RS(n, k) over GF(2^m).

    A codeword is an array of length n, message symbols first, then n-k parity
    symbols. Position j carries the coefficient of x^(n-1-j). The generator has
    roots alpha^0 .. alpha^(n-k-1).
    """

    def __init__(self, gf: GF, n: int, k: int):
        if not 0 < k < n <= gf.order:
            raise ValueError(f"invalid RS parameters n={n}, k={k} for GF(2^{gf.m})")
        self.gf, self.n, self.k, self.nsym = gf, n, k, n - k
        g = np.array([1], dtype=np.int64)
        for i in range(self.nsym):
            g = gf.poly_mul(g, [gf.alpha_pow(i), 1])  # (x + alpha^i)
        self.gen_desc = g[::-1].copy()  # monic, gen_desc[0] = 1
        self.pos_pow = np.arange(n - 1, -1, -1, dtype=np.int64)  # power of x at position j

    def encode(self, msgs: np.ndarray) -> np.ndarray:
        """Encode a (rows, k) array of messages into (rows, n) codewords."""
        gf = self.gf
        msgs = np.atleast_2d(np.asarray(msgs, dtype=np.int64))
        rows = msgs.shape[0]
        reg = np.zeros((rows, self.nsym), dtype=np.int64)
        g_tail = self.gen_desc[1:][None, :]
        for j in range(self.k):
            fb = msgs[:, j] ^ reg[:, 0]
            reg[:, :-1] = reg[:, 1:]
            reg[:, -1] = 0
            reg ^= gf.mul(fb[:, None], g_tail)
        return np.concatenate([msgs, reg], axis=1)

    def syndromes(self, cws: np.ndarray) -> np.ndarray:
        """Syndromes S_i = c(alpha^i), i = 0..nsym-1, for (rows, n) codewords."""
        gf = self.gf
        cws = np.atleast_2d(np.asarray(cws, dtype=np.int64))
        a = gf.alpha_pow(np.arange(self.nsym))[None, :]
        s = np.zeros((cws.shape[0], self.nsym), dtype=np.int64)
        for j in range(self.n):  # Horner over the codeword positions
            s = gf.mul(s, a) ^ cws[:, j: j + 1]
        return s

    def _berlekamp_massey(self, s):
        gf = self.gf
        size = len(s) + 1
        C = np.zeros(size, dtype=np.int64); C[0] = 1
        B = C.copy()
        L, m, b = 0, 1, 1
        for i in range(len(s)):
            d = int(s[i])
            if L:
                d ^= int(np.bitwise_xor.reduce(gf.mul(C[1: L + 1], s[i - 1:: -1][:L])))
            if d == 0:
                m += 1
                continue
            coef = int(gf.div(d, b))
            T = C.copy()
            C[m:] ^= gf.mul(coef, B[: size - m])
            if 2 * L <= i:
                L, B, b, m = i + 1 - L, T, d, 1
            else:
                m += 1
        return C[: L + 1]

    def erasure_locator(self, erase_pos) -> np.ndarray:
        gf = self.gf
        loc = np.array([1], dtype=np.int64)
        for p in self.pos_pow[np.asarray(erase_pos, dtype=np.int64)]:
            loc = gf.poly_mul(loc, [1, gf.alpha_pow(p)])
        return loc

    def decode(self, cw, erase_pos=(), synd=None, erase_loc=None):
        """Correct errors and erasures in one codeword.

        Returns (corrected codeword, number of symbol errors corrected excluding
        erasures). Raises RSDecodeError when too many errors are present.
        """
        gf = self.gf
        cw = np.array(cw, dtype=np.int64)
        erase_pos = np.asarray(erase_pos, dtype=np.int64)
        e = len(erase_pos)
        if e > self.nsym:
            raise RSDecodeError("too many erasures")
        cw[erase_pos] = 0
        if synd is None:  # callers passing synd must have zeroed the erasures
            synd = self.syndromes(cw)[0]
        if e == 0 and not synd.any():
            return cw, 0
        gamma = erase_loc if erase_loc is not None else self.erasure_locator(erase_pos)
        forney = gf.poly_mul(synd, gamma)[: self.nsym]
        lam = self._berlekamp_massey(forney[e:])
        nu = len(lam) - 1
        if 2 * nu + e > self.nsym:
            raise RSDecodeError("too many errors")
        err_pos = np.empty(0, dtype=np.int64)
        if nu:
            vals = gf.poly_eval(lam, gf.alpha_pow(-self.pos_pow))
            err_pos = np.nonzero(vals == 0)[0]
            if len(err_pos) != nu:
                raise RSDecodeError("error locator has wrong number of roots")
        psi = gf.poly_mul(lam, gamma)
        omega = gf.poly_mul(synd, psi)[: self.nsym]
        dpsi = np.zeros(max(len(psi) - 1, 1), dtype=np.int64)
        dpsi[0::2] = psi[1::2]  # formal derivative in characteristic 2
        all_pos = np.concatenate([erase_pos, err_pos])
        if len(all_pos) == 0:
            raise RSDecodeError("non-zero syndrome but no errata found")
        x = gf.alpha_pow(self.pos_pow[all_pos])
        xinv = gf.alpha_pow(-self.pos_pow[all_pos])
        den = gf.poly_eval(dpsi, xinv)
        if np.any(den == 0):
            raise RSDecodeError("Forney denominator is zero")
        cw[all_pos] ^= gf.mul(x, gf.div(gf.poly_eval(omega, xinv), den))
        return cw, int(nu)


GF6 = GF(6)
GF14 = GF(14)
