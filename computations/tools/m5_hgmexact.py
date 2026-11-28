"""Exact hypergeometric traces by Gauss sums in a finite field (plan v20.7, D91). System Python (numpy, sympy).

  python -B tools/m5_hgmexact.py --selftest

H_q(α, β | t) (Beukers–Cohen–Mellit, the normalization of tools/m5_hgmgen.py) is computed **exactly**:

* every Gauss sum g(χ^m) = Σ_k ζ_p^{Tr γ^k} ζ_Q^{mk} of F_{p^r} (Q = p^r − 1) is computed in F_ℓ, for primes
  ℓ ≡ 1 mod lcm(2Q, p) below 2^40, by Bluestein's chirp transform; the length-Q DFT becomes a convolution, computed
  exactly over ℤ by floating FFTs on 8-bit limbs (each limb product sum stays below 2^40, far inside double
  precision), then reduced mod ℓ;
* modular products use the double-precision quotient estimate with an integer correction (ℓ < 2^40, so the
  estimate is off by at most 1);
* X = p^{rk} H_{p^r}(t) is an integer with |X| ≤ n·p^{r w/2}. It is reconstructed by CRT over enough moduli, and the
  bound is checked (a wrong residue gives a reconstruction far outside it, so every value certifies itself).
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from sympy import isprime, primitive_root

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import m5_hgmfam as H  # noqa: E402

LIMB = 8
NLIMB = 5  # 40 bits


def mulmod(a: np.ndarray, b: np.ndarray, m: int) -> np.ndarray:
    a = np.asarray(a, dtype=np.int64)
    b = np.asarray(b, dtype=np.int64)
    qf = np.floor(a.astype(np.float64) * b.astype(np.float64) / m).astype(np.int64)
    r = a * b - qf * m  # exact modulo 2^64; the true value lies in (−2m, 2m)
    return np.mod(r, m)


def conv_mod(x: np.ndarray, y: np.ndarray, m: int) -> np.ndarray:
    """Exact (x * y) mod m for nonnegative int64 arrays with entries < m < 2^40."""
    n = len(x) + len(y) - 1
    N = 1 << (n - 1).bit_length()
    mask = (1 << LIMB) - 1
    X = [np.fft.rfft(((x >> (LIMB * i)) & mask).astype(np.float64), N) for i in range(NLIMB)]
    Y = [np.fft.rfft(((y >> (LIMB * i)) & mask).astype(np.float64), N) for i in range(NLIMB)]
    out = np.zeros(n, dtype=np.int64)
    for s in range(2 * NLIMB - 1):
        acc = None
        for i in range(max(0, s - NLIMB + 1), min(NLIMB, s + 1)):
            t = X[i] * Y[s - i]
            acc = t if acc is None else acc + t
        c = np.fft.irfft(acc, N)[:n]
        ci = np.rint(c).astype(np.int64)
        if np.max(np.abs(c - ci)) > 0.25:
            raise ArithmeticError("limb convolution rounding")
        out = np.mod(out + mulmod(np.mod(ci, m), pow(2, LIMB * s, m) * np.ones(1, dtype=np.int64), m), m)
    return out


def find_moduli(L: int, count: int, lo: int = 1 << 38, hi: int = 1 << 40) -> list[int]:
    out = []
    c = lo // L + 1
    while len(out) < count:
        ell = c * L + 1
        if ell >= hi:
            raise ValueError("no modulus below 2^40")
        if isprime(ell):
            out.append(ell)
        c += 1
    return out


def gauss_all(p: int, r: int, ell: int) -> tuple[np.ndarray, dict[int, int], int]:
    """g(χ^m) mod ℓ for m = 0..Q−1, with χ(γ) = ζ_Q, ψ(x) = ζ_p^{Tr x}; and the logs of F_p^× (as in m5_hgmfam)."""
    s, norm = H.trace_sequence(p, r)
    Q = p ** r - 1
    g0 = primitive_root(ell)
    zp = pow(g0, (ell - 1) // p, ell)
    c = pow(g0, (ell - 1) // (2 * Q), ell)  # ζ_{2Q}, c² = ζ_Q
    ztab = np.array([pow(zp, j, ell) for j in range(p)], dtype=np.int64)
    u = ztab[np.asarray(s, dtype=np.int64) % p]
    # chirp c^{k²} for k < 2Q, exponents mod 2Q
    K = np.arange(2 * Q, dtype=np.int64)
    e = (K * K) % (2 * Q)
    ctab = powtable(c, 2 * Q, ell)
    chirp = ctab[e]
    inv_chirp = ctab[(-e) % (2 * Q)]
    a = mulmod(u, chirp[:Q], ell)
    b = inv_chirp[:2 * Q - 1]  # c^{-(j)²} for j = 0..2Q−2, used at index j − (Q − 1)
    bb = np.concatenate([inv_chirp[1:Q][::-1], inv_chirp[:Q]])  # j = −(Q−1)..(Q−1)
    cv = conv_mod(a, bb, ell)  # cv[m + Q − 1] = Σ_k a_k c^{−(m−k)²}
    G = mulmod(chirp[:Q], cv[Q - 1:2 * Q - 1], ell)
    del b
    logs = {}
    x = 1
    for k in range(p - 1):
        logs[x] = k
        x = x * norm % p
    return G, logs, Q // (p - 1)


def powtable(c: int, n: int, ell: int) -> np.ndarray:
    B = 1 << 11
    sm, x = [], 1
    for _ in range(B):
        sm.append(x)
        x = x * c % ell
    small = np.array(sm, dtype=np.int64)
    big_n = (n + B - 1) // B
    cb = pow(c, B, ell)
    bg, x = [], 1
    for _ in range(big_n):
        bg.append(x)
        x = x * cb % ell
    big = np.array(bg, dtype=np.int64)
    idx = np.arange(n, dtype=np.int64)
    return mulmod(big[idx // B], small[idx % B], ell)


def trace_mod(p: int, r: int, t: int, alpha: list[F], beta: list[F], k: int, ell: int) -> int:
    G, logs, step = gauss_all(p, r, ell)
    Q = p ** r - 1
    m = np.arange(Q, dtype=np.int64)
    A = np.ones(Q, dtype=np.int64)
    for a_ in alpha:
        aq = int(a_ * Q) % Q
        A = mulmod(A, G[(m + aq) % Q], ell)
        A = mulmod(A, np.full(1, pow(int(G[aq]), -1, ell), dtype=np.int64), ell)
    for b_ in beta:
        bq = int(b_ * Q) % Q
        A = mulmod(A, G[(-m - bq) % Q], ell)
        A = mulmod(A, np.full(1, pow(int(G[(-bq) % Q]), -1, ell), dtype=np.int64), ell)
    n = len(alpha)
    arg = (((-1) ** n) * t) % p
    L = (step * logs[arg]) % Q
    g0 = primitive_root(ell)
    zQ = pow(g0, (ell - 1) // Q, ell)
    w = powtable(zQ, Q, ell)
    S = int(np.sum(mulmod(A, w[(m * L) % Q], ell) % ell) % ell)
    # H = S / (1 − q); X = p^{rk} H
    X = S * pow((1 - p ** r) % ell, -1, ell) % ell * pow(p, r * k, ell) % ell
    return X


def trace_exact(p: int, r: int, t: int, alpha: list[F], beta: list[F], k: int, weight: int) -> int:
    n = len(alpha)
    bound = n * p ** (r * weight // 2) + 1
    Q = p ** r - 1
    L = 2 * Q * p // math.gcd(2 * Q, p)
    need = 1
    while (1 << (38 * need)) < 4 * bound:
        need += 1
    mods = find_moduli(L, need)
    res, M = 0, 1
    for ell in mods:
        x = trace_mod(p, r, t, alpha, beta, k, ell)
        # CRT
        res = res + M * ((x - res) * pow(M, -1, ell) % ell)
        M *= ell
    if res > M // 2:
        res -= M
    if abs(res) > bound:
        raise ArithmeticError(f"reconstruction {res} outside the Weil bound {bound}")
    return res


def twist_k(p: int, alpha: list[F], beta: list[F]) -> int:
    import m5_hgmgen as G  # noqa: PLC0415

    return G.twist(p, alpha, beta)


def charpoly_exact(p: int, t: int, alpha: list[F], beta: list[F], weight: int, rmax: int | None = None) -> dict:
    """Exact normalized characteristic polynomial (orthogonal, weight w); δ from s_{h+1} when available."""
    import m5_hgmgen as Gm  # noqa: PLC0415

    n = len(alpha)
    h = n // 2
    rmax = rmax or h + 1
    k = twist_k(p, alpha, beta)
    s = [F(trace_exact(p, r, t, alpha, beta, k, weight), p ** (weight * r // 2)) for r in range(1, rmax + 1)]
    e = [F(1)]
    for j in range(1, rmax + 1):
        e.append(sum((-1) ** (i - 1) * e[j - i] * s[i - 1] for i in range(1, j + 1)) / j)
    fits = []
    for delta in (1, -1):
        E = [F(0)] * (n + 1)
        for j in range(h + 1):
            E[j] = e[j]
        for j in range(h + 1, n + 1):
            E[j] = delta * E[n - j]
        if any(E[j] != e[j] for j in range(h + 1, min(rmax, n) + 1)):
            continue
        coeffs = [(-1) ** j * E[j] for j in range(n + 1)]
        sp = Gm.exact_split(coeffs)
        if sp["rest_on_circle"]:
            fits.append({"det": delta, "coeffs": [str(c) for c in coeffs], **sp})
    return {"p": p, "k": k, "power_sums": [str(x) for x in s], "fits": fits,
            "determined": len(fits) == 1}


def selftest() -> None:
    import m5_hgmgen as Gm  # noqa: PLC0415

    for name in ("H2", "S3"):
        al, be = Gm.FAMILIES[name]
        for p in (7, 13):
            k = Gm.twist(p, al, be)
            for r in (1, 2):
                xf = Gm.hyper_ab(p, r, al, be)[p - 1] * p ** (r * k)
                xe = trace_exact(p, r, p - 1, al, be, k, 4)
                print(name, p, r, "float", round(xf.real, 3), "exact", xe, "OK" if abs(xf.real - xe) < 0.01 else "MISMATCH")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    if "--charpoly" in sys.argv:
        a = json.loads(sys.argv[sys.argv.index("--charpoly") + 1])
        al = [F(x) for x in a["alpha"]]
        be = [F(x) for x in a["beta"]]
        print(json.dumps(charpoly_exact(a["p"], a["t"] % a["p"], al, be, a["weight"], a.get("rmax")), default=str))
