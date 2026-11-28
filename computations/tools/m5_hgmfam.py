"""Multi-family wall data (plan v15, E72): weight-4 rank-5 hypergeometric motives H(α, 0 | t) over F_p.

  python -B tools/m5_hgmfam.py --family D6 [--pmax 79]      → out/m5/wall/FAM-<family>.json

Families (β = 0, so maximal unipotent monodromy and Hodge numbers (1, 1, 1, 1, 1); α Galois-stable, so the motive is
defined over ℚ):
* D6 = (1, 2, 3, 4, 5)/6, the Dwork sextic fourfolds;
* H2 = (1/2)⁵;
* H4 = (1/4, 1/2, 1/2, 1/2, 3/4);
* H8 = (1, 3, 4, 5, 7)/8;
* H10 = (1, 3, 5, 7, 9)/10;
* H12 = (1/4, 1/3, 1/2, 2/3, 3/4).
Only D6 is realized in H⁴ of a family of fourfolds. The others test the universality of the engine's laws (S6).

Gauss sums over F_{p^r}, r = 1, 2, 3, use a primitive polynomial f of degree r: the traces s_k = Tr(γ^k) follow the
linear recurrence of f, so a single FFT gives every Gauss sum. The Beukers–Cohen–Mellit sum is a second FFT, which
gives H_q(t) for all t at once. The parameter t ∈ F_p has log_γ t = ((q − 1)/(p − 1)) · log_{N γ} t.

The determinant ε is read from s₃ (q = p³, double precision, for p ≤ P3MAX). Beyond that it is the unique ε passing
the Weil test, or is marked ambiguous. The provenance of every ε is recorded.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out" / "m5" / "wall"
FAMILIES = {
    "D6": [F(k, 6) for k in range(1, 6)],
    "H2": [F(1, 2)] * 5,
    "H4": [F(1, 4), F(1, 2), F(1, 2), F(1, 2), F(3, 4)],
    "H8": [F(1, 8), F(3, 8), F(1, 2), F(5, 8), F(7, 8)],
    "H10": [F(k, 10) for k in (1, 3, 5, 7, 9)],
    "H12": [F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(3, 4)],
}
P3MAX = 19
CYCLO = {1: [1, -1], 2: [1, 1], 3: [1, 1, 1], 4: [1, 0, 1], 6: [1, -1, 1], 5: [1, 1, 1, 1, 1], 8: [1, 0, 0, 0, 1],
         10: [1, -1, 1, -1, 1], 12: [1, 0, -1, 0, 1]}


def is_prime(n: int) -> bool:
    return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))


def factors(n: int) -> list[int]:
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def polymulmod(a: list[int], b: list[int], f: list[int], p: int) -> list[int]:
    """Multiply polynomials (low degree first) modulo the monic f (low degree first) over F_p."""
    r = len(f) - 1
    prod = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                prod[i + j] = (prod[i + j] + x * y) % p
    for k in range(len(prod) - 1, r - 1, -1):
        c = prod[k]
        if c:
            for j in range(r + 1):
                prod[k - r + j] = (prod[k - r + j] - c * f[j]) % p
    return (prod + [0] * r)[:r]


def polypow(x: list[int], e: int, f: list[int], p: int) -> list[int]:
    r = [1] + [0] * (len(f) - 2)
    while e:
        if e & 1:
            r = polymulmod(r, x, f, p)
        x = polymulmod(x, x, f, p)
        e >>= 1
    return r


def primitive_poly(p: int, r: int) -> list[int]:
    q = p ** r
    fac = factors(q - 1)
    one = [1] + [0] * (r - 1)
    from itertools import product as iprod  # noqa: PLC0415

    for coeffs in iprod(range(p), repeat=r):
        if coeffs[0] == 0:
            continue
        f = list(coeffs) + [1]
        x = [0, 1] + [0] * (r - 2) if r >= 2 else [0]
        if r == 1:
            g = (-coeffs[0]) % p
            if all(pow(g, (q - 1) // l, p) != 1 for l in fac):
                return f
            continue
        if polypow(x, q - 1, f, p) != one:
            continue
        if all(polypow(x, (q - 1) // l, f, p) != one for l in fac):
            return f
    raise ValueError


def trace_sequence(p: int, r: int) -> tuple[np.ndarray, int]:
    """s_k = Tr_{F_{p^r}/F_p}(γ^k) for k = 0..q−2, and N(γ) ∈ F_p."""
    f = primitive_poly(p, r)
    q = p ** r
    Q = q - 1
    if r == 1:
        g = (-f[0]) % p
        s = np.empty(Q, dtype=np.int64)
        x = 1
        for k in range(Q):
            s[k] = x
            x = x * g % p
        return s, g
    # power sums of the roots of f by Newton's identities, then the recurrence
    c = [(-x) % p for x in f[:-1]]  # x^r = Σ c_j x^j
    s = np.zeros(Q, dtype=np.int64)
    # initial power sums via companion matrix traces
    M = np.zeros((r, r), dtype=object)
    for i in range(1, r):
        M[i, i - 1] = 1
    for j in range(r):
        M[j, r - 1] = c[j]
    P = np.identity(r, dtype=object)
    for k in range(r):
        s[k] = int(sum(P[i, i] for i in range(r))) % p
        P = P.dot(M) % p
    for k in range(r, Q):
        s[k] = sum(c[j] * int(s[k - r + j]) for j in range(r)) % p
    norm = ((-1) ** r * f[0]) % p
    return s, norm


def gauss_sums(p: int, r: int) -> tuple[np.ndarray, dict[int, int], int]:
    s, norm = trace_sequence(p, r)
    q = p ** r
    Q = q - 1
    G = np.fft.ifft(np.exp(2j * np.pi * s / p)) * Q
    logs = {}
    x = 1
    for k in range(p - 1):
        logs[x] = k
        x = x * norm % p
    return G, logs, (q - 1) // (p - 1)


def hyper_all(p: int, r: int, alpha: list[F]) -> dict[int, complex]:
    G, logs, step = gauss_sums(p, r)
    q = p ** r
    Q = q - 1
    m = np.arange(Q)
    A = np.ones(Q, dtype=complex)
    for a in alpha:
        aq = int(a * Q)
        A *= G[(m + aq) % Q] * G[(-m) % Q] / (G[aq] * G[0])
    S = np.fft.ifft(A) * Q
    n = len(alpha)
    out = {}
    for t in range(2, p):
        arg = (((-1) ** n) * t) % p
        out[t] = S[(step * logs[arg]) % Q] / (1 - q)
    return out


def poly_div(num: list[F], den: list[int]) -> tuple[list[F], list[F]]:
    num = [F(x) for x in num]
    d = [F(x) for x in den]
    out: list[F] = []
    while len(num) >= len(d):
        c = num[0] / d[0]
        out.append(c)
        num = [x - c * y for x, y in zip(num, d + [F(0)] * (len(num) - len(d)), strict=True)][1:]
    return out, num


def vp(x: F, p: int) -> float:
    if x == 0:
        return float("inf")
    v, n, d = 0, x.numerator, x.denominator
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return float(v)


def newton(coeffs: list[F], p: int) -> list[float]:
    pts = [(i, vp(c, p)) for i, c in enumerate(coeffs) if c != 0]
    hull = [pts[0]]
    for pt in pts[1:]:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (pt[0] - x1) >= (pt[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(pt)
    sl: list[float] = []
    for (x1, y1), (x2, y2) in zip(hull, hull[1:], strict=False):
        sl += [(y2 - y1) / (x2 - x1)] * (x2 - x1)
    return sl


def analyse(p: int, t: int, hs: dict[int, complex]) -> dict[str, Any]:
    h1, h2 = hs[1], hs[2]
    rec: dict[str, Any] = {"p": p, "t": t, "H_p": round(h1.real), "H_p2": round(h2.real)}
    margin = max(abs(h1.real - round(h1.real)), abs(h2.real - round(h2.real)), abs(h1.imag), abs(h2.imag))
    rec["margin"] = margin
    if margin > 0.05:
        rec["ok"] = False
        return rec
    s1, s2 = F(rec["H_p"], p ** 2), F(rec["H_p2"], p ** 4)
    e1, e2 = s1, (s1 * s1 - s2) / 2
    cands = []
    for eps in (1, -1):
        a = e1 - eps
        b = e2 - eps * a
        roots = np.roots([1, -float(a), float(b), -float(a), 1])
        if all(abs(abs(x) - 1) < 1e-6 for x in roots):
            cands.append((eps, a, b))
    if 3 in hs and cands:
        h3 = hs[3]
        if abs(h3.real - round(h3.real)) < 0.05 and abs(h3.imag) < 0.05:
            s3 = F(round(h3.real), p ** 6)
            e3 = (s1 ** 3 - 3 * s1 * s2 + 2 * s3) / 6
            fit = [c for c in cands if c[1] + c[0] * c[2] == e3]
            if len(fit) == 1:
                cands, rec["eps_source"] = fit, "s3"
    if len(cands) == 1 and "eps_source" not in rec:
        rec["eps_source"] = "weil"
    if not cands:
        rec["ok"] = False
        return rec
    if len(cands) > 1:
        rec["eps_source"] = "ambiguous"
        rec["ok"] = True
        rec["candidates"] = [describe(p, e, x, y) for e, x, y in cands]
        rec["eps"] = None
        return rec
    eps, a, b = cands[0]
    rec.update({"ok": True, **describe(p, eps, a, b)})
    return rec


def describe(p: int, eps: int, a: F, b: F) -> dict[str, Any]:
    rest = [F(1), -a, b, -a, F(1)]
    mult: dict[int, int] = {}
    for k, cy in CYCLO.items():
        while len(rest) >= len(cy):
            qq, rr = poly_div(rest, cy)
            if any(x != 0 for x in rr):
                break
            mult[k] = mult.get(k, 0) + 1
            rest = qq
    m = 1 + sum((len(CYCLO[k]) - 1) * v for k, v in mult.items())
    quartic = [F(1), -a * p ** 2, b * p ** 4, -a * p ** 6, F(p ** 8)]
    disc22 = a * a - 4 * (b - 2)
    return {"eps": eps, "a": str(a), "b": str(b), "m": m,
            "cyclotomic": {str(k): v for k, v in mult.items()}, "non_tate": [str(x) for x in rest],
            "newton_quartic": newton(quartic, p), "split22_disc": str(disc22),
            "coeff_vp": [vp(c, p) for c in quartic]}


def run(name: str, pmax: int) -> dict[str, Any]:
    alpha = FAMILIES[name]
    D = 1
    for a in alpha:
        D = D * a.denominator // __import__("math").gcd(D, a.denominator)
    primes = [p for p in range(5, pmax + 1) if is_prime(p) and (p - 1) % D == 0]
    rows = []
    for p in primes:
        per = {r: hyper_all(p, r, alpha) for r in ((1, 2, 3) if p <= P3MAX else (1, 2))}
        for t in range(2, p):
            rows.append(analyse(p, t, {r: per[r][t] for r in per}))
    return {"family": name, "alpha": [str(a) for a in alpha], "primes": primes, "rows": rows}


def main() -> int:
    name = sys.argv[sys.argv.index("--family") + 1] if "--family" in sys.argv else "D6"
    pmax = int(sys.argv[sys.argv.index("--pmax") + 1]) if "--pmax" in sys.argv else 79
    rec = run(name, pmax)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"FAM-{name}.json").write_bytes((json.dumps(rec, ensure_ascii=False, indent=1) + "\n").encode("utf-8"))
    ok = [r for r in rec["rows"] if r.get("ok")]
    src: dict[str, int] = {}
    for r in ok:
        src[r["eps_source"]] = src.get(r["eps_source"], 0) + 1
    print("FAM", name, "primes", rec["primes"], "rows", len(rec["rows"]), "ok", len(ok), "eps", src,
          "m (decided rows):", {k: sum(1 for r in ok if r.get("m") == k) for k in (1, 3, 5)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
