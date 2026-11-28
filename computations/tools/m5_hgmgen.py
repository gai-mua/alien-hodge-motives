"""General hypergeometric point counts H_q(α, β | t) (Beukers–Cohen–Mellit) and the fixed-point analysis of the
symmetric families found by `gaimua.discover.ahmsym.symmetric_scan` (plan v20.3, D87). System Python (numpy).

  python -B tools/m5_hgmgen.py --family NAME [--pmax 300]   → out/m5/v20/fixed-<NAME>.json

For q ≡ 1 mod the denominators of α and β:
  H_q(α, β | t) = 1/(1 − q) Σ_m ∏_j g(m + α_j Q) g(−m − β_j Q) / (g(α_j Q) g(−β_j Q)) · ω((−1)^n t)^m, Q = q − 1.
The Frobenius polynomial of the rank-5 weight-4 piece at a point t is recovered from the power sums H_{q^r}(t),
r = 1, 2, 3 (exact rounding checked), with the functional equation fixing the rest; the record lists, at t = ±1, the
factorization type (line, Tate pairs, non-Tate pairs) at every prime.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import m5_hgmfam as H  # noqa: E402

FAMILIES = {
    "H2": ([F(1, 2)] * 5, [F(0)] * 5),
    "S3": ([F(1, 3), F(1, 2), F(1, 2), F(1, 2), F(2, 3)], [F(0), F(0), F(0), F(1, 6), F(5, 6)]),
    "S33": ([F(1, 3), F(1, 3), F(1, 2), F(2, 3), F(2, 3)], [F(0), F(1, 6), F(1, 6), F(5, 6), F(5, 6)]),
}


def hyper_ab(p: int, r: int, alpha: list[F], beta: list[F]) -> dict[int, complex]:
    G, logs, step = H.gauss_sums(p, r)
    q = p ** r
    Q = q - 1
    m = np.arange(Q)
    A = np.ones(Q, dtype=complex)
    for a in alpha:
        aq = int(a * Q) % Q
        A *= G[(m + aq) % Q] / G[aq]
    for b in beta:
        bq = int(b * Q) % Q
        A *= G[(-m - bq) % Q] / G[(-bq) % Q]
    S = np.fft.ifft(A) * Q
    n = len(alpha)
    out = {}
    for t in range(1, p):
        arg = (((-1) ** n) * t) % p
        out[t] = S[(step * logs[arg]) % Q] / (1 - q)
    return out


_K: dict[tuple, int] = {}


def twist(p: int, alpha: list[F], beta: list[F]) -> int | None:
    """The smallest k ≥ 0 with q^k H_q(t) integral at every t (the Tate normalization of a non-MUM datum)."""
    key = (p, tuple(alpha), tuple(beta))
    if key not in _K:
        h = hyper_ab(p, 1, alpha, beta)
        _K[key] = next((k for k in range(5) if all(abs(p ** k * v.real - round(p ** k * v.real)) < 0.02
                                                    for v in h.values())), None)
    return _K[key]


def charpoly(p: int, t: int, alpha: list[F], beta: list[F]) -> dict | None:
    """Normalized characteristic polynomial (eigenvalues / p²) of the rank-5 weight-4 piece, from r = 1, 2, 3; the
    sums are scaled by q^{rk} (`twist`)."""
    k = twist(p, alpha, beta)
    if k is None:
        return None
    s = []
    for r in (1, 2, 3):
        hv = hyper_ab(p, r, alpha, beta)[t] * p ** (r * k)
        x = round(hv.real)
        if abs(hv.real - x) > 0.05 or abs(hv.imag) > 0.05:
            return None
        s.append(F(x, p ** (2 * r)))
    e1 = s[0]
    e2 = (s[0] ** 2 - s[1]) / 2
    e3 = (s[0] ** 3 - 3 * s[0] * s[1] + 2 * s[2]) / 6
    # x^5 − e1 x^4 + e2 x^3 − e3 x^2 + e4 x − e5, with |roots| = 1 and the orthogonal functional equation:
    # P(x) = −δ x^5 P(1/x), δ = det; so e5 = δ, e4 = δ e1, e3 = δ e2.
    for delta in (1, -1):
        if e3 != delta * e2:
            continue
        coeffs = [F(1), -e1, e2, -e3, delta * e1, -delta]
        roots = np.roots([float(c) for c in coeffs])
        if all(abs(abs(z) - 1) < 1e-6 for z in roots):
            return {"det": delta, "coeffs": [str(c) for c in coeffs], "roots": [complex(z) for z in roots]}
    return None


def structure(cp: dict) -> dict:
    roots = cp["roots"]
    tate = [z for z in roots if any(abs(z ** k - 1) < 1e-6 for k in range(1, 13))]
    return {"tate_rank": len(tate), "tate": [str(np.round(z, 6)) for z in tate],
            "non_tate": [str(np.round(z, 6)) for z in roots if not any(abs(z ** k - 1) < 1e-6 for k in range(1, 13))]}


def run(name: str, pmax: int) -> dict:
    al, be = FAMILIES[name]
    D = 1
    for x in al + be:
        D = D * x.denominator // math.gcd(D, x.denominator)
    primes = [p for p in range(7, pmax + 1) if H.is_prime(p) and (p - 1) % D == 0]
    rec = {"family": name, "alpha": [str(x) for x in al], "beta": [str(x) for x in be], "points": {}}
    for t0 in (-1, 1):
        rows = []
        for p in primes:
            t = t0 % p
            cp = charpoly(p, t, al, be)
            if cp is None:
                rows.append({"p": p, "ok": False})
                continue
            rows.append({"p": p, "ok": True, "det": cp["det"], "coeffs": cp["coeffs"], **structure(cp)})
        rec["points"][str(t0)] = rows
    return rec


def charpoly_sq(p: int, t: int, alpha: list[F], beta: list[F]) -> dict | None:
    """For p with p² ≡ 1 mod the denominators: the normalized characteristic polynomial of Frob_p² (eigenvalues /
    p⁴), from H over F_{p^2}, F_{p^4}, F_{p^6}; the Tate normalization read on F_{p^2}."""
    h2 = hyper_ab(p, 2, alpha, beta)
    k = next((k for k in range(9) if all(abs(p ** k * v.real - round(p ** k * v.real)) < 0.02 for v in h2.values())),
             None)
    if k is None:
        return None
    s = []
    for j, r in enumerate((2, 4, 6), start=1):
        hv = (h2 if r == 2 else hyper_ab(p, r, alpha, beta))[t] * p ** (j * k)
        x = round(hv.real)
        if abs(hv.real - x) > 0.05 * max(1, abs(hv.real)) ** 0 or abs(hv.imag) > 0.05:
            return None
        s.append(F(x, p ** (4 * j)))
    e1 = s[0]
    e2 = (s[0] ** 2 - s[1]) / 2
    e3 = (s[0] ** 3 - 3 * s[0] * s[1] + 2 * s[2]) / 6
    for delta in (1, -1):
        if e3 != delta * e2:
            continue
        coeffs = [F(1), -e1, e2, -e3, delta * e1, -delta]
        roots = np.roots([float(c) for c in coeffs])
        if all(abs(abs(z) - 1) < 1e-6 for z in roots):
            return {"det": delta, "coeffs": [str(c) for c in coeffs], "roots": [complex(z) for z in roots],
                    "twist_k": k}
    return {"fail": "no functional equation fit", "s": [str(x) for x in s], "k": k}


def charpoly_sq2(p: int, t: int, alpha: list[F], beta: list[F]) -> dict | None:
    """Frob_p² from F_{p²} and F_{p⁴} only: Frob² is a proper similitude (det = +1), so P(x) = x⁵ − e1 x⁴ + e2 x³ −
    e2 x² + e1 x − 1; checked by |roots| = 1 (a strong test of the rounding)."""
    h2 = hyper_ab(p, 2, alpha, beta)
    k = next((k for k in range(9) if all(abs(p ** k * v.real - round(p ** k * v.real)) < 0.02 for v in h2.values())),
             None)
    if k is None:
        return None
    h4 = hyper_ab(p, 4, alpha, beta)
    v1, v2 = h2[t] * p ** k, h4[t] * p ** (2 * k)
    x1, x2 = round(v1.real), round(v2.real)
    if abs(v1.real - x1) > 0.05 or abs(v2.real - x2) > 0.3:
        return {"fail": "rounding", "v": [v1.real, v2.real]}
    s1, s2 = F(x1, p ** 4), F(x2, p ** 8)
    e1, e2 = s1, (s1 * s1 - s2) / 2
    best = None
    for delta in (1, -1):  # det Frob² = (det Frob)² = 1 for the full motive; the twist k may flip the sign
        coeffs = [F(1), -e1, e2, -delta * e2, delta * e1, F(-delta)]
        roots = np.roots([float(c) for c in coeffs])
        if all(abs(abs(z) - 1) < 1e-6 for z in roots):
            best = {"ok": True, "det": delta, "coeffs": [str(c) for c in coeffs], "roots": [complex(z) for z in roots],
                    "twist_k": k}
            break
    return best or {"ok": False, "s": [str(s1), str(s2)], "twist_k": k}


def exact_split(coeffs: list[F]) -> dict:
    """Divide out (x − 1) and (x + 1) exactly (Fractions); the rest is checked on the unit circle numerically. Repeated
    roots at ±1 make numerical roots inaccurate (error ~ ε^{1/m}), so the Tate factors are removed exactly first."""
    def div(c: list[F], r: F) -> tuple[list[F], F]:
        out, acc = [], F(0)
        for x in c:
            acc = acc * r + x
            out.append(acc)
        return out[:-1], out[-1]
    c = list(coeffs)
    mult = {1: 0, -1: 0}
    for r in (F(1), F(-1)):
        while len(c) > 1:
            q, rem = div(c, r)
            if rem != 0:
                break
            c = q
            mult[int(r)] += 1
    rest = np.roots([float(x) for x in c]) if len(c) > 1 else np.array([])
    on_circle = all(abs(abs(z) - 1) < 1e-8 for z in rest)
    return {"mult_plus1": mult[1], "mult_minus1": mult[-1], "rest": [str(x) for x in c], "rest_on_circle": on_circle,
            "rest_roots": [complex(z) for z in rest]}


def frob_sq(p: int, t: int, alpha: list[F], beta: list[F]) -> dict | None:
    """Frob_p² on the rank-5 piece (F_{p²}, F_{p⁴}), exact Tate factors."""
    h2 = hyper_ab(p, 2, alpha, beta)
    k = next((k for k in range(9) if all(abs(p ** k * v.real - round(p ** k * v.real)) < 0.02 for v in h2.values())),
             None)
    if k is None:
        return None
    h4 = hyper_ab(p, 4, alpha, beta)
    v1, v2 = h2[t] * p ** k, h4[t] * p ** (2 * k)
    x1, x2 = round(v1.real), round(v2.real)
    if abs(v1.real - x1) > 0.05 or abs(v2.real - x2) > 0.3:
        return {"fail": "rounding"}
    s1, s2 = F(x1, p ** 4), F(x2, p ** 8)
    e1, e2 = s1, (s1 * s1 - s2) / 2
    for delta in (1, -1):
        coeffs = [F(1), -e1, e2, -delta * e2, delta * e1, F(-delta)]
        sp = exact_split(coeffs)
        if sp["rest_on_circle"]:
            return {"det": delta, "coeffs": [str(c) for c in coeffs], "twist_k": k, **sp}
    return {"fail": "no fit", "s": [str(s1), str(s2)]}


def charpoly_n(p: int, t: int, alpha: list[F], beta: list[F], weight: int, rmax: int | None = None) -> dict | None:
    """Rank-n orthogonal piece of weight w: normalized characteristic polynomial (eigenvalues / p^{w/2}) from the
    power sums r = 1..rmax (default n//2 + 1), with e_{n−k} = δ e_k; δ chosen by the extra power sums and the unit
    circle; Tate factors split exactly."""
    n = len(alpha)
    h = n // 2
    rmax = rmax or h + 1
    k = twist(p, alpha, beta)
    if k is None:
        return None
    s = []
    for r in range(1, rmax + 1):
        hv = hyper_ab(p, r, alpha, beta)[t] * p ** (r * k)
        x = round(hv.real)
        if abs(hv.real - x) > 0.05 * max(1.0, abs(hv.real)) ** 0.5 or abs(hv.imag) > 0.5:
            return {"fail": f"rounding r={r}"}
        s.append(F(x, p ** (weight * r // 2)))
    e = [F(1)]
    for j in range(1, rmax + 1):
        e.append(sum((-1) ** (i - 1) * e[j - i] * s[i - 1] for i in range(1, j + 1)) / j)
    for delta in (1, -1):
        full = e[:h + 1] + [delta * e[n - j] for j in range(h + 1, n + 1)] if False else None
        E = [F(0)] * (n + 1)
        for j in range(0, h + 1):
            E[j] = e[j]
        for j in range(h + 1, n + 1):
            E[j] = delta * E[n - j]
        if any(E[j] != e[j] for j in range(h + 1, min(rmax, n) + 1)):
            continue
        coeffs = [(-1) ** j * E[j] for j in range(n + 1)]
        sp = exact_split(coeffs)
        if sp["rest_on_circle"]:
            return {"det": delta, "coeffs": [str(c) for c in coeffs], "twist_k": k, **sp}
    return {"fail": "no fit"}


if __name__ == "__main__":
    name = sys.argv[sys.argv.index("--family") + 1]
    pmax = int(sys.argv[sys.argv.index("--pmax") + 1]) if "--pmax" in sys.argv else 200
    out = run(name, pmax)
    (ROOT / "out" / "m5" / "v20" / f"fixed-{name}.json").write_text(json.dumps(out, ensure_ascii=False, indent=1),
                                                                      "utf-8")
    for t0, rows in out["points"].items():
        ok = [r for r in rows if r["ok"]]
        print(name, "t0 =", t0, "primes", len(rows), "ok", len(ok),
              "tate ranks", [(r["p"], r["tate_rank"]) for r in ok][:24])
