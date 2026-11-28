"""The computations behind the density theorem (paper, Theorem 11.6 and Appendix B.2).

For each fixed-point world and each prime q in PRIMES (q not bad, q != ell), the characteristic polynomial of the
normalised Frobenius phi (or of phi^2, over F_{q^2}, when q is not 1 modulo the denominators of the datum) on the
rank-5 summand is computed exactly (tools/m5_hgmexact.py: Gauss sums in finite fields, CRT, Weil bound) and determined
(the functional-equation sign is fixed by the third power sum). It is factored over Q into
  * cyclotomic factors (x - 1, x + 1, and monic irreducible factors with integer coefficients), and
  * non-cyclotomic irreducible quadratics, which are classified by the q-adic valuations of their roots: valuations
    {-2, 2} (for phi; {-4, 4} for phi^2) can only come from the definite block W (Hodge slopes 0, 2, 4 of S), and
    valuations {-1, 1} ({-2, 2} for phi^2) only from the CM block C (Hodge slopes 1, 3); Mazur's inequality.
So W (resp. C) is potentially Tate at q iff no factor of W-type (resp. C-type) occurs. From these flags:
  (a) the finite and unipotent images on S are excluded by one prime where W is not potentially Tate;
  (b) for every quadratic character chi unramified outside B and ell, a prime with chi(q) = -1 and W not potentially
      Tate excludes the dihedral image with character chi;
  (c) for every quadratic character chi unramified outside B and ell other than 1 and chi_K, a prime with
      chi(q) = -1 and C not potentially Tate shows det(phi | C) != chi (a reflection is always potentially Tate).

    python -B tools/density_check.py          -> out/P0/density.json   (exit 1 if a case is not excluded)
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import sympy

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import m5_hgmexact as X  # noqa: E402
import m5_hgmgen as G  # noqa: E402

WORLDS = {"H2": {"bad": [2], "ell": 3, "cm": -4}, "S33": {"bad": [2, 3], "ell": 5, "cm": -4},
          "S3": {"bad": [2, 3], "ell": 5, "cm": -3}}
PRIMES = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
CHEAP_FROB2 = 53          # phi^2 over F_{q^4} only for q up to this bound (cost ~ q^4)
X_ = sympy.symbols("x")


def fundamental_discriminants(primes: list[int]) -> list[int]:
    odd = [p if p % 4 == 1 else -p for p in primes if p != 2]
    out = set()
    for k in range(len(odd) + 1):
        for sub in combinations(odd, k):
            m = 1
            for x in sub:
                m *= x
            for two in ([1, -4, 8, -8] if 2 in primes else [1]):
                if m * two != 1:
                    out.add(m * two)
    return sorted(out)


def kron(d: int, q: int) -> int:
    r = pow(d % q, (q - 1) // 2, q)
    return 0 if r == 0 else (1 if r == 1 else -1)


def vq(x: sympy.Rational, q: int) -> int:
    n, d = int(x.p), int(x.q)
    v = 0
    while n % q == 0:
        n //= q
        v += 1
    while d % q == 0:
        d //= q
        v -= 1
    return v


def classify(coeffs: list[F], q: int, power: int) -> dict:
    """Factor the characteristic polynomial (coefficients from the top) and classify the factors."""
    poly = sympy.Poly([sympy.Rational(c.numerator, c.denominator) for c in coeffs], X_)
    out = {"cyclotomic_degree": 0, "W_factors": [], "C_factors": [], "other": []}
    for fac, mult in sympy.factor_list(poly)[1]:
        mon = sympy.Poly(fac, X_).monic()
        cs = mon.all_coeffs()
        if all(c.q == 1 for c in cs):
            out["cyclotomic_degree"] += mon.degree() * mult
            continue
        if mon.degree() != 2:
            out["other"].append(str(mon.as_expr()))
            continue
        # x^2 - t x + 1: roots of valuations +-v with v = -v_q(t) when v_q(t) < 0
        t = -cs[1]
        v = -vq(t, q) if t != 0 else 0
        rec = {"factor": str(mon.as_expr()), "mult": mult, "slope": v}
        if v == 2 * power:
            out["W_factors"].append(rec)
        elif v == power:
            out["C_factors"].append(rec)
        else:
            out["other"].append(str(mon.as_expr()))
    return out


def charpoly(name: str, q: int) -> tuple[list[F], int, str] | None:
    al, be = G.FAMILIES[name]
    if X.twist_k(q, al, be) is not None:
        r = X.charpoly_exact(q, q - 1, al, be, 4, 3)
        if not r["determined"]:
            return None
        return [F(c) for c in r["fits"][0]["coeffs"]], 1, "phi over F_q"
    if q > CHEAP_FROB2:
        return None
    h2 = G.hyper_ab(q, 2, al, be)
    k2 = next(j for j in range(9) if all(abs(q ** j * v.real - round(q ** j * v.real)) < 0.02 for v in h2.values()))
    k = k2 // 2
    t = (-1) % q
    s1 = F(X.trace_exact(q, 2, t, al, be, k, 4), q ** 4)
    s2 = F(X.trace_exact(q, 4, t, al, be, k, 4), q ** 8)
    e1, e2 = s1, (s1 * s1 - s2) / 2
    # det(phi^2) = det(phi)^2 = 1, so the functional equation of phi^2 has sign +1
    c = [F(1), -e1, e2, -e2, e1, F(-1)]
    if not G.exact_split(c)["rest_on_circle"]:
        return None
    return c, 2, "phi^2 over F_{q^2}"


def main() -> int:
    out, ok_all = {}, True
    for name, w in WORLDS.items():
        rows = []
        for q in PRIMES:
            if q in w["bad"] or q == w["ell"]:
                continue
            cp = charpoly(name, q)
            if cp is None:
                continue
            coeffs, power, how = cp
            cl = classify(coeffs, q, power)
            rows.append({"q": q, "how": how, **cl, "W_pot_tate": not cl["W_factors"],
                         "C_pot_tate": not cl["C_factors"], "inert_in_K": kron(w["cm"], q) == -1})
        chars = fundamental_discriminants(w["bad"] + [w["ell"]])
        wit_W = {str(d): [r["q"] for r in rows if kron(d, r["q"]) == -1 and not r["W_pot_tate"]] for d in chars}
        wit_C = {str(d): [r["q"] for r in rows if kron(d, r["q"]) == -1 and not r["C_pot_tate"]]
                 for d in chars if d != w["cm"]}
        unclassified = [r["q"] for r in rows if r["other"]]
        ok = all(wit_W.values()) and all(wit_C.values()) and any(not r["W_pot_tate"] for r in rows) \
            and not unclassified
        # the theorem's set T among the primes computed: W potentially Tate, or C potentially Tate at a split prime
        T = [r["q"] for r in rows if r["W_pot_tate"] or (r["C_pot_tate"] and not r["inert_in_K"])]
        C_inert = [r["q"] for r in rows if r["inert_in_K"] and not r["C_pot_tate"]]
        ok_all &= ok
        out[name] = {"ell": w["ell"], "bad": w["bad"], "rows": rows, "characters": chars, "witnesses_W": wit_W,
                     "witnesses_C": wit_C, "T": T, "C_not_tate_at_inert": C_inert, "unclassified": unclassified,
                     "all_cases_excluded": ok}
        print(f"{name}: ell = {w['ell']}; primes {[r['q'] for r in rows]}")
        print(f"   T among these primes: {T};  C not potentially Tate at an inert prime: {C_inert}")
        print(f"   unclassified factors at {unclassified}")
        for d in chars:
            cw = wit_C.get(str(d), "-")
            print(f"   chi_{d:>5}: W witnesses {wit_W[str(d)][:5]}   C witnesses {cw if cw == '-' else cw[:5]}")
        print("   all cases excluded:", ok)
    (HERE / "out" / "P0" / "density.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
