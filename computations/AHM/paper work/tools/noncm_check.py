"""P0 check: the transcendental block W of each fixed-point world is not CM (paper, proof of the density statement).

If W were induced from an algebraic Hecke character of an imaginary quadratic field K, then K is unramified outside
the bad primes of the motive ({2} for H2, {2, 3} for S33 and S3), and W would be Tate at every prime inert in K.
So it suffices to exhibit, for each such K, one prime q inert in K at which W is not Tate.

The Tate rank of Frob_q^2 on the rank-5 summand is computed exactly (tools/m5_hgmexact.py: Gauss sums in finite
fields, CRT, Weil bound), from the power sums over F_{q^2} and F_{q^4} and the functional equation. The rank is the
multiplicity of the roots of unity among the normalised eigenvalues; the part with non-integral rational
coefficients carries no root of unity.

    python -B tools/noncm_check.py            (system Python with numpy and sympy)
Output: out/P0/noncm.json
"""
from __future__ import annotations

import json

import sympy
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import m5_hgmexact as X  # noqa: E402
import m5_hgmgen as G  # noqa: E402

# imaginary quadratic fields unramified outside the bad primes, given by their discriminants
FIELDS = {"H2": [-4, -8], "S33": [-3, -4, -8, -24], "S3": [-3, -4, -8, -24]}
# the CM field of the block C of each world (paper, Table of worlds): C is Tate exactly at primes inert in it
C_FIELD = {"H2": -4, "S33": -4, "S3": -3}
PRIMES = [5, 7, 11, 13]


def kron(d: int, q: int) -> int:
    """Kronecker symbol (d/q) for an odd prime q not dividing d."""
    r = pow(d % q, (q - 1) // 2, q)
    return 1 if r == 1 else -1


def frob2(name: str, q: int) -> dict:
    al, be = G.FAMILIES[name]
    k = X.twist_k(q, al, be)
    if k is None:
        # q ≢ 1 mod the denominators: F_q carries no Gauss-sum formula, so read the Tate twist off F_{q^2}
        h2 = G.hyper_ab(q, 2, al, be)
        k2 = next(j for j in range(9) if all(abs(q ** j * v.real - round(q ** j * v.real)) < 0.02 for v in h2.values()))
        assert k2 % 2 == 0, (name, q, k2)
        k = k2 // 2
    t = (-1) % q
    s1 = F(X.trace_exact(q, 2, t, al, be, k, 4), q ** 4)
    s2 = F(X.trace_exact(q, 4, t, al, be, k, 4), q ** 8)
    e1, e2 = s1, (s1 * s1 - s2) / 2
    fits = []
    for delta in (1, -1):
        coeffs = [F(1), -e1, e2, -delta * e2, delta * e1, F(-delta)]
        sp = G.exact_split(coeffs)
        if sp["rest_on_circle"]:
            # factor the rest over Q; an irreducible factor carries roots of unity iff it is cyclotomic, i.e. iff its
            # (monic) coefficients are integers (all roots lie on the unit circle; Kronecker's theorem)
            rest = [F(x) for x in sp["rest"]]
            x = sympy.symbols("x")
            poly = sympy.Poly([sympy.Rational(c.numerator, c.denominator) for c in rest], x)
            cyc = 0
            factors = []
            for fac, mult in sympy.factor_list(poly)[1]:
                monic = sympy.Poly(fac, x).monic()
                integral = all(c.q == 1 for c in monic.all_coeffs())
                factors.append({"factor": str(monic.as_expr()), "mult": mult, "cyclotomic": integral})
                if integral:
                    cyc += monic.degree() * mult
            tate = sp["mult_plus1"] + sp["mult_minus1"] + cyc
            fits.append({"det": delta, "tate_rank": tate, "factors": factors})
    return {"q": q, "s1": str(s1), "s2": str(s2), "fits": fits}


def main() -> None:
    out = {}
    for name in FIELDS:
        rows = []
        for q in PRIMES:
            r = frob2(name, q)
            ranks = {f["tate_rank"] for f in r["fits"]}
            c_tate = kron(C_FIELD[name], q) == -1
            expect_nonW = 1 + (2 if c_tate else 0)  # the line L, plus C at its inert primes
            r["C_tate"] = c_tate
            r["W_tate"] = None if len(ranks) != 1 else (ranks.pop() > expect_nonW)
            rows.append(r)
            print(name, q, "fits", [(f["det"], f["tate_rank"]) for f in r["fits"]], "C tate", c_tate, "W tate", r["W_tate"])
        verdict = {}
        for d in FIELDS[name]:
            wit = [r["q"] for r in rows if kron(d, r["q"]) == -1 and r["W_tate"] is False]
            verdict[str(d)] = wit
        out[name] = {"rows": rows, "inert_witnesses": verdict,
                     "not_CM": all(verdict[str(d)] for d in FIELDS[name])}
        print(name, "witnesses", verdict, "not CM:", out[name]["not_CM"])
    dst = HERE / "out" / "P0" / "noncm.json"
    dst.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
