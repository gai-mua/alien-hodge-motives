"""Appendix B, Table B.1: the motive H2 at t = -1 for all primes 5 <= q < 1000, recomputed exactly.

For each q: the exact normalised power sums p1 = tr(phi), p2 = tr(phi^2) of Frobenius on the rank-5 summand
(tools/m5_hgmexact.py, BCM normalisation; Gauss sums in finite fields, CRT, Weil bound). The decomposition
L + C + W is then checked as follows: eps = (-2/q) on the line L; on C the polynomial x^2 - (a/q) x + chi(q), with a the
q-th coefficient of eta(4 tau)^6 and chi = chi_{-4}; the trace tW of W is solved from p1 and the identity for p2 is
checked exactly. W is potentially Tate iff tW lies in {-2, -1, 0, 1, 2}.

    python -B tools/h2_table.py [qmax]      -> out/P0/h2-table.json (resumable: finished primes are kept)
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import m5_hgmexact as X  # noqa: E402
import m5_hgmgen as G  # noqa: E402
from sympy import primerange  # noqa: E402

OUT = HERE / "out" / "P0" / "h2-table.json"


def eta6(n: int) -> list[int]:
    """Coefficients c[1..n] of eta(4 tau)^6 = q prod_{m>=1} (1 - q^{4m})^6."""
    c = [0] * (n + 1)
    c[0] = 1
    for m in range(1, n // 4 + 1):
        for _ in range(6):
            for k in range(n, 4 * m - 1, -1):
                c[k] -= c[k - 4 * m]
    return [0] + c[:n]          # index k -> coefficient of q^k


def leg(a: int, p: int) -> int:
    r = pow(a % p, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def main() -> None:
    qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    al, be = G.FAMILIES["H2"]
    coef = eta6(qmax)
    rows = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else []
    done = {r["q"] for r in rows}
    for q in primerange(5, qmax):
        if q in done:
            continue
        t0 = time.time()
        k = X.twist_k(q, al, be)
        p1 = F(X.trace_exact(q, 1, q - 1, al, be, k, 4), q ** 2)
        p2 = F(X.trace_exact(q, 2, q - 1, al, be, k, 4), q ** 4)
        eps, a, chi = leg(-2, q), coef[q], (1 if q % 4 == 1 else -1)
        tW = p1 - eps - F(a, q)
        p2_pred = 1 + (F(a, q) ** 2 - 2 * chi) + (tW ** 2 - 2)
        rows.append({"q": q, "p1": str(p1), "p2": str(p2), "eps": eps, "a_eta": a, "tW": str(tW),
                     "p2_check": p2 == p2_pred, "W_pot_tate": tW in (F(-2), F(-1), F(0), F(1), F(2)),
                     "sec": round(time.time() - t0, 1)})
        OUT.write_text(json.dumps(sorted(rows, key=lambda r: r["q"]), indent=0), encoding="utf-8")
        print(q, rows[-1]["tW"], rows[-1]["p2_check"], rows[-1]["W_pot_tate"], rows[-1]["sec"], flush=True)
    bad = [r["q"] for r in rows if not r["p2_check"]]
    pot = [r["q"] for r in rows if r["W_pot_tate"]]
    print(f"{len(rows)} primes; p2 identity fails at {bad}; W potentially Tate at {pot}")


if __name__ == "__main__":
    main()
