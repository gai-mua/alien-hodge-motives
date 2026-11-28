"""Appendix B, Table B.4: the rank-seven worlds against the discriminant-field prediction (paper, Section 14).

Input: the exact characteristic polynomials of the normalised Frobenius on the rank-7 motives at t = -1
(out/m5/v20/rank7-exact-v2.json of the GAI-MUA workspace; exact Gauss-sum arithmetic). For each prime with a
determined functional-equation sign delta = det(phi) and Tate multiplicity m = (number of eigenvalues +1) + (number -1):

  * the Levelt splitting is S (rank 3) + R (rank 4); phi has an eigenvalue lambda_S = det(phi|S) on S, and
    det(phi) = lambda_S * det(phi|R);
  * the prediction is det(phi|R) = chi_F(q), F = Q(sqrt(disc R_B));
  * m = 1: R has no eigenvalue +-1, so det(phi|R) = +1 (Lemma 8.6) and the data DETERMINE it;
  * m = 3: R has two eigenvalues +-1; the data are CONSISTENT with det(phi|R) = -1 iff the three signs are not all
    equal, and with det(phi|R) = +1 in every case, so they do not determine it.

    python -B tools/rank7_table.py        -> out/P0/rank7.json
"""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
SRC = HERE.parents[1] / "out" / "m5" / "v20" / "rank7-exact-v2.json"


def squarefree(n: int) -> int:
    s, m, p = (1 if n > 0 else -1), abs(n), 2
    while p * p <= m:
        while m % (p * p) == 0:
            m //= p * p
        p += 1
    return s * m


def kron(d: int, q: int) -> int:
    r = pow(d % q, (q - 1) // 2, q)
    return 1 if r == 1 else -1


def main() -> None:
    worlds = json.loads(SRC.read_text(encoding="utf-8"))
    out = []
    for i, w in enumerate(worlds):
        W = w["world"]
        rS, sigS, diagS = W["blocks"]["1"]
        rR, sigR, diagR = W["blocks"]["-1"]
        disc = 1
        for x in diagR:
            disc *= x
        D = squarefree(disc)
        rows = []
        for r in w["rows"]:
            q = r["p"]
            if len(r["fits"]) != 1:
                rows.append({"q": q, "status": "sign of the functional equation not determined"})
                continue
            f = r["fits"][0]
            m = f["plus"] + f["minus"]
            chi = kron(D, q)
            if m == 1:
                status = "determined, agrees" if chi == 1 else "determined, DISAGREES"
            elif m == 3:
                mixed = f["plus"] not in (0, 3)
                status = "consistent, not determined" if (chi == -1 and mixed) or chi == 1 else "INCONSISTENT"
            else:
                status = f"Tate multiplicity {m}"
            rows.append({"q": q, "delta": f["det"], "plus": f["plus"], "minus": f["minus"], "chi_F": chi,
                         "status": status})
        out.append({"world": i, "alpha": W["alpha"], "beta": W["beta"], "hodge": W["hodge"], "S_diag": diagS,
                    "S_signature": sigS, "R_diag": diagR, "R_signature": sigR, "disc_R": disc, "F_R": D,
                    "rows": rows})
        print(f"world {i}: hodge {W['hodge']}  R = {diagR} {sigR}  F = Q(sqrt {D})")
        for r in rows:
            print("   ", r)
    (HERE / "out" / "P0" / "rank7.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
