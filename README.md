<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24618111"><img src="assets/banner.png" alt="Alien Hodge Motives and Grothendieck's Standard Conjectures — the Alien Hodge Motive at the centre; round it the two summits, Hilbert reciprocity, the fixed point, sign reversal, and the Alien Hodge Conjectures I and II" width="100%"></a>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24618111"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24618111-1E5A88?style=flat" alt="DOI 10.5281/zenodo.24618111"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/paper-CC%20BY%204.0-0A131E?style=flat" alt="Paper: CC BY 4.0"></a>
  <a href="LICENSE-APACHE"><img src="https://img.shields.io/badge/Lean%20code-Apache%202.0-0A131E?style=flat" alt="Lean code: Apache 2.0"></a>
  <img src="https://img.shields.io/badge/Lean%204-210%20theorems%2C%203%20axioms-536372?style=flat" alt="Lean 4: 210 theorems, three standard axioms">
  <img src="https://img.shields.io/badge/pages-113-536372?style=flat" alt="113 pages">
  <img src="https://img.shields.io/badge/version-1.0.0-536372?style=flat" alt="Version 1.0.0">
  <a href="https://orcid.org/0009-0000-8718-222X"><img src="https://img.shields.io/badge/ORCID-0009--0000--8718--222X-A6CE39?style=flat" alt="ORCID 0009-0000-8718-222X"></a>
</p>

<p align="center">
  <b><a href="paper/Alien-Hodge-Motives.pdf">Read the paper</a></b> (0.9 MiB, 113 pages) ·
  <a href="https://doi.org/10.5281/zenodo.24618111">Zenodo</a> ·
  <a href="src/">LaTeX source</a> ·
  <a href="lean/">Lean companion</a> ·
  <a href="supplement/lean-anchors.md">Lean anchors</a> ·
  <a href="computations/">Computations</a>
</p>

# Alien Hodge Motives and Grothendieck's Standard Conjectures

***Levelt Splitting, Sign Reversal, and the Hodge-Type Conjecture for Non-CM Hypergeometric Motives***

Vincent Liu · [WiseMotif.ai](https://wisemotif.ai) · Version 1.0.0 · November 2026 · doi:[10.5281/zenodo.24618111](https://doi.org/10.5281/zenodo.24618111)

A research result of the GAI-MUA engine of WiseMotif.ai.

## Abstract

Grothendieck proposed his standard conjectures in 1968 as the foundation of the theory of motives. Their two central open cases meet on fourfolds: the Lefschetz conjecture *B* in characteristic zero, and the Hodge-type conjecture for codimension-two cycles in positive characteristic. We introduce Alien Hodge Motives: systems of realisations over a finite field recording, for every Frobenius block, its quadratic spaces at all finite places and a sign at infinity read from the Newton polygon rather than from a Betti lift. Hilbert reciprocity gives positivity criteria free of the Tate conjecture, a sign law for blocks of rank two, and a dichotomy: local data decide blocks of rank at most three and are blind in rank four. We apply this to three hypergeometric motives of Hodge type (1,1,1,1,1) at the fixed point *t* = −1 of *t* ↦ 1/*t*. They are not of CM type, and no algebraic correspondence relating them to abelian varieties or K3 surfaces is known. A Levelt involution splits each orthogonally into a definite part of rank three and a CM part of rank two, negative definite in Betti cohomology. Under stated geometric hypotheses we prove that the intersection form is positive definite on numerical classes in the hypergeometric summand at all primes outside a finite set and a set of density zero, without the Tate conjecture or CM lifts; on the CM part the sign is opposite to the Betti sign. The arithmetic core is verified in Lean 4. Two Alien Hodge Conjectures, whose implications are formal, give both central cases.

## Scope

We do not prove the standard conjectures, nor either summit in general. The obstruction that motivated this work, the walls of the Dwork family of sextic fourfolds, is not resolved. The main theorem rests on geometric hypotheses stated in the paper and concerns cycles modulo numerical equivalence. The two implications from the Alien Hodge Conjectures to the two central cases are formal. The paper has not been refereed.

## The paper

The three main theorems are stated in Section 1:

- **Theorem A** (The fixed-point theorem)
- **Theorem B** (Local–global principles)
- **Theorem C** (The Alien Hodge Conjectures)

| Part | Title | Sections |
|---|---|---|
| I | Grothendieck’s dream and the two summits | §§2–4 |
| II | Alien Hodge Motives | §§5–11 |
| III | The fixed-point theorem | §§12–19 |
| IV | The Alien Hodge Conjectures and the two summits | §§20–23 |

Appendix A is the formal companion, Appendix B the exact computations and their data, Appendix C the published
results used as inputs and their applicability, Appendix D the certificates.

## The Lean companion

[`lean/`](lean/) is a self-contained Lean 4 package: the ten Alien Hodge modules of the paper and the modules of the
GAI-MUA library they use, 66 modules in all, with the toolchain `leanprover/lean4:v4.36.0-rc2` (a release candidate) and
Mathlib at commit `b7fb16a940e9d6383e4376cecea18bb818a2d2e3`. For each of its 210 theorems `#print axioms` reports no axioms other than
`propext`, `Classical.choice` and `Quot.sound` (2 of them none), and the environment replays through the
kernel checker `leanchecker`. The Lean code verifies the arithmetic core and the reduction steps of the paper; the
geometric inputs enter as hypotheses, stated in the paper (Appendices A and C).

```sh
cd lean
bash run_verify.sh        # lake build, #print axioms, leanchecker; logs in ../verification/ of a working copy
```

The record of the rebuild is in [`verification/`](verification/); every anchored statement of the paper, with its page
and its Lean declarations, is in [`supplement/lean-anchors.md`](supplement/lean-anchors.md).

## The computations

[`computations/`](computations/) holds the scripts of Appendix B and their output, in the layout in which they were run:
the exact Gauss-sum library (`tools/m5_hgmexact.py`, with `--selftest`), the scripts of the appendix and their JSON
output (`AHM/paper work/tools/`, `AHM/paper work/out/P0/`), and the rank-seven data (`out/m5/v20/`). Python 3.11 or
later with numpy and sympy; run the scripts from `computations/AHM/paper work/`.

## Building the PDF

The source compiles with pdfLaTeX alone, with no script and no bibliography program:

```sh
cd src
pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
```

The deposited PDF was built with TeX Live 2025 in its final state (LaTeX 2025-11-01, newpxmath 1.551), the
environment in which Hexagon compiles; with it the three passes give the same PDF line for line.

## Contents of the repository

| Path | Contents |
|---|---|
| [`paper/Alien-Hodge-Motives.pdf`](paper/Alien-Hodge-Motives.pdf) | the paper, as deposited at Zenodo |
| [`src/`](src/) | the LaTeX source (pdfLaTeX; ASCII), the same as the source archive at Zenodo |
| [`lean/`](lean/) | the Lean 4 companion |
| [`verification/`](verification/) | build log, axiom report, kernel replay, the exported declarations |
| [`supplement/lean-anchors.md`](supplement/lean-anchors.md) | every anchored statement with its page and its Lean declarations |
| [`computations/`](computations/) | the scripts of the exact computations and their output |
| [`ledger/`](ledger/) | the front matter, the bibliography with its online check, the quotations |
| [`SHA256SUMS`](SHA256SUMS) | SHA-256 of the PDF and of the two archives deposited at Zenodo |

## Authorship and the use of AI

WiseMotif.ai is an AI-native company, and the research reported here was carried out throughout with AI assistance, including the GAI-MUA engine for reasoning and the discovery of mathematical structure, for search and for formal verification. The ideas, the framework and the theory of Alien Hodge Motives originate with the author, who is responsible for the paper. The work is protected by copyright.

## Citation

```bibtex
@misc{Liu2026AlienHodge,
  author    = {Liu, Vincent},
  title     = {Alien Hodge Motives and Grothendieck's Standard Conjectures: Levelt Splitting, Sign Reversal, and the Hodge-Type Conjecture for Non-CM Hypergeometric Motives},
  year      = {2026},
  version   = {1.0.0},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24618111},
  url       = {https://doi.org/10.5281/zenodo.24618111}
}
```

## Licence

The text of the paper is released under the Creative Commons Attribution 4.0 International licence
([`LICENSE`](LICENSE)); the Lean code of the formal companion under the Apache License 2.0
([`LICENSE-APACHE`](LICENSE-APACHE)). See [`NOTICE`](NOTICE).

---

<sub>Vincent Liu · <a href="https://wisemotif.ai">WiseMotif.ai</a> · ORCID <a href="https://orcid.org/0009-0000-8718-222X">0009-0000-8718-222X</a> · <a href="https://grothendiecklab.com">Grothendieck Lab</a></sub>
