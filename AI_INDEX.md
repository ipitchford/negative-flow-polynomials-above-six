# AI_INDEX

Machine-oriented index of this package. Theorem numbers refer to [manuscript.pdf](manuscript.pdf) ([source](manuscript.tex)).

- Title: Negative flow polynomials above six: a certified disproof of the Jacobsen–Salas conjecture, with density and complexity consequences
- Version 0.1.0-candidate. DOI [10.5281/zenodo.25091140](https://doi.org/10.5281/zenodo.25091140) (concept DOI [10.5281/zenodo.25091139](https://doi.org/10.5281/zenodo.25091139)). Repository https://github.com/ipitchford/negative-flow-polynomials-above-six. Page https://evidencepress.org/releases/negative-flow-polynomials-above-six/
- Author: Anonymous. Licences: text, figures and outputs CC0-1.0; code MIT ([LICENSE.md](LICENSE.md), [licences/](licences/)).
- Status: AI-assisted; internally checked; not peer reviewed; not formalised. The scripts check finite statements only.
- Field: algebraic and enumerative graph theory (flow polynomials, Tutte and random-cluster polynomials), computational complexity, computer-assisted proof.
- Problem addressed: Jacobsen and Salas, "Is the five-flow conjecture almost false?", J. Combin. Theory Ser. B 103 (2013) 532–565, Conjecture 1.9 (arXiv:1009.4062v4); Dong, J. Graph Theory 92 (2019), Conjectures 7.5 and 7.6.

## Claims

| Id | Statement (short) | Location | Status | Evidence |
|---|---|---|---|---|
| C1 | There is a simple cubic graph, cyclically 4-edge-connected, of girth ≥ 7, with ≤ 3,816 vertices and Φ_G(601/100) < 0. The Jacobsen–Salas conjecture is false. No explicit witness is given; the certificate proves existence. | Theorem 1 | Proved, computer-assisted | [evidence/certificate.log](evidence/certificate.log), [evidence/forward.log](evidence/forward.log), [evidence/crt601.txt](evidence/crt601.txt), [evidence/brute_transfer.txt](evidence/brute_transfer.txt), [evidence/comparison.txt](evidence/comparison.txt) |
| C2 | The same at 121/20 with ≤ 5,216 vertices. | Theorem 2 | Proved, computer-assisted | [evidence/flow_605.log](evidence/flow_605.log), [evidence/forward2.log](evidence/forward2.log), [evidence/exact2.log](evidence/exact2.log), [evidence/crt605.txt](evidence/crt605.txt) |
| C3 | If Φ_H(q₀) < 0 for some graph H and q₀ > 2, then simple real flow roots are dense near q₀ (graphs simple, bridgeless, any girth), and zeros of Z_G are dense in v < −q near q₀. | Theorem 3 | Proved | Proof only |
| C4 | For real q > 2: either (−1)^{\|E\|} Z_G(q,v) > 0 for all G and all v < −q, or C3 holds at q. The closure of simple real flow roots in (2,∞) equals the closure of the set of negative points. | Theorem 4 | Proved | Proof only |
| C5 | For rational non-integer q > 2 and rational v ≤ −q, the sign of Z_G(q,v) is #P-hard if some graph is negative at q, and polynomial-time otherwise. This includes the sign of Φ_G(601/100) and Φ_G(121/20). | Corollary 5 | Proved using Goldberg–Jerrum Lemma 2 (cited, not reproved) | Proof only |
| C6 | Φ_{G(16,6)} is negative exactly between its two roots above 4, at 4.0252… and 4.2331…. C3 and C5 hold on that whole interval. | Theorem 6 | Proved, computer-assisted | [evidence/petersen_16_6.txt](evidence/petersen_16_6.txt), [code/petersen_sign.py](code/petersen_sign.py); scan [evidence/gp_scan.txt](evidence/gp_scan.txt) |
| C7 | The certified sums stay negative for \|q − 6.01\| < 10^−400 and \|q − 6.05\| < 10^−530. | Proposition 14 | Proved | [evidence/comparison.txt](evidence/comparison.txt), [code/compare.py](code/compare.py) |
| H1 | The construction's threshold seems to grow with the number of sockets (≈ 6.03 to 6.21 for N = 42 to 60). | Section 9 | Floating-point heuristic, not claimed | [evidence/eigen_heuristic.txt](evidence/eigen_heuristic.txt) |
| O1 | An explicit witness graph above six; boundedness of real flow roots (Dong's Conjecture 7.6). | Section 9 | NOT established; open | — |

## Key objects

- Construction: N sockets with one hub. A round attaches two new vertices to the hub and to any ordinary socket (with replacement). After t rounds all sockets are paired, and every history is summed.
- State: (h; P) = hub-block size and the multiset of other block sizes (parts ≥ 2); p(N−2) states.
- Recurrence: equation (5) (Proposition 9) and terminal recursion (4).
- Certificate parameters: N = 46, t = 1900, initial (3; 3^13, 4) at 601/100; N = 48, t = 2600, initial (3; 3^15) at 121/20.

## Replay

From `code/`, run `bash reproduce.sh quick` (Python 3.10 or later, standard library only; set `PYTHON=<interpreter>` if `python3` is not a working interpreter; about 2.5 to 4 minutes). It ends `ALL quick CHECKS PASSED` and compares every output with [evidence/](evidence/). `bash reproduce.sh full` also recompiles and reruns the C++ certificate computations (C++17, OpenMP, GMP; about 90 minutes). Runner: [code/reproduce.sh](code/reproduce.sh). Records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt), [VERIFICATION.md](VERIFICATION.md).

## Related work

The construction adapts a public, Lean-checked Left to Solve contribution credited to JoshuaHobbes, which answered Mohar's question at q = 11/2; nothing in this package depends on it. The density route was sketched by Ok and Perrett (2018); the hardness lemma is Lemma 2 of Goldberg and Jerrum (2014), who anticipated generalised Petersen graphs in this role. Seymour's integer six-flow theorem is untouched. No priority claim is made.

## Scope and limits

No explicit graph with a negative flow value above six is given. Whether real flow roots are bounded (Dong's Conjecture 7.6) remains open. The eigenvalue estimates of Sections 4 and 9, which suggest that the construction reaches further as it grows, are floating-point heuristics, not results. The scripts check finite statements only. Unrefereed candidate.

## Assurance

AI-assisted, internally checked, not peer reviewed, not formalised. Checks: line-by-line rederivation by the lead; a brute-force check of the recurrence against flow polynomials of 285,675 small graphs; an independently written multi-modular recomputation that confirms both large certificate integers exactly by the Chinese remainder theorem; a byte-identical replay of the full C++ certificate computations by the lead; a structured AI-assisted review and AI proof audits by a second system; and a clean replay of the quick checks at release. These are AI-assisted checks, not peer review. See [REVIEW.md](REVIEW.md), [VERIFICATION.md](VERIFICATION.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json).

## Files

- [manuscript.tex](manuscript.tex), [manuscript.pdf](manuscript.pdf): the paper (19 pages).
- [code/reproduce.sh](code/reproduce.sh): runner (`quick` or `full`). Each step compares with `evidence/`.
- [code/](code/): C++ and Python sources (see [README.md](README.md)).
- [evidence/](evidence/): recorded outputs.
- [README.md](README.md), [VERIFICATION.md](VERIFICATION.md), [REVIEW.md](REVIEW.md), [LICENSE.md](LICENSE.md), [licences/](licences/), [CITATION.cff](CITATION.cff), [SHA256SUMS](SHA256SUMS).
