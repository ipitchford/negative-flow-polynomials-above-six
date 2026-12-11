# Negative flow polynomials above six

**A certified disproof of the Jacobsen–Salas conjecture, with density and complexity consequences**

Start with **manuscript.pdf**.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25091140](https://doi.org/10.5281/zenodo.25091140) (all versions: [10.5281/zenodo.25091139](https://doi.org/10.5281/zenodo.25091139)).

The flow polynomial Φ_G(q) of a graph counts the ways to place nonzero values from a group of order q on its edges so that the values balance at every vertex. Seymour's six-flow theorem makes it positive at q = 6, 7, 8, … for every graph without a bridge. In 2013 Jacobsen and Salas conjectured that it is positive at every real q ≥ 6 (Conjecture 1.9 of arXiv:1009.4062; Conjecture 7.5 in Dong's 2019 survey).

Main results:

- **The conjecture is false.** Some simple, connected, cubic graph with at most 3,816 vertices, girth at least 7 and no cut of at most three edges separating two cycles has Φ_G(6.01) < 0. Some graph of the same kind with at most 5,216 vertices has Φ_G(6.05) < 0. Each has a real flow root in (6, 6.01) or (6, 6.05) respectively, and another below 7. The proof is an exact integer computation. It shows that the sum of Φ over an explicit, very large family of graphs is negative, and a minimal-counterexample argument supplies the structure. No specific graph is identified.
- **Density and a dichotomy.** At any q₀ > 2 where some graph has a negative flow value, simple real flow roots are dense near q₀, and zeros of the random-cluster polynomial Z_G(q, v) are dense in the region v < −q near q₀. At a real q > 2 where no graph is negative, (−1)^|E| Z_G(q, v) > 0 for all v < −q. This completes a route sketched by Ok and Perrett.
- **Complexity.** At such q (rational, not an integer), computing the sign of Z_G(q, v) for v ≤ −q is #P-hard, even for simple graphs of large girth. In particular this holds for the sign of Φ_G(601/100) and Φ_G(121/20). The proof uses a lemma of Goldberg and Jerrum.
- **An interval above four.** The exact flow polynomial of the generalised Petersen graph G(16,6) is negative between its roots 4.0252… and 4.2331…. Hence the density and hardness statements hold on that whole interval.

**What is not claimed.** No explicit graph with a negative flow value above six is given. Whether real flow roots are bounded (Dong's Conjecture 7.6) remains open. The eigenvalue estimates in Section 9, which suggest the construction reaches further as it grows, are floating-point observations, not results.

The research, proofs, computations and drafting were carried out with AI assistance. The manuscript has been checked internally (see `REVIEW.md` and `VERIFICATION.md`) but has **not been peer reviewed**, and no part of it is formalised in a proof assistant. The scripts check finite statements only. Author: Anonymous.

## Reproduce the checks

From `code/`:

~~~sh
bash reproduce.sh quick    # about 4 minutes; Python 3.10+ standard library only
bash reproduce.sh full     # adds the large exact computations (C++17, OpenMP, GMP; about 90 minutes)
~~~

The quick mode reruns four checks:

1. two brute-force checks of the recurrence against flow polynomials of every graph the construction produces for small parameters;
2. the cross-checks of the recorded certificate integers;
3. the Chinese-remainder verification of the recorded exact integers against independently computed residues;
4. the exact flow polynomial of G(16,6), with a Sturm root count.

The full mode also recompiles and reruns the five certificate computations and the multi-modular recomputation, then compares every output byte for byte with `evidence/`. On a 2026 Apple laptop it needed about 15 minutes on 3 threads for the certificates, with a peak of 2 GB, plus about 70 minutes on one thread for the residues (measured on a busy machine). Outputs are written to `code/replay-output/`, and nothing is deleted. The Python scripts exit non-zero on failure. `verify_small_flow.py` and `compare.py` use `assert`, so `reproduce.sh` unsets `PYTHONOPTIMIZE`.

| File | Role |
|---|---|
| `code/flow_certificate.cpp`, `code/flow_605.cpp` | Backward integer enclosures that certify the signs at 601/100 and 121/20 (Lemma 10) |
| `code/forward.cpp` | Exact forward computation of the same two integers, and a forward enclosure at 121/20 |
| `code/modular_crt.cpp`, `code/crt_verify.py` | Independent recomputation modulo 896 and 1,040 primes from a mechanically generated transfer; CRT confirmation of both exact integers |
| `code/brute_transfer.py`, `code/verify_small_flow.py` | Brute-force checks of the recurrence (105 and 24 cases) |
| `code/compare.py` | Consistency of all recorded integers, and the derivative budgets of Appendix A |
| `code/petersen_sign.py`, `code/gp_scan.py` | Exact flow polynomials of generalised Petersen graphs by a frontier dynamic programme; Sturm root isolation |
| `code/eig.cpp`, `code/scout.cpp`, `code/eigen_table.sh` | Floating-point heuristics quoted in Sections 4 and 9 (not part of any proof) |
| `evidence/` | Recorded outputs that the runner compares against |

To rebuild the PDF: `latexmk -pdf manuscript.tex`. The source needs only standard LaTeX packages (amsmath, tikz, hyperref, cleveref, booktabs, lmodern).

## Files

- `manuscript.tex`, `manuscript.pdf`: the paper.
- `code/`, `evidence/`: programs and recorded outputs (see the table above).
- `VERIFICATION.md`: what was checked, how, with what result, and what was not checked.
- `REVIEW.md`: the record of AI-assisted checking. It is not peer review.
- `AI_INDEX.md`: a machine-oriented index of claims and files.
- `LICENSE.md`, `licences/`: CC0 1.0 for text, figures and outputs, MIT for code, and the font licence.
- `SHA256SUMS`: digests of every other file.
