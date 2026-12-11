# Record of AI-assisted checking

This file records how the manuscript was checked. All of the checking was AI-assisted. **It is not peer review.** No human referee has assessed the paper. The file lists the objections that were raised and what was done about each.

## What was done

1. **Attempts to break the main theorem.** The conjecture was read at its source (Jacobsen and Salas, arXiv:1009.4062v4, Conjecture 1.9: every bridgeless graph is positive on [6, ∞)). The literature, including the works citing that paper, was searched for an earlier disproof, and none was found. Every step from "the sum is negative" to "a simple, cubic, girth ≥ 7, cyclically 4-edge-connected graph is negative" was rederived by hand. The one-round recurrence was rederived from all sixteen subset terms. The integer scaling, the error recursion and the derivative budgets were checked.
2. **Independent code.** Two programs were written separately from the original certificate programs:
   - a brute-force check that builds every graph of the construction for small parameters and compares the summed flow polynomials with a mechanically generated recurrence;
   - a multi-modular recomputation of both certified integers, which confirms them exactly by the Chinese remainder theorem.
   A third program computes the flow polynomial of G(16,6) exactly.
3. **Clean replay.** All original computations were rerun in a fresh copy and matched the archived outputs byte for byte.
4. **Structured multi-role review** of the earlier draft. Five roles were covered: editor, methodology (rigour and reproducibility), domain specialist (graph polynomials), a cross-disciplinary perspective (statistical physics and complexity) and a devil's advocate. No step of any proof was found to be false, and no critical issue was raised.
5. **Independent proof audits by a second AI system,** one prompt per headline claim. Each prompt gave the definitions and full proofs and asked only for counterexamples and gaps.
6. **Prior-art check.** Bibliographic records were checked against Crossref. The quoted statements of Jacobsen–Salas, Jackson, Dong, Ok–Perrett and Goldberg–Jerrum were read in their arXiv versions.

## Objections and dispositions

### Correctness and verification

| Objection | Disposition |
|---|---|
| The two large computations in the earlier draft were described as independent, but the exact forward program types the same five-term recurrence as the certificate. They therefore check arithmetic, not the derivation. | Section 4.1 now names three checks, each with its scope. The derivation is checked by brute force (105 cases, 285,675 graphs) and by a mechanically generated recurrence. The two integers are confirmed by an independently written multi-modular recomputation. |
| The key derivation was compressed, so a reader could not verify the recurrence. | Lemma 8 (two averaging rules) and Table 3 (all sixteen terms, with sign, weight and resulting state) were added. |
| Does every graph in the family have the claimed structure? | No, and none is claimed. The family contains loops, bridges and disconnected graphs. The structure comes from a smallest negative cubic graph (Proposition 12), and the text says so. |
| The minimality class in the structural proposition was unclear. | It is stated: cubic multigraphs, with loops and parallel edges allowed. |
| The local density statement, and its fixed-v version, were not part of a numbered theorem. | They are now Theorem 3, with the non-constancy argument given on both fixed-q and fixed-v slices. |
| The derivative budgets behind the negativity intervals were asserted. | Appendix A writes out the factorisation and the row-sum bounds. |
| The dichotomy is not effective. | Stated after its proof. |
| The gadget in the hardness reduction was not explicit. | It is a fixed constant of the reduction and depends only on (q, v). This is now stated. |
| Why does the sign change only after about 1,850 rounds? | A spectral heuristic is given and labelled non-rigorous. Floating point gets the sign wrong at round 1,900, which is why exact arithmetic is used. The parameters were found by trial and do not affect validity. |

### Positioning and presentation

| Objection | Disposition |
|---|---|
| An outside reader had no overview, no figure and a jargon-filled abstract. | The paper now opens with a plain introduction, a claims table, a notation table, a figure of one construction round, a figure of the G(16,6) polynomial and a plain-English summary. |
| Credit to Ok–Perrett (density route, pp. 9–10) and to Goldberg–Jerrum (Lemma 2, Remark 24) was too weak. | Both are credited where used. The text says what is new: a single negative graph suffices, because a smallest one and an edge deletion have opposite signs. |
| The girth criterion is due to Oxley and Jackson. | Jackson's Corollaries 39–40 are cited, and the relation to Proposition 12 is explained. |
| Does the result say anything between 4 and 6? | Yes. A new exact computation shows Φ_{G(16,6)} < 0 on an interval above four, giving Theorem 6. |
| The construction's origin was described informally. | It is now described in mathematical terms: what the earlier Lean-checked contribution proved (q = 11/2), how the construction differs, and that nothing here depends on it. |
| No explicit witness. | Discussed in Section 9. The text explains why derandomisation fails here and poses the question as open. |

### Second-system audit

Round 1 audited the source draft, with one prompt per headline claim:
- the certificate and the structured witness;
- density, dichotomy, complexity and the derivative budgets.

Round 2 audited the rewritten manuscript, the new G(16,6) theorem and the new verification code. The auditor re-derived the transfer terms, the degree budgets, the cut and cycle reductions, the error recursions and the radius inequalities. It found no fatal objection. Its repairable objections, and what was done about each:

| Objection | Disposition |
|---|---|
| The exact forward logs were not in the audited folder, so the comparisons could not be rerun there. | All logs are in `evidence/`. The runner reproduces them byte for byte, and the CRT check confirms them independently. |
| The forward program's default round count is 1,900 even in the 121/20 build. | The commands used are documented in the source header, README and runner, which pass the round counts explicitly. |
| The "sign problem" imported from Goldberg–Jerrum should be the three-valued sign, with the scalar identity stated. | Section 7 now defines the three-valued sign and states sgn Z = sgn(C)·sgn Z′ for the gadget scalar C ≠ 0. It also states that component processing makes polynomially many queries. |
| Attribution of the opposite-sign mechanism: Goldberg–Jerrum Lemma 23 and Ok–Perrett pp. 9–10. | Both are cited, and the text lists what is added here. |
| The CRT magnitude bound was computed in floating point, and the verifier did not check that the moduli were distinct. | `crt_verify.py` now recomputes the bound B = ‖M‖∞^t (N−1)!! max(\|Q−D\|,2D)^{N/2} in exact integers. It rejects repeated or composite moduli, and the rejection was tested. Both integers still verify, with margins of 208 and 530 bits. |
| The Sturm count for G(16,6) stopped at 10^6. | It now counts to +∞ from leading coefficients and checks squarefreeness, and the program fails unless the counts and signs stated in Theorem 6 hold. The auditor's own Sturm computation agreed (V(4) = 8, V(5) = V(∞) = 6). |
| The stretching step needed uniformity in q and an explicit rational-function argument. | Step 6 now bounds the normalised two-terminal sums uniformly for q ≥ 1 and compares orders in the logarithmic-derivative identity on both slices. |
| The free-singleton rule was literally too broad: a loop factor does not vanish. | Reworded to require a factor K(X,Z) with Z a different, independent colour. |
| Wording of the computational descriptions (one algorithm with two vertex orders; frontier of nine or ten; the scan range 2 ≤ k < m/2; interpolation points). | Corrected. |

## What remains open

The paper states that no explicit graph with a negative flow value above six is known, that the boundedness of real flow roots (Dong's Conjecture 7.6) is open, and that the growth of the threshold with the number of sockets is a floating-point observation. Nothing is formalised.
