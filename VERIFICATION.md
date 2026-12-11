# Verification record

This file lists every check behind the claims in `manuscript.pdf`, what it establishes, its result and what it does not cover. All checks were run on 11 December 2026 on a 2026 Apple laptop: Apple clang 21.0.0, GMP 6.3.0, Python 3.14. Theorem numbers refer to the PDF.

## The negative values at 6.01 and 6.05 (Theorems 1 and 2)

The proof has three parts: the recurrence, the certified sign of its value and the reduction to a structured graph. Each check below addresses one possible failure.

| Check | What it establishes | Result |
|---|---|---|
| Hand derivation of the one-round recurrence from all sixteen subset terms (Table 3) and of the terminal recursion | The formula is right | Agrees with the manuscript |
| `brute_transfer.py`: written independently of the certificate programs. It builds every graph the construction produces (every word with repetition and every perfect matching), computes each flow polynomial from the edge-subset definition, and compares the sum, as an exact polynomial in q, with a transfer whose coefficients are generated mechanically (union–find expansion of the eight subsets) | The formula is right at small sizes, in every state | 105 (state, rounds) cases with N ≤ 10 sockets, 285,675 labelled graphs, all equal; the hard-coded recurrence equals the mechanical one at all 295 states with N ≤ 16 |
| `verify_small_flow.py` (from the original computation) | Same, smaller | 24 identities, N ≤ 6, t ≤ 2 |
| `flow_certificate.cpp`, `flow_605.cpp`: backward integer enclosures with a rigorous error recursion | The signs (Lemma 10) | Negative at 601/100: \|u\| of 1,119 bits against an error of 872 bits. Negative at 121/20: 671 bits against 520 |
| `forward.cpp`: exact forward computation (no rounding) | The arithmetic of the two large integers. It is not an independent derivation, because it types the same five-term formula | 100^1923·A_1900 (26,519 bits) and 20^2624·A_2600 (30,321 bits), both negative and both inside the enclosures (`compare.py`) |
| `modular_crt.cpp` + `crt_verify.py`: written independently. States are found by breadth-first search, the transfer is generated mechanically, the terminal recursion starts from a different block, and arithmetic is modulo 896 (6.01) and 1,040 (6.05) primes below 2^31 | That the two exact integers are what an independent derivation of the recurrence gives | All residues agree. The verifier checks that the moduli are distinct primes and, in exact integer arithmetic, that their product exceeds \|X\| + B with B = ‖M‖∞^t (N−1)!! max(\|Q−D\|,2D)^{N/2} bounding the recomputed value. So the agreement is exact equality (CRT): 27,776-bit product against 27,568 bits (6.01), 32,240 against 31,710 (6.05). Run times 1,151 s and 2,896 s on one thread |
| Clean replay of all five large computations at 3 OpenMP threads | Reproducibility | Byte-identical to the recorded logs; times 25 s, 65 s, 249 s, 66 s, 504 s; peak 2.0 GB |
| Hand check of Lemma 11 (vertex splitting), the cut identity, the cycle identity and Proposition 12 | The reduction to a simple, cubic, cyclically 4-edge-connected graph of girth ≥ 7 | No gap found |

The structural properties (simple, cubic, girth ≥ 7, cyclically 4-edge-connected) are not properties of every graph the construction produces. That family contains loops, bridges and disconnected graphs. The properties come from taking a smallest negative cubic graph (Proposition 12).

## Density, dichotomy and complexity (Theorems 3 and 4, Corollary 5)

The proofs were checked line by line, including the two-terminal identities at integer q, the cube trick that keeps R in (0,1), simplicity of the zeros, and the stretching asymptotics on both fixed-q and fixed-v slices. The hypotheses of Goldberg and Jerrum's Lemma 2 (q > 1, γ₁ ∈ (−2,−1), γ₂ ∉ [−2,0]) and their problem definition (Section 2.3, rational fixed parameters) were compared with the source. These are proofs, not computations, and no script checks them.

## The interval above four (Theorem 6)

`petersen_sign.py` computes Z_{G(16,6)}(q, −q) exactly at q = 1, …, 18 by a frontier dynamic programme over set partitions, interpolates the degree-17 flow polynomial, and confirms it at three further integers with two vertex orders. Sturm sequences in exact rational arithmetic (including the count at +∞ from leading coefficients) then give exactly two simple roots in (4, ∞), in (4.0252, 4.0253) and (4.2331, 4.2332), and signs +, −, −, −, + at 4.0252, 4.0253, 4.1, 4.2331, 4.2332. The program reproduces the known Petersen polynomial. A scan of 65 generalised Petersen graphs (`gp_scan.py`) finds roots above four only for G(16,6), consistent with the literature.

## Bibliographic checks

The conjecture was read at source: arXiv:1009.4062v4, p. 5, Conjecture 1.9. It is also Conjecture 7.5 in Dong's survey. Web searches on 11 December 2026 found no earlier disproof, and none of the 17 works that Semantic Scholar lists as citing arXiv:1009.4062 claims one. The DOIs of all journal references were checked against Crossref. The quoted results of Jackson, Ok–Perrett and Goldberg–Jerrum were read in their arXiv versions.

## What was not checked

- No part of the work is formalised in a proof assistant.
- No independent human has read the proofs.
- No explicit graph with a negative flow value above six is known, so no single flow polynomial above six was evaluated.
- The eigenvalue estimates (Sections 4 and 9) are floating-point heuristics and were not certified.
