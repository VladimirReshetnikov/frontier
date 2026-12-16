# Pseudoforests with multiplicity one

[Topic](../README.md) · [Paper](pseudoforests.pdf) · [LaTeX source](pseudoforests.tex) · [Overview](../../../complexity-overview.pdf)

Theorem 7.3 gives polynomial space under scalar Boolean contraction using the [dense transfer precision lemma](../dense_counts/README.md).


Research manuscript, 13 December 2026. Read `pseudoforests.pdf`; the
complete source, with the figure and the references, is `pseudoforests.tex`.

## What is claimed

**Unconditional (Sections 3 to 5).** A signed expansion over *root systems* in which every
pseudoforest is counted exactly once. A tree is rooted at a vertex (weight +t) or at an edge
(weight -t), so its total weight is t times its Euler characteristic; a unicyclic component is
rooted at its cycle, without orientation. Two consequences are sums with a constant number of
states per edge and one permutation sign:

* `Phi_G(v, x) = sum over edge sets A of v^|A| x^(number of acyclic components of (V, A))`, which is
  the Tutte polynomial of the bicircular matroid of G after a change of variables;
* `Psi_G(z, t) = sum over vertex sets S inducing a pseudoforest of z^|S| t^(number of tree components)`.

**Conditional (Sections 6 and 7).** Assuming the clique-evaluation theorem of *A 2^o(n) Time
Algorithm for 3-SAT* (stated in the paper as Input 2.2), both polynomials are computed with
`2^O(m / sqrt(log m)) n^O(1)` operations for every graph with m edges. This gives the Tutte
polynomial of the bicircular matroid and the number of pseudoforest deletion sets of every size.

## What is not claimed

* The external input is used, not re-proved and not re-checked. See Appendix B of the paper and
  `sources.md`.
* The manuscript is not refereed and not formally verified. A literature search was made; it does
  not establish priority.
* The bounds are asymptotic and have no practical use. The clique-evaluation time bound alone gives no polynomial-space guarantee.
* The parameterized question (counting deletion sets of size k in time 2^o(k) poly(n)) is open.
* The method does not reach the Tutte polynomial of the graph or the count of connected vertex
  sets; Section 8.2 explains where it stops.

## Files

| File | Content |
| --- | --- |
| `pseudoforests.tex`, `pseudoforests.pdf` | the paper |
| `pfcore.py` | definitions only: tree components, Phi, Psi, bicircular rank by brute force |
| `models.py` | the root-system sum, the two signed local sums, the sign factorisation, the clique form |
| `grouping.py` | balanced grouping by exact conditional expectations (Lemma 6.1) |
| `splitting.py` | degree reduction by paths of forced edges (Lemma 7.1) |
| `verify.py` | runs every check; its output is `checks.txt` |
| `frobenius_check.py` | the superdimension-one Frobenius model of Appendix A |
| `demo.py` | worked numbers for K4 and for a 5-cycle with a chord |
| `sources.md` | external inputs, provenance, and what was consulted |
| `Makefile`, `SHA256SUMS` | reproduction and integrity |

## Reproduce

Python 3.10 or later, standard library only, assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py > reproduced.txt && diff -u checks.txt reproduced.txt
python3 -B frobenius_check.py
python3 -B demo.py
```

or `make check`. The whole run takes well under a minute. To rebuild the PDF run `make paper`
(pdfLaTeX three times; standard TeX Live packages including TikZ and Latin Modern). PDF bytes can
differ between installations.

## What the checks cover

| Block | Statement | How |
| --- | --- | --- |
| A | Theorem 3.3 (root systems) | all root systems and pointer structures, explicit acyclicity test, 1358 graphs |
| B | Proposition 5.3 (edge model) | all states of the signed sum against `Phi_G` from the definition, 962 graphs |
| C | Proposition 5.4 (vertex model) | the same against `Psi_G`, 710 graphs |
| D | Lemma 2.1, Corollary 4.1 | bicircular rank by brute force over subsets, 958 graphs |
| E | Lemma 6.2 (sign) | every permutation of every subset of 5 points under every grouping, and random larger cases |
| F | Lemma 6.3 (clique form) | both models as products of group tables with the parity register |
| G | Lemma 6.1 (grouping) | the greedy rule never exceeds the exact expectation |
| H | Lemma 7.1 (splitting) | graphs with a vertex of degree four, with forced edges |

The programs enumerate everything that the asymptotic algorithm would contract implicitly. They
test the identities and reductions on small graphs. They do not implement or test the external
clique algorithm and they are not benchmarks.
