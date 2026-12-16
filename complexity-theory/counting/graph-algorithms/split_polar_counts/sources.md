# External Sources and Provenance Boundaries

This file records the exact external theorems imported by `split_polar_counts.tex` and separates manuscript-proved theorems from Lean 4 machine-checked theorems and Python finite verification.

## 1. Route A Leaf Engine (Signed Weights, Polynomial Space)

- **Source:** OpenAI Math Team, *The Exponential Time Hypothesis is False* (October 25, 2026).
- **Pinned file:** `https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex`
- The scalar case of `thm:tensor-contraction` uses $\mathbb{Z}/2^W\mathbb{Z}$ with $W=O(s)$, $O(s)$ Boolean wires and maximum degree at most $\lceil s^{9/10}\rceil$. With the stated local access it takes $2^{O(s/\sqrt{\log s})}$ time up to input polynomials and polynomial space.
- **Formalization boundary:** `thm:tensor-contraction` is proved in the pinned LaTeX manuscript above; as documented in `https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/378.md`, the companion Lean 4 development in that repository formalizes a weaker `#k-SAT` bound with an additional $(\log\log)^2$ factor and without the polynomial-space guarantee.

## 2. Route B Leaf Engine (Unweighted Counting, Lean 4 Machine-Checked)

- **Source:** Anthropic Formal Math Team, *Formal Proof of Subexponential `#k-SAT` in Lean 4* (Lean 4.33.1 / Mathlib v4.33.1).
- **Pinned file:** `https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/eth/MainResults.lean`
- **Declaration:** `MainResults.MainTheorem` (deterministic `#d-SAT` on $m_{\mathrm{cl}} \ge 2$ clauses and $n_{\mathrm{var}} \ge 4$ occurring variables in time $2^{O(\min\{d^2 n_{\mathrm{var}}\log\log n_{\mathrm{var}}/\sqrt{\log n_{\mathrm{var}}},\; d m_{\mathrm{cl}}/\sqrt{\log m_{\mathrm{cl}}}\})}\operatorname{poly}(n_{\mathrm{var}} + m_{\mathrm{cl}})$; we use the clause-based branch $d = 3$, $m_{\mathrm{cl}} = O(k\Delta)$).

## 3. Post-ETH Parameterized Complexity Context (December 2026)

- M. Kundu, F. Panolan, S. Saurabh, J. Xue, and M. Zehavi, *After ETH: Foundations of Subexponential Parameterized Algorithms* (Dec 2, 2026): `https://arxiv.org/html/2612.03668v1` (Corollary 5.4: decision `k-Split Vertex Deletion` via Cygan–Pilipczuk non-disjoint partitions; Corollary 8.2 / Theorem 1.7: decision `List q-Coloring` parameterized by vertex cover / treedepth modulator; Proposition A.1: effective subexponentiality convention for unrestricted `CNF-SAT` $\implies \mathsf{FPT} = \mathsf{W}[1]$).
- T. Koana and S. Kumabe, *On Problems Exactly as Hard as $\mathsf{FPT} = \mathsf{W}[1]$* (Dec 7, 2026): `https://arxiv.org/html/2612.10657v1` (Lemma 3.1: logarithmic parameter reductions from `$r$-Clique` transfer effective subexponentiality to $\mathsf{FPT} = \mathsf{W}[1]$).

## 4. Classical Structural Graph Theory & Parameterized Complexity

- S. Földes and P. L. Hammer (1977), *Split graphs*, Congressus Numerantium XIX, 311–315.
- P. L. Hammer and B. Simeone (1981), *The splittance of a graph*, Combinatorica 1(3), 275–284.
- F. Maffray and M. Preissmann (1994), *Linear recognition of pseudo-split graphs*, Discrete Applied Mathematics 52(3), 307–312.
- M. Cygan and M. Pilipczuk (2013), *Split vertex deletion meets vertex cover: new fixed-parameter and exact exponential-time algorithms*, Information Processing Letters 113(5–6), 179–182.
- R. G. Downey and M. R. Fellows (1995), *Fixed-parameter tractability and completeness II: On completeness for $W[1]$*, Theoretical Computer Science 141(1–2), 109–131.
- Y. Chen, J. Flum, and M. Grohe (2003), *Bounded nondeterminism and alternating logarithmic space*, CCC 2003, 240–251.

## Long weights and sparse assignments

The [two-stage reconstruction](../feedback_sets/feedback_sets.pdf) supplies separate bit accounting for large entries. The [bounded-degree argument](../bounded_degree_counts/bounded_degree_counts.pdf) treats the precision of each contracted network. The sharper Hamming-layer route uses [Theorem 10.1 on signed scores](../../sat/layer_count/layer_count.pdf) under its own assumptions.
