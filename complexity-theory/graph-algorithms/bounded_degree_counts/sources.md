# External Sources and Provenance Boundaries

This document pins the exact external computational primitives imported by `bounded_degree_counts.tex` and distinguishes manuscript-level results from Lean 4 machine-checked results.

## 1. Imported Primitive for Route A (Weighted Counting, Polynomial Space)

- **Source:** OpenAI Math Team, *The Exponential Time Hypothesis is False* (October 25, 2026).
- **Pinned file:** `https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex`
- The scalar case of `thm:tensor-contraction` uses $\mathbb{Z}/2^W\mathbb{Z}$ with $W=O(s)$, $O(s)$ Boolean wires and maximum degree at most $\lceil s^{9/10}\rceil$. With the stated local access it takes $2^{O(s/\sqrt{\log s})}$ time up to input polynomials and polynomial space.
- **Scope note:** This polynomial-space contraction theorem is proved in the pinned LaTeX preprint manuscript above; the companion Lean 4 formalization in the same repository (`lean/docs/378.md`) establishes a weaker `#k-SAT` endpoint with an additional $(\log\log)^2$ factor.

## 2. Imported Primitive for Route B (Unweighted Counting, Lean 4 Machine-Checked)

- **Source:** Anthropic Formal Math Team, *Formal Proof of Subexponential `#k-SAT` in Lean 4* (Lean 4.33.1 / Mathlib v4.33.1).
- **Pinned file:** `https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/eth/MainResults.lean`
- **Declaration:** `MainResults.MainTheorem`
- **Statement used:** Single deterministic machine counting satisfying assignments of any $k$-CNF formula with $m \ge 2$ clauses on $n \ge 4$ variables (each occurring) in time $2^{O(\min\{k^2 n \log\log n / \sqrt{\log n},\; k m / \sqrt{\log m}\})}\mathrm{poly}(n+m)$.

## 3. Related 2026 Literature Cited for Context

- *After ETH: Foundations of Subexponential Parameterized Algorithms* (Dec 2, 2026): `https://arxiv.org/html/2612.03668v1` (decision algorithms only for `k-Vertex Cover` and `k-Hitting Set`; no exact counting and no `Bounded-Degree-r Deletion`).
- *Subexponential parameterized algorithms for graph modification* (Dec 7, 2026): `https://arxiv.org/html/2612.04656v2` (decision FVS with hitting constraints).
- OpenAI Math Team, *The Logarithmic Exponent of Integer Multiplication on Tapes* (Nov 24, 2026): `https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/paper.pdf`.
- J. Alman and V. Vassilevska Williams, *Subquadratic 3SUM and Subcubic APSP* (Oct 5, 2026): `https://arxiv.org/abs/2610.06783`.

## Long weights and sparse assignments

The [two-stage reconstruction](../feedback_sets/feedback_sets.pdf) supplies separate bit accounting for large entries. The [bounded-degree argument](../bounded_degree_counts/bounded_degree_counts.pdf) treats the precision of each contracted network. The sharper Hamming-layer route uses [Theorem 10.1 on signed scores](../../sat/layer_count/layer_count.pdf) under its own assumptions.
