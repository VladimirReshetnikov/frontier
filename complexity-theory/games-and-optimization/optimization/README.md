# Integer, convex and semidefinite optimization

[Complexity theory](../../README.md) · [Games and optimization](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Choose between an algorithm for a fixed input, enumeration of a regularization path and the size of a single relaxation valid for many objectives.

**Reading order.** The local search and semidefinite papers address different models. For matrix games and stochastic policies use the games guide.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 256 | [Common semidefinite relaxations for matching and tours](geometric_sdp_lower_bounds/README.md) | Separates the algorithmic ease of line matching from the size of a common relaxation and gives an additive threshold for Euclidean tours. | [PDF](geometric_sdp_lower_bounds/paper.pdf) · [TeX](geometric_sdp_lower_bounds/paper.tex) |
| 257 | [Convex mixing in local face search](asymptotic_complexity_barriers_2026-12-02/README.md) | Characterizes the limits of parallel local face moves and convex mixing for Euclidean projection, even with restarts. | [PDF](asymptotic_complexity_barriers_2026-12-02/convex_mixing.pdf) · [TeX](asymptotic_complexity_barriers_2026-12-02/convex_mixing.tex) |
| 258 | [Cut-parity thresholds for regular graphs](regular_graph_sdp_threshold/README.md) | Embeds a matching face uniformly across regular degrees and locates the one-unit additive transition for cut parity. | [PDF](regular_graph_sdp_threshold/paper.pdf) · [TeX](regular_graph_sdp_threshold/paper.tex) |
| 259 | [Exact quadratic regularization paths](../../algebra-and-transforms/fourier-algorithms/proveit_complexity_2026-12-02/README.md) | Traces exact parametric quadratic programs with polynomial delay per affine segment under strong LP and QP assumptions. Includes Lasso fitted values. | [PDF](../../algebra-and-transforms/fourier-algorithms/proveit_complexity_2026-12-02/papers/quadratic_paths.pdf) · [TeX](../../algebra-and-transforms/fourier-algorithms/proveit_complexity_2026-12-02/papers/quadratic_paths.tex) |
| 260 | [Graver norms and normalized determinants](ai_math_research/README.md) | Relates primitive integer relations and proximity in box-constrained integer programs to a normalized determinant. | [PDF](ai_math_research/determinant_bounds.pdf) · [TeX](ai_math_research/determinant_bounds.tex) |
| 261 | [Min-plus convolution for integer programs](subquadratic_determinant_ilp_2026-12-01/README.md) | Transfers min-plus running times to normalized determinant dependence via a local cyclic encoding, including infeasibility and unboundedness. | [PDF](subquadratic_determinant_ilp_2026-12-01/subquadratic_determinant_ilp.pdf) · [TeX](subquadratic_determinant_ilp_2026-12-01/subquadratic_determinant_ilp.tex) |
| 262 | [Rational correlation matrices of rank two or three](elliptope_rank_gap_2026-12-02/README.md) | Separates exact rational rank from real and approximate rank in constrained elliptopes, conditional on rational Diophantine undecidability. | [PDF](elliptope_rank_gap_2026-12-02/paper.pdf) · [TeX](elliptope_rank_gap_2026-12-02/paper.tex) |
| 263 | [Rational orthogonal dimension with local realizations](../../hardness-and-inference/inference-hardness/local_probabilities_and_rational_rank/README.md) | Matroid universality transfers rational undecidability to a rank gap even when real and all local field realizations exist. | [PDF](../../hardness-and-inference/inference-hardness/local_probabilities_and_rational_rank/orthogonality/rational_orthogonal_rank.pdf) · [TeX](../../hardness-and-inference/inference-hardness/local_probabilities_and_rational_rank/orthogonality/rational_orthogonal_rank.tex) |

## Other papers in these packages

- [Study 96 · Counting hardness of group-algebra rank](asymptotic_complexity_barriers_2026-12-02/group_rank.pdf) in [Algebra multiplication and quivers](../../algebra-and-transforms/algebra-multiplication/README.md)
- [Study 78 · List recovery of integral lattice isometries](ai_math_research/lattice_recovery.pdf) in [Computational number theory and lattice algorithms](../../algebra-and-transforms/computational-number-theory/README.md)

## Related topics

[Equilibria and stochastic games](../games/README.md) · [Computational number theory and lattice algorithms](../../algebra-and-transforms/computational-number-theory/README.md) · [Integer constraints, flows and matroids](../../counting/integer-counting/README.md)
