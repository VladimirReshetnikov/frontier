# Integer, convex and semidefinite optimization

[Complexity theory](../../README.md) · [Games and optimization](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Choose between an algorithm for a fixed input, enumeration of a regularization path and the size of a single relaxation valid for many objectives.

**Reading order.** The local search and semidefinite papers address different models. For matrix games and stochastic policies use the games guide.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 256 | [Common semidefinite relaxations for matching and tours](geometric_sdp_lower_bounds/README.md) | Separates the algorithmic ease of line matching from the size of a common relaxation and gives an additive threshold for Euclidean tours. | [PDF](geometric_sdp_lower_bounds/paper.pdf) · [TeX](geometric_sdp_lower_bounds/paper.tex) |
| 257 | [Convex mixing in local face search](convex-mixing/README.md) | Characterizes the limits of parallel local face moves and convex mixing for Euclidean projection, even with restarts. | [PDF](convex-mixing/convex_mixing.pdf) · [TeX](convex-mixing/convex_mixing.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_barriers_2026-12-02/README.md) |
| 258 | [Cut-parity thresholds for regular graphs](regular_graph_sdp_threshold/README.md) | The regular-factor threshold persists up to exponentially small gaps under the quantitative matching estimate. | [PDF](regular_graph_sdp_threshold/paper.pdf) · [TeX source](regular_graph_sdp_threshold/paper.tex) |
| 259 | [Exact quadratic regularization paths](quadratic-regularization-paths/README.md) | Traces exact parametric quadratic programs with polynomial delay per affine segment under strong LP and QP assumptions. Includes Lasso fitted values. | [PDF](quadratic-regularization-paths/papers/quadratic_paths.pdf) · [TeX](quadratic-regularization-paths/papers/quadratic_paths.tex) · [Shared files](../../../source-manifests/bundles/proveit_complexity_2026-12-02/README.md) |
| 260 | [Graver norms and normalized determinants](determinant-bounds/README.md) | Cyclic Steinitz runs sharpen LP proximity using the actual number of fractional coordinates. | [PDF](determinant-bounds/determinant_bounds.pdf) · [TeX](determinant-bounds/determinant_bounds.tex) · [Shared files](../../../source-manifests/bundles/ai_math_research/README.md) |
| 261 | [Min-plus convolution for integer programs](subquadratic_determinant_ilp_2026-12-01/README.md) | A finer rational ellipsoid update lowers determinant loss. Enumeration uses a radius with rational square. | [PDF](subquadratic_determinant_ilp_2026-12-01/subquadratic_determinant_ilp.pdf) · [TeX source](subquadratic_determinant_ilp_2026-12-01/subquadratic_determinant_ilp.tex) |
| 262 | [Rational correlation matrices of rank two or three](elliptope_rank_gap_2026-12-02/README.md) | Separates exact rational rank from real and approximate rank in constrained elliptopes, conditional on rational Diophantine undecidability. | [PDF](elliptope_rank_gap_2026-12-02/paper.pdf) · [TeX](elliptope_rank_gap_2026-12-02/paper.tex) |
| 263 | [Rational orthogonal dimension with local realizations](rational-orthogonal-rank/README.md) | Compare rational orthogonal representations and correlation ranks through their common rational feasibility degree. | [PDF](rational-orthogonal-rank/rational_orthogonal_rank.pdf) · [TeX](rational-orthogonal-rank/rational_orthogonal_rank.tex) · [Shared files](../../../source-manifests/bundles/local_probabilities_and_rational_rank/README.md) |

## Further results · 302–303

Compare the limits of finite semidefinite representability with quantitative lower bounds for approximating sets close to the Euclidean ball.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 302 | [Hyperbolicity cones near the ball without finite semidefinite lifts](nearly_euclidean_hyperbolicity/README.md) | A quadratic spectral substitution and symmetrization preserve nonliftability while bringing compact sections arbitrarily close to a ball. | [PDF](nearly_euclidean_hyperbolicity/paper.pdf) · [TeX](nearly_euclidean_hyperbolicity/paper.tex) |
| 303 | [Robust semidefinite lower bounds near the Euclidean ball](near_ball_sdp/README.md) | Transfers shifted matching slack lower bounds to smooth, positively curved bodies near the ball. One example also admits efficient randomized weak membership. | [PDF](near_ball_sdp/paper.pdf) · [TeX](near_ball_sdp/paper.tex) |

## Related topics

For rectangular matrix bounds in linear, semidefinite and sum-of-squares programming see [Study 361](../../matrices/matrix-products/attention_learning_optimization_complexity/README.md), Section 5. The [overview](../../complexity-overview.pdf#page=178) distinguishes the cost expressions from the claimed improvements.

[Equilibria and stochastic games](../games/README.md) · [Computational number theory and lattice algorithms](../../algebra-and-transforms/computational-number-theory/README.md) · [Integer constraints, flows and matroids](../../counting/integer-counting/README.md)
