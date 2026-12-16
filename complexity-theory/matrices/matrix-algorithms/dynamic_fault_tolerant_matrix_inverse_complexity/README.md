# Dynamic inversion, graph updates and fault oracles

[Topic](../README.md) · [Theorem overview](../../../complexity-overview.pdf) · [PDF](dynamic_fault_tolerant_matrix_inverse_complexity.pdf) · [TeX source](dynamic_fault_tolerant_matrix_inverse_complexity.tex)

**Study 108.** Sections 2–3 compare a one-window baseline with two worst-case rebuild schedules. Theorem 3.1 optimizes the latter cost formula. Theorem 4.3 handles rank and graph updates by testing small Schur complements before committing a change. Inverse updates require nonsingular endpoints. Rank tests can handle singular input matrices through an auxiliary completion.

**Study 316.** For exact directed unweighted distance start at Theorem 4.4. For one batch of faults followed by many queries see Theorem 5.2 and Corollary 5.3, including the case of a graph without an initial perfect matching. Theorem 6.2 gives bounds for vector queries. Lemma 6.3 handles scalar outputs via [Study 109](../online_matrix_latency_complexity/paper.tex) and [Study 118](../../matrix-products/attention-loss/papers/attention_loss_complexity.tex). Theorem 7.1 proves the sharp delay tradeoff for rank-one determinant updates. These bounds allow twice continuously differentiable gates and free smooth preprocessing of the initial matrix. The latency plateau at exponent 5/4 uses independent coefficient matrices. For a fixed coefficient matrix see [Study 109](../online_matrix_latency_complexity/README.md).

The rectangular exponent law is an explicit hypothesis. The thin-product input applies to bounded integers on a word RAM. The smooth lower bounds have continuous inputs and a different output interface. The graph guarantees are randomized over a specified horizon or a fixed batch. A one-sided column update permits a row query. Arbitrary simultaneous replacement of all incident arcs would require additional arguments.

## Checks and related work

- [Small examples and parameter checks](verify_dynamic_fault_tolerant_matrix_inverse.py) use Python 3 and SymPy. Dense reference computations, a simulated outer rebuilding budget and direct integer dot products illustrate the identities. They do not benchmark the asymptotic algorithms.
- [Exact boundary checks](check_dynamic_bounds.py) use only the Python standard library. They cover the sextic and cubic brackets, singular intermediate changes, a singular starting graph after matching evaluation, mixed faults and determinant resets.
- [Study 107](../matrix_speedups_extended/README.md) treats static bottleneck, equality and Boolean products. [Study 110](../rectangular_mm_speedups/README.md) supplies the bit-complexity transfer. [Study 111](../thin-product-witnesses/README.md) uses the thin index for witness reporting.
