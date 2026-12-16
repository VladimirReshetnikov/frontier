# Testing dependence in symplectic graph observations

[Combinatorics and probability](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Edge labels record alternating pairings of independent random nonzero vectors. The comparison experiment has independent labels with the same one-edge distributions. Graph structure, field size and the choice of retained observations change the detection threshold.

## Papers and reading order

Begin with sparse graphs and the first likelihood correction. On cacti, odd cycles, squares and longer even cycles give different laws. On binary cliques, compare retaining cycle parities with subclique compression, which can lose testing power even when nearly every independent coordinate is retained.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Testing dependence in symplectic pairings on sparse graphs](symplectic-girth/README.md) | For independent nonzero symplectic vectors at the vertices, the first likelihood correction on graphs of girth at least five gives equal weight to two adjacent cycle lengths. Weighted cycle and multipartite counts determine optimal testing error on bounded-degree graphs of polynomial size in the space cardinality. Here geometric roots are counted with multiplicity. The closed-boundary papers optimize distinct roots. | [PDF](symplectic-girth/paper.pdf) · [TeX](symplectic-girth/paper.tex) · [Shared files](../../source-manifests/bundles/proveit_graph_detection_and_padic_roots/README.md) |
| [Three detection laws for finite-field cycle observations](symplectic-trichotomy/README.md) | For alternating pairings of random nonzero vectors in a plane over a growing finite field, cactus graphs have distinct detection limits for odd cycles, squares and longer even cycles. The limits arise from forbidden patterns, Poisson counts and Gaussian fluctuations respectively, while every fixed higher even dimension has Gaussian limits. The shared overview and collected PDF cover all three independent studies. | [PDF](symplectic-trichotomy/symplectic_trichotomy.pdf) · [TeX](symplectic-trichotomy/symplectic_trichotomy.tex) · [Shared files](../../source-manifests/bundles/proveit_new_results_2026-11-29/README.md) |
| [Study 312 · Testing symplectic edge observations after linear compression](cycle-information/README.md) | For binary cliques of size s growing more slowly than √n in symplectic dimension 2n, all cycle parities retain asymptotically one quarter of the leading testing information. A subclique summary can retain nearly every independent linear coordinate yet lose all distinguishing power at an explicit sample size. | [PDF](cycle-information/papers/cycle_information.pdf) · [TeX](cycle-information/papers/cycle_information.tex) · [Shared files](../../source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) |

## Related topics

[Rank and nullity laws over finite fields](../matrix-rank-laws/README.md) · [Information inequalities and experimental design](../statistical-information/README.md) · [Queries, testing and Boolean degree](../../complexity-theory/computation-and-information/query-complexity/README.md)
