# Arithmetic progressions and sparse Ramsey theory

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

These papers ask when colorings or graph constraints force progressions in the integers, in the primes or in a random sample. In the random setting, the answer can change if the graph is chosen after the sample is revealed.

**Reading order.** For colorings, begin with the van der Waerden, Brauer and Rado bounds, then turn to the sparse canonical theorem. For random samples, read sparse Szemerédi before the fixed and adaptive graph comparison. Flexible blocking pairs widen the adaptive range, while the endpoint paper determines a sharp threshold for its particular rule.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Sparse Szemerédi supersaturation and weighted recurrence](sparse_szemeredi_research/README.md) | A weighted container argument transfers the quasipolynomial Szemerédi premise to random subsets near the classical sparse scale. A separate construction gives a lower bound on the largest progression-free subset, and weighted reciprocal sums distinguish oversampling regimes. | [PDF](sparse_szemeredi_research/main.pdf) · [TeX](sparse_szemeredi_research/main.tex) | 2026-12-01 |
| [Canonical progressions in sparse sets and equal-GCD bounds](sparse_canonical_ramsey/README.md) | Assuming the quantitative Szemerédi estimate, arbitrary colorings of sufficiently dense subsets yield monochromatic or rainbow progressions. The paper also treats primes in short intervals under RH and canonical equal-GCD thresholds under the sunflower premise. | [PDF](sparse_canonical_ramsey/sparse_canonical_ramsey.pdf) · [TeX](sparse_canonical_ramsey/sparse_canonical_ramsey.tex) | 2026-12-02 |
| [Fixed and adaptive graphs on sparse arithmetic progressions](ramsey_quantifier_gap/README.md) | Graph constraints fixed before sampling can force progression cliques where graphs chosen afterward can block all progressions on nearly the whole sample. Fixed positive density uses classical Szemerédi, while explicit vanishing-density rates use the quasipolynomial form. | [PDF](ramsey_quantifier_gap/paper.pdf) · [TeX](ramsey_quantifier_gap/paper.tex) | 2026-12-02 |
| [Adaptive blocking of progressions in random sets](adaptive_arithmetic_ramsey/README.md) | A triangle-free graph chosen after sampling can block every k-term progression on almost all sampled vertices, up to a density governed by 1/(2k−3) with a logarithmic loss. The quantitative comparison with fixed graphs uses the quasipolynomial Szemerédi estimate. | [PDF](adaptive_arithmetic_ramsey/paper.pdf) · [TeX](adaptive_arithmetic_ramsey/paper.tex) | 2026-12-02 |
| [The endpoint threshold for arithmetic Ramsey obstructions](endpoint_ramsey_threshold/README.md) | Joining the endpoints of each k-term progression gives a sharp threshold for deleting a negligible fraction of a random set to avoid a clique of order s. The stronger vanishing-density estimate uses the quasipolynomial Szemerédi bound. | [PDF](endpoint_ramsey_threshold/paper.pdf) · [TeX](endpoint_ramsey_threshold/paper.tex) | 2026-12-02 |
| [Quantitative van der Waerden, Brauer and Rado bounds](quasipolynomial_ramsey_bounds/README.md) | The quasipolynomial Szemerédi estimate gives bounds for monochromatic progressions and partition-regular equations. A separate fixed-base sunflower assumption gives quantitative canonical sunflower thresholds. | [PDF](quasipolynomial_ramsey_bounds/quasipolynomial_ramsey_bounds.pdf) · [TeX](quasipolynomial_ramsey_bounds/quasipolynomial_ramsey_bounds.tex) | 2026-12-02 |

## Related topics

[Canonical equal-GCD tuples and sunflower capacity](../equal-gcd-ramsey/README.md) · [Off-diagonal Ramsey numbers and clique constraints](../graph-ramsey/README.md) · [Fractal distance sets and Ramsey colorings](../euclidean/fractal-ramsey/README.md)

For progressions with step $\omega^\alpha-\omega^\beta$ and the finite word test for arbitrary set-sized palettes, see [Ramsey patterns on the omnific integers](../../surreal-numbers/omnific-integers/monomial-patterns/README.md).
