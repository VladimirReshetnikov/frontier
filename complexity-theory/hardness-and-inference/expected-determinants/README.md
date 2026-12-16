# Expected determinants and independence

[Complexity theory](../../README.md) · [Hardness and exact inference](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with rank-two random updates. Then follow coupling, required precision and how much independence the update law supplies.

**Reading order.** Start with rank-two updates. Coupling and precision give different hardness regimes. For correlated variables, compare the limited-independence construction with the maximal-independence threshold.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 227 | [A rank-two threshold for expected determinants](rank_two_annealed_determinant/README.md) | The rank-two construction links annealed determinants to weighted matchings. It initiates the studies of fixed couplings, precision, spectral bounds and limited independence. | [PDF](rank_two_annealed_determinant/paper.pdf) · [TeX](rank_two_annealed_determinant/paper.tex) |
| 228 | [Weak noncommuting determinant updates](annealed_determinant_spectral_law/README.md) | A spectral barrier extends weak-update approximation to arbitrary-rank noncommuting positive semidefinite matrices. Exact hardness uses separate permanent inputs. | [PDF](annealed_determinant_spectral_law/paper.pdf) · [TeX](annealed_determinant_spectral_law/paper.tex) |
| 229 | [A precision hierarchy for weak random determinants](annealed_determinant_precision_2026-12-02/README.md) | Row and column sums control the first three matching coefficients. Weighted four-cycles explain the matrix multiplication cost at the next precision level. | [PDF](annealed_determinant_precision_2026-12-02/paper.pdf) · [TeX](annealed_determinant_precision_2026-12-02/paper.tex) |
| 230 | [Fixed-coupling hardness through long paths](fixed_coupling_determinants_2026-12-02/README.md) | Long paths replace fine input amplitudes in a single-query reduction for expected determinants. The paper compares exact hardness to high-precision deterministic approximation. | [PDF](fixed_coupling_determinants_2026-12-02/paper.pdf) · [TeX](fixed_coupling_determinants_2026-12-02/paper.tex) |
| 231 | [Limited independence and rank-one updates](limited_independence_determinants/README.md) | Parity blocks break the independent rank-one identity. The maximal-independence paper subsequently sharpens the hardness threshold to every proper marginal. | [PDF](limited_independence_determinants/paper.pdf) · [TeX](limited_independence_determinants/paper.tex) |
| 232 | [Maximal incomplete independence for determinants](maximal_independence_determinant_2026-12-02/README.md) | Parity masking reaches the sharp independence threshold with only one update per coordinate and exponentially small global bias. | [PDF](maximal_independence_determinant_2026-12-02/paper.pdf) · [TeX](maximal_independence_determinant_2026-12-02/paper.tex) |

## Related topics

[Matching and spanning tree hardness](../matching-hardness/README.md) · [Gaussian, optical and local inference](../inference-hardness/README.md) · [Spin systems and local observables](../spin-models/README.md)
