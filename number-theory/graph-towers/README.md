# Spanning trees and sandpile ranks in graph towers

[Number theory](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

In a sequence of abelian graph covers, when does the spanning-tree valuation reach its eventual law? The correction to sandpile rank can instead have a genuine period, controlled by tangent directions in the associated plane curve.

## Papers and reading order

Use the determinant bound before the equality and rigidity cases. Delaying the onset of the growth law in rank three needs max(4, p) bouquet loops. The p(d − 1) threshold concerns vanishing μ and positive λ in rank d. The sandpile period theorem gives a 2p-step threshold over a rank-two, one-vertex base.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [The loop threshold for delayed stabilization in graph towers](graph_threshold/README.md) | For bouquet towers with deck groups (ℤ/pⁿℤ)^d in dimensions d ≥ 3, exactly p(d−1) loops suffice and are necessary for μ = 0 and λ > 0 in the spanning-tree valuation. At that threshold two towers can agree for arbitrarily many layers while having different λ. | [PDF](graph_threshold/report.pdf) · [TeX](graph_threshold/report.tex) |
| [Rigidity at the higher-rank moment bound](higher_rank_moment_rigidity/README.md) | For m spanning vectors in dimension d and prime characteristic p > 2m, equality dt = m at the first nonzero even moment of order 2t with t ≥ 3 forces d independent lines carrying root-of-unity configurations. The congruence 2t dividing p−1 determines when graph towers attain the extremal valuation. The moment-rank paper gives the general bound and treats quadratic extremizers. This paper classifies the higher equality cases. | [PDF](higher_rank_moment_rigidity/moment_rigidity.pdf) · [TeX](higher_rank_moment_rigidity/moment_rigidity.tex) |
| [A sharp rank bound for vanishing moments](moment_rank_breakthrough/README.md) | For m vectors spanning dimension d over a field of characteristic zero or greater than qm, the first nonzero moment of order qt with q ≥ 2 satisfies dt ≤ m. A determinant argument sharpens this to a count modulo qth roots of unity and bounds spanning-tree valuations. | [PDF](moment_rank_breakthrough/report.pdf) · [TeX](moment_rank_breakthrough/report.tex) |
| [The loop threshold for delayed stabilization in rank-three graph towers](rank_three_onset_2026-11-29/README.md) | A connected rank-three bouquet tower can delay stabilization of the p-adic spanning-tree valuation arbitrarily long exactly when the number of loops is at least max(4, p). Paired towers first disagree at a prescribed level, giving logarithmic worst-case onset in the voltage height with the general upper bound. | [PDF](rank_three_onset_2026-11-29/rank_three_onset.pdf) · [TeX](rank_three_onset_2026-11-29/rank_three_onset.tex) |
| [Periods of the sandpile rank in abelian graph towers](sandpile_rank_periods/README.md) | In rank-two one-vertex towers, 2p undirected voltage steps realize every positive integer as the least period of the bounded correction to sandpile p-rank. Fewer steps give bounded periods, while one fixed simple cubic base for each prime suffices if several vertices are allowed. | [PDF](sandpile_rank_periods/sandpile_periods.pdf) · [TeX](sandpile_rank_periods/sandpile_periods.tex) |

## Related topics

[Spectra and walks on Cayley graphs](../../combinatorics-and-probability/cayley-graphs/README.md) · [Integral Gram determinant minima](../../geometry/gram-extrema/README.md) · [Smith torsion of bipartite cacti](../../combinatorics-and-probability/cactus-torsion/README.md) · [Simultaneous specialization at p-power torsion](../local-fields/torsion-specialization/README.md) · [Graph algorithms and exact counting](../../complexity-theory/counting/graph-algorithms/README.md)
