# A198683 · Distinct values of powers of i

[Periods and transcendence](../README.md) · [Paper](paper/a198683.pdf) · [LaTeX](paper/a198683.tex) · [Survey directory](../../../research-overview.pdf#page=56)

How many values can a tower of $n$ copies of $i$ take when we vary its parentheses? In [OEIS A198683](https://oeis.org/A198683), every power uses the principal logarithm. Already at three copies, $i^{(i^i)}$ and $(i^i)^i$ both have modulus one, but their principal arguments are $\pi e^{-\pi/2}/2$ and $-\pi/2$ respectively.

The [paper](paper/README.md) groups expressions using exact identities and separates the remaining values with interval arithmetic. It reports the following computer-assisted results. SC denotes Schanuel’s conjecture as used in the proofs.

| Copies | Conclusion |
| --- | --- |
| 12 | 5,139 candidates give exactly 2,926 values without SC. |
| 13 | 7,540 to 7,541 values without SC, exactly 7,541 under SC. |
| 14 | 19,605 to 19,619 values without SC, exactly 19,619 under SC. |
| 15 | 51,486 to 51,490 under SC. Four possible coincidences remain unresolved. |
| 16–18 | The formal class counts are 136,444, 364,031 and 977,776. The paper gives upper bounds under SC. Certification ran out of memory at 18. |

For the obstacle at 15, start with Sections 8–9. A coincidence of $(i^X)^i$ and $(i^i)^X$ depends on whether $-2<\operatorname{Re}X\le2$. The estimate of about 0.712 for one case is a heuristic. Reducing the count to two alternatives also uses hypothesis (NM).

## Supporting material

- [Code](code/README.md) explains the exact and parametric engines, independent checks and required inputs.
- [Data](data/README.md) gives the candidate partitions and unresolved comparisons.
- [Run logs](logs/README.md) distinguish successful separation, consistency checks and interrupted runs.

The single reading copy incorporates the three manuscripts in `a198683-schanuel-v3.zip`. The [archive registry](../../../REGISTRY.md) records the delivery. The original ZIP is preserved under Git tag `archives-2026-12-17-05`.
