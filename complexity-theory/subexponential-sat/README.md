# Subexponential SAT and exact contraction

[Complexity theory](../README.md) · [Part VII of the overview](../complexity-overview.pdf#page=151) · [Overview source](../complexity-overview.tex) · [Source registry](../../REGISTRY.md)

These 43 studies in 36 papers ask how to count satisfying assignments exactly and how to reduce the cost of the tensor contractions used in that computation. Start with [Study 318](sat-algorithms/claude-2o-n-3sat/eth.pdf) for the independent integer-clique approach. For the Boolean-network approach, read studies 319 and 325 on clause density, then follow the algorithmic question below. For contraction by degree and edge multiplicity, start with [Study 360, Balanced rectangular grids for exact tensor contraction](adaptive-contraction/balanced_grids/balanced_grids.pdf) ([TeX](adaptive-contraction/balanced_grids/balanced_grids.tex)). [Study 18](../counting/sat/subexponential_sat/subexponential_sat.pdf) supplies the crossing construction and the reduction from CNF to incidence blocks.

## Find a paper by the problem

| Topic | Studies | Start here |
| --- | ---: | --- |
| [SAT algorithms, density and exponent barriers](sat-algorithms/README.md) | 4 | Compare an exact k-CNF count in terms of n variables or m clauses with density-sensitive parity checks. Identify which proposed exponent improvements remain conditional. |
| [Recovery precision and collision packing](precision-and-packing/README.md) | 9 | Find the two-adic precision needed for Hermite recovery. Bound packet collisions via balancing, higher moments or matching potentials. |
| [Cauchy modes and exact kernel algorithms](cauchy-kernels/README.md) | 7 | Separate crossing blocks, compute Smith valuations and accelerate exact coefficient extraction and feature tables. |
| [Adaptive schedules and contraction trees](adaptive-contraction/README.md) | 11 | Compare streamed and cached tables, adaptive grouping trees and balanced grids. Find applications to SAT and spin partition functions. |
| [Affine geometry and support certificates](affine-plans/README.md) | 6 | Use affine lines and compatible support choices to bound both time and storage. Compare the two partial duplication sizes. |
| [Rectangular products and degree-sensitive contraction](rectangular-contraction/README.md) | 6 | Check the matrix exponent and ring assumptions. Distinguish generic degree, restricted degree and normalized literal occurrences. |

## Shared manuscripts

Each row below leads to one manuscript. The study numbers locate individual results and their supporting files.

| Studies | Manuscript | What to compare |
| --- | --- | --- |
| [319](sat-algorithms/sat_density_improvement/README.md), [325](sat-algorithms/eth_density_refinement/README.md) | [Density-sensitive exact counting with polynomially many parity tests](sat-algorithms/eth_density_refinement/report.pdf) · [TeX](sat-algorithms/eth_density_refinement/report.tex) | The density theorem, polynomial test selection and the additive Max-SAT application. |
| [328](precision-and-packing/eth_balanced_packing/README.md), [329](precision-and-packing/eth_high_moment/READING.md), [331](precision-and-packing/eth_packet_refinement/README.md), [333](precision-and-packing/eth_matching_refinement/README.md) | [Balanced collision packing for exact counting](precision-and-packing/eth_balanced_packing/report.pdf) · [TeX](precision-and-packing/eth_balanced_packing/report.tex) | Two-sided discrepancy, high moments, orbit padding and matching potentials. |
| [342](adaptive-contraction/sat_adaptive_bounds/README.md), [344](adaptive-contraction/sat_adaptive_matrix_partition/README.md) | [Adaptive triangles, linear flags and streamed separators](adaptive-contraction/sat_adaptive_bounds/report/report.pdf) · [TeX](adaptive-contraction/sat_adaptive_bounds/report/report.tex) | A sharp triangle estimate, cached tables and streamed separator trees. |
| [349](affine-plans/sat_affine_contraction/READING.md), [350](affine-plans/sat_affine_plane/README.md) | [Affine-plane contraction plans with joint time and storage bounds](affine-plans/sat_affine_contraction/report.pdf) · [TeX](affine-plans/sat_affine_contraction/report.tex) | Four affine directions and the choice between time and space on two different tails. |
| [354](rectangular-contraction/3sat_consistency/READING.md), [359](rectangular-contraction/sat_rectangular_refinement/READING.md) | [Support certificates and degree-sensitive schedules for exact SAT contraction](rectangular-contraction/sat_rectangular_refinement/report.pdf) · [TeX](rectangular-contraction/sat_rectangular_refinement/report.tex) | Pair and triple certificates, an exact selector bound and two matrix assumptions. |

## Compare like quantities

For a network with at most **s Boolean wires**, the time coefficients in the table multiply s/√log₂ s in a base-two exponent, up to a lower-order term and polynomial factors. Cached bounds also charge storage. Check degree, available precision, entry access and the imported multiplication estimates. For normalized 3-CNF, **L literal occurrences** and **n variables** can differ substantially from the wire count. The two independent SAT algorithms do not specify comparable leading constants for every input family.

[Theorem 1.1 of Study 360](adaptive-contraction/balanced_grids/balanced_grids.pdf) uses the exponent scale $s/\sqrt{2\log_2 J}$. For degrees $d_v$ and edge multiplicities $m_{uv}$, the parameter is

$$
J=\min\left\{\sqrt s,\ \frac{s^2}{\sum_v d_v^2},\ \frac{s}{\sqrt{\sum_{u<v}m_{uv}^2}}\right\}.
$$

As $J\to\infty$, the time coefficient is **2.184** in polynomial space or **1.781** with stored tables. Both apply to commutative rings with identity under the paper’s bit and entry bounds. For modular arithmetic and truncated polynomials over the same residue rings, [Uznański’s Theorem 1.1](https://arxiv.org/pdf/2610.10494v2#page=2) over the rationals brings the cached coefficient to **1.33533**.

For maximum degree $\lceil s^\delta\rceil$ with fixed $0\le\delta<1$, the degree and multiplicity sums give a factor $1/\sqrt{1-\delta}$ on the table’s scale. The last column uses the stronger matrix bound for cached rows.

| Root degree | Space model | October schedule | [Study 18](../counting/sat/subexponential_sat/subexponential_sat.pdf) | [Study 360](adaptive-contraction/balanced_grids/balanced_grids.pdf) |
| --- | --- | ---: | ---: | ---: |
| ⌈s^(9/10)⌉ | Polynomial | [46.040](adaptive-contraction/sat_adaptive_frontier/report.pdf) | 9.901 | 6.907 |
| ⌈s^(9/10)⌉ | Cached tables | [28.434](rectangular-contraction/sat_rectangular_refinement/report.pdf) | 5.778 | 4.223 |
| ⌈s^(1/12)⌉ | Polynomial | [16.813](affine-plans/sat_pairwise_certificates/report.pdf) | 3.270 | 2.282 |
| ⌈s^(1/12)⌉ | Cached tables | [10.337](rectangular-contraction/3sat_rectangular_research/report.pdf) | 1.909 | 1.395 |

These rounded upper bounds apply where the respective theorem hypotheses hold. Study 18 also treats small edge multiplicity and biconnected incidence blocks. The October studies supply other proofs, local algorithms and time–space tradeoffs. For a lower storage coefficient on the October general-degree scale compare [349](affine-plans/sat_affine_contraction/report.pdf), [359](rectangular-contraction/sat_rectangular_refinement/report.pdf). For an estimate per literal occurrence compare [355](affine-plans/3sat_partial_affine/report.pdf), [356](rectangular-contraction/3sat_rectangular_research/report.pdf). The method barriers in [320](sat-algorithms/3sat_asymptotic_analysis/report/report.pdf), [347](rectangular-contraction/subsat_rectangular/report.pdf), [358](rectangular-contraction/sat_minimax/report.pdf) concern the specified constructions.

## Reading order and chronology

The [chronological index](../../archives.tsv) records the October folder modification times. Some papers review the same earlier set and offer parallel arguments. The following groups use the reports’ comparisons and source snapshots. Study 318 is a separate source. A later folder timestamp alone does not establish a dependency.

| Research stage | Studies | What changed |
| --- | --- | --- |
| First seven proposals | 319–325 | Density, Hermite precision, incidence parity and Cauchy separation |
| Packing and precision | 326–333 | Matching, moment and residue arguments, with several parallel proofs |
| Combined schedules | 334–338 | Shared costs, contraction trees, exact kernels and streaming |
| Adaptive evaluation | 339–347 | Plan selection by mode weights, cached tables and rectangular products |
| Geometric plans | 348–352 | Affine parallel classes and pairwise support bounds |
| Further refinements | 353–359 | Consistency, partial duplication, occurrence bounds and matrix inputs. Studies 357–358 also compare against the earlier 29-report collection. |

[Study 360](adaptive-contraction/balanced_grids/README.md) develops the rectangular recursion from Study 18 and applies it to the interaction ranks of [Study 217](../counting/partition-functions/adaptive_rank_research/paper.pdf). The manuscript was written in this repository. Its revision history is in Git.

The [source inventory](../../source-manifests/archives-2026-12-16-05.tsv) lists all 1,600 files supplied in the folders. The [reference map](../../source-manifests/archives-2026-12-16-05-references.tsv) identifies earlier copies and pinned sources for files named in release manifests but omitted from the supplied folders. Supplied software and experiment logs illustrate individual studies. A finite check alone cannot establish a general asymptotic bound.

## Which result gives the stronger bound?

For ordinary 3-CNF, the largest cycle rank of an incidence block is at most two thirds of the normalized literal count L and at most twice the number m of clauses. [Study 18, Corollary 1.3](../counting/sat/subexponential_sat/subexponential_sat.pdf) therefore gives streamed and cached time coefficients of 2.08734 and 1.218 per L, or 6.262 and 3.654 per m. With the same reduction, [Study 360](adaptive-contraction/balanced_grids/balanced_grids.pdf) gives coefficients 1.456 and 0.89022 per L, or 4.368 and 2.67066 per m, under its contraction hypotheses and with the stronger cached matrix bound. For ordered state paths or scores, use [Study 19](../counting/sat/subexponential_sat_progress/subexponential_sat_progress.pdf).

The crossing inequality in [Study 18, Theorem 6.1](../counting/sat/subexponential_sat/subexponential_sat.pdf) rules out the proposed uniform rank saving below 1/√2 with polynomially many pieces over any field. This leaves room for methods that change the decomposition or aggregate modes. The compression argument in [Study 320](sat-algorithms/3sat_asymptotic_analysis/report/report.pdf) explicitly assumes a recursively closed kernel.

## Related work

[Exact SAT by incidence blocks](../counting/sat/README.md) · [Dense CNF gates](../computation-and-information/cnf-counting/README.md) · [Rectangular matrix algorithms](../matrices/matrix-algorithms/README.md) · [Projected counting](../counting/projected-counting/README.md)
