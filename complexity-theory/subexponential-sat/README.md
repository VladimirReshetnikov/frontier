# Subexponential SAT and exact contraction

[Complexity theory](../README.md) · [Part VII of the overview](../complexity-overview.pdf#page=151) · [Overview source](../complexity-overview.tex) · [Source registry](../../REGISTRY.md)

These 42 papers ask how to count satisfying assignments exactly and how to reduce the cost of the tensor contractions used in that computation. Start with [Study 318](sat-algorithms/claude-2o-n-3sat/eth.pdf) for the independent integer-clique approach. For the Boolean-network approach, read studies 319 and 325 on clause density, then follow the algorithmic question below. For the later explicit bounds, go directly to [Study 18](../counting/sat/subexponential_sat/subexponential_sat.pdf), especially Section 1 and Theorem 4.1.

## Find a paper by the problem

| Topic | Papers | Start here |
| --- | ---: | --- |
| [SAT algorithms, density and exponent barriers](sat-algorithms/README.md) | 4 | Compare an exact k-CNF count in terms of n variables or m clauses with density-sensitive parity checks. Identify which proposed exponent improvements remain conditional. |
| [Recovery precision and collision packing](precision-and-packing/README.md) | 9 | Find the two-adic precision needed for Hermite recovery. Bound packet collisions via balancing, higher moments or matching potentials. |
| [Cauchy modes and exact kernel algorithms](cauchy-kernels/README.md) | 7 | Separate crossing blocks, compute Smith valuations and accelerate exact coefficient extraction and feature tables. |
| [Adaptive schedules and contraction trees](adaptive-contraction/README.md) | 10 | Decide when to stream or cache intermediate tables. Compare grouping trees chosen after observing the mode weights. |
| [Affine geometry and support certificates](affine-plans/README.md) | 6 | Use affine lines and compatible support choices to bound both time and storage. Compare the two partial duplication sizes. |
| [Rectangular products and degree-sensitive contraction](rectangular-contraction/README.md) | 6 | Check the matrix exponent and ring assumptions. Distinguish generic degree, restricted degree and normalized literal occurrences. |

## Compare like quantities

For a network with at most **s Boolean wires**, a time coefficient c multiplies s/√log₂ s in a base-two exponent, up to a lower-order term and polynomial factors. Cached bounds also charge storage. Check degree, available precision, entry access and the imported multiplication estimates. For normalized 3-CNF, **L literal occurrences** and **n variables** can differ substantially from the wire count. The two independent SAT algorithms do not specify comparable leading constants for every input family.

| Root degree | Space model | October time coefficient | Later time coefficient in [Study 18](../counting/sat/subexponential_sat/subexponential_sat.pdf) |
| --- | --- | ---: | ---: |
| ⌈s^(9/10)⌉ | Polynomial | [46.072](rectangular-contraction/eth_rectangular_portfolios/report.pdf) | 9.901 |
| ⌈s^(9/10)⌉ | Cached tables | [28.434](rectangular-contraction/sat_rectangular_refinement/report.pdf) | 6.282 |
| ⌈s^(1/12)⌉ | Polynomial | [16.813](affine-plans/sat_pairwise_certificates/report.pdf) | 3.270 |
| ⌈s^(1/12)⌉ | Cached tables | [10.337](rectangular-contraction/3sat_rectangular_research/report.pdf) | 2.075 |

These rounded upper bounds apply where the respective theorem hypotheses hold. Study 18 also treats small edge multiplicity and biconnected incidence blocks. The October papers retain separate proofs, local algorithms and time–space tradeoffs. For a lower storage coefficient on the October general-degree scale compare [349](affine-plans/sat_affine_contraction/report.pdf), [359](rectangular-contraction/sat_rectangular_refinement/report.pdf). For an estimate per literal occurrence compare [355](affine-plans/3sat_partial_affine/report.pdf), [356](rectangular-contraction/3sat_rectangular_research/report.pdf). The method barriers in [320](sat-algorithms/3sat_asymptotic_analysis/report/report.pdf), [347](rectangular-contraction/subsat_rectangular/report.pdf), [358](rectangular-contraction/sat_minimax/report.pdf) concern the specified constructions.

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

The [source inventory](../../source-manifests/archives-2026-12-16-05.tsv) lists all 1,600 files supplied in the folders. The [reference map](../../source-manifests/archives-2026-12-16-05-references.tsv) identifies earlier copies and pinned sources for files named in release manifests but omitted from the supplied folders. Supplied software and experiment logs illustrate individual studies. A finite check alone cannot establish a general asymptotic bound.

## Related work

[Exact SAT by incidence blocks](../counting/sat/README.md) · [Dense CNF gates](../computation-and-information/cnf-counting/README.md) · [Rectangular matrix algorithms](../matrices/matrix-algorithms/README.md) · [Projected counting](../counting/projected-counting/README.md)
