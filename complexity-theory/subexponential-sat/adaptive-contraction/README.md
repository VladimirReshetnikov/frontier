# Adaptive schedules and contraction trees

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with the separate costs of streamed evaluation and cached tables. The choice of groups, separators or trees can depend on the observed mode weights. Look for charges for child tables as well as final products.

For a multistage schedule start at [334](subexponential_sat_frontier/report.pdf). Compare the cached tree of [336](subsat_contraction_tree/report/report.pdf) with streamed separators in [337](sat_adaptive_contraction/adaptive_sat_review.pdf). Studies [342](sat_adaptive_bounds/report/report.pdf), [344](sat_adaptive_bounds/report/report.pdf) arrive at the same cached coefficients with different streaming results. For a later streamed bound see [357](../rectangular-contraction/eth_rectangular_portfolios/report.pdf).

## Papers

The 10 studies below refer to 9 manuscripts in Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. The later [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) gives stronger contraction bounds on overlapping inputs.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 334 | [Multistage schedules, cached scores and residual precision](subexponential_sat_frontier/README.md) · [Reading guide](subexponential_sat_frontier/READING.md) | Composing asymmetric packing with whole-block modes gives coefficient 63.8522 in polynomial space. Row-sum caching accelerates exact label scoring. | [PDF](subexponential_sat_frontier/report.pdf) · [TeX](subexponential_sat_frontier/report.tex) |
| 336 | [Cached contraction trees and linear Cauchy prefixes](subsat_contraction_tree/README.md) | Binary trees give time and space coefficients 35.3546 and 34.2748. Prefix products evaluate B Cauchy modes at P ports in O(L+PB) operations. | [PDF](subsat_contraction_tree/report/report.pdf) · [TeX](subsat_contraction_tree/report/report.tex) |
| 337 | [Adaptive triples and streamed separator summation](sat_adaptive_contraction/README.md) · [Reading guide](sat_adaptive_contraction/READING.md) | Partitioning nine groups after seeing the weights limits crossing weight to three quarters. Streamed separators give coefficient 55.7095 in polynomial space. | [PDF](sat_adaptive_contraction/adaptive_sat_review.pdf) · [TeX](sat_adaptive_contraction/adaptive_sat_review.tex) |
| 339 | [Variable grouping alphabets and centered packet extraction](3sat_round3_frontier/README.md) · [Reading guide](3sat_round3_frontier/READING.md) | A depth-dependent alphabet gives streamed coefficient 63.758. Section 7 treats half-grid extraction, including a zero-sum filter when a target exponent is one. | [PDF](3sat_round3_frontier/report/report.pdf) · [TeX](3sat_round3_frontier/report/report.tex) |
| 340 | [Rational schedules and incremental matching potentials](eth_adaptive_schedules/README.md) | Incremental matching potentials admit arbitrary vertex orders with O(MQ+VQ) rational operations after initialization. The paper also analyzes multistage caching. | [PDF](eth_adaptive_schedules/report.pdf) · [TeX](eth_adaptive_schedules/report.tex) |
| 342 | [Linear flags and adaptive matrix contraction](sat_adaptive_bounds/README.md) | Theorem 4.2 proves a sharp bound for balanced triangles. Sections 4–5 compare cached contractions and streamed flags. | [PDF](sat_adaptive_bounds/report/report.pdf) · [TeX](sat_adaptive_bounds/report/report.tex) |
| 343 | [Adaptive quartets, joint covariance and degree flow](sat_adaptive_frontier/README.md) | Section 4 gives sharp five- and six-group separator estimates. Applying both to the schedule of Study 357 gives a streamed coefficient below 46.040. The cached coefficient remains below 31.253. | [PDF](sat_adaptive_frontier/report.pdf) · [TeX](sat_adaptive_frontier/report.tex) |
| 344 | [Nine-group triangles and streamed separators](sat_adaptive_matrix_partition/README.md) | Theorems 4.2–4.4 and Section 5 of the joint paper cover balanced triangles and streamed separators. The isolated nine-group triangle factor is exactly √(57/175). | [PDF](sat_adaptive_bounds/report/report.pdf) · [TeX](sat_adaptive_bounds/report/report.tex) |
| 345 | [Adaptive tree averaging and exact full-table width](sat_adaptive_tree_certificate/README.md) | Three trees give time and space coefficients below 30.892 and 30.754. A separate sharp width theorem applies to complete directed boundary tables. | [PDF](sat_adaptive_tree_certificate/report.pdf) · [TeX](sat_adaptive_tree_certificate/report.tex) |
| 346 | [Sharp four-block contractions and adaptive separators](subexponential_sat_adaptive_four/README.md) | For the three four-block matchings the sharp Euclidean cost factor is √(244/75). The cached time coefficient is below 32.916. | [PDF](subexponential_sat_adaptive_four/report.pdf) · [TeX](subexponential_sat_adaptive_four/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
