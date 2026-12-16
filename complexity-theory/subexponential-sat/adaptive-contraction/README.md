# Adaptive schedules and contraction trees

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with the separate costs of streamed evaluation and cached tables. The choice of groups, separators or trees can depend on the observed mode weights. Look for charges for child tables as well as final products.

For a multistage schedule start at [334](subexponential_sat_frontier/report.pdf). Compare the cached tree of [336](subsat_contraction_tree/report/report.pdf) with streamed separators in [337](sat_adaptive_contraction/adaptive_sat_review.pdf). Studies [342](sat_adaptive_bounds/report/report.pdf), [344](sat_adaptive_matrix_partition/report.pdf) arrive at the same cached coefficients with different streaming results. For a later streamed bound see [357](../rectangular-contraction/eth_rectangular_portfolios/report.pdf).

## Papers

Study numbers follow Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. The later [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) gives stronger contraction bounds on overlapping inputs.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 334 | [Multistage schedules, cached scores and residual precision](subexponential_sat_frontier/README.md) · [Reading guide](subexponential_sat_frontier/READING.md) | Composing asymmetric packing with whole-block modes gives coefficient 63.8522 in polynomial space. Row-sum caching accelerates exact label scoring. | [PDF](subexponential_sat_frontier/report.pdf) · [TeX](subexponential_sat_frontier/report.tex) |
| 336 | [Cached contraction trees and linear Cauchy prefixes](subsat_contraction_tree/README.md) | Binary trees give time and space coefficients 35.3546 and 34.2748. Prefix products evaluate B Cauchy modes at P ports in O(L+PB) operations. | [PDF](subsat_contraction_tree/report/report.pdf) · [TeX](subsat_contraction_tree/report/report.tex) |
| 337 | [Adaptive triples and streamed separator summation](sat_adaptive_contraction/README.md) · [Reading guide](sat_adaptive_contraction/READING.md) | Partitioning nine groups after seeing the weights limits crossing weight to three quarters. Streamed separators give coefficient 55.7095 in polynomial space. | [PDF](sat_adaptive_contraction/adaptive_sat_review.pdf) · [TeX](sat_adaptive_contraction/adaptive_sat_review.tex) |
| 339 | [Variable grouping alphabets and centered packet extraction](3sat_round3_frontier/README.md) · [Reading guide](3sat_round3_frontier/READING.md) | Vary the alphabet with recursion depth to get polynomial-space time coefficient 63.758, or 23.667 at root degree at most ⌈s^(1/12)⌉. Centered packets support antipodal extraction. | [PDF](3sat_round3_frontier/report/report.pdf) · [TeX](3sat_round3_frontier/report/report.tex) |
| 340 | [Rational schedules and incremental matching potentials](eth_adaptive_schedules/README.md) | The cached schedule gives time coefficient 37.592 and space coefficient 33.624. Updating only the affected matching products preserves each deterministic labeling decision. | [PDF](eth_adaptive_schedules/report.pdf) · [TeX](eth_adaptive_schedules/report.tex) |
| 342 | [Linear flags and adaptive matrix contraction](sat_adaptive_bounds/README.md) | Binary linear flags give polynomial-space time coefficient 46.185. Cached time drops below 13.38 at root degree at most ⌈s^(1/12)⌉. | [PDF](sat_adaptive_bounds/report/report.pdf) · [TeX](sat_adaptive_bounds/report/report.tex) |
| 343 | [Adaptive quartets, joint covariance and degree flow](sat_adaptive_frontier/README.md) | Joint covariance gives cached time and space coefficients below 31.253. The degree-flow identity tracks how substitution moves degree between groups. | [PDF](sat_adaptive_frontier/report.pdf) · [TeX](sat_adaptive_frontier/report.tex) |
| 344 | [Nine-group triangles and streamed separators](sat_adaptive_matrix_partition/README.md) | Choose a triangle partition from the mode-list sizes. The cached coefficients match Study 342. A distinct streamed separator gives time coefficient 50.211. | [PDF](sat_adaptive_matrix_partition/report.pdf) · [TeX](sat_adaptive_matrix_partition/report.tex) |
| 345 | [Adaptive tree averaging and exact full-table width](sat_adaptive_tree_certificate/README.md) | Three trees give time and space coefficients below 30.892 and 30.754. A separate sharp width theorem applies to complete directed boundary tables. | [PDF](sat_adaptive_tree_certificate/report.pdf) · [TeX](sat_adaptive_tree_certificate/report.tex) |
| 346 | [Sharp four-block contractions and adaptive separators](subexponential_sat_adaptive_four/README.md) | For the three four-block matchings the sharp Euclidean cost factor is √(244/75). The cached time coefficient is below 32.916. | [PDF](subexponential_sat_adaptive_four/report.pdf) · [TeX](subexponential_sat_adaptive_four/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
