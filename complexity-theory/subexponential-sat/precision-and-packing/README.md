# Recovery precision and collision packing

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

For reconstruction loss start with Hermite precision. For the number of packets, compare deterministic balancing of rows, moments and matchings. These estimates feed later recursive schedules.

Read [321](3sat_precision_refinement/report.pdf), [324](eth_contraction_improvements/report.pdf) for precision, then [326](3sat_round2_refinement/report/report.pdf), [327](eth_asymmetric_packet_balancing/report.pdf) for changed grouping rules. The same coefficient of about 94.7482 in [328](eth_balanced_packing/report.pdf), [329](eth_balanced_packing/report.pdf), [333](eth_balanced_packing/report.pdf) comes from different proofs. For a barrier allowing asymmetric multiplicities see [347](../rectangular-contraction/subsat_rectangular/report.pdf).

## Papers

The 9 studies below refer to 6 manuscripts in Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. For the integral crossing construction see [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf). [Study 360](../adaptive-contraction/balanced_grids/balanced_grids.pdf) uses the two sums of squares for degree and edge multiplicity to choose the grid size.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 321 | [Exact Hermite precision and an optimal taper](3sat_precision_refinement/README.md) · [Reading guide](3sat_precision_refinement/READING.md) | Theorem 6.2 minimizes integer precision by a backward sweep. The continuous taper and the actual worst precision have different objectives. | [PDF](3sat_precision_refinement/report.pdf) · [TeX](3sat_precision_refinement/report.tex) |
| 322 | [A sharp incidence-degree cap for the parity lift](3sat_refinement/README.md) · [Reading guide](3sat_refinement/READING.md) | The scalar parity lift has a sharp incidence-degree cap k(n+a) for a tests. The row profile can impose a smaller cap. | [PDF](3sat_refinement/3sat_refinement_report.pdf) · [TeX](3sat_refinement/3sat_refinement_report.tex) |
| 324 | [Tapered contraction and streamed coefficient extraction](eth_contraction_improvements/README.md) | A retuned schedule gives contraction coefficient 648.4411 in polynomial space. Streamed finite differences cost at most 2^R times a polynomial for R factors. | [PDF](eth_contraction_improvements/report.pdf) · [TeX](eth_contraction_improvements/report.tex) |
| 326 | [Matching potentials and a two-stage contraction schedule](3sat_round2_refinement/README.md) · [Reading guide](3sat_round2_refinement/READING.md) | Matching-based packing and grouping by 37 then 8 give a polynomial-space coefficient below 85 on the normalized network. | [PDF](3sat_round2_refinement/report/report.pdf) · [TeX](3sat_round2_refinement/report/report.tex) |
| 327 | [Asymmetric child degrees and annular Cauchy modes](eth_asymmetric_packet_balancing/README.md) | Asymmetric child degree bounds give coefficient 76.9090 in polynomial space. Annular Cauchy modes exploit restricted two-adic rows. | [PDF](eth_asymmetric_packet_balancing/report.pdf) · [TeX](eth_asymmetric_packet_balancing/report.tex) |
| 328 | [Two-stage balancing of packet loads](eth_balanced_packing/README.md) | Theorem 4.3 controls both signs of every cell error in polynomial time. Theorem 11.1 gives the common streamed coefficient about 94.7482. | [PDF](eth_balanced_packing/report.pdf) · [TeX](eth_balanced_packing/report.tex) |
| 329 | [Higher moments and nearly lossless packet padding](eth_high_moment/README.md) · [Reading guide](eth_high_moment/READING.md) | Sections 5–6 of the packing paper give the high-moment argument and orbit-dependent padding. Compare the polynomial-time construction in Theorem 4.3. | [PDF](eth_balanced_packing/report.pdf) · [TeX](eth_balanced_packing/report.tex) |
| 331 | [Deterministic pair loads and additive precision reserves](eth_packet_refinement/README.md) | Section 4 controls row loads. Section 12 compares the fixed schedule and the adaptive capacity rule. | [PDF](eth_balanced_packing/report.pdf) · [TeX](eth_balanced_packing/report.tex) |
| 333 | [Near-perfect packet packing via matchings](eth_matching_refinement/README.md) | Section 7 gives a rational potential over matchings, including parallel edges. Theorem 11.1 supplies the shared contraction bound. | [PDF](eth_balanced_packing/report.pdf) · [TeX](eth_balanced_packing/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
