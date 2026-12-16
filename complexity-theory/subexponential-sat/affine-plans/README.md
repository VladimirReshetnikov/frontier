# Affine geometry and support certificates

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Use finite affine planes to give several contraction plans for the same instance. A support certificate bounds the cost of the selected operations. Joint choices can lower storage and improve on separate pairwise estimates.

Begin with [350](sat_affine_plane/report.pdf) for the four directions of the affine plane. The simultaneous storage choice is in [349](sat_affine_contraction/report.pdf). Continue from pairwise maximization in [351](sat_pairwise_certificates/report.pdf) to consistency in [353](sat_compatible_affine/report.pdf), [354](../rectangular-contraction/3sat_consistency/report.pdf) and triples in [359](../rectangular-contraction/sat_rectangular_refinement/report.pdf). See [348](../cauchy-kernels/sat_affine_cauchy/report.pdf) for the associated Cauchy transform.

## Papers

Study numbers follow Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. The later [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) gives stronger contraction bounds on overlapping inputs.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 349 | [Joint time and storage selection on the affine plane](sat_affine_contraction/README.md) · [Reading guide](sat_affine_contraction/READING.md) | Choose one of four affine plans using both work and storage. The recursive bound gives time coefficient 30.258 and space coefficient 25.990. | [PDF](sat_affine_contraction/report.pdf) · [TeX](sat_affine_contraction/report.tex) |
| 350 | [Sharp four-plan averaging on nine affine points](sat_affine_plane/README.md) | Four parallel classes give the sharp local coefficient 1/√3. Full recursion gives cached time and space coefficients below 30.692 and 29.467. | [PDF](sat_affine_plane/report.pdf) · [TeX](sat_affine_plane/report.tex) |
| 351 | [Weighted pair certificates and low-degree streaming](sat_pairwise_certificates/README.md) | Pairwise support maximization gives cached coefficients below 29.812. A separate low-degree flag schedule gives a polynomial-space time coefficient below 16.813. | [PDF](sat_pairwise_certificates/report.pdf) · [TeX](sat_pairwise_certificates/report.tex) |
| 352 | [Punctured affine menus and Toeplitz packet actions](sat_affine_geometry/README.md) | Punctured affine plans give cached time and space coefficients below 30.270 and 29.488. A separate convolution applies a packet matrix exactly. | [PDF](sat_affine_geometry/report.pdf) · [TeX](sat_affine_geometry/report.tex) |
| 353 | [Twelve compatible plans from a ten-point extension](sat_compatible_affine/README.md) | A tenth point extends the affine plane to twelve plans. Consistent support choices and a sharper rectangular envelope give both cached coefficients below 29.149. | [PDF](sat_compatible_affine/report.pdf) · [TeX](sat_compatible_affine/report.tex) |
| 355 | [Partial affine duplication for literal-occurrence bounds](3sat_partial_affine/README.md) | With L normalized literal occurrences, fifteen groups give time and space coefficients below 10.879 and 10.123. Full doubling lowers space below 9.978. | [PDF](3sat_partial_affine/report.pdf) · [TeX](3sat_partial_affine/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
