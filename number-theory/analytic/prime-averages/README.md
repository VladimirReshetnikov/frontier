# Positive averages and covariance of prime errors

[Analytic number theory and L-functions](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

One approach chooses common cutoffs that cancel several prime-counting errors, while another bounds the variance left by a fixed filter. The arithmetic estimates use Dirichlet GRH and distinguish central contributions from oscillating terms.

## Papers and reading order

For sparse balancing, read the Laplace-transform estimate before its application to d residue classes and the sharpness example. For quadratic twists, start with the covariance kernel at bounded separations, then the stronger estimate for filters whose coefficients sum to zero.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Sparse positive averages of prime-counting errors](positive_balance/README.md) | Under Dirichlet GRH, at most d + 1 common cutoffs in a fixed multiplicative window balance d normalized von Mangoldt errors to order log X/√X after removing central zeros. This residual is sharp for general lists, and an unconditional Laplace-transform theorem gives inverse-power accuracy in logarithmic windows. | [PDF](positive_balance/positive_balance.pdf) · [TeX](positive_balance/positive_balance.tex) |
| [A uniform covariance floor for quadratic-twist prime errors](twist_covariance_research/README.md) | Under Dirichlet GRH, for prime conductors d congruent to 7 modulo 8 and any coprime modulus q, the normalized logarithmic covariance of shifted prime errors dominates the kernel (2 + h) exp(−h/2) at separation h ≥ 0 up to a vanishing error. The bound is uniform over bounded shifts and unrestricted growth of q, with a sharper rate for zero-sum filters. | [PDF](twist_covariance_research/twist_covariance.pdf) · [TeX](twist_covariance_research/twist_covariance.tex) |

## Related topics

[Laplace cancellation on short windows](../../../analysis/cutoff-windows/README.md) · [Record discrepancies in prime races](../prime-races/README.md) · [Positive filters with prescribed transform zeros](../../../analysis/positive-filters/README.md)
