# Positive filters with prescribed transform zeros

[Analysis and special functions](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Positive measures can cancel specified frequencies or complex zeros of zeta and Dirichlet L-functions. The smallest support width reflects spacing, multiplicity and the imposed symmetry.

## Papers and reading order

Begin with the strip inequality and the arithmetic band asymptotic. The asymmetry paper uses a retained Fourier coefficient to bound the excess width. For two frequencies compare the convergence rates under their stated hypotheses. The dyadic paper treats a missing odd channel.

The [zeta-zero filter source](positive_filters/positive_filters_reconstructed.tex) is an editable reconstruction of the supplied PDF. An [independent arithmetic check](positive_filters/check_table.py) verifies the finite certificate in Table 1.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Deleting one odd channel from a dyadic filter](dyadic_filter_deletion_research/README.md) | Deleting an interior odd index in a positive dyadic filter leads to two angular branches and an exact one-variable optimization. At any fixed odd distance from the end, the reflected branch eventually dominates, with an explicit asymptotic loss. | [PDF](dyadic_filter_deletion_research/dyadic_deletion.pdf) · [TeX](dyadic_filter_deletion_research/dyadic_deletion.tex) |
| [Degree and discriminant from optimal zeta-zero filters](positive_filters/README.md) | The paper estimates the least interval width supporting a probability measure whose Laplace transform vanishes with multiplicities at centered zeta zeros in a fixed ratio of heights. For number fields the slope and intercept of optimal dyadic width recover the degree and absolute discriminant. | [PDF](positive_filters/positive_filters.pdf) · [TeX](positive_filters/positive_filters_reconstructed.tex) |
| [Rates for two-frequency zero-filter widths](proveit_quantitative_width_law_2026-11-29/README.md) | Assuming the critical-line hypothesis for the sampled primitive Dirichlet L-function, the extra-width distribution converges uniformly at rate 1/log T. Unramified prime resonances make this rate sharp, and every sufficiently high dyadic block comes within order 1/(log T)² of the maximum. | [PDF](proveit_quantitative_width_law_2026-11-29/width_law.pdf) · [TeX](proveit_quantitative_width_law_2026-11-29/width_law.tex) |
| [The width penalty for asymmetric positive zero filters](spectral_asymmetry/README.md) | For zeta zeros in a band from T to RT with fixed R greater than one, the least support diameter of a positive annihilating measure exceeds the mean-height lower bound by order 1/log T. For prime frequencies the excess has order 1/(log T)³ in circle units, and explicit certificates bound the square-frequency constant between 0.23345675 and 0.235687. | [PDF](spectral_asymmetry/spectral_asymmetry.pdf) · [TeX](spectral_asymmetry/spectral_asymmetry.tex) |

## Square frequencies

For square frequencies, the general power bound gives an upper estimate of about 0.238826. The [positive-filter paper](positive_filters/README.md) proves existence of the limit C₂ and gives C₂ < 0.236798230916. The [rational covering certificate](../power-frequency-gaps/power_gap_extension/README.md) gives 0.23621. For the tightest interval in this collection, see the [asymmetry paper](spectral_asymmetry/README.md), which reports **0.23345675 < C₂ < 0.235687**. Its Fourier-weighted argument improves the lower bound √3 − 3/2. The exact value remains open.

## See also in other topics

- [Zero-free gaps near all even resonances](../power-frequency-gaps/kozma_oravecz_even_resonances_2026-11-28/README.md) · [PDF](../power-frequency-gaps/kozma_oravecz_even_resonances_2026-11-28/even_resonances.pdf) · [TeX](../power-frequency-gaps/kozma_oravecz_even_resonances_2026-11-28/even_resonances.tex) · [Zero-free intervals of trigonometric polynomials](../power-frequency-gaps/README.md)
- [The zero-free gap just above resonance two](../power-frequency-gaps/kozma_oravecz_resonance_2026-11-28/README.md) · [PDF](../power-frequency-gaps/kozma_oravecz_resonance_2026-11-28/resonance_law.pdf) · [TeX](../power-frequency-gaps/kozma_oravecz_resonance_2026-11-28/resonance_law.tex) · [Zero-free intervals of trigonometric polynomials](../power-frequency-gaps/README.md)
- [A minimax law for wide zero-free progressions](../power-frequency-gaps/proveit_wide_progression_minimax_2026-11-29/README.md) · [PDF](../power-frequency-gaps/proveit_wide_progression_minimax_2026-11-29/progression_phase.pdf) · [TeX](../power-frequency-gaps/proveit_wide_progression_minimax_2026-11-29/progression_phase.tex) · [Zero-free intervals of trigonometric polynomials](../power-frequency-gaps/README.md)
- [Sparse positive averages of prime-counting errors](../../number-theory/analytic/prime-averages/positive_balance/README.md) · [PDF](../../number-theory/analytic/prime-averages/positive_balance/positive_balance.pdf) · [TeX](../../number-theory/analytic/prime-averages/positive_balance/positive_balance.tex) · [Positive averages and covariance of prime errors](../../number-theory/analytic/prime-averages/README.md)

## Related topics

[Detecting zeta zeros through primes and subfields](../../number-theory/analytic/zeta-detection/README.md) · [Laplace cancellation on short windows](../cutoff-windows/README.md) · [Fourier zeros and minimal support radii](../fourier-support/README.md) · [Zero-free intervals of trigonometric polynomials](../power-frequency-gaps/README.md) · [Statistical observations of zeta zeros](../../number-theory/analytic/zeta-zero-statistics/README.md) · [Positive averages and covariance of prime errors](../../number-theory/analytic/prime-averages/README.md)
