# Zero-free intervals of trigonometric polynomials

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

How long can a real trigonometric polynomial avoid zero when its frequencies are consecutive squares or other powers? The square-frequency papers bound the length in circle units after rescaling by the first square root in the frequency block.

**Reading order.** For square frequencies, the general power bound gives an upper estimate of about 0.238826. The [positive-filter paper](../positive-filters/positive_filters/README.md) proves existence of the limit C₂ and gives C₂ < 0.236798230916. The [rational covering certificate](power_gap_extension/README.md) gives 0.23621. For the tightest interval in this collection, see the [asymmetry paper](../positive-filters/spectral_asymmetry/README.md), which reports **0.23345675 < C₂ < 0.235687**. Its Fourier-weighted argument improves the lower bound √3 − 3/2. The exact value remains open.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Zero-free intervals for power frequencies](power_frequency_gaps_2026-12-02/README.md) | Bounds the asymptotic constant for zero-free intervals of real trigonometric polynomials with consecutive square frequencies by about 0.238826. The corresponding lower constant is about 0.232051. | [PDF](power_frequency_gaps_2026-12-02/paper.pdf) · [TeX](power_frequency_gaps_2026-12-02/paper.tex) | 2026-12-03 |
| [Rational covering certificates for square frequencies](power_gap_extension/README.md) | A continuous covering criterion and rational annihilating measures give the certified upper bound 0.23621 for the square-frequency constant. The certificate uses 20,697 exact coverage checks. | [PDF](power_gap_extension/paper.pdf) · [TeX](power_gap_extension/paper.tex) | 2026-12-03 |

## Further papers

For arithmetic progressions begin just above step ratio two, then use the fractional-power expansion at every positive even resonance. The wide-step minimax formula treats all phases uniformly when the ratio grows and the number of frequencies is fixed.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Zero-free gaps near all even resonances](kozma_oravecz_even_resonances_2026-11-28/README.md) | For K+1 positive frequencies in arithmetic progression with fixed K, the sharp zero-free gap just above each positive even step ratio has a fractional-power expansion of exponent 1/(2K+1). A sine positivity argument gives the first two coefficients and the unique critical positive annihilator. This extends the step-ratio-two result to every positive even resonance and permits perturbations outside arithmetic progressions. | [PDF](kozma_oravecz_even_resonances_2026-11-28/even_resonances.pdf) · [TeX](kozma_oravecz_even_resonances_2026-11-28/even_resonances.tex) |
| [The zero-free gap just above resonance two](kozma_oravecz_resonance_2026-11-28/README.md) | For K+1 positive frequencies N+jb, the extremal zero-free interval near b/N = 2 from above follows an analytic branch in (b/N−2)^(1/(2K+1)). The paper computes a second term and proves uniqueness of the critical positive annihilator. | [PDF](kozma_oravecz_resonance_2026-11-28/resonance_law.pdf) · [TeX](kozma_oravecz_resonance_2026-11-28/resonance_law.tex) |
| [A minimax law for wide zero-free progressions](proveit_wide_progression_minimax_2026-11-29/README.md) | For a fixed number of frequencies the first correction to the longest zero-free interval at large step ratio is the reciprocal of a sine minimax error. The contact pattern yields an exact formula at sufficiently large ratio and a unique annihilating probability away from resonance. The even-resonance papers study a fixed step ratio locally. This minimax formula takes the ratio large while retaining all phases. | [PDF](proveit_wide_progression_minimax_2026-11-29/progression_phase.pdf) · [TeX](proveit_wide_progression_minimax_2026-11-29/progression_phase.tex) |

## See also in other topics

- [Degree and discriminant from optimal zeta-zero filters](../positive-filters/positive_filters/README.md) · [PDF](../positive-filters/positive_filters/positive_filters.pdf) · [TeX](../positive-filters/positive_filters/positive_filters_reconstructed.tex) · [Positive filters with prescribed transform zeros](../positive-filters/README.md)
- [The width penalty for asymmetric positive zero filters](../positive-filters/spectral_asymmetry/README.md) · [PDF](../positive-filters/spectral_asymmetry/spectral_asymmetry.pdf) · [TeX](../positive-filters/spectral_asymmetry/spectral_asymmetry.tex) · [Positive filters with prescribed transform zeros](../positive-filters/README.md)


## Related topics

[Infinite series and universal sampling](../series-and-sampling/README.md) · [Fabius and Rvachev functions](../fabius-rvachev/README.md)

[Fourier zeros and minimal support radii](../fourier-support/README.md)
