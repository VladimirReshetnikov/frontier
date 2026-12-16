# Certified sampling of the Barnes G derivative

[Analysis and special functions](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Both reports evaluate the third logarithmic derivative of Barnes G on the positive axis from a rational cubic series. Compare the number of direct rows, the tail approximation and the treatment of rounding.

## Papers and reading order

The dyadic method groups 2²⁶−1 rows into 26 polynomial blocks. The midpoint methods reach 128 absolute bits with either 20 direct rows and a polynomial or 16 direct rows and a rational function.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Dyadic sampling of the Barnes cubic series](barnes-cubic-dyadic/README.md) | For rational x ≥ 1, a fifth-order endpoint correction and 26 dyadic blocks of 95 polynomial terms approximate the third logarithmic derivative of Barnes G to absolute error below 2⁻¹²⁸. The midpoint sampler reaches the same accuracy with 42 summands and a different rational certificate. | [PDF](barnes-cubic-dyadic/report.pdf) · [TeX](barnes-cubic-dyadic/report.tex) |
| [Midpoint certificates for the Barnes G derivative](barnes-midpoint-sampler/README.md) | Twenty direct terms and a 22-term midpoint correction give uniform unrounded error below 2⁻¹²⁹ on x ≥ 1. A quotient with 22 stored coefficients reduces the direct rows to 16 and bounds the unrounded error by 2⁻¹³⁰. | [PDF](barnes-midpoint-sampler/report.pdf) · [TeX](barnes-midpoint-sampler/report.tex) |

## Related topics

[Infinite series and universal sampling](../series-and-sampling/README.md) · [Gamma asymptotics and sinc integrals](../special-function-identities/README.md)
