# Midpoint certificates for the Barnes G derivative

[Topic](../README.md) · [PDF](report.pdf) · [TeX](report.tex)

Twenty direct terms and a 22-term midpoint correction give uniform unrounded error below 2⁻¹²⁹ on x ≥ 1. A polynomial certificate also bounds the error after binary rounding by 2⁻¹²⁸.

The rational variant on pages 3–4 uses 16 direct terms and the derivative of a quotient. It stores 22 endpoint coefficients besides the implicit leading one. Run `python rational_tail.py` to replay the exact polynomial proof and print the value at 1, or supply a rational argument such as `7/3`. For x ≥ 1 the error before rounding is below 2⁻¹³⁰. The benchmark only concerns the polynomial and dyadic methods.

## Files

- [Rational tail and exact certificate](rational_tail.py)

- [`barnes.py`](barnes.py)
- [`benchmark.py`](benchmark.py)
- [`benchmark.txt`](benchmark.txt)
- [`dyadic_baseline.py`](dyadic_baseline.py)
- [`README.txt`](README.txt)
- [`SHA256SUMS`](SHA256SUMS)
- [`verification.txt`](verification.txt)
