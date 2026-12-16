# Prime values of quadratic expressions and sums of three squares

[Up one level](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

The Erdős problems ask when subtracting an allowed multiple of a square always gives a prime. The representation problems ask which integers are sums of three positive squares and which admit three distinct positive squares.

**Reading order.** For prime values, compare problem 1140, which allows zero and varies the coefficient, with problem 1141, which requires a positive argument coprime to the target. For representations, read the positivity classification before the stronger distinctness requirement. The large-number bounds have different Riemann hypothesis assumptions.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Erdős problem 1140 and prime values of n − ax²](erdos1140_package/README.md) | Determines all n for which every positive value n − ax² is prime, for each coefficient a from 1 to 100. Odd coefficients are elementary and even coefficients use RH for real quadratic fields. | [PDF](erdos1140_package/erdos1140_grh.pdf) · [TeX](erdos1140_package/erdos1140_grh.tex) | 2026-12-03 |
| [Erdős problem 1141 and square-prime integers](erdos1141_package/README.md) | Uses a splitting-prime bound and a sieve to classify the 42 integers n with n − k² prime whenever k is positive, coprime to n and k² is below n. The upper cutoff assumes RH for real quadratic fields. | [PDF](erdos1141_package/erdos1141_grh.pdf) · [TeX](erdos1141_package/erdos1141_grh.tex) | 2026-12-03 |
| [Three distinct positive squares and Shallit’s conjecture](three_distinct_squares_package/README.md) | Under Dirichlet GRH, among integers represented by three squares the exceptions to distinct positive representation are powers of four times one of 38 listed numbers. The proof combines genus theory with Gauss’s representation formula. | [PDF](three_distinct_squares_package/three_distinct_squares_grh.pdf) · [TeX](three_distinct_squares_package/three_distinct_squares_grh.tex) | 2026-12-03 |
| [Which integers are sums of three positive squares?](three_squares_package/README.md) | Under RH for imaginary quadratic fields, the usual three-square exclusion and ten additional families account for all failures of positive representation. A splitting-prime argument supplies the large-number bound. | [PDF](three_squares_package/three_positive_squares_grh.pdf) · [TeX](three_squares_package/three_positive_squares_grh.tex) | 2026-12-03 |

## Related topics

[Class numbers, discriminants and Artin L-functions](../class-numbers/README.md) · [Computational number theory and lattice algorithms](../../../complexity-theory/algebra-and-transforms/computational-number-theory/README.md) · [Arithmetic progressions and sparse Ramsey theory](../../../ramsey-theory/arithmetic-ramsey/README.md)
