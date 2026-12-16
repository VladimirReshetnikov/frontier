# One determinant coefficient and two complexity scales

[Matrix functions](../README.md) · [Paper](paper.pdf) · [LaTeX](paper.tex) · [Theorem overview](../../../complexity-overview.pdf)

**Study 134** treats a determinant series with identity constant term over any field. Theorems 1.1 and 1.3 give the single-coefficient and rectangular exponents. Section 7 covers the first two orders and a flat prefix of prescribed length.

**Study 139** treats one coefficient of a product of determinants. Theorem 1.2 and Sections 5–6 compare the matrix and Fourier contributions uniformly in the block count. The directed triangle works in every characteristic. For the symmetric variant, including well-conditioned real matrices, the two orientations contribute a factor of two. This proof leaves symmetric characteristic two open. Section 8 treats cyclic products and heterogeneous rectangular dimensions.

The field exponents depend on the input statements in Section 2. [Source notes](SOURCES.md) and the [source manifest](source_manifest.json) identify the relevant claims. See [Study 315](../division_free_parallel_determinant_complexity/README.md) for the underlying division-free parallel determinant tree and [Study 266](../../matrix-products/power_series_polynomial_matrix_complexity/README.md) for a full polynomial determinant with unrestricted constant term.

## Checks and build

- [Directed reductions](verification/README.md) include a rectangular cycle and small prime fields.
- [Symmetric and batch checks](verify.py) cover coefficients, derivatives, a chirp and a Newton/Jacobi example. [Recorded results](verification.json) concern finite instances only.
- The [Makefile](Makefile) builds the article and runs the batch checks. For a standalone build run pdfLaTeX twice on `paper.tex`.
