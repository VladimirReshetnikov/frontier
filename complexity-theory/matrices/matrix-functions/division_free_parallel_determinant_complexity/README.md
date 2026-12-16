# Parallel determinants and Pfaffians without division

[Matrix functions](../README.md) · [Paper](division_free_parallel_determinant_complexity.pdf) · [LaTeX](division_free_parallel_determinant_complexity.tex) · [Theorem overview](../../../complexity-overview.pdf)

**Study 315** gives an arithmetic circuit for characteristic polynomials, determinants, weighted adjugate coefficients, the Pfaffian pencil and the co-Pfaffian. Theorems 1.1–1.3 require a logarithmic-depth bilinear matrix product of size O(nᵃ) for a fixed a > 2. Integer circuits specialize to every commutative ring with identity, even in characteristic two. The numerical exponent 9/4 plus arbitrary positive slack uses the field rank hypothesis.

Section 3 derives the Toeplitz solve. Section 4 shows why increasing the Krylov stride gives a logarithmic number of precision doublings. Section 5 covers reverse differentiation and the alternating case. Theorem 6.1 treats a product of truncated determinant series. See [Studies 134 and 139](../determinant_coefficient_complexity/README.md) for lower bounds from a single coefficient.

Theorem 7.1 gives a separate, dyadic evaluation order in quadratic workspace. It uses a fixed bilinear base algorithm and a cache with room for a sufficiently large constant number of blocks. The comparison with transfer lower bounds uses the formal model in [Study 17](../../../tensors/rank-and-data-movement/euclidean_io_complexity/README.md). The theorem makes no assertion of backward stability.

## Checks and build

- [Small-ring examples](verify_division_free_parallel_determinant.py) exercise Toeplitz generators, the recurrence, adjugates, Pfaffians, polynomial truncation and stride selection.
- [Independent identity checks](check_projections.py) cover both cyclotomic recursions, the Toeplitz coefficient window and the Pfaffian permutation. Run `python check_projections.py` with assertions enabled.
- Compile the linked source twice with pdfLaTeX. Both Python scripts use only the standard library. Finite checks do not establish the exponent assumptions or resource bounds.
