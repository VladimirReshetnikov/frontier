# Computational number theory and lattice algorithms

[Complexity theory](../../README.md) · [Algebra and transforms](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Start with the lattice paper for exact lattice counts and the monograph for convolution, primality and relations among group elements. Check the computational model and cited inputs for each theorem.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 36 | [Lattice point counts with large rational offsets](exact_lattice_count/README.md) | Use Gaussian sums to count lattice points in rational polytopes. | [PDF](exact_lattice_count/exact_lattice_count.pdf) · [TeX](exact_lattice_count/exact_lattice_count.tex) |
| 37 | [From group convolution to relation lattices](post2026_algebraic_complexity_monograph/README.md) | Check the field assumptions, Hecke corners, prime witnesses and elliptic relation hypotheses. | [PDF](post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.pdf) · [TeX](post2026_algebraic_complexity_monograph/post2026_algebraic_complexity_monograph.tex) |

## Number theory and lattice algorithms · 73–79

Compare deterministic factoring over the integers and finite fields. Integral Gram factors, sums of squares and lattice isometries impose different requirements on dimension and rank.

**Reading order.** The integral Gram problem fixes the number of additional rows. The sums-of-squares paper allows unrestricted row count. The finite-field construction separates the cost of factoring over a prime field from the cost of constructing an extension.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 73 | [Batched nonresidue search for square and cube roots](deterministic_roots_2026-12-02/README.md) | Computes square and cube roots modulo primes with a remainder tree and reciprocity. The near-quadratic cost assumes a small nonresidue. | [PDF](deterministic_roots_2026-12-02/paper.pdf) · [TeX](deterministic_roots_2026-12-02/paper.tex) |
| 74 | [Building finite fields from prime-field factoring](finite_fields_deterministic_2026-12-02/README.md) | Constructs irreducible polynomials and extension fields using prime-field factoring. Gives explicit call bounds and algorithms for higher nonresidues. | [PDF](finite_fields_deterministic_2026-12-02/paper.pdf) · [TeX](finite_fields_deterministic_2026-12-02/paper.tex) |
| 75 | [Counting prime patterns and large prime factors](prime_pattern_complexity/README.md) | Counts finite prime patterns, large-factor histograms and smooth numbers under the imported arithmetic counting assumptions. | [PDF](prime_pattern_complexity/paper.pdf) · [TeX](prime_pattern_complexity/paper.tex) |
| 76 | [Integral Gram factors with prescribed codimension](gram_and_transport_research_2026-11-30/README.md) | Lists integral Gram realizations with a fixed row count using quantum lattice recovery and discriminant gluing. | [PDF](gram_and_transport_research_2026-11-30/gram_factorization/gram_factorization.pdf) · [TeX](gram_and_transport_research_2026-11-30/gram_factorization/gram_factorization.tex) |
| 77 | [Integral sums of squares with unrestricted row count](integral_sums_of_squares_research/README.md) | Removes the prescribed row count in integral Gram factorization. Bounds the number of classes by determinant alone and minimizes the number of squares. | [PDF](integral_sums_of_squares_research/paper.pdf) · [TeX](integral_sums_of_squares_research/paper.tex) |
| 78 | [List recovery of integral lattice isometries](../../games-and-optimization/optimization/ai_math_research/README.md) | Lifts corrupted modular data to exact lattice isometries using the stated quantum decomposition algorithm. Known erasures avoid guessing damaged columns. | [PDF](../../games-and-optimization/optimization/ai_math_research/lattice_recovery.pdf) · [TeX](../../games-and-optimization/optimization/ai_math_research/lattice_recovery.tex) |
| 79 | [Recombining factors of integer polynomials](integer_poly_factoring_2026-12-02/README.md) | Uses meet-in-the-middle recombination after modular factorization. The smallest local degree determines how far to lift. | [PDF](integer_poly_factoring_2026-12-02/paper.pdf) · [TeX](integer_poly_factoring_2026-12-02/paper.tex) |

## Other papers in these packages

- [Study 72 · Truncation in simultaneous Euclidean couplings](gram_and_transport_research_2026-11-30/sharp_transport/sharp_transport.pdf) in [Channel inference and population recovery](../../computation-and-information/population-recovery/README.md)

## Related topics

[Fourier algorithms and convolution](../fourier-algorithms/README.md) · [Algebra multiplication and quivers](../algebra-multiplication/README.md) · [Quantum simulation and observables](../quantum-computation/README.md) · [Integer, convex and semidefinite optimization](../../games-and-optimization/optimization/README.md)

[Discrete logarithms](../discrete-logarithms/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md) · [Fourier algorithms and convolution](../fourier-algorithms/README.md)
