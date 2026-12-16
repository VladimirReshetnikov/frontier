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

**Reading order.** Read the integral Gram results together for bounded excess and minimum length. The finite-field and lattice papers address separate computational models.

Study numbers follow [Parts V and VI of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 73 | [Batched nonresidue search for square and cube roots](deterministic_roots_2026-12-02/README.md) | Computes square and cube roots modulo primes with a remainder tree and reciprocity. The near-quadratic cost assumes a small nonresidue. | [PDF](deterministic_roots_2026-12-02/paper.pdf) · [TeX](deterministic_roots_2026-12-02/paper.tex) |
| 74 | [Building finite fields from prime-field factoring](finite_fields_deterministic_2026-12-02/README.md) | Constructs irreducible polynomials and extension fields using prime-field factoring. Gives explicit call bounds and algorithms for higher nonresidues. | [PDF](finite_fields_deterministic_2026-12-02/paper.pdf) · [TeX](finite_fields_deterministic_2026-12-02/paper.tex) |
| 75 | [Counting prime patterns and large prime factors](prime_pattern_complexity/README.md) | Counts finite prime patterns, large-factor histograms and smooth numbers under the imported arithmetic counting assumptions. | [PDF](prime_pattern_complexity/paper.pdf) · [TeX](prime_pattern_complexity/paper.tex) |
| 76 | [Integral Gram factors and minimum length](integral-gram-factors/README.md) | Lists integral Gram realizations with a fixed row count using quantum lattice recovery and discriminant gluing. | [PDF](integral-gram-factors/gram_factorization.pdf) · [TeX](integral-gram-factors/gram_factorization.tex) · [Shared files](../../../source-manifests/bundles/gram_and_transport_research_2026-11-30/README.md) |
| 77 | [Gram recovery with unrestricted row count](integral_sums_of_squares_research/README.md) | The same integral Gram argument covers minimum length and equivalence of all representations. | [PDF](integral-gram-factors/gram_factorization.pdf) · [TeX](integral-gram-factors/gram_factorization.tex) |
| 78 | [List recovery of integral lattice isometries](lattice-isometry-lists/README.md) | Lifts corrupted modular data to exact lattice isometries using the stated quantum decomposition algorithm. Known erasures avoid guessing damaged columns. | [PDF](lattice-isometry-lists/lattice_recovery.pdf) · [TeX](lattice-isometry-lists/lattice_recovery.tex) · [Shared files](../../../source-manifests/bundles/ai_math_research/README.md) |
| 79 | [Recombining factors of integer polynomials](integer_poly_factoring_2026-12-02/README.md) | Uses meet-in-the-middle recombination after modular factorization. The smallest local degree determines how far to lift. | [PDF](integer_poly_factoring_2026-12-02/paper.pdf) · [TeX](integer_poly_factoring_2026-12-02/paper.tex) |

## Further results · 275–281

For imaginary quadratic class groups, follow the deterministic fifth-power estimate, the relation method, then the smooth-form refinement. The structure and certificate papers address generators and verification. For the distribution of class numbers see the number-fields guide.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 275 | [Class group certificates and relations among specified classes](class_group_certificates_2026-12-02/README.md) | Genus theory removes the two-rank penalty in the injectivity test. The relation algorithm is unconditionally correct, while certificate soundness uses an Euler-product bound. | [PDF](class_group_certificates_2026-12-02/paper.pdf) · [TeX](class_group_certificates_2026-12-02/paper.tex) |
| 276 | [Imaginary quadratic class groups without a generation assumption](class_group_structure_2026-12-02/README.md) | Tests injectivity on elements of prime order to certify a generated subgroup. Comparing its order with the class number under the Euler-product premise gives the full structure. | [PDF](class_group_structure_2026-12-02/paper.pdf) · [TeX](class_group_structure_2026-12-02/paper.tex) |
| 277 | [A deterministic one-fifth exponent for imaginary quadratic class numbers](class_numbers_2026-12-02/README.md) | Recovers the Shanks–Lenstra running time using RH only for the quadratic Dirichlet L-function attached to the discriminant. | [PDF](class_numbers_2026-12-02/paper.pdf) · [TeX](class_numbers_2026-12-02/paper.tex) |
| 278 | [Smooth forms and the sharper subexponential class-number bound](smooth_forms_class_numbers_2026-12-02/README.md) | Counts smooth reduced forms through staged prime pools and a knapsack recursion. The sharper count improves the expected class-number exponent from 2 to √2 under the same single-function RH premise. | [PDF](smooth_forms_class_numbers_2026-12-02/paper.pdf) · [TeX](smooth_forms_class_numbers_2026-12-02/paper.tex) |
| 279 | [Subexponential class numbers from a relation lattice](subexp_class_numbers_2026-12-02/README.md) | A lower bound on the subgroup of smooth forms identifies the unique class-number multiple in a short interval. This avoids assuming generation by small prime forms. | [PDF](subexp_class_numbers_2026-12-02/paper.pdf) · [TeX](subexp_class_numbers_2026-12-02/paper.tex) |
| 280 | [Rank censuses for all subfields and twists](../../../number-theory/elliptic-ranks/rank_flag_census/README.md) | A compressed restriction graph counts rank-constrained field flags and inherited twists in polynomial time from succinct minimal-rank data. The arithmetic interpretation assumes the rank-pattern theorem. | [PDF](../../../number-theory/elliptic-ranks/rank_flag_census/paper.pdf) · [TeX](../../../number-theory/elliptic-ranks/rank_flag_census/paper.tex) |
| 281 | [Simultaneous ranks and joint character counts](../../../number-theory/elliptic-ranks/simultaneous_multiquadratic_ranks/README.md) | Under the shared-cubic classification, bounds divisibility of simultaneous rank-zero counts and the number of rank vectors on index-two subfields. A Walsh computation counts all joint character patterns. | [PDF](../../../number-theory/elliptic-ranks/simultaneous_multiquadratic_ranks/simultaneous_multiquadratic_ranks.pdf) · [TeX](../../../number-theory/elliptic-ranks/simultaneous_multiquadratic_ranks/simultaneous_multiquadratic_ranks.tex) |

## Additional studies in Part VI

Compare conductor recovery from noisy magnitudes with sparse character mixtures. Both prime sampling results invoke Dirichlet GRH. The p-adic root test uses a short window of moments for fixed support.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 304 | [Dirichlet characters from sparse magnitude samples](../../../number-theory/analytic/prime-recovery/dirichlet_magnitude_recovery/README.md) | Magnitudes on any nonconstant real polynomial schedule to the right of one identify a finite primitive Dirichlet packet despite constant calibration and finitely many Euler omissions. Under Dirichlet GRH, polylogarithmically many noisy readings suffice for a single character of bounded conductor. | [PDF](../../../number-theory/analytic/prime-recovery/dirichlet_magnitude_recovery/dirichlet_magnitude_recovery.pdf) · [TeX](../../../number-theory/analytic/prime-recovery/dirichlet_magnitude_recovery/dirichlet_magnitude_recovery.tex) |
| 309 | [A short moment window for sparse p-adic root counts](../../../number-theory/local-fields/padic-geometric-roots/padic-short-moment-window/README.md) | At rational depth r above 1/(p−1), the exact geometric maximum for a given support uses a matrix whose size grows only logarithmically in the term count at fixed depth. A search over truncated reciprocal polynomials handles unrestricted supports. | [PDF](../../../number-theory/local-fields/padic-geometric-roots/padic-short-moment-window/report.pdf) · [TeX](../../../number-theory/local-fields/padic-geometric-roots/padic-short-moment-window/report.tex) |
| 313 | [Sparse Dirichlet mixtures from nearly linear prime samples](../../../number-theory/analytic/prime-recovery/prime-sparse-recovery/README.md) | Under Dirichlet GRH, a mixture of k characters in a dictionary of size D admits stable recovery from order k log(eD) log²(2k) distinct prime samples for fixed accuracy. Exhaustive decoding approaches the sharp worst-case corruption fraction 1/(4k) for dictionaries with the subgroup obstruction. | [PDF](../../../number-theory/analytic/prime-recovery/prime-sparse-recovery/papers/prime_sparse_recovery.pdf) · [TeX](../../../number-theory/analytic/prime-recovery/prime-sparse-recovery/papers/prime_sparse_recovery.tex) · [Shared files](../../../source-manifests/bundles/symplectic_information_and_prime_recovery_2026-11-28/README.md) |

## See also in other topics

- [Beyond the Riemann hypothesis for Dirichlet L-functions](../../../number-theory/analytic/dirichlet-grh/beyond-dirichlet-grh/README.md) · [PDF](../../../number-theory/analytic/dirichlet-grh/beyond-dirichlet-grh/article.pdf) · [TeX](../../../number-theory/analytic/dirichlet-grh/beyond-dirichlet-grh/article.tex) · [Consequences of Dirichlet GRH](../../../number-theory/analytic/dirichlet-grh/README.md)


## Related topics

[Fourier algorithms and convolution](../fourier-algorithms/README.md) · [Algebra multiplication and quivers](../algebra-multiplication/README.md) · [Quantum simulation and observables](../quantum-computation/README.md) · [Integer, convex and semidefinite optimization](../../games-and-optimization/optimization/README.md)

[Discrete logarithms](../discrete-logarithms/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md) · [Fourier algorithms and convolution](../fourier-algorithms/README.md)
