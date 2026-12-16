# Prime splitting, field recovery and preimage trees

[Up one level](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

For a family of quartic fields, one prime gives a row of splitting types. The coverage papers ask how many rows reveal every pattern, possibly on subsets of the fields or with repeated observations. Identification instead asks how many rows distinguish fields despite errors and erasures.

**Reading order.** Start with the one-occurrence Gumbel law before the partial-coverage paper, whose supplied folder time is earlier. Compare the Poisson-process and gamma waiting-time proofs of the repeated-coverage threshold. The covering-array paper combines repetitions and subsets. For quadratic dynamics, study the single preimage tree before forests conditioned on a growing split level.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Small primes with prescribed character values and errors](prime-signatures/README.md) | An exact Fourier invariant for radius-one Hamming balls gives a Dirichlet GRH bound for a prime matching all but one prescribed independent quadratic sign. Code bounds treat a fixed fraction of errors. | [PDF](prime-signatures/prime_signatures.pdf) · [TeX](prime-signatures/prime_signatures.tex) · [Shared files](../../../source-manifests/bundles/elliptic_ramsey_and_related_results/README.md) | 2026-12-01 |
| [Splitting laws independent of Lucas ranks](lucas-splitting/README.md) | Characterizes independence between Frobenius classes and Lucas indices by absence of a nontrivial totally real abelian subfield. Exact index sets additionally use a totally real zeta hypothesis. | [PDF](lucas-splitting/lucas.pdf) · [TeX](lucas-splitting/lucas.tex) · [Shared files](../../../source-manifests/bundles/mathematical_research_notes/README.md) | 2026-12-03 |
| [Quadratic preimage forests below a split level](split-preimage-forests/README.md) | Conditional on the stated totally real extended RH, identifies the sharp range for a growing forest of quadratic preimages to approximate independent critical branching trees. It also gives the joint limit of size and height. | [PDF](split-preimage-forests/split-forests.pdf) · [TeX](split-preimage-forests/split-forests.tex) · [Shared files](../../../source-manifests/bundles/twist-ranks-and-split-forests/README.md) | 2026-12-03 |
| [Partial splitting patterns and common shocks](partial_prime_splitting_research/README.md) | Analyzes the time until every pattern appears on every large subset of a family of quartic fields. The conditional arithmetic transfer gives a mixed limiting law with two atoms and a continuous component. | [PDF](partial_prime_splitting_research/paper.pdf) · [TeX](partial_prime_splitting_research/paper.tex) | 2026-12-03 |
| [Collecting simultaneous splitting patterns in quartic fields](prime_splitting_gumbel_research/README.md) | Under the cited squarefree-value and extended RH inputs, derives the Gumbel law for the last first occurrence among all simultaneous quartic splitting patterns. Patterns with one double transposition drive the limit. | [PDF](prime_splitting_gumbel_research/prime_splitting.pdf) · [TeX](prime_splitting_gumbel_research/prime_splitting.tex) | 2026-12-03 |
| [The transition for repeated splitting patterns](prime_splitting_transition/README.md) | Under the stated quartic sampling and analytic inputs, a repetition threshold proportional to log r separates Gumbel and Gaussian limits for r fields. For general product alphabets with several tied least weights, the completion law is Gumbel at arbitrary repetition counts. This uses a separate continuous-time thinning argument. | [PDF](prime_splitting_transition/paper.pdf) · [TeX](prime_splitting_transition/paper.tex) | 2026-12-03 |
| [Quadratic preimage trees at primes](quadratic_preimage_trees/README.md) | Assuming totally real Dedekind RH, the backward tree of zero under x² − 3 modulo a random prime approaches a critical binary branching law at a sharp inverse square-root logarithmic rate. | [PDF](quadratic_preimage_trees/arboreal.pdf) · [TeX](quadratic_preimage_trees/arboreal.tex) | 2026-12-03 |
| [Gamma waiting times for repeated prime splitting](repeated_prime_splitting/README.md) | Reduces the last repeated quartic splitting pattern to independent gamma waiting times. The squarefree-value premise gives the arithmetic transition, with totally real extended RH used for moment convergence. | [PDF](repeated_prime_splitting/repeated_prime_splitting.pdf) · [TeX](repeated_prime_splitting/repeated_prime_splitting.tex) | 2026-12-03 |
| [Robust identification from splitting fingerprints](robust_prime_fingerprints/README.md) | Separates the sample threshold for distinguishing every field pair under errors and erasures from the threshold for identifying a typical field. The squarefree-conditioned result uses the cited quartic sampling law. | [PDF](robust_prime_fingerprints/paper.pdf) · [TeX](robust_prime_fingerprints/paper.tex) | 2026-12-03 |
| [Repeated coverage of partial prime-splitting patterns](prime_covering_transition/README.md) | Combines large subsets and growing repetition counts. Common splitting events give a Poisson-shifted Gumbel law or a Gaussian limit under the stated sampling theorem and iterated height limit. | [PDF](prime_covering_transition/paper.pdf) · [TeX](prime_covering_transition/paper.tex) | 2026-12-03 |

## Further papers

Compare direct observations of splitting types with the weighted-sum theorem. In the latter, start with square-root separation in each large dyadic interval and then pass to sparse complete sampling blocks to recover the field and all nontrivial zero multiplicities.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Recovering Galois fields from sparse split-prime sums](split-prime-recovery/README.md) | One fixed weighted sum over completely split primes, sampled on any infinite subsequence of specified complete blocks with errors o(√x), determines a finite Galois field over the rationals and its nontrivial Dedekind zeta zeros with multiplicities. Distinct fields of the same degree separate by at least a constant times √X in every sufficiently large dyadic interval. The recovery and lower bound are unconditional. The matching upper bound for abelian fields uses Dirichlet GRH. | [PDF](split-prime-recovery/split-prime-recovery.pdf) · [TeX](split-prime-recovery/split-prime-recovery.tex) |

## See also in other topics

- [Split-prime deficits and the root discriminant](../../analytic/prime-races/prime_deficit_research/README.md) · [PDF](../../analytic/prime-races/prime_deficit_research/prime_deficit.pdf) · [TeX](../../analytic/prime-races/prime_deficit_research/prime_deficit.tex) · [Record discrepancies in prime races](../../analytic/prime-races/README.md)
- [Detecting Dedekind zeta zeros in torus fixed fields](../../analytic/zeta-detection/torus_zero_detection/README.md) · [PDF](../../analytic/zeta-detection/torus_zero_detection/torus_zeros.pdf) · [TeX](../../analytic/zeta-detection/torus_zero_detection/torus_zeros.tex) · [Detecting zeta zeros through primes and subfields](../../analytic/zeta-detection/README.md)


## Related topics

[Arithmetic equivalence and distinguishing primes](../arithmetic-equivalence/README.md) · [Primitive roots, multiplicative orders and rational rotations](../primitive-roots/README.md) · [Prime progressions, polynomial grids and additive representations](../../prime-patterns/README.md)

[Reconstruction from prime samples](../../analytic/prime-recovery/README.md)
