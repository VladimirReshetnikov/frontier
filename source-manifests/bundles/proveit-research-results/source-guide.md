# Fixed quotas, prime products, and periodic Cayley walks

Three research notes developing questions from Vladimir Reshetnikov's ProveIt. The repository revision inspected was 22cb158b557d0da140ca73059e58aeb3e887f832.

## Reading guide

1. **Removing fixed quotas from finite abelian group sums** proves a uniform and sharp total variation comparison for the joint sums in prescribed-size boxes. Theorem 2 gives the explicit covariance correction. Section 4 proves an exact transition in a growing-box experiment. With one mark per box on average and R = h², the limiting total variation distance between the two parity laws is about 0.112915. Section 5 recovers rare attainable targets by a bounded higher-order expansion.
2. **Residue profiles of disjoint products of small primes** applies independent allocation to the bounded quotient in the repository's prime-product theorem. It classifies the dense, sparse and mixed limiting laws, proves their arithmetic realization, and proves a logarithmic growing-block range by a separate coupling argument. Its coupling proof gives a weaker fixed-block rate than the Fourier proof in the first note.
3. **Minimum outdegrees of periodic Cayley walks over the fields of seven and eleven elements** completes the missing ranks at two primes. In rank 3t+1 the exact minimum outdegrees at spectral spacing p√(−p) are 24t+12 and 60t+40, respectively. In rank four the minima are 36 and 100. This note is independent of the first two.

## Dependencies and status

The allocation results and graph results are unconditional. The prime-product results use the source article's bounded-quotient theorem under Dirichlet GRH. The new proofs are written mathematical arguments. No new Lean formalization is included. The repository's further conic-walk archives are cited in the third note, which distinguishes their established ranks from the new ones. Priority beyond the cited literature has not been established.

## Reproduction

Each subdirectory contains a complete LaTeX source and its compiled PDF. Run pdfLaTeX twice on that subdirectory's .tex file in a standard TeX Live installation. The checks use only Python 3.9+ and the standard library.

- In 01-fixed-quotas run python3 check_quotas.py and compare its output with quota_checks.txt. It checks the exact parity sharpness identities and computes finite total variation distances from integer counts.
- In 03-cayley-walks run python3 check.py and compare its output with checks.json. It enumerates the spectra of the finite building blocks and checks the indicated incidence constraints.

The programs illustrate the formulas and verify explicit constructions. The universal lower bounds and limit theorems are proved in the manuscripts.
