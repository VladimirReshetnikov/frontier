# Study 310 · Recovering polynomials by sparse rescaling under symmetric noise

[Topic](../README.md) · [PDF](paper.pdf) · [TeX](paper.tex) · [Theorem overview](../../../complexity-overview.pdf)

Binary noise symmetry hides (n+1)² bits of an n-variable cubic over the field of four elements. Sparse rescaling restores optimal sample complexity, and for uniform binary noise a deterministic polynomial-time decoder achieves the exact minimum numbers of measurements and rescalings.

At fixed trace crossover probability strictly between zero and one half, Theorem 2.2 gives the iterated-logarithm correction to the number of rescaled probes needed when the total count is optimal up to a bounded remainder. Section 8 proves the adaptive lower bound and gives matching deterministic designs. See [Studies 307 and 308](../optimal_noisy_tensor_polynomial_recovery/README.md) for the general sample law and the exact ordinary-query obstruction.

[Shared material and related papers](../../../../source-manifests/bundles/proveit_algebraic_limits_and_sparse_repair/README.md) · `proveit_algebraic_limits_and_sparse_repair.zip`

## Subdirectories

- [Code](code/README.md) · Programs for the constructions, computations and finite checks.
- [Evidence](evidence/README.md) · Certificates and computed examples underlying the results.

## Files

- [`Makefile`](Makefile)
- [`provenance.json`](provenance.json)
- [`README.txt`](README.txt)
- [`requirements.txt`](requirements.txt)
