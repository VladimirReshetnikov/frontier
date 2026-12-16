# Restricted transversal decompositions of identity tensors

The proofs assume the Euclidean-price and shifted-crossing results listed in [the source notes](provenance/sources.md).

## Principal results

- Three equal wires: exact common rank exponents 3, sqrt(5), 2, sqrt(3) for one, two, three and four permitted transversal cuts, respectively, over every field, including geometric border decompositions.
- Weights (a,b,b), a,b > 0: with one cut forbidden the exact exponent is (a + sqrt(a^2+8b^2))/2.
- Theorem 6.1 gives the complete three-cut tradeoff for budgets (r,s,s), using the routing argument of [Study 291, Theorem 3.1](../tensor_rank_allocation_2026-12-01/paper.tex). For r < a + 2b the least s is sqrt(a² + 4b² − max(0,r−a)²). At and above a + 2b it is zero. Section 5 covers any two distinct cuts.
- Finite-size Euclidean/semidefinite lower-bound certificates for arbitrary permitted cut families. Sufficiency for arbitrary families is not established.
- Root-sum-square fusion law for restricted families with matching Gram certificates. For k triples, each with one forbidden cut, the exact exponent is 2 sqrt(k) with 6^k/2 allowed cuts out of 8^k/2 (k fixed while wire dimensions grow).

## Reproduction

`paper.pdf` is the compiled manuscript. `paper.tex` is its standalone source. To repeat the finite algebraic tests, use Python 3:

```sh
python3 code/verify.py
```

To recompile using a standard TeX Live installation (AMS, Latin Modern, microtype, hyperref, booktabs):

```sh
make pdf
```

To verify file integrity before editing or rerunning the build:

```sh
sha256sum -c SHA256SUMS.txt
```

The tests check exact rational Gram and energy identities, finite rank transfer over prime fields, the two-cut obstruction, and exact cut counts. They do not prove the imported Euclidean-price or shifted-crossing results, or replace the manuscript's proofs. No asymptotic decomposition arrays or Lean proofs are claimed to be generated. See `provenance/sources.md` for the precise source boundary and prior-work comparison.
