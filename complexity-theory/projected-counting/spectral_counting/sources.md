# Sources and proof boundaries

This note records the sources used for the manuscript dated 13 December 2026. Exact commits, blob hashes, and SHA-256 hashes of the supplied artifacts are in `source_manifest.json`.

## Imported computational inputs

### Input 1: exact bounded-width counting

Repository: [anthropics/formal-math](https://github.com/anthropics/formal-math).

Pinned statement: [eth/MainResults.lean](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/eth/MainResults.lean), declaration `MainResults.MainTheorem`.

The statement specifies a fixed finite-alphabet multistack machine for exact counting, with time exponential in a constant times the minimum of `k*C/sqrt(log C)` and `k^2*V*loglog V/sqrt(log V)`, above its stated small-instance thresholds. The manuscript regularizes the logs and supplies preprocessing for unused variables, duplicate clauses, and small instances. A polynomial simulation overhead does not change the exponential orders used.

This input supplies the principal Boolean-circuit, projected-CNF, and algebraic-quantum **time** results. The quantum reduction does not require a weighted counting theorem: each fixed-field coordinate is a difference of two ordinary sparse counts. No polynomial-space conclusion is inferred from this endpoint alone.

### Input 2: sharp scalar contraction in polynomial space

Repository: [openai/math](https://github.com/openai/math).

Pinned manuscript: [quantitative-reduction.tex](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex), theorem `thm:tensor-contraction`, scalar case.

This input evaluates the specified Boolean tensor networks over a power-of-two residue ring at the sharp subexponential rate and in polynomial space. The present paper uses only constant-degree scalar networks with fixed integer local tables; exact bounds on coordinates permit unique signed lifting. Capping moment discovery before fallback enumeration gives space polynomial in the original input even when the positive-value diversity is large.

The [Lean scope note](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/378.md) describes a separate exact counting endpoint with an extra `(loglog)^2` factor. The sharper space statement here therefore explicitly imports the manuscript theorem. We do not label the new sharp theorem as checked by that Lean endpoint.

The statement files and scope notes were read; the external proof projects were not rebuilt. Source-code presence and executable finite checks are not substitutes for rebuilding or reviewing every imported proof.

### Input 3: simultaneous structured transfers

Supplied archive: `dense_counts.zip`, manuscript *Subexponential exact counting for dense structured matrices*, dated 13 December 2026.

Section 9 uses its Proposition `prop:sim` for a fixed number of ordinary and exterior transfers, coordinatewise constraints and weights, and fixed many total constraints. The source includes numerical Toeplitz and finite-group convolution factorizations and specified closures. The cycle identity is explicitly attributed to its Lemma `lem:cancel`.

The new applications keep the transfer count fixed by assuming a fixed diversity bound. Exact integer moments are recovered before any Hankel-rank operation. For rational layer scaling, all matching terms have degree `k` and all rooted-tree terms have degree `k-1`, independent of determinant choices. No growing-diversity extension of this structured input is asserted.

## Classical ingredients and prior-art overlap

1. **Cheng, Hill and Wan, *Counting Value Sets: Algorithm and Complexity*.** [arXiv:1111.1224](https://arxiv.org/abs/1111.1224), The Open Book Series 1 (2013), 235–248. Proposition 4 expresses image cardinality through fiber-product collision counts and a polynomial that is one at all possible positive fiber sizes. Their parameter is a bound on fiber size; the present transfer uses the number of different positive sizes.

2. **Joshua Erin Hill, dissertation (2014).** [Institutional record](https://escholarship.org/uc/item/9dw3d1gj), *On Calculating the Cardinality of the Value Set of a Polynomial (and some related problems)*. Chapter 2 develops fiber products and full fiber signatures. Recovering a fiber histogram itself is not a new claim.

3. **Ben-Or and Tiwari, STOC 1988.** [Primary paper](https://www.cecm.sfu.ca/~mmonagan/teaching/TopicsinCA13/BenOrTiwari.pdf), [DOI](https://doi.org/10.1145/62212.62241). Sparse interpolation and its positive-coefficient stopping rule precede this work. Their Section 8 treats unknown positive sparsity; Sections 7–8 also supply antecedents for the moment-prefix discussion.

4. **Josz, Lasserre and Mourrain, *Sparse polynomial interpolation: sparse recovery, super resolution, or Prony?*** [arXiv:1708.06187](https://arxiv.org/abs/1708.06187). This is background for sparse moment reconstruction. The finite positive Vandermonde proof used here is included in full.

5. **Lenstra, Lenstra and Lovasz, *Factoring Polynomials with Rational Coefficients* (1982).** [Institutional record](https://ir.cwi.nl/pub/9304), [DOI](https://doi.org/10.1007/BF01457454). Deterministic polynomial bit complexity of rational factorization supplies one route to integer-level recovery. The reference implementation instead uses exact Sturm isolation with sign-preserving primitive normalization.

6. **Aziz, Chu, Muise and Stuckey, *Projected Model Counting* (2015).** [arXiv:1507.07648](https://arxiv.org/abs/1507.07648). Context for existential projection and counting distinct visible assignments.

7. **Mei, Bonsangue and Laarman, *Simulating Quantum Circuits by Model Counting* (2024).** [arXiv:2403.07197](https://arxiv.org/abs/2403.07197). Direct antecedent for quantum model-counting encodings; the present contribution is the positive-probability diversity parameter and the stated exact support bound.

## Relationship to earlier supplied work

- `perfect_projection.zip` already supplies exact uniform projected sampling and relative approximate counting. The new contribution concerns deterministic exact counts and complete completion profiles under a diversity restriction.
- `sparse_outputs.zip` identifies varying decoder multiplicities as an obstacle to distinct-object counting. The new theorem would apply if those multiplicities had small diversity, but no such unrestricted bound is proved here.
- `tour_spectra.zip` concerns distinct tour-cost values, a different spectrum from the positive numbers of witnesses per projected object.
- The other supplied papers and the Hexagon catalog were used to map the available frontier and avoid duplicating previous deliverables. No theorem from them is needed beyond the inputs explicitly listed above.

## Scope of the proposed contribution

The proposed contribution is the quantitative diversity-sensitive reduction, its asymmetrical CNF resource bound, exact algebraic quantum implementation, restricted-profile services, and structured graph corollaries. The paper does not claim to have invented power moments, Prony reconstruction, positive Hankel rank detection, fiber products, or quantum counting encodings.

The targeted search located these close antecedents but no identical complexity statement. It cannot certify global priority. The new deductions have not been formally verified. All code in this archive is a reference implementation for checking finite reductions, not an implementation of the imported fast algorithms.
