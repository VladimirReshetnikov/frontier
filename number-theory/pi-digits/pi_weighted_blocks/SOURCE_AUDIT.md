# Source audit and logical dependencies

Research date: 13 December 2026 (Pacific time).

The requested OpenAI commit was inspected through GitHub: [`2c4c41bc28c6b9ea621a8ca587988cfff55c269c`](https://github.com/openai/math/commit/2c4c41bc28c6b9ea621a8ca587988cfff55c269c).

| File relative to the repository root | Git blob SHA |
|---|---|
| `lean/docs/382.md` | `fda2e1a45472986b29b51ec52db4eb5a02de941c` |
| `lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean` | `39015677d52b776faaa865abecef822794b4f269` |
| `lean/ComparatorChallenges/CurvePeriodSubspace.lean` | `21f2b2a799c040d4e9d3da2c811168bf233a6e5a` |
| `lean/ComparatorChallenges/CurvePeriodSubspace.json` | `92013d8b964b60f2e35f679e644b8ebe272f3c2a` |

These are Git blob identifiers returned by the GitHub connector, not SHA-256 hashes.

The decisive theorem is `OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace`, in the implementation file, at lines 184–200. Its statement requires dimension at least two, independent archimedean forms with curve-period coefficients, independent finite-place algebraic forms, and a fixed positive epsilon in a product inequality bounded by a negative power of the sup norm. It concludes containment in finitely many proper rational linear subspaces. There is no primitive-vector restriction. The proof invokes an assembled lower-level theorem. The comparator contains target specifications (including `sorry`), while the JSON points to the implementation and lists `propext`, `Quot.sound`, and `Classical.choice` as permitted axioms. **This work did not rebuild, replay, or audit the entire upstream proof closure.** The manuscript states the exact imported result and treats all deductions that require it as conditional on its correctness. No new Lean verification is claimed.

The field definition permits the elementary membership proof for pi by integrating dz/z along a loop from 1 to 1 on the multiplicative group and dividing by 2i. Classical transcendence gives independence of 1 and its distinct positive integer powers. The additional Schanuel claim is used only in the optional extension to logarithms of primes and monomials, not in the principal pi results.

The ProveIt [theorem catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems), [web catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web), and [OpenAI number-theory index](https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web/openai/number-theory) were consulted. The older irrationality-exponent result concerns two-coordinate approximation and is not sufficient by itself for the new multidimensional elimination. The supplied archives were examined for the stated results and relevant proof sections, rather than independently certified in full. The source files are not duplicated in this deliverable.

## New deductions and status

- Weighted coordinate elimination and its sparse separation and modular-packing corollaries: conditional on the stated curve-period subspace theorem.
- Fourier box comparison and moment counting: elementary, independent of that imported theorem once their hypotheses are supplied. Application to pi and its powers: conditional.
- BBP tail bound: unconditional using the classical BBP identity. The ensemble conclusion for corrected pi states is conditional.
- Biased Bernoulli counterexample: unconditional. It does **not** claim the full weighted inequality for exponential coefficient sizes, joint separation of powers of the random variable, or membership in the curve-period field.
- Exact finite checks certify examples, not any asymptotic conclusion or upstream proof.
- Normality and simple normality of pi itself are not established. The novelty comparison is limited to the six supplied manuscripts and the sources inspected, not an exhaustive priority search.
