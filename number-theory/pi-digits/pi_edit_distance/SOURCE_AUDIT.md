# Source audit and reproducibility boundary

Prepared 13 December 2026, America/Los_Angeles. This record accompanies **Beyond nonautomaticity: edit distance and mixed-base separation for the digits of π**. It records what was inspected and what the resulting evidence supports. It is not a new Lean verification or a certificate of priority.

## 1. Eight supplied manuscripts

All eight archives were read from their supplied local copies. The original ZIP bytes were hashed directly; the digests below do not come from filenames or earlier manifests. The companion `source_manifest.json` also hashes their TEX/PDF members and records their roles. Inputs are not duplicated in this deliverable.

| Original attachment | Bytes | SHA-256 of original ZIP |
| --- | ---: | --- |
| `pi_digit_changes(4).zip` | 476,643 | `6e76354b6643bf942499690c00f07a173cbd8865f5e88331c257a7b7f73c7e3e` |
| `pi_local_blocks.zip` | 269,563 | `1db2b5ef1910eb358a690353333938ec75b898293be9ef03c4dc2b6c53694fff` |
| `pi_hierarchical_digits.zip` | 659,343 | `1ffc66c753a6d494ebd3fd112c805854a3d6d1c3bc3ba24be32bda2b38f3e02e` |
| `pi_block_complexity(1).zip` | 219,650 | `36861ca94ea7a9128720ce62c7f3285ec1e280a45c67128e65be2a927d4f5e4f` |
| `pi_sparse_blocks(1).zip` | 262,258 | `bb673d756a5ffd20f5e91e70c54dbc168b5b63cf9888a7bc48d7e5be522a4c70` |
| `pi_sparse_complexity(1).zip` | 414,631 | `553b08c7ae27305d4e25385839cc0e88f64eaa9f62f5457803ac51984fcf8773` |
| `pi_weighted_blocks.zip` | 439,780 | `975ee3ff9459cb6b4dd98252f9d82c8c4da83b37e4f5b5f5961078d1af89046e` |
| `pi_common_denominators.zip` | 270,100 | `5940d22e9e670ac3b50e13e3813f73f15a35b44d876dacc5f18199f9b5dbcf92` |

The first six papers supply the antecedents: quantitative digit-change and prediction bounds; local vocabulary and editing for complexity constants below three; two-template hierarchical comparisons; sparse separation, early nonrepetition, superlinear factor complexity, nonautomaticity, and BBP transfer or collision criteria. Their quantitative geometric arguments and upstream dependencies have not all been formally certified by this review.

**Attribution to the seventh paper matters.** The weighted-block paper already proves weighted separation with prime-to-S factors, permits arbitrary smooth integer multipliers, and uses exact rational BBP truncations with a growing number of terms. The present short S-unit argument is a specialization or alternative route. The additional applications concern editing against every fixed linear-complexity class, model switches, radices varying within one labelled expansion, and simultaneous affine families. The explicit single-orbit discrepancy/Fourier differences refine the existing truncation construction; the construction itself is not presented as new.

The eighth paper develops common-denominator restrictions, joint-window counts, multiplier distributions, a rational BBP criterion, and sparse-field limitation constructions. Its π applications identify the same imported period theorem. Those claims are credited to that manuscript, rather than recast as new results here. Source inspection, mathematical review, and formal certification remain distinct.

## 2. Repository snapshots and catalogue status

The requested OpenAI commit is [`2c4c41bc28c6b9ea621a8ca587988cfff55c269c`](https://github.com/openai/math/commit/2c4c41bc28c6b9ea621a8ca587988cfff55c269c), with message “Add December 12 mathematics manuscripts and Lean formalizations” and author timestamp `2026-12-12T16:59:06Z`. The main revision observed in this task is [`0a7d702ba75db81ba09de7600adeefcd637588c1`](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1), timestamp `2026-12-12T17:28:30Z`, which merges that release. Earlier sparse attachments already cite this main revision. The requested commit therefore does not supply a subsequent theorem beyond the release those attachments use.

The ProveIt snapshot is [`734ca6d57353663146439e54b2dacb56b54c7079`](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems), including its [web catalogue](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web). The local catalogue texts were inspected. After replacing trailing whitespace by one final newline, their computed Git blob identities match the records in the eighth attachment. Raw local SHA-256 hashes and normalization details are retained in the JSON manifest.

ProveIt's theorem README expressly describes collected research statements as not yet checked or formalized by ProveIt. Catalogue presence is therefore not independent certification. The web catalogue's embedded OpenAI snapshot `3344da59991ed94f9ba711217b29c1d760badfa6` is distinct from the December release inspected directly. Statements from that older index must not be silently promoted to claims about the later implementation.

## 3. The decisive imported interface

The relevant declaration is

`OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace`

in [ApproximationAndSubspace.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean). The current task inspected its statement and proof wrapper, [scope page 382](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/docs/382.md), the corresponding Comparator target and JSON, selected polynomial-approximation assembly files, the projective-to-integer conversion, and the π-membership source. Full paths and inspection roles appear in the manifest.

The field is generated over the algebraic numbers by the specified iterated integrals on smooth affine curves, along piecewise C1 paths with algebraic endpoints. It is not identified here with the ordinary Kontsevich–Zagier period ring. The theorem has dimension at least two, fixed independent archimedean forms over that field, and fixed independent algebraic-coefficient forms at a finite set of primes. Its small-product condition concerns nonzero integer vectors; there is no primitivity hypothesis. The conclusion is a finite union of proper **rational** linear subspaces. The manuscript selects coordinate forms at finite places.

The public implementation inspected has a proof body and no `sorry`. Its wrapper identifies two definitions of the coefficient field and invokes `curve_period_subspace_theorem_int`. The selected membership lemma `Curves.pi_mem_periodField` uses a logarithmic period; the paper also gives the elementary integral representation of π as a field-membership explanation. These observations establish what the interface says and how its wrapper is assembled, not the correctness of every transitive dependency.

The Comparator challenge deliberately contains `sorry` targets. Its separate JSON points to the implementation and permits `propext`, `Quot.sound`, and `Classical.choice`; `enable_nanoda` is false. Reading that configuration is **not** running Comparator. No fresh Lean build, kernel replay, Comparator run, complete transitive axiom audit, or Lean formalization of the new digital arguments was performed.

The Schanuel wrapper and polynomial-approximation interfaces were also inspected for relevance. Their qualitative algebraic-independence or approximation statements do not themselves supply cancellation of the lacunary phases needed for normality. They are not silently substituted for the stronger finite-prime Subspace Theorem. No effective last-exception threshold for the present application is inferred from its qualitative statement.

## 4. Claims, deductions, and finite checks

The central superlogarithmic editing theorem and its uniform labelled-radix and affine applications are **written deductions conditional on the displayed curve-period theorem**. All proof steps in these deductions are presented in the manuscript. They are not described as newly machine-checked theorems. In particular, there is no claimed explicit divergent rate for every fixed complexity constant.

The finite vocabulary-to-edit inequality is elementary and independent of the period input. Its exact enumeration checks cover 65,025 binary word pairs and 4,047,870 single-interval inequalities. The 65,536 binary digits used for finite certificates come from independent outward-rounded Machin enclosures. At that prefix length the certified edit lower bounds for complexity constants 2, 8, 32, and 128 are respectively 5,613, 4,341, 3,627, and 3,173. These are finite certificates against the stated full target classes, not statistical evidence for an infinite limit.

The classical fallback uses the published inequality μ(π)<8 to prove logarithmic editing against bounded-period words, including edit realignment and model switches. It needs none of the recent period claims. The BBP tail and discrepancy/Fourier transfer are likewise unconditional consequences of the classical formula. Eventually exact growing BBP labels additionally use μ(π)<8; no explicit onset threshold is claimed. Exact checks verify 129 positive decompositions, 195 independently enclosed tails, and 57 nonempty block labels. The square-position counterexample, including its Θ(√N) editing and density-one boundary mismatch, is elementary; no transcendence or curve-period membership is attributed to it.

Finite checks supplement the proofs. They do not prove the imported theorem, any asymptotic digit frequency, or normality. Full records and commands are in the included code and `checks/` files.

## 5. Classical sources and the remaining limitation

- **Bailey–Borwein–Plouffe (1997):** [author PDF](https://www.davidhbailey.com/dhbpapers/digits.pdf), *Mathematics of Computation* 66, 903–913; DOI `10.1090/S0025-5718-97-00856-9`. Source of the BBP identity and digit-extraction decomposition.
- **Bailey–Crandall (2001):** [author manuscript](https://www.davidhbailey.com/dhbpapers/baicran.pdf), *Experimental Mathematics* 10, 175–190. Hypothesis A is expressly a distribution hypothesis; this review does not prove it.
- **Lagarias (2001):** [arXiv:math/0101055v2](https://arxiv.org/abs/math/0101055v2), *Experimental Mathematics* 10, 355–368. The orbit correspondence is broader than the distribution statement and does not replace it.
- **Zeilberger–Zudilin (2020):** [arXiv:1912.06345v2](https://arxiv.org/abs/1912.06345v2), *Moscow Journal of Combinatorics and Number Theory* 9, 407–419; DOI `10.2140/moscow.2020.9.407`. Its published bound below 7.104 supplies the convenient weaker bound μ(π)<8. This is not a claim about the best current bound.

The precise unresolved BBP target remains cancellation of every fixed nonzero Fourier character along the single orbit, equivalently vanishing interval discrepancy. Bounds for differences of orbits transfer such cancellation if available; they do not establish it. Neither normality nor simple normality of π, prescribed digit frequencies, positive entropy per digit, nor occurrence of every word is proved. Novelty comparisons are limited to the sources reviewed, and no exhaustive priority certification is asserted.

## 6. Supplementary consequence of the eighth construction

The final paper explicitly imports the eighth attachment’s sparse-field existence theorem only for the no-universal-edit-rate corollary. Its bound on the number of ones, o(f(N) log N) for any prescribed divergent f, bounds editing to the all-zero target from above. The present word principle and ST lower bound give editing/log N tending to infinity for the same numbers. This proves a rate limitation across abstract ST fields if that separate construction is taken as given. It neither limits additional π-specific results nor enters any main theorem about π. Its lattice and avoidance arguments were reviewed but are not reproduced or formally certified in the present deliverable.
