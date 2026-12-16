# Source, dependency, and verification audit

Research date: 13 December 2026, America/Los_Angeles.

## Status of the report

The arithmetic conclusions are deductions from an explicitly stated external curve-period Subspace Theorem (CPST). Selected actual Lean solution files and assembly layers were inspected, but the complete upstream development was not rebuilt and its proof closure was not kernel-replayed here. The new deductions are ordinary mathematical proofs, not new formally verified Lean theorems. Exact finite calculations have the narrower scope described below.

All eight supplied main TEX documents were reviewed. Independent reviews checked the key new arguments and the last attachment's full-field barrier. This is mathematical review, not a formal certificate for every assertion in every attachment.

## Exact input archives

The following hashes identify the actual uploaded archives and extracted main sources, without treating filenames alone as version identifiers. Archive member paths and byte sizes are also recorded in `source_manifest.json`.

### 1. `pi_digit_changes(3).zip`

- Archive SHA-256: `6e76354b6643bf942499690c00f07a173cbd8865f5e88331c257a7b7f73c7e3e`
- Main source: `pi_digit_changes.tex`
- Main TEX SHA-256: `b2806b928abdd9455100c0764131a2d4fc4bf2cbba1803b2d9faeb4492cbcf4c`
- Role: earlier quantitative digit changes, predictor errors, and averaged shift distributions. Its exceptional-scale machinery is not an input to the new arithmetic deductions in this report.

### 2. `pi_local_blocks(2).zip`

- Archive SHA-256: `1db2b5ef1910eb358a690353333938ec75b898293be9ef03c4dc2b6c53694fff`
- Main source: `pi_local_blocks.tex`
- Main TEX SHA-256: `2a4e4a403337ecb982e9b7abf779a3745e41264219f73e0a39b3c0526bc67137`
- Role: early local block diversity, edit distance, and multiplier averaging. Averaging over multipliers does not select multiplier 1.

### 3. `pi_hierarchical_digits(2).zip`

- Archive SHA-256: `1ffc66c753a6d494ebd3fd112c805854a3d6d1c3bc3ba24be32bda2b38f3e02e`
- Main source: `pi_hierarchical_digits/pi_hierarchical_digits.tex`
- Main TEX SHA-256: `551330227f42e5dc99b3e31274ba57d9191cf1938197d2f105135f0006892080`
- Role: hierarchical template separation, finite certificates, and selected XOR blocks. Structured-template separation is distinguished from frequencies of ordinary words.

### 4. `pi_sparse_complexity(1).zip`

- Archive SHA-256: `553b08c7ae27305d4e25385839cc0e88f64eaa9f62f5457803ac51984fcf8773`
- Main source: `pi_sparse_complexity/pi_sparse_complexity.tex`
- Main TEX SHA-256: `b9cfc5cef29d5fa5172327880f55131a8645cf88851036e2a779332f0b72ff28`
- Role: single-radix sparse separation, superlinear factor complexity, sublinear longest repeats, nonautomaticity, and joint powers of pi.

### 5. `pi_sparse_blocks(1).zip`

- Archive SHA-256: `bb673d756a5ffd20f5e91e70c54dbc168b5b63cf9888a7bc48d7e5be522a4c70`
- Main source: `pi_sparse_blocks/pi_sparse_blocks.tex`
- Main TEX SHA-256: `72dcce815d3368eda6ac1a1698cdbd05be008bb9d532cfc0b13d68e5e528a662`
- Role: related sparse linear forms, joint digit restrictions, and a finite BBP close-pair target.

### 6. `pi_block_complexity(1).zip`

- Archive SHA-256: `36861ca94ea7a9128720ce62c7f3285ec1e280a45c67128e65be2a927d4f5e4f`
- Main source: `pi_block_complexity/pi_block_complexity.tex`
- Main TEX SHA-256: `92fef6c6497a787ef4c24c59c745213037ccd6ef592c86e572bd3706cab0c8d8`
- Role: finite state/error tradeoffs, related sparse complexity, and all-order rational BBP corrections.

### 7. `pi_weighted_blocks(1).zip`

- Archive SHA-256: `975ee3ff9459cb6b4dd98252f9d82c8c4da83b37e4f5b5f5961078d1af89046e`
- Main source: `pi_weighted_blocks/pi_weighted_blocks.tex`
- Main TEX SHA-256: `44e559be243379a9ae0d07c354d1ff5337bd5b5e8e7674d52d6b9e1bd355d03b`
- Role: weighted elimination, arbitrary fixed smooth multiplier sets, exponential coefficient-box packing, and multiplier ensembles. The report inherits this arithmetic result and reproduces its relevant argument; smooth-multiplier separation is not claimed as new.

### 8. `pi_common_denominators(1).zip`

- Archive SHA-256: `5940d22e9e670ac3b50e13e3813f73f15a35b44d876dacc5f18199f9b5dbcf92`
- Main source: `pi_common_denominators/pi_common_denominators.tex`
- Main TEX SHA-256: `acb72b9617992b7785c8cca119e81544ea2c0ea2ae43ab086603033dd4ec7305`
- Role: common denominators, counting and multiplier laws, overlap-sensitive phase spacing, a local-logarithmic BBP criterion, and the full-field no-normality/no-universal-rate barrier.

## The last attachment materially changes the contribution ledger

The eighth paper already proves an overlap-sensitive arithmetic spacing lemma. The present report's dense-packing statement is an explicit finite-block consequence plus an exact description of radix relations and a sharp obstruction when two starts are too close. It is not presented as the first overlap-sensitive spacing theorem.

The eighth paper also proves that uncountably many sparse transcendental x generate fields Qbar(x) satisfying the entire integer Subspace Theorem, and strengthens this to arbitrarily slow divergent complexity above the linear lower bound. This is stronger than the elementary fixed-complexity scalar barrier independently proved in the present report. The elementary argument is retained for its separate, direct proof and is explicitly marked as superseded in strength.

Targeted review of the eighth paper's `sec:barrier` checked the following chain against its actual text: the sparse-cylinder small-interval estimate; interpolation and derivative bounds for wedge norms; the finite set of relevant rational subspaces; the first-crossing flag selection and its disjointness at each insertion depth; the shortest-vector contradiction; weighted elimination on a quotient minimizing total basis weight; and an algebraic specialization preserving all bounded-degree rational-subspace minors. The slow-rate refinement additionally uses a uniform conditional finite-prefix estimate and nested compact avoidance. No definite logical gap was found in this chain. This conclusion is a targeted mathematical audit, not a formal proof check.

The resulting obstruction concerns the qualitative integer field theorem. It does not identify the sparse generator with pi or reproduce pi's specific period or BBP representation.

## Upstream repository snapshots

### OpenAI mathematics repository

- Requested commit: `2c4c41bc28c6b9ea621a8ca587988cfff55c269c`.
- Observed main head: `0a7d702ba75db81ba09de7600adeefcd637588c1`.
- Public scope document: [lean/docs/382.md](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/docs/382.md).
- Actual decisive solution: [CurvePeriods/ApproximationAndSubspace.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean).
- Decisive Git blob: `39015677d52b776faaa865abecef822794b4f269`.
- Declaration: `OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace`.

The theorem permits fixed complex coefficients in the curve-period field at infinity and algebraic coefficients at the selected finite places. It requires independent forms at each place, dimension at least two, and a fixed positive exponent in the small-product inequality. It concludes containment in finitely many proper rational subspaces. It gives no explicit number or height of those subspaces, no effective threshold, and no uniformity as the dimension or forms vary.

Pi's membership was inspected in `Curves/PeriodBasic.lean`; it uses the logarithm of -1 and division by algebraic i. The actual pi-approximation solution and its fixed-degree quantifiers were inspected as well. Schanuel and p-adic Schanuel were screened for their precise domains and conclusions, with no additional bridge to single-orbit digit frequencies found.

`source_manifest.json` lists all 16 selected upstream files with immutable URLs and exact Git blob identifiers. The chain includes public statements, field definitions, the projective/integer normalization, and the assembly supplying intermediate proof structures. Inspecting an intermediate parameterized assembly lemma alone would not show whether its hypotheses remain assumptions of the final theorem; the assembled exports were therefore inspected too.

Comparator challenge files intentionally contain placeholder proofs. Their JSON configurations name the separate actual solution modules. The allowed logical axioms in the inspected configurations are `propext`, `Quot.sound`, and `Classical.choice`. A challenge placeholder is neither a solution proof nor evidence of an incomplete solution.

### ProveIt catalog

Pinned snapshot: `734ca6d57353663146439e54b2dacb56b54c7079`.

- [docs/theorems](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems)
- [docs/theorems/web](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web)

The catalog was used for discovery and scope screening. Its web snapshot precedes the directly inspected December-12 release. Catalog entries were not adopted collectively as assumptions. Approximation, transcendence, packet equidistribution, and RH/GRH assertions each require their own explicit bridge before they can imply distribution of the single orbit {b^n*pi}.

## External verification report

[Andrew Sutherland's report](https://math.mit.edu/~drew/leopoldt/), observed with update time 2026-12-12 23:36 UTC, names the observed OpenAI head, Lean 4.34.1, and Mathlib d13f23b7. It reports successful challenge/solution comparisons and exported-proof checks for CPST and pi approximation, and only the three standard logical axioms for the target declarations. Fresh whole-closure Lean and lean4lean replays remain marked as running. These are reported external checks, not runs performed here. The report separately distinguishes kernel validity from whether a formal statement expresses a manuscript's intended claim.

## Mathematical dependency ledger

| Result in this report | Inputs and status |
| --- | --- |
| Weighted elimination and representation-height smooth separation | CPST; inherited from the supplied weighted paper, with the relevant proof reproduced. |
| Conversion to intrinsic integer/vector height | Smooth separation plus the classical rational Subspace Theorem and nondegenerate S-unit equation finiteness. The height lemma is classical; the stated applications are further deductions. |
| Convergent numerators, denominators, fixed linear combinations, and polynomial coefficient restrictions | Intrinsic separation and elementary approximation identities. |
| Bounded varying-radix and joint labelled block separation | Smooth vector separation and the common-cylinder identity. Radix labels cannot be silently discarded. |
| Exact overlap relation classification | Weighted separation, the rounding inequality, and division by the monic polynomial T-b. |
| Dense coefficient-box packing and sharp short-gap obstruction | Explicit finite-block corollary atop prior overlap-sensitive spacing, with an exact carry identity establishing the obstruction. |
| Higher-order sum uniqueness and collision energy | Sparse separation, elementary power-sum uniqueness, and rounding. |
| Elementary zero-density fixed-complexity barrier | Independent fair bits, elementary smooth-number counting, and Borel-Cantelli; does not need CPST and is weaker than the eighth attachment's field barrier. |
| Full-field barrier and absence of a universal divergent complexity rate | Supplied eighth-paper theorem, reviewed and credited; based on the classical algebraic Subspace Theorem, cylinder nondivergence, weighted quotients, and compact avoidance. |
| BBP transfer and finite collision/Fourier identities | Exact identities and elementary estimates. Their missing asymptotic cancellation is not claimed. |

The classical S-unit equation input is Evertse, Schlickewei, and Schmidt, *Linear equations in variables which lie in a multiplicative group*, Annals of Mathematics 155 (2002), 807-836, [primary publication](https://annals.math.princeton.edu/2002/155-3/p04). Its nondegeneracy condition is used explicitly: zero subsums are removed before the intrinsic-height argument, and exact ratios inside minimal vanishing blocks reduce the number of terms.

## Exact finite verification and reproduction limits

`code/verify.py` uses only Python's standard library and exact integers/rational numbers. Its Machin-formula enclosure certifies 8192 binary places, and each requested floor is required to agree at both interval endpoints. The included decimal counts and digit strings therefore do not rely on floating-point approximations.

The verifier recalculates 15 pair-sum/energy cases, nine radix examples, four smooth-orbit configurations, three binary higher-order sum cases, three overlapping coefficient boxes, 1703 power-sum cases, 101 rational BBP identities, and 20 finite recurrence/tail-splitting cases. The JSON records the complete enclosure, exact residues, and witnesses, including the short-gap obstruction in the overlapping example.

The main TEX contains inline numerical table rows. The verifier regenerates comparison fragments under `checks/`; it does not automatically rewrite the main paper. `build.sh` runs the verifier before compilation and prefers Tectonic, falling back to latexmk. Changes to experimental parameters require a deliberate synchronization of the inline tables.

No finite computation in this archive proves normality, an ineffective eventual threshold, an infinite field theorem, or publication priority. No additional upstream Lean build, fresh kernel replay, or formalization of this report's deductions is claimed.
