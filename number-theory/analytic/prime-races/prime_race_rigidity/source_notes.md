# Source and dependency map

Repository: https://github.com/VladimirReshetnikov/ProveIt

Files read via GitHub connector on `main` on 28 November 2026. Branch query returned commit `2bde3d7503e35358944f0bb1a0549e0995b0384a` after the file reads; individual Git blob hashes below identify the actual bytes returned. No claim that all files were fetched in one atomic commit snapshot. Long files were read selectively, not audited in full.

All paths below are relative to `Analysis/GeneralizedRiemannHypothesis/`.

| Path | Git blob SHA | Role |
|---|---|---|
| `Lean/grh/src/Statements.lean` | `1cd1bce93344065936b2b392b23306254e0785ef` | Exact GRH statements in Mathlib terms. |
| `Lean/grh/src/Main.lean` | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `LFunction_eq_zero_re` and `LFunction_ne_zero_of_half_lt_re` derive from `New.grh`. |
| `Lean/grh/src/New/Reduction/Zeros/PrimeError.lean` | `79cda7c15e646349c7c614ecde90943642637085` | `New.lambdaKResidueClass`, `New.logDerivMean`, `New.primeRemainder`, header describing `New.isPolar_primeRemainder`; supplies the smoothed kernel and signed pole residues. |
| `Lean/grh/src/New/Reduction/Zeros/Criterion.lean` | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le`, twist chosen to avoid cancellation; contrasts with positive spectral method in this note. |
| `Lean/grh/GUIDE.md` | `c0dd5155ee6cd7acd7f3b2e24e4bc2993561a0ab` | Main inequality and analytic reduction architecture. |
| `Lean/grh/README.md` | `17adccf139e062c3cf59658b6176d302b1963acb` | Upstream checks and build instructions; not a claim of checking the current modifications. |
| `docs/guide/chapters/transform.tex` | `e7937da658b6038668972a67096f4420aff61330` | Detailed derivation of the Laplace/Mellin transform, centering, residue formula. |
| `docs/guide/README.md` | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | Guide provenance, comparisons and caveats. |

Independent verification of upstream commit 72fead10: https://math.mit.edu/~drew/shortgrh/ (updated 27 November 2026). RH certification: https://leanprover-community.github.io/blog/posts/riemann-hypothesis/. These are not reports of a local build performed for this note.

## Mathematical dependency chain

1. Character orthogonality, Euler factors and the smoothed transform, adapted from PrimeError and the guide. Use primitive completed functions and separate the signed twist before imposing positivity.
2. Dirichlet GRH (`Main.lean` public critical-strip statement), classical contour estimates, zero count, Hadamard factorization and functional equation. Result: absolutely summable spectral series, mass constant, exact finite correction. This is the main analytic bridge needing formalization.
3. Positive finite-mass Fourier combination on the unit group times the additive real line. Gram positivity, Cauchy–Schwarz and Parseval yield deterministic rigidity estimates. Restriction to characters lifted from divisor moduli gives simultaneous control.
4. Compact finite-dimensional torus orbit closure, Haar measure, and elementary character averaging prove recurrence and lower density; the analytic tail is bounded by its total positive mass. No LI assumption.
5. Jump size of derivative at a prime power (the finite prime observable) proves the zeta spectral kernel cannot have an exact nonzero period; consequently the group metric is nondegenerate.
6. Apply the divisor-character embedding to the untwisted and twisted families to return to the exact observable in the source proof.

## Suggested Lean integration (plan, not checked Lean code)

- Start a new module importing `Main` and `New.Reduction.Zeros.PrimeError`. Isolate the analytic bridge as an explicit theorem with the GRH statement as a parameter before discharging it from `Main`.
- Define a multiset or countable index of nontrivial zeros with analytic multiplicities. Prove summability of `1 / (1/4 + γ^2)` from the zero count, including the central zero and the symmetry under conjugating the character.
- Build a generic lemma for a summable nonnegative mass `w` on a countable index set and unit-modulus complex-valued group characters `u`. For `F g = ∑' i, w i * u i g`, show `2 * (B - Re (F g)) = ∑' i, w i * ‖u i g - 1‖^2`, then derive the Cauchy–Schwarz inequality for translations, first for finite sums and then by convergence. This part is independent of analytic number theory.
- Add finite group orthogonality and the injective character pullback for divisor moduli. The strongest statement in the paper (the master inequality) follows by subset monotonicity for nonnegative deficits.
- For the exact formula, extend the source transform proof to each character; justify Perron inversion, contour shifts including the pole at 0, and finite Euler factors. The current paper supplies the residue bookkeeping rather than a formal implementation.
- Prove recurrence first for finitely many modes using compactness of the torus; derive the uniform recurrence result with summability. For the lower-density refinement, use Haar integration and trigonometric polynomial approximation. Formalize derivative jumps for the exact metric nondegeneracy proof last.

## Novelty review limits

The preliminary web search considered smoothed Mertens sums, prime races, limiting distributions, almost periodicity, and positivity of explicit formulas. Closely related classical ingredients are cited in the paper, including Rubinstein–Sarnak and Akbary–Ng–Shahabi (arXiv:1306.1657). Directory names under `docs/incoming` were inspected; existing archive contents were not exhaustively compared. A distinct quantitative combined record-rigidity/metric/twist result is proposed, not a priority-certified first discovery or a resolution of a named open conjecture.
