# Lean integration roadmap (not a compiled formalization)

The environment did not contain Lean or the pinned Mathlib build. This is a dependency and statement-design note, not Lean source, not a completed Lean proof, and not an axiom-free certification.

Suggested new project modules, outside the vendored proof:

1. `Applications/PrimeMatrixLifts/UnitChart.lean` (unconditional). Define `U`, `L`, `D1`, `D2` on `Matrix (Fin 2) (Fin 2) (ZMod q)`. Use units for the six parameters and matrix multiplication for the chart. Work with `[NeZero q]` and `2 ≤ q`. The conclusion quantifies a list over the two fixed elementary generators (length ≤ 143), six units, and the equality in Lemma 6 of the manuscript. A separate statement handles `Nat.Coprime q 6` with empty prefix. Prove the field calculation by expanding the four entries; the determinant comparison uses cancellation by the unit lower-left entry. CRT supplies simultaneous local choices over the distinct prime divisors; no division by nonunits is permitted.
2. `Applications/PrimeMatrixLifts/DistinctProduct.lean` (unconditional). First state the finite Fourier inversion bound for the pushforward of a probability mass function on labels to a finite commutative group. Use the finite sum over functions `Fin k → P` and partition by the equality of two labels. The key identity is the collision mass `∑ p, ν(p)^2 * μ^(k-2)(a * g(p)^(-2))`. Obtain an upper bound for each pair and use the union bound. Use labels rather than their residue images to preserve distinct primes.
3. `Applications/PrimeMatrixLifts/SmoothedPrimeBias.lean` (analytic). Import the public theorem from `Main` in the supplied GRH package; verify compatibility of the pinned `lean-toolchain` and manifest. The new theorem needs a **uniform** bound over conductor, not merely a fixed-character asymptotic. Reuse the Dirichlet-series identity used in `PrimeError.lean`, then formalize Mellin inversion and the contour shift with the `s*(s+1)` denominator. Standard local zero count / Hadamard logarithmic derivative estimates and control of contours are the largest remaining obligations. Use `LFunction_eq_zero_re_of_isPrimitive` and the Euler factors for imprimitive characters. Alternatively formalize a published smoothed explicit formula with the same uniform error, explicitly proving its hypotheses. Do not replace these obligations by axioms or `sorry` in a final proof. The triangular weight is a combination of three ramps, so its transform needs no additional contour argument.
4. `Applications/PrimeMatrixLifts/Lifting.lean`. From the quantitative analytic bound derive the scalar exact-product theorem. Express `k` and `D` with real logs and natural floors/ceilings, with eventual quantification in `q`; prove the two small-o estimates separately. Induct over the target list and each six-element parameter tuple, maintaining a `Finset ℕ` of forbidden or used primes. Use the budget hypothesis. Integer matrices can be encoded with entries in `ℕ` (then cast to `ℤ` for the determinant); prove strict positivity via the positive `L * D1(P2) * U` subword and nonzero rows/columns. Cast the chart equality to `ZMod q` and prove the determinant by multiplicativity.
5. `Applications/PrimeMatrixLifts/Resilience.lean`. Separate the constant-bias argument and determinant-character obstruction. Show the normalized survivor bias bound from triangle inequality, and the erasure fraction via the quadratic character sum. The counting argument needs only finite cardinalities and asymptotics for `ω(q)`.

Suggested statement interface (mathematical notation, deliberately not claimed to elaborate):

```
chart : ∀ q ≥ 2, ∀ M ∈ GL₂(ZMod q), ∃ B g,
  positive_prefix B ∧ length B ≤ 143 ∧
  (Nat.Coprime q 6 → B = []) ∧
  M = word B (g : Fin 6 → Units (ZMod q))

main : DirichletLNonvanishingRightOfHalf →
  ∀ A > 2, ∀ κ > 2/(A-2), ∀ᶠ q : ℕ in atTop,
  ∀ F targets, forbidden_subset F → |F| + 6*k*length targets ≤ D →
  ∃ lifts, congruent lifts targets ∧ positive lifts ∧
     disjoint_prime_blocks lifts ∧ determinant_and_height_bounds lifts
```

The source's primitive critical-line result can be used directly after `import Main`; if the application is parametrized only by its half-plane proposition, use the functional equation for the opposite half of the critical strip. The project README prescribes `lake build` and `lake env lean scripts/PrintAxioms.lean` for its upstream proof. For the new modules add `#print axioms` and independent kernel replay only after an actual complete build. The finite Python certificates are diagnostics, not substitutes for those steps.
