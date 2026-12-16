# Integration plan for the Lean development (not compiled)

The mathematical argument in `extremal_cusps.tex` is complete relative to Dirichlet GRH and classical analytic facts. This document is a design for a follow-up formalization, not Lean source and not a kernel-checked result. No Lean executable was available in the artifact-building environment.

## Suggested module hierarchy

Use the repository's exact pinned toolchain and Mathlib manifest. Keep the new analytic application separate from the proof of GRH itself.

| Proposed module | Contents | Prerequisites |
|---|---|---|
| `Applications/ExtremalCusps/Ramp.lean` | Generalized residue-class ramp, Laurent centering, Laplace/Mellin transform | `New.Reduction.Zeros.PrimeError`, Mathlib Dirichlet character orthogonality |
| `Applications/ExtremalCusps/ExplicitFormula.lean` | Absolute sum of zero terms, vertical shift to real part 1/4 | Primitive zero count with multiplicities, log derivative estimates, inverse Mellin kernel, `DirichletLZerosOnLine` |
| `Applications/ExtremalCusps/Rigidity.lean` | Abstract summable positive-weight phase estimate and relatively dense returns | Summable complex series, Cauchy–Schwarz, finite product of circles and compactness |
| `Applications/ExtremalCusps/Cusp.lean` | Stieltjes estimate and Mellin integral of `(1-cos u)/u^2` | Measure counting zeros, integration by parts, Gamma/Beta identities, real asymptotics |
| `Applications/ExtremalCusps/Conductors.lean` | CRT and Fourier transform of local conductor exponent | Character group of units, reduction maps, character sum orthogonality |
| `Applications/ExtremalCusps/Main.lean` | Main and twisted theorems, diagonal observable statement | Previous modules, `Main` or an explicit GRH hypothesis |

## Formal theorem interfaces (pseudocode, deliberately not advertised as Lean)

1. **Abstract rigidity.** Given a countable multiset index `I`, nonnegative real weights `w : I → ℝ` with `Summable w`, real frequencies `gamma : I → ℝ`, and bounded complex coefficients `b : I → ℂ` with `‖b i‖ ≤ B`, put `M = ∑' i, w i` and `F b t = ∑' i, w i * b i * exp(I * gamma i * t)`. Prove for any `t h`:
   `‖F b (t+h) - F b h‖ ≤ B * sqrt(2*M*(M - re(F 1 t)))`.
   Do not need `gamma` injective. Prove the exact square identity first, then Cauchy–Schwarz for finite sums and pass to the limit. Obtain uniform convergence in `h` directly from the uniform bound.
2. **Return lemma.** Given finite frequencies and an epsilon, the closure of the image of `[0,∞)` in the finite product of circles is compact. Cover it by finitely many epsilon balls centered at image points. Translation by one of the centers gives a near-return in each sufficiently long interval. Truncate a summable weight family and bound the remaining deficit by twice its tail.
3. **Ramp identity.** Start with `New.integral_primeRemainder` for the weighted identity class, generalize the Fourier coefficient from `1` to `conj (χ a)` and remove or retain the quadratic twist as needed. Prefer a statement with an explicit zero multiset and multiplicities. Imprimitive Euler factors can have zeros only on real part zero, and their log derivatives are bounded in the contour strip. No need to enumerate all zeros computationally.
4. **Two-term spectral cusp.** Take the signed counting function error `J(T) = N(T) - T/π*(log(f*T/(2π))-1)`. Formalize the Stieltjes integration as integration against a locally finite counting measure and an integration-by-parts lemma. The kernel `g(u)` is extended continuously at zero. Establish its derivative bound separately on `(0,1]` and `[1,∞)`. Derive the two integrals with a real parameter `0<α<2`, use dominated differentiation near 1.
5. **Finite conductor algebra.** For a prime power `p^e` define `k(χ)` as the least exponent through which `χ` factors. Show `k=e-∑_{j<e} 1[k≤j]`, identify the set of lower-level characters via surjective reduction, then use character orthogonality. This module is independent of GRH, zero theory and complex analysis. Exact finite checker in the archive can supply regression fixtures (including powers of 2).
6. **Quadratic twist.** Prove `conductor(χ*η_d)=d*conductor(χ)` for coprime prime `d`, using the same CRT lemma. Use the source's centering identity `New.ofReal_re_logDerivMean_one` to identify the new observable with `New.primeRemainder` in its admissible cases.

## Verification boundary

The existing `Main.lean` provides `LFunction_eq_zero_re : DirichletLZerosOnLine`; this is the only new result's dependence on the GRH proof. The theorem can first be proved with an explicit hypothesis of that type, then specialized by importing `Main`. Audit `#print axioms` on the eventual exported theorem, and replay it in the repository's normal build. The contour shift, Riemann–von Mangoldt asymptotic with both ordinate signs, and the Stieltjes estimate are real formalization obligations; they have not been hidden as claimed existing declarations. Search the pinned library for reusable components before implementing them. The report is not a proof-checker log.
