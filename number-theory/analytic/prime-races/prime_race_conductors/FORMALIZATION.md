# Lean integration outline (not checked Lean code)

The source theorem in the supplied repository is `LFunction_eq_zero_re_of_isPrimitive : PrimitiveDirichletLZerosOnLine`, whose exact type is defined in `src/Statements.lean`. Use `import Main` at the application boundary. Keep all analytic assumptions explicit until the corresponding proof is supplied. Do not add axioms or `sorry` to an accepted development.

## Suggested sequence of theorem families

1. **Ramp transform.** Isolate the character-specific ramp sum and the finite part of the logarithmic derivative at 1. Derive its Mellin transform with the same kernel as `New.integral_primeRemainder`. The derivation in the paper avoids twists. Check the two normalizing terms for the principal character.
2. **Absolute explicit formula.** Prove the fixed-character smoothed Perron identity; shift to Re s = -1/4 first for primitive characters. Establish the local zero count and logarithmic-derivative bound for the contour, the absolutely summable mass, and the remainder at 0. Transfer by finite Euler products to imprimitive characters. This is a substantial analytic formalization task; the current source map does not assert that it is already available as one Lean lemma.
3. **Prime-only correction.** Prove the integral identity for the higher-power tail and apply fixed-modulus PNT to the square term. Use the elementary bound on k >= 3. Fourier inversion uses the annihilator of the image of squaring.
4. **Spectral and compact-group layer.** Abstract finite positive total mass on a countable list of frequencies and characters. Show uniform convergence of the corresponding character sum, the Gram positivity identity, and syndetic recurrence of a finite list of phases under a chosen torus rotation. Then truncate and diagonalize.
5. **Conductor cusp.** Establish the two-sided Riemann-von Mangoldt formula for the primitive inducing character. The needed estimate is N(T) = T/pi * log(f*T/(2*pi*e)) + O(log(2+T)). Stieltjes integration by parts reduces the asymptotic to two elementary Mellin integrals. Formally prove their values via differentiation of Gamma and the sine integral, and the uniform derivative bounds from the paper.
6. **CRT slope identity.** Prove that the exponent of p in the conductor counts reductions modulo p^j through which a character does not factor. Prove finite quotient character orthogonality; the rest is rational coefficients and logarithm additivity. The Python artifact independently tests this step exactly.
7. **Converse.** Use the transform identity and holomorphy of the integral under the identity-class boundedness assumption. Show the pole has nonzero residue because zero orders are nonnegative integers and all have the same scalar factor. Reflect remaining zeros by the functional equation.

## Validation commands for the supplied upstream project

From its Lean project directory, the README recommends:

```
lake exe cache get
lake build
lake env lean scripts/PrintAxioms.lean
```

The README specifies Lean v4.35.0 and a pinned Mathlib commit. These commands were not executed in this environment; there is no Lean executable available here. The outline deliberately does not include speculative compilable declarations, since the required analytic interfaces have not been located or tested in full.
