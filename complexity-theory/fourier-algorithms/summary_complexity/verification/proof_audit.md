# Internal mathematical audit

This records separate AI-assisted reasoning and implementation review passes.
It is not external peer review or a proof-assistant certificate. The final
manuscript contains the complete proofs; this file records the specific risks
that were checked.

## Main theorem

- **Advice-to-rank reduction:** On independent raw/summary inputs, a linear
  circuit computes Mx+Qz. Substitution z=Lx gives T=M+QL. Zeroing the summary
  wires leaves at most the same gate count. The reduction also preserves unique
  solvability for linear feedback.
- **Optimal canceled mass:** A correction column space of dimension b contains
  at most b independent column types. This remains true over the algebraic
  closure. Canceling all columns in the b largest groups attains the mass bound.
- **Input incidence:** The graph-components proof establishes g >= n0-rank(M),
  including zero outputs, isolated direct input readouts, inessential variables,
  repeated edges, and uniquely solvable binary feedback. Single-wire output
  readouts are essential to the argument.
- **Hard minor:** Retaining one coordinate from each group yields the original
  Fourier batch exactly. Column restriction preserves the rank budget. The
  source permits cross-block mixing and constants in the algebraic closure.
- **Combining bounds:** Since tau>=1, the Fourier floor absorbs the subtraction
  of H from the input bound. No assumption on the numeric value of beta is used.
- **Upper accounting:** Online aggregation is exactly E_b-(H-b), offline cache
  aggregation is exactly E-E_b-b, and their sum is E-H.

## Nonlinear summaries

- Preprocessing consists of b formal rational functions; online gates have
  arity at most two. All composed denominators are nonzero rational functions.
- A common regular point exists over the infinite algebraic closure after
  avoiding the finitely many relevant numerator and denominator zero sets.
- The derivative of each gate is one weighted binary linear gate. The b
  summaries provide at most b derivative linear forms. The target derivative
  is T, even in positive characteristic.
- The nonlinear definitions explicitly retain the same scaled single-wire
  output convention. General uncharged output functions are not allowed.
- The finite-field statement is a formal identity statement, not merely a
  pointwise function statement. The real C1 version requires a nonempty open
  correctness domain. Nonlinear feedback is not claimed.

## Entropy and explicit parameters

- Group multiplicity is d^(s-|u|), repeated 2^t times per binary label u.
- Partial-layer cache budgets, complete-layer cutoffs, and both binomial
  identities are exact. The input-mass bias is 1/(d+1), not 1/2.
- Stirling bounds and geometric tail ratios retain the s^(-1/2) factor;
  floors and strict endpoints change only bounded constants for fixed a,d.
- For d=31, a=2/5, kappa=1/6, delta>0 and rho<1/2 have exact integer
  certificates 3125<3456 and 93,096,875<113,246,208.
- In the general sigma construction, the explicit inequality
  (3/8+sigma/4)*r/(r-1)<1/2 follows from r>4/(1-2*sigma).
- The o(H) budget eventually lies below every fixed positive robust fraction.
  No practical finite threshold or explicit beta is inferred.
- The logarithmic exponent statements do not set epsilon to zero. Input
  lengths belong to the displayed explicit sequence, without an unstated
  all-dimensions padding claim.

## Balanced family and maintenance

- Every two-column minor of the first two rows of the displayed A is 1.
  Independent random local bases yield uniform global basis marginals.
- At most bN/R columns can be canceled; residual rank is at most R+b.
  Thus g >= N-R-b(1+N/R). With R/N<=2/3 and b/R<=1/12 the coefficient is 7/36.
- The specified coordinate minor is exactly I_(2^s) tensor W_t.
- Compression and expansion counts are exactly 2(N-R) and N-R.
- Point increments change at most one cached sum. The choice of groups is
  fixed; their stored values change with the data. Routing/indexing is
  distinguished from field operations.
- The query lower bound is a static functional-summary statement, not an
  unrestricted lower bound for history-dependent stateful encodings.

## Rectangular appendix

- Canonicalization deletes zero columns and restores projective row copies
  with free readouts in both directions.
- Essential column counts, projective row-class counts, and ranks multiply.
- The lower bounds E-H, D-H, and H*sqrt(r) are separately valid.
- Actual contractions and expansions charge dimension changes; their sums
  telescope. No hidden factor equal to the number of tensor axes is introduced.
- The r=0 case and zero factors are explicit. The U/V example gives the exact
  0 versus 3^s-2^s distinction over every field, including characteristic two.
- This appendix has an additional imported bounded-invertible-tensor theorem,
  which is not needed for the main summary and balanced-family results.

## Implementation and document checks

- The reference code uses the classical H*t Walsh backend and says so.
- All manuscript verification counts were compared with the machine-readable
  report. The 15,385 count is budget comparisons over small profiles, not the
  number of distinct profiles.
- The final verification suite was rerun from the delivered code.
- The final PDF was compiled, checked for unresolved references and overflow,
  and visually reviewed. The separate `pdf_audit.json` records the build and
  layout facts.
