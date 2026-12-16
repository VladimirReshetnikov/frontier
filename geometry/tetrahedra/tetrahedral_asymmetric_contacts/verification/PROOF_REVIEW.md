# Review of the new analytic proof

Reviewed manuscript fragment: `research_root/new_analysis.tex`.

SHA-256 of the reviewed version:
`63ae82132b1ce904bf9a817713bf36ac16de8fe5bd58c2e3d10d1f5ef4b41de3`.

## Finding

No mathematical error was found in the new analytic argument. The review
covered the tilted support constraints, the convex diagonal dual, both
largest-depth contact caps, the local variance sharpening, the shifted-product
envelope reduction, and the amplification using one forced positive diagonal
deficit. The displayed frozen parameters agree with the supplied exact
certificates.

Two wording/hypothesis clarifications were recommended to the manuscript author:

1. Explicitly write `sum_j p_j = s = L-a` in the general dual lemma. This
   identity is implicit in the defined word “row,” but the proof uses it.
   Explicit positive coordinate interval endpoints are also helpful.
2. Replace the statement that tilted support points “are distinct from” actual
   depth contacts with “are selected separately from” or equivalent. The two
   constructions need not yield different points.

The author accepted these clarifications. They are not changes to the
certificate or its numerical parameters.

## Mathematical points checked

- The full-product convex dual has positive second derivative on the positive
  axis. Its tangent correction is valid on the entire coordinate interval.
- The dual upper bound is increasing in L and decreasing in the tested
  diagonal when `0 < mu < ell_0`. Its logarithmic difference reduces to a
  rational positive certificate through `log(T) >= 1-1/T`.
- The shorter upper-cap proof is valid: maximality of alpha_0 implies
  `alpha_j <= D/2`, and `y + min(1,theta/(1+y))` is increasing for `y >= 0`.
- The special lower cap follows from the paired-excursion bound and
  `D <= 3(alpha_0+alpha_j)`. Its affine dependence on L is retained in the
  fixed-weight conversion, so no endpoint lower cap is used outside its range.
- The special capped-simplex minimizing vector is feasible throughout the
  whole L interval. Both endpoint feasibility margins are positive.
- The variance identity and derivative of its coefficient C_beta(m) are
  correct. Retaining C_beta(m_a) is justified uniformly on each interval;
  every bootstrap iteration remains an upper bound for the whole interval.
- The shifted-product substitution uses a positive coefficient of sigma_2.
  Clearing its denominator produces a polynomial of degree at most five.
- The product of the four affine row bounds increases with each deficit.
  Minimization under delta_0 >= epsilon therefore occurs at
  `(epsilon,0,0,0)`. The eight directed cycles use each directed gap exactly
  twice, producing the stated fourth-root bound.

## Exact checks executed during this review

The independent diagonal checker was rerun. It reconstructs the frozen
fractions without importing the primary implementation; both rational margins
are positive. A separate rational logarithm lower bound also passes.

The independent envelope checker was rerun on `combined_certificate.json`.
It verified the continuous cover of `[0,7/100]`, all 28 variance bootstraps,
and all 168 strictly positive degree-five Bernstein coefficients by exact
interpolation, without importing the primary polynomial implementation.

A separate direct Fraction calculation rechecked the contact-domain and
amplification margins. In particular:

| Comparison | Positive margin (decimal display) |
| --- | ---: |
| Uniform squared contact cap | 0.00000022380025 |
| Special middle-coordinate lower feasibility | 1.1020626708724683 |
| Special middle-coordinate upper feasibility | 0.6619546582550635 |
| Four-row product monotonicity | 0.21217871473464398 |
| `16 P_star - theta^4` | 0.0004316571185573164 |

The exact fractions and reviewed hash are in `new_analysis_review.json`.
The independent envelope replay is in `envelope_review_checked.json`.

## Scope

This is a mathematical and exact-arithmetic review of the new analytic
component, not a proof-assistant formalization. It does not independently
establish the finite contact theorem, its entire exhaustive traversal, or the
inherited geometric lemmas preceding this fragment. Those are separate proof
dependencies. The reviewer supplied the original dual idea, then checked the
manuscript author's assembled presentation and independently reconstructed the
frozen arithmetic in separate code; no claim of a wholly independent research
origin is made.
