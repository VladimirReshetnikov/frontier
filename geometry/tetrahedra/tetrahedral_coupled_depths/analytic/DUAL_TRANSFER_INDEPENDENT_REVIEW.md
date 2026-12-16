# Independent review of the reciprocal duals and reflected transfer

## Outcome

All three duals, the geometric authorization of their fixed weights, the
finite threshold roundings, and the final scalar transfer pass an independent
exact check. No gap was found in the largest-depth dichotomy, its use of a
constant positive lower cap, or the endpoint strictness argument.

The second checker is `audit_duals_transfer.py`. It imports only Python's
standard library and no primary proof checker. Its receipt is
`duals_transfer_independent_audit.json`. The integrated `verify_all.py` now
runs this independent check as well as the primary checks and independent
envelope/box audit.

## Independent arithmetic

The new checker solves the first and third stationarity equations using
rational Gaussian elimination. It does not import or call the primary
closed-form multiplier calculation. It reconstructs all three errors,
uses the minimum of the two endpoint corrections directly, and evaluates
`C+nu*(T-1)/T` as an exact fraction. The exact margins exceed `9/50000000`
in all three cases. Their approximate values are:

| Dual | Rational-criterion margin (approximate only) |
|---|---:|
| Uniform contact cap | 1.887967728485331e-7 |
| All supporting depths small | 2.066188086006289e-7 |
| Largest supporting depth large | 2.022191119920173e-7 |

As a second mathematical cross-check, it bounds `log(T)` by an independently
implemented rational power-series enclosure. With `z=(T-1)/(T+1)` and four
terms, the expansion is

    log(T) = 2 sum_{j=0}^{3} z^(2j+1)/(2j+1) + remainder,

and the remainder has absolute value at most

    2 |z|^9 / (9(1-z^2)).

The direct logarithmic dual margin is positive even using the lower endpoint
of that enclosure. The logarithm is never evaluated numerically. The primary
rational inequality remains the proof's acceptance criterion; this additional
check independently confirms the stronger logarithmic expression from which
it was derived.

## Contact geometry and fixed weights

For each of the three rows the checker reconstructs the weights from its
geometric cap data. At each actual sum endpoint `L=3` and `L=3+e`, it verifies
that `(M,L-M-l,l)` has the prescribed sum and every entry lies in `[l,M]`.
The entries depend affinely on `L`, so this covers every intermediate sum.
It also checks that replacing `L` by `L*=3+e` changes this allocation by
exactly `(0,L*-L,0)`. After division by the ordered tilted coordinates, the
resulting slack is `(L*-L)/p_2 <= (L*-L)/ell`.

The special lower cap is `l=a+1-theta`, where the high-depth branch assumes
the maximal original supporting depth is at least `a`. The pair-excursion
inequality gives `x_j >= alpha_0+alpha_j+1-theta >= l` at that actual contact.
The cap is therefore valid at every actual total depth; it is not a lower
cap that was evaluated at an unauthorized endpoint.

For each dual, the checker verifies `0<mu<ell` and `nu>0`. The derivative of
the dual's upper budget with respect to `L` has positive lower bound
`1-mu/ell`, and its derivative with respect to the actual diagonal is
strictly negative. This validates reduction to `(L,a)=(L*,d)` in the
contradiction argument.

## Transfer and strictness

The checker reconstructs the least outward `10^-4` cube-root bound `R0`,
the dyadic outward rounding `Rhat`, and the least outward `10^-6` defect
threshold. All recorded thresholds agree with these independent calculations.

The paired-excursion transfer inequality holds at equality for the *fixed
comparison parameter* `kappa=D0/Gamma`. This does not remove the needed
strictness: the new depth theorem proves `D_original>Gamma`, so the actual
contraction is `lambda=D0/D_original<kappa`. Since `theta-2/3>0`, the actual
paired budget is strictly smaller than its value at `kappa`, which is
exactly `theta0`.

The remaining scalar margins are strictly positive. Their approximate
values, supplied for orientation and not used for acceptance, are:

| Margin | Approximate value |
|---|---:|
| Row-cap transfer | 0.0001064783915791 |
| Corner transfer | 0.02378172905248 |
| Defect transfer | 0.0002289432455722 |

The defect comparison function is

    f(lambda)=lambda^2(R-1)+D0(1-2lambda).

It increases for `lambda>D0/(R-1)`. The actual contraction lies in that
range because the mixed-volume depth bound gives
`D_original <= r-1 < R-1`. The checker independently confirms
`D0/(R-1)<kappa` and the exact identity

    f(kappa)-f(D0/(R-1))
      = (kappa-D0/(R-1))^2(R-1) > 0.

Thus the argument comparing the actual defect budget with the value at
`kappa` has the correct monotonicity and strictness.

Finally, exact cubing proves the sharper explanatory enclosure

    7.633585326628 < (7231623046875/16257362402)^(1/3)
                   < 7.633585326629.

## Boundary of this review

This audit verifies the new analytic scalar proof, including the rational
dual calculations and the geometry that authorizes their weights. The
finite contact alternative remains a separate computer-assisted theorem:
its complete successful traversal and arithmetic/domain audit are required
in addition to this analytic replay. This is not a proof-assistant
formalization.
