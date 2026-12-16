# Final independent review: supporting-depth profiles

## Reviewed result

The final manuscript gives

```
9/2 <= v_* <= (18076921875/40694834)^(1/3)
           = 7.630067850434815548...
```

The exact parameters are

```
theta0 = 41/25,
D0     = 529/256,
Gamma  = 1293/625,
theta  = 40694834/24796875,
kappa  = 330625/331008,
R0     = 35379/10000,
R      = 442329/125000,
G      = 106213/50000.
```

No unresolved mathematical issue was found in the final profile geometry,
finite-contact interface, or reflected transfer. The finite implementation
was separately reviewed in full in `FINITE_SOURCE_REVIEW.md`. The scalar
arithmetic was independently reconstructed without producer imports in
the portable `audit_transfer_independent.py`, with a `PASS` result.

## 1. Geometry of the depth profiles

For the maximal original depth `a=alpha_0` in a closed interval `[u,v]`,
the common contact-coordinate upper bound
`min(1+v,sqrt(3 theta))` is valid for every row. The special row bound

```
M = min(Gamma/2+c(Gamma/2), v+c(v), Gamma-u+c(u)),
c(t) = min(1,theta/(1+t)),
```

follows from `alpha_j<=min(a,D-a)` and monotonicity on the two branches.
All five lower bounds in

```
m = max(0,5/3-theta,1+u-theta,1+u-2c(u),3-2v-theta)
```

are justified individually. In particular the last bound uses
`a+alpha_j=D-alpha_k-alpha_l>=2-2v`; it does not impose an endpoint
total depth at the actual smaller total. The penultimate bound follows by
subtracting the other two contact upper bounds from their exact row sum.

The 29 closed intervals `[n/40,(n+1)/40]`, `20<=n<=48`, cover the
whole possible maximum-depth range. The lower endpoint comes from
`a>=D/4>=1/2`, and the upper endpoint follows from
`(1+a)^2<=3 theta<(89/40)^2`. Their overlap at endpoints causes no loss.

For fixed contact caps `[m,M]`, the feasibility inequalities ensure that
`(M,L-M-m,m)` is an admissible triple for every actual `3<=L<=L_*`.
Pairing it with decreasing tilted coordinates minimizes the reciprocal
tangent. Replacing only the middle weight by its `L_*` value introduces
exactly `(L_*-L)/p_2`, bounded by `(L_*-L)/ell`. Thus the rational dual
uses a justified uniform upper bound and does not replace the actual
contact row by an infeasible endpoint row.

The case-specific shifts are used consistently. In a profile with common
diagonal bound `d` and special bound `d_sp`, the actual deficit box is
`[d-d_sp,d] x [0,d]^3`. The row and pair bounds use that same `d`.
The independent analytic checker, provided separately, reconstructs the
caps, 58 dual certificates, 58 envelope intervals, 170 pair intervals,
5898 Bernstein coefficients, and all 464 vertex margins. The manuscript's
counts and common slopes `b=11/10`, `k=23/4` agree with those final data.

## 2. Finite theorem and its scope

The final manuscript correctly uses the strongest newly supplied report's
completed finite theorem. It does not rely on the incomplete earlier trial
at a weaker base. The source parameters are exactly
`(41,25,16928,8192,16928)`, and the theorem uses the outward thresholds

```
tau0 = 236364902385199757/144115188075855872
     = 1.640110980258289698...,
C0   = 235747/500000 = 0.471494.
```

The five rectangles in the paper agree with an independent reconstruction.
The complete node counts refer to the supplied 125-root forest; the paper
states that it audits those records without claiming a new full traversal.
The supplied case-124 independent replay is correctly identified as a
selected cross-check of slightly weaker thresholds.

The full-source audit verifies closed domain coverage, row relaxations and
degenerate vertices, matching defects, pure-corner and both pure-defect
stages, the fixed-candidate/all-vertex quantifier, exact depth minimization,
and failure handling. For the enlarged maximum multiplier 64, the principal
absolute integer envelope is `189936*10^6*Q*S^3<2^126`, with auxiliary
and pre-promotion products checked separately. The `GN=DN` specialization
does make the support budget exactly constant; the redundant endpoint is
nevertheless included in the arithmetic audit because C++ evaluates it.

## 3. Transfer and strictness

The reflected body has exact total depth `D0` when the actual contraction
is `lambda=D0/D_original`. Since the analytic theorem proves
`D_original>Gamma`, one has `lambda<kappa` strictly. At the chosen target,

```
2/3+kappa*(theta-2/3) = theta0.
```

This equality is legitimate. The nonconstant clipped-pair bound is strictly
increasing in `lambda`, and its constant branch is `1<theta0`. Therefore
the actual contracted excursions enter the strict cap cover.

The row-cap transfer uses an interpolated point of `K` with coordinate
`z_i=-a_i`; that point need not itself be a support contact of `K` for
the one-point corner inequality to apply. Its other coordinate exceeds the
reflected contact coordinate by exactly `2(1-lambda)/3`. The stated scalar
row inequality therefore supplies the finite row cap. Summing row caps
gives the finite individual-depth cap.

The all-contact corner budget is strictly below the scalar endpoint because
`r<R`, `lambda<kappa`, and `R>G`. The defect budget is also strictly below
its endpoint. After replacing `r` by `R`, its derivative is positive on
the whole interval from the actual contraction to `kappa`, since
`1+D_original<=r<R` implies `lambda_actual*(R-1)>D0`.

The independent exact transfer margins are

| Comparison | Exact margin |
|---|---|
| Paired excursion | `0` |
| Row cap | `852071207/6155973000000` |
| Corner budget | `140512553749145283769802130211/4533415065944064000000000000000` |
| Defect budget | `195794628503/547831480320000` |

All nonzero entries are positive. They exceed the paper's displayed rational
lower bounds. Root rounding was independently checked, including the signs
needed to deduce `G>4sqrt(theta)-3` from the squared comparison.

Exact integer cubing proves

```
7.630067850434815
  < (18076921875/40694834)^(1/3)
  < 7.630067850434816.
```

This upper endpoint is strictly below the strongest supplied upper endpoint
`9*(82029/50000)^(-1/3)`. The lower endpoint remains `9/2`; no exact
determination of the extremal constant is claimed.

## 4. Packaging observation

During review, the text asserted that both finite source files and their
exact primary diff were included, while only the source files were initially
present in the assembled output. The parent editor added
`verification/primary_source.diff`; this artifact consistency observation is
resolved. No open packaging issue remains from this review.

## 5. Independence limits

This review supplies manual mathematical/source inspection and independent
short exact arithmetic. It does not claim a proof-assistant formalization,
an independent implementation of the entire 19,699,686-node traversal, or
a newly executed exhaustive search. The completed supplied finite theorem,
its execution provenance, the independently checked analytic certificates,
and the exact scalar transfer are explicit separate dependencies.
