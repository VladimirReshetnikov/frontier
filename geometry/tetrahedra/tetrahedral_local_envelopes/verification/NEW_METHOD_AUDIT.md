# Analytic audit of the combined tilted-support bound

## Scope and conclusion

This independent source-level mathematical review covers the new analytic
argument at

    theta = 81809/50000 = 1.63618,
    beta = 5/2, E = 7/100,
    e = 68193/10^6, d = 312107/5,000,000,
    A = 818091/10^6, b = 28/25.

No gap was found in the reviewed argument. The exact dual and nine-cell
shifted-envelope checkers were also executed successfully. The result still
uses the supplied finite contact theorem; this audit does not replace a
review or replay of that inherited theorem.

## 1. Tilted support and global row estimates

At a maximizer of the tilted logarithmic objective, with off-diagonal
coordinates p_j, diagonal d_i and s=sum p_j, the tangent inequality is

    sum x_j/p_j - beta*x_i <= 3-beta*d_i.

Eliminating x_i by the constant coordinate sum yields an enclosing
tetrahedron whose volume implies the exact transformed product inequality

    (1+beta*s/3)^3 * product p_j >= product(1+beta*p_j).

Concavity of `log(p/(1+beta*p))` gives s>=3 and the two-sided coordinate
bounds from the rational endpoint tests. The endpoint function is increasing
up to its mean and decreasing thereafter, so both endpoint checks are
required and sufficient. They pass at

    ell=629373/10^6, upper=1496491/10^6.

Writing m=s/3, W=sum(p_j-m)^2 and J=product(p_j-m), the centered expansion
of the transformed product is correct. The bound J<=H*W/6, together with
the increasing lower coefficient of W, gives the stated global and local
variance bounds. The initial coefficient `W0=571801/100000` is valid.
Each local bootstrap is uniform up to its specified endpoint: it replaces
H by an outward square-root bound for `(2/3)*W*G`, recomputes a valid
coefficient and retains the smaller of all already proved coefficients.

## 2. Tilted AM-GM diagonal dual

Assuming a diagonal exceeds d forces its off-diagonal excess g=s-3 to
satisfy g<q=e-d. The locally bootstrapped variance bound therefore supplies
a product lower bound P>0 before the dual contradiction is applied.

For the actual original opposite contact, its three other coordinates w_j
are in [0,M], sum to L and satisfy the reciprocal tangent constraint

    sum w_j/p_j <= 3-beta*d_i,
    M=277/125=2.216.

The original one-contact corner bound gives the cap because
`M^2-3*theta=0.002116>0`. The rearrangement to `(M,L-M,0)` after sorting p
is justified by `M<L<2M`.

For the rational dual weights, the identity `a1*a2*P=c^3` is exact. Adding
one three-term and two two-term AM-GM inequalities and then using the
reciprocal tangent puts `(1+beta*mu)*d_i` on the left. This explains the
denominator in the code; dropping that factor would lose the tilt's effect.
The endpoint replacement of L by 3+e is valid because
`(1-a2)*mu<3-M`. Both square roots are rounded downward in the dual
lower bound, which weakens the estimate safely.

The executed certificate yields approximately

    d_i <= 0.06242112499137 < d=0.0624214.

The final exact margin is positive. This contradiction establishes the
common diagonal cap for all four tilted support points under the target
counterexample assumption.

## 3. Nine-cell direct shifted-product envelope

Let s=3+g and

    D(s)=(1+beta*s/3)^3-beta^3,
    P2=sum_{j<k}p_j*p_k,
    P3=product p_j.

The transformed product is exactly

    D(s)*P3 >= 1+beta*s+beta^2*P2.

The local variance coefficient W on a cell gives

    P2 = s^2/3-W_actual/2 >= s^2/3-W*g/2.

Crucially, `beta^2-d*D(s)>0` on all of [0,E]. Thus substituting this
**lower** bound into the exact expression for the shifted product is in
the correct direction:

    product(p_j-d)
      >= [1+beta*s+(beta^2-d*D(s))*P2]/D(s)+d^2*s-d^3.

The verifier constructs D(s) times the difference between this lower
bound and the desired envelope. The required envelope is A on [0,q]
and `A-b*(g-q)` on [q,E]. Every coefficient in the Bernstein basis is
nonnegative on each accepted rational cell. The power-to-Bernstein
conversion has the correct binomial factors. The recorded cells are
adjacent, begin at zero and end at E; the split at q is explicit.

The execution returned nine accepted cells, maximum adaptive depth six
and a smallest Bernstein coefficient approximately
`0.0001628790102430832`. All acceptance decisions use exact fractions.
This was a fresh execution and source-level review of the existing
checker, not a separate implementation of Bernstein arithmetic.

## 4. Two-factor coefficient and common-shift product

The actual rows have `g<=e=q+d` under the depth-authorization assumption
`L<=3+e`. On those rows the envelope implies the uniform bound

    product(p_j-d) >= B:=A-b*d = 0.748179032 >0.

Since every shifted factor is positive and less than `upper-d`, each
product of the other two shifted factors is at least

    c = B/(upper-d) = 93522379/179258700.

This step is correct and avoids the weaker square-of-minimum bound. The
qualification `g<=e` matters: the envelope is certified on the larger
interval `[0,E]`, but B is not claimed to be its minimum on that larger
interval.
For delta_i=d-d_i, the row excess satisfies g_i<=q+delta_i. Expanding
the gaps `G_ij=(X_ij-d)+delta_j` and dropping only nonnegative terms
therefore gives

    product_{j!=i} G_ij >= U_i=A-b*delta_i+c*sum_{j!=i}delta_j.

The original sufficient monotonicity test is already comfortably positive:

    3*c*B-b*(A+3*c*d)
      = 1085480317882157/7469112500000000 > 0.

Thus the product of all four U_i is minimized at delta=0 and is at
least A^4. Each directed gap occurs twice among the eight directed
triangle products, so AM-GM supplies a corner determinant at least 2A.
Finally,

    2*A-theta = 1/500000 >0.

The corner-simplex theorem contradicts the target volume assumption.
This proves the original-depth authorization `L>3+e`.

## 5. Reflected-hull transfer to the inherited finite theorem

Put `D0=8461/4096`, `theta0=327/200`, `kappa=D0/(2+e)` and take

    R=3535073/10^6, G=2116531/10^6.

The supplied reflected-hull theorem applies to
`C_lambda=conv(P,lambda*K+(1-lambda)*F)` with `lambda=D0/(L-1)<kappa`.
The clipped excursion formula and the shifted row-cap construction are
valid, as reviewed separately in `GEOMETRY_AUDIT.md`.

At these exact rational values the pair-transfer margin is

    theta0-[2/3+kappa*(theta-2/3)]
      = 146149/158837222400 >0.

The row margin is approximately 0.000148638. The corner-cube margin
using even the weakened threshold 27*theta0 is approximately 0.0328542.
The defect margin using the weakened unrounded finite budget is
approximately 0.000366746. The bounds `R^3>27*theta`,
`((G+3)/4)^2>theta` and G<R hold. Retaining the actual outward finite
thresholds only enlarges the last two margins.

The transfer therefore maps a hypothetical target counterexample into
the already excluded finite contact domain and violates both conclusions
of its finite alternative. This proves the claimed upper endpoint

    v_* <= (36450000/81809)^(1/3).

The lower endpoint 9/2 is unchanged and is independently attained by
parallelepipeds. This audit establishes no optimality or priority claim.
