# Independent review of the refined transfer

Reviewed from the geometric statements in the cubic-amplification attachment,
the new finite-agent scalar checker, and fresh algebra. This is a mathematical
review, not a second complete native traversal.

## 1. Mixed support budget for an individual excursion

Let the original body be in minimum-enclosing position `P subset K subset -3P`,
with `m(K)=27|P|`, `L=1+D=V(K,P,P)/|P|`, `r=|K|/|P|`.
Let `b=-min_K(z_i+z_j)>0` and choose `q` attaining it. The existing pair-grouping
lemma applies to `Q=conv(P,q)`. Its grouped area vectors are `w_h`, with relative
matrix determinant `1+b`. Mix this grouped positive surface-area measure with
`S(P,P)` using weights `t,1-t`, for any `0<t<=1`.

The new grouped vectors are `(1-t)u_h+t w_h`. Their coefficient matrix is
`I+t(M-I)`, whose nontrivial two-by-two block has determinant `1+t b`; it fixes
the all-ones vector, so its quotient determinant is the same. The support
budget is at most

`3[(1-t)V(K,P,P)+t V(K,Q,Q)] <= 3|P|[(1-t)L+t r]`.

The four-normal volume formula and `m(K)=27|P|` therefore give

`27(1+t b) <= [(1-t)L+t r]^3`.

All measure weights are nonnegative and `Q subset K`; this step uses no
unjustified negative surface-area weights. It also applies to `b=0` by taking
`Q=P`, or by observing that `L>=3` makes its right-hand bound nonnegative.

## 2. Coupling to the actual depth: essential monotonicity check

A lower bound `D>Gamma` does NOT by itself authorize replacing `L` by
`1+Gamma` in the uncontracted excursion bound. The following coupling fixes
that issue.

Let `R>r`, `D0<Gamma`, `lambda=D0/D`, and `h=(1-lambda)/3`. The reflected
excursion is `b#=(lambda b-h)_+`. Write

`k=1-t`, `c=1-t+tR`, `H(D)=c+kD`,

`B(D)=(H(D)^3/27-1)/t`,

`F(D)=D0*(B(D)+1/3)/D-1/3`.

Then `b#<=max(0,F(D))`. The sign of `F'(D)` is the sign of

`N(D)=(2kD-c)(c+kD)^2+27-9t`.

Direct differentiation yields `N'(D)=6 k^2 D(c+kD)>=0`.
Since `D<=r-1<R-1`, it suffices to check

`N(R-1)=[3(1-t)(R-1)-R]R^2+27-9t < 0`.

It follows that `F(D)<F(Gamma)` for every actual counterexample depth
`D>Gamma`. Thus the valid endpoint expression is

`max(0, (D0/Gamma)*B(Gamma) - (1-D0/Gamma)/3)`.

This derivative calculation was reconstructed independently of the parent
and finite-agent code. It avoids the more conservative two-range split at
`D=2.07` in the finite-agent draft checker.

## 3. Direct transfer into the five closed cap rectangles

Let the closed cover be

- `(a,c)` and `(c,a)`,
- `(b,d)` and `(d,b)`,
- `(e,e)`,

with `0<c<d<=e<b<a`. It is enough to prove the individual cap `b#<=a` and
exclude both ordered holes `(e,d)` and `(b,c)`, allowing interchange of the
two complementary excursions.

Indeed, order the two transformed excursions as `x>=y`. If `x<=e`, the
central square covers them. If `e<x<=b`, then exclusion of the first hole
forces `y<=d`, placing them in the middle rectangle. If `b<x<=a`, exclusion
of the second hole forces `y<=c`, placing them in the outer rectangle.
Shared endpoints cause no omission.

Let `kappa=D0/Gamma`, `h_kappa=(1-kappa)/3`. For a positive hole threshold
`X`, any `b#>X` implies

`b > (X+(1-lambda)/3)/lambda >= (X+h_kappa)/kappa`,

because `lambda<kappa` and `(X+1/3)/lambda-1/3` decreases with lambda.
Consequently, for each hole `(X,Y)`, it suffices to exhibit a rational
`0<t<1` for which

`[1+t(X+h_kappa)/kappa]*[1+(1-t)(Y+h_kappa)/kappa] >= theta`.

Both original excursions would then make the product strictly greater than
`theta`, contradicting the original complementary-excursion theorem under
`r^3<27theta`. The all-weights original bound is available, so choosing a
rational optimizing weight is legitimate. No common transformed all-weights
bound at `theta0` is required; the finite theorem requires only membership
in its five-rectangle cover.

## 4. Stronger row-cap transfer

For an original contact with depth `alpha`, let its selected off-diagonal
barycentric coordinate be `n`. Existing elementary corners give

`n<=min(1,theta/(1+alpha))`, `(1+alpha)^2<=3theta`.

The reflected contact has `a=lambda alpha`,
`N=lambda n+(1-lambda)/3`. Its trivial cap `N<=1` is immediate. For the
other cap, maximize

`f(alpha)=(1+lambda alpha)*[lambda min(1,theta/(1+alpha))+(1-lambda)/3]`.

For `alpha<=theta-1`, this increases with alpha. Above that breakpoint,

`f'(alpha)=lambda(1-lambda)*[1/3-theta/(1+alpha)^2] <= 0`,

using the original depth cap. Thus

`(1+a)N <= (1+lambda(theta-1))*(1+2lambda)/3`

and the right side is increasing in lambda. The exact scalar condition

`(1+kappa(theta-1))*(1+2kappa)/3 <= theta0`

therefore establishes the required finite row cap. Summing the three row
caps then gives `(1+a)^2<=3theta0`. This proof retains the original depth
before multiplying by the contraction factor; it is stronger than the
older condition `theta(1+2kappa)/3<=theta0`.

## 5. Other transfer components

The reflected corner budget and defect budget from the attached report
remain valid. In particular, the new axis and hole arguments change only
how the contacts enter the already certified finite domain. They do not
change the finite theorem's algebraic alternative, its corner determinant,
its pair-defect sum, or the containment `C_lambda subset B_lambda subset K`.

The final manuscript must state whether it relies on supplied or newly
completed native finite records. A pending or selected-root computation
cannot be described as a complete new finite theorem.
