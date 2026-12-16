# Independent mathematical and exact-arithmetic audit

## Reviewed components

The sharp centered-variance envelope, affine two-entry lower coefficient, and
four-row vertex amplification in `research/alternate_methods/PROOF_NOTES.md`
are mathematically valid for the positive rational parameters used in the final
certificate. The new quartic diagonal reduction is supplied separately in
`diagonal_proof.md`.

### Centered cubic and variance barrier

For three centered reals `h1+h2+h3=0`, put `W=sum(hj^2)` and `J=prod(hj)`.
The cubic having these three roots is `t^3-(W/2)t-J`. Its discriminant is
`prod_{i<j}(hi-hj)^2=W^3/2-27J^2>=0`, proving
`J<=W^(3/2)/(3sqrt(6))` (with the case `J<0` immediate).

The transformed-product expansion is exactly `B>=aW-DJ`, so
`phi(W)=aW-DW^(3/2)/(3sqrt(6))<=B`. Coordinate barriers and Popoviciu give
`0<=W<=363/400<1`. The coefficient `a` increases with `m>=1`, because
`2a'(m)=(1+beta*m)^2(1+4beta*m)-beta^3>0`; hence the rational check
`24*a_min^2>D_max^2` makes `phi` strictly increasing on `[0,1]`.

The proposed barrier `Wbar=U/V` is legitimate because `V>0` is checked
strictly on the full domain by `beta^2-d*D_max>0`, while polynomial
certificates give `0<=U<=V`, `Z=aU-BV>=0`, and
`54*V*Z^2-D^2*U^3>=0`. Consequently `phi(Wbar)>=B` with no reversal
or extraneous branch from squaring. This gives `W<=Wbar` and precisely
the asserted shifted-product envelope after retaining the full product/pair-sum
coupling. All relevant denominators are strictly positive.

### Affine pair coefficient

For `c=C-k*delta`, `R=A-b*delta`, `N=d*c+R`, and `Y=s*c-N`, the rational
candidate coordinate bound is `v=N/c=d+R/c`. The polynomial

`(c+beta*N)(2c+beta*Y)^2-(1+beta*s/3)^3*N*Y^2`

is the exact cleared-denominator form of the transformed coordinate barrier
`R_s(v)<=1`. Conditions `3N-sc>=0`, `Y>=0`, and `c>0` ensure
`s/3<=v<=s`. The endpoint `Y=0` causes no problem: then `v=s` and every
positive triple has `p_j<s`. When `Y>0`, monotonicity of the coordinate
barrier on `[s/3,s]` proves `p_j<=v`. Therefore
`(p_j-d)(p_k-d)>=R/(v-d)=c` follows from the positive shifted row product.

The proof requires `b>=0` when passing from the envelope at row excess
`g_i<=q+delta_i` to `R(delta_i)`. The delivered parameters obey this and
have `k>=0`, `A-bd>0`, and `C-kd>0`. The primary checker now verifies these
premises explicitly, together with `e<=E`.

### Vertex amplification

`U_i=A-b*delta_i+(C-k*delta_i)*sum_{j!=i}delta_j` is positive on the
whole specified box. With the other three coordinates fixed, every `U_i`
is affine in the remaining coordinate. Therefore `sum_i log(U_i)` is
concave in each coordinate separately. Consecutively moving a coordinate to
one of its two endpoints never increases the minimum. This proves that the
minimum occurs at a vertex; joint concavity is not being assumed.

For each of the 16 vertices the exact check is `16*prod(U_i)>theta^4`.
The product of the eight directed triangular cycle products is the square of
the product of all 12 positive directed gaps. Thus their sum is at least
`8*(prod_i U_i)^(1/4)`. One of the four paired cycle sums, i.e. one corner
determinant, exceeds `theta`. The factor 16 in the vertex check is correct.

## Independent exact checker

`sharp_independent.py` imports no primary implementation. It evaluates the
five envelope formulas and five pair formulas directly at rational arguments,
then reconstructs each Bernstein coefficient vector by exact rational linear
algebra. It also checks the formula identity at `n+1` distinct rational nodes,
where `n` is a separately derived upper bound for the formula degree. This is
an exact polynomial-identity certificate, not a numerical sampling argument.
When leading coefficients cancel, the identity check uses the larger proved
degree bound, so it does not trust the primary output's shorter degree.

The upper degree bounds used are 3,5,5,9,21 for the envelope and 1,1,2,2,8
for the affine-pair certificate. The actual squared-margin polynomial in the
current parameters has degree 19. The independent checker verifies the
recorded power representation too, without using it to derive the Bernstein
vectors. It checks contiguous closed interval coverage, matching parameters
across components, positivity conditions, and all 16 vertices from scratch.

## Completed old-base candidate

`theta=10227/6250=1.63632`, `beta=13/5`, `e=68491/1000000`,
`d=6238899/100000000`, `d0=1206837/20000000`, `A=204397/250000`,
`b=549/500`, `C=94/125`, and `k=6`.

- Global diagonal: 8 closed intervals, 40 strictly positive quartic coefficients.
- Special diagonal: 8 closed intervals, 40 strictly positive quartic coefficients.
- Sharp envelope: 2 closed intervals, 92 nonnegative coefficients.
- Affine pair coefficient: 6 closed intervals, 114 nonnegative coefficients.
- Amplification: all 16 vertices have strictly positive rational margins.

Independent results are in `final_global_diagonal_independent.json`,
`final_special_diagonal_independent.json`, and `final_sharp_independent.json`.
These checks establish only the new analytic component. The geometric cap
authorization, reflected-hull transfer, and complete finite contact theorem
remain separate premises and must be included in the final paper.
