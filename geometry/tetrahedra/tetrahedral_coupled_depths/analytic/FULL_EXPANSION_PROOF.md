# Full gap expansion and the two-box certificate

These notes apply to the exact parameters in `parameters.json`. The finite
contact theorem, geometry of the actual contacts, and rational duals are
separate inputs checked by the accompanying dual/transfer replay.

## Data obtained before amplification

Write `q=e-d` and `delta_i=d-d_i`. The uniform dual gives
`0 <= delta_i <= d`. The depth dichotomy gives one of the following boxes:

1. If all original supporting depths are at most `a`, then every actual
   contact coordinate is at most `1+a`, and all four low-cap duals apply:
   `delta_i in [d-dL,d]` for every `i`.
2. If some original supporting depth is at least `a`, relabel it as the
   largest depth, with index zero. Its actual contact has every off-diagonal
   shifted coordinate at least `a+1-theta`, by the one-excursion inequality,
   and at most the specified special cap. The special dual gives
   `delta_0 in [d-dS,d]`; the remaining deficits lie in `[0,d]`.

This is a union of two rectangular boxes. No optimization over a simplex of
fixed total deficit, or joint concavity assumption, is needed.

For each tilted row let `p_ij` be its off-diagonal coordinates. The exact
sharp envelope and pair certificate give

    product_{j != i}(p_ij-d) >= A-b*delta_i,
    (p_ij-d)(p_ik-d) >= C-k*delta_i,
    p_ij-d > ell-d > 0.

The final inequality follows from the single global coordinate barrier at
`E=7/100`, here `ell=5/8` and `u=1503/1000`. The row excess obeys
`g_i <= q+delta_i`, which is the link from the row envelope to its deficit.
The functions `A-b*delta` and `C-k*delta` are positive for `0<=delta<=d`.

## Lemma: retain every term of the row expansion

The directed gap is

    G_ij = p_ij-d+delta_j > 0.

Put

    U_i = A-b*delta_i
        + (C-k*delta_i) * sum_{j != i} delta_j
        + (ell-d) * sum_{j<k, j,k != i} delta_j*delta_k
        + product_{j != i} delta_j.

Then `product_{j != i} G_ij >= U_i`.

Proof: expand the product of the three factors `p_ij-d+delta_j`. Bound its
constant term by the row-product certificate, its three coefficients of a
single deficit by the pair-product certificate, its three coefficients of
two deficits by `ell-d`, and retain its cubic term exactly. All deficit
monomials are nonnegative, so every substitution has the required direction.
This proves the displayed inequality. Every `U_i` is strictly positive since
its constant lower bound is positive and all remaining terms are nonnegative.

## Lemma: thirty-two vertices suffice

Each `U_i` is affine in each individual deficit when the other three are
held fixed. This includes the term `(C-k*delta_i)*sum_{j != i}delta_j`:
there is no squared individual variable. Therefore, along any coordinate
line, `log(product_i U_i) = sum_i log U_i` is concave. A concave function on
an interval is bounded below by the smaller of its two endpoint values.
Applying this observation successively to all four coordinates shows that
the minimum of `product_i U_i` on either of the two boxes occurs at a vertex.
There are sixteen vertices in each box. Only separate concavity is used.

The exact standard-library replay verifies `16*product_i U_i > theta^4`
at all thirty-two vertices. The smallest margins in the two boxes are,
respectively, greater than `1648/10^6` and `2624/10^6`. These rational display
bounds are weaker than the exact computed fractions. Hence, throughout the
union of the two boxes,

    product_{i != j} G_ij >= product_i U_i > theta^4/16.

There are eight oriented triangle products on four indices. Each directed
gap occurs twice across them. Their product is therefore the square of the
product of the twelve directed gaps. AM-GM gives a sum greater than
`8*(theta^4/16)^(1/4)=4*theta`. Each of the four admissible corner determinants
is a pair of these oriented products, so at least one corner determinant
is greater than `theta`. The normalized corner-simplex inequality contradicts
`r^3<27*theta`.

Thus the assumption `L<=3+e` is impossible in a hypothetical counterexample,
and the required strict original-depth bound is `D_original>2+e`.

## Independent check and provenance

`sharp_polynomials.py` and `sharp_interpolation.py` are unchanged copies of,
respectively, `certify_sharp_envelope.py` and `sharp_independent.py` in the
supplied sharp-supports report. The former constructs rational polynomials
and their Bernstein coefficients. The latter reconstructs the coefficients
from direct rational formula evaluations at interpolation nodes and checks
all degree bounds, interval coverage, and signs.

`verify_boxes.py` is the new full-expansion checker. `audit_boxes.py` imports
no primary polynomial or box checker; it independently checks both box
domains, all parameter identities, all thirty-two fully expanded vertex
expressions, and their strict margins, in addition to the independently
reconstructed polynomial certificates.

The sharp envelope uses two intervals and 92 nonnegative coefficient
comparisons. The affine pair certificate uses three intervals and 57
nonnegative coefficient comparisons. All arithmetic used for acceptance is
Python `Fraction`; displayed decimal gains are explanatory only.

## Review of the new contact lower cap

At an actual contact with maximal original depth `alpha_0`, the excursion
bound gives `z_0+z_j >= 1-theta`. Since `z_0=-alpha_0`, its shifted coordinate
is `x_j=alpha_j+z_j >= alpha_0+alpha_j+1-theta`. In the large-depth branch this
is at least `a+1-theta`. Thus the constant lower cap used in the special dual
is valid over the full varying range of the actual total depth.

For a sorted tilted row `p_1>=p_2>=p_3`, the reciprocal functional of an
actual contact with common upper cap `M`, lower cap `l`, and sum `L` is
minimized by `(M,L-M-l,l)`, provided `M+2l<=L<=2M+l`. The supplied constants
satisfy these inequalities at both endpoints `L=3` and `L=3+e`. Replacing
`L` by `L*=3+e` adds exactly `(L*-L)/p_2`, bounded by `(L*-L)/ell`.
This is precisely the fixed-weight tangent slack used in the rational dual.
No equality of the tilted maximizer and the actual contact is assumed.
