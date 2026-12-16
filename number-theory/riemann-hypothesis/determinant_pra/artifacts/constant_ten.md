# The constant ten: a finite strengthening of the reference comparison

Repository snapshot: `VladimirReshetnikov/RH`, commit
`161683ec208cf08df64e35d3e159e0d74dd7407f`.

## What is actually stated

`grh/Lean/grh/src/New/Reduction/MainInequality.lean`, lines 85--86, states

\[
 m\,\operatorname{rem}\le 11L,\qquad L=f\,a(\log b)^4.
\]

The intermediate inequality in lines 136--138 is
`n * (m * rem) <= targetDim * (10 * loss)`.  The passage to eleven is a
rank-loss payment, using `10 * targetDim <= 11 * n` in lines 140--146.
Consequently the reference theorem as stated does not directly give the
constant-ten inequality of `TerminalScalarReduction.terminal_of_scalar`.

Likewise `TerminalScalarReduction.scalar_of_terminal` explicitly gives
eleven, not ten.  The common-determinant schema is a sufficient interface
for ten, not a demonstrated equivalence with ten.

## A concrete countermodel to a generic ten implication

Take natural row terms

```
selectedCutoff = 1, level = 5, r = 10, dim = 11,
H = gp = gm = vp = eu = 0,
U = 10, W = 0, T = 110, vm = 1000, el = 10.
```

The original rank, rounding reserve, upper row and lower row are all
equalities:

\[
10\cdot11=11\cdot10,\quad
10\cdot10=10\cdot10,\quad
10\cdot110=1000+10\cdot10,\quad
1000=9\cdot11\cdot10+10.
\]

But `T > W + 10*U`. This is a countermodel to an inference about arbitrary
row terms; it is not a counterexample to the concrete prime-remainder
inequality.

## Where one full unit of loss can be recovered

Keep the notation of `New.Data.integral_forms_long` in
`New/Determinant/Twist/LongForms.lean`, lines 128--179.  Write

* `v = D.targetDim`, `r = n`, `r' = n'`, `H = D.mainAmount`;
* `L = D.f * D.a * D.logB^4`, `b = D.b`;
* `c` for its covolume bound, `delta` for its index bound, and `g` for its
  gain lower bound.

The proof already establishes

\[
0\le c+2\delta-2rg
      +r'(2x_1^2b^2+b)+v(b+L-H),
\]

and

\[
r'(2x_1^2b^2+b)\le vb.
\]

These are precisely the local facts called `h_nonneg` and `h_completion`.
Adding them yields the sharper, unadvertised conclusion

\[
\boxed{v(H-L-2b)+2rg\le c+2\delta.}
\]

The existing code replaces each of the two occurrences of `b` by `L`,
giving `v(H-3L)+2rg <= c+2*delta`.  Instead the stronger scale allowance

\[
\boxed{2b\le L}
\]

gives

\[
\boxed{v(H-2L)+2rg\le c+2\delta.}
\]

This scale allowance follows, for example, from
`b >= 0`, `f >= 1`, `x >= 2`, `logB >= 1`, and `a=x*b`:
`f*x*logB^4 >= 2`, hence `2*b <= f*a*logB^4`.  The admissible reference
scales are much stronger. This observation adds no new theorem about
Selmer groups, theta lifts, second moments, or periods. A Lean adaptation
would replace the final bound in `integral_forms_long` by
`2*D.b <= D.f*D.a*D.logB^4` (which should be supplied explicitly or via
the existing scale machinery). No reference Lean build is claimed here.

## Exact finite statement, with rounding

Let all quantities below be natural-number codes with one common positive
denominator. Put `E=eu+el`. Suppose

\[
1\le r\le v,\quad 10v\le11r,\quad 10E\le rU,
\]

and the two rows are

\[
v_p+rT+2rg_-\le v_m+rH+rW+rU+2rg_++e_u,
\]

\[
vH+2rg_++v_m\le v_p+8vU+2rg_-+e_l.
\]

Then

\[
\boxed{T\le W+10U.}
\]

The two rows sum to

\[
rT+vH\le rW+rH+rU+8vU+E.
\]

For `A=rH+rU+8vU+E` and `B=vH+10rU`, the exact polynomial certificate is

\[
10(B-A)=
10(H+U)(v-r)+9U(11r-10v)+(rU-10E).
\]

Every term on the right is nonnegative by the three stated guards. Hence
`A <= B`, so additive and positive multiplicative cancellation give the
claim. This is entirely finite arithmetic and is compatible with the
existing signed-volume encoding.

An equivalent proof uses `rH+rU <= vH+vU` to get
`rT <= rW+9vU+E`, followed by
`10*(9vU+E) <= 100rU`.

## How the strengthened lower row is paid

The refined long-form loss is `2vU`. The translate count pays an index of
at most `3vU`, whose doubled contribution is `6vU`. Their sum is `8vU`.
Thus the new row needs the same hard determinant and index certificates,
plus the stronger level allowance `2*levelNumerator <= U` in the PRA
`heightBudget` formulation. Merely reusing the existing lower row with
coefficient nine does not justify ten.

At the exact real-valued reference level, with no rounding,
`r*m*rem <= 9vL`, so `m*rem <= 99L/10 <= 10L`.
The tenth remaining part of a loss unit pays a rounding allowance
`E <= rU/10` in the natural-code version.

## A shorter exact-reference variant: retain the main-height term

There is another route to ten in the unrounded reference proof which
does not change the exported long-form bound. Keep
`integral_forms_long` with its original coefficient three. The upper
bound and index charge then give, before the codimension term is
discarded,

\[
r(m\,\operatorname{rem})+(v-r)H\le rL+9vL.
\]

If `H>=9L`, then

\[
rL+9vL-(v-r)H\le rL+9vL-9(v-r)L=10rL.
\]

The rank is positive, so `m*rem<=10L`. This comparison does not need the
ten-elevenths rank estimate once the long-form hypotheses have already
been supplied. It still needs the original rank fraction upstream to
pay for completing the family in `integral_forms_long`.

The source already gives

\[
H\ge x^4fa
\]

in `New/Reduction/PrimeSums.lean:289--292`, lemma
`New.Data.le_mainAmount`. Thus the additional numerical guard

\[
9(\log b)^4\le x^4
\]

implies `9L<=H`. This is elementary under the admissible reference scale
conditions (`(log b)^100<=x` and the stated very large lower scale).
The exact guard should be retained in a Lean adaptation instead of
being assumed from the name `mainAmount`.

At the pure natural-row level, with the original lower-nine row and
`eu=el=0`, `r<=v` and `9U<=H` suffice for scalar ten. Its polynomial
certificate is

\[
\bigl(vH+10rU\bigr)-\bigl(rH+rU+9vU\bigr)
 =(v-r)(H-9U).
\]

This route must not be silently applied to the rounded PRA statement.
For `E=eu+el>0`, the residual term is `E`. If `r=v`, even an arbitrarily
large value of `H` cannot absorb it, because the codimension multiplier
is zero. The lower-eight route proved above preserves an explicit
rounding margin and remains the main proposed PRA repair. Both variants
are conditional on the same actual-column identification; neither
allows an arbitrary term `height` to be treated as the source main
amount without a derivation.

## Status

The polynomial identities and the row countermodel are checked by the
included standard-library Python script. The mathematical argument above
is a proof of the finite comparison lemma and a source-level tightening
of the reference's final comparison. It is not a PRA proof of the
unconditional prime inequality. The outstanding work is to construct the
finite short, spread, index and height inputs at the selected parameters.
