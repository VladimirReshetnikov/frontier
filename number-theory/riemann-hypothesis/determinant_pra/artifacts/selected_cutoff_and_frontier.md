# What the selected cutoff removes, and what it does not

Snapshot: `161683ec208cf08df64e35d3e159e0d74dd7407f`.

## 1. A finite sequence replaces universal spreading

The reference `New.IsSpread` is defined in
`New/Spanning/SecondMoment/FewTranslates.lean:41` by

\[
\forall F\le W\ \exists g:\quad
\dim(B_g^{-1}F)\le
\left(\frac{1+\dim F/\dim W}{2}+\eta\right)\dim V.
\]

For `New.Data.enough_forms`, its source restriction uses
`eta=3/(32*K)` with `K=2*x1^2*b+1`; see
`New/Reduction/ShortAndEnough.lean:312--352`.
The proof downstream never consumes the universal statement at an
arbitrary external subspace. It repeatedly consumes it at the subspace
spanned by already selected images.

Consequently the following **finite certificate statement** suffices for
the selection part. All its variables are natural numbers, and all
sequences have a specified finite length. Let `v>=1`, `s>=1`, `K>=2`,
and let a finite family of exact coded matrices `B_g` have `v` rows and
`s` columns. A certificate supplies a length `ell`, translate indices
`g_0,...,g_(ell-1)`, and ranks `r_0,...,r_ell` and
`q_0,...,q_(ell-1)` satisfying

\[
r_0=0,\qquad 0\le r_j\le v,
\]

\[
r_j=\operatorname{rank}[B_{g_0}\mid\cdots\mid B_{g_{j-1}}],
\]

and, for every `j<ell` at which `K*(v-r_j)>v`,

\[
\boxed{r_{j+1}+q_j=r_j+s,}
\]

\[
\boxed{32Kvq_j\le \bigl(16K(v+r_j)+3v\bigr)s.}
\]

At a stage already satisfying `K*(v-r_j)<=v`, the procedure stops or
repeats the current span. These assertions are finite rank and natural
arithmetic formulas. The displayed `q_j` can be removed using the first
equality; the resulting all-addition inequality is

\[
32Kv(r_j+s)\le32Kvr_{j+1}
  +\bigl(16K(v+r_j)+3v\bigr)s.
\]

The exact matrix-rank predicates are bounded determinant/minor predicates
over a supplied finite field-of-coefficients code. The source of those
matrices is still an obligation. In particular, rational numerical
approximations alone cannot decide exact zero minors.

Write `c_j=v-r_j`. While `c_j>v/K`, the two displayed assertions give

\[
r_{j+1}-r_j\ge\frac{s c_j}{2v}-\frac{3s}{32K}
 >\frac{13s c_j}{32v}\ge\frac{2s c_j}{5v}.
\]

Thus the missing dimension contracts by at least the reference rate
`rate=2*s/(5*v)`. The reference proof uses

\[
\ell=\left\lceil\frac{\log K}{\mathrm{rate}}\right\rceil,
\quad
\ell s\le\frac52(1+\log K)v,
\]

and the scale inequality `log K <= (6/5)logB-1` then gives
`ell*s <= 3*v*logB`. The existing PRA spread/decay modules already
implement the arithmetic stopping and payment portion, according to
their hypotheses; the additional input is the actual rank sequence and
its spread inequalities.

This is a genuine weakening of the source theorem: only finitely many
explicitly generated subspaces and translates are requested. It is not
yet a proof that the particular Poincare maps possess the finite
certificate.

## 2. The selected parameters avoid the whole eventual theorem

`New/Reduction/OneSidedBound.lean:55` constructs data uniformly for every
`W` in a real power window, with fixed place ratio. Its eventual results
then run through a signed far-window argument and a zero-free criterion.
For the determinant task one can discard this generality and request only
the data/certificates for the one selected natural far cutoff in the PRA
formula. This removes the need to re-prove, as part of this branch:

* an eventual statement at every sufficiently large real argument;
* an arbitrary real epsilon parameter and all intermediate real `W`;
* the real-to-integer floor estimate when the natural selected cutoff is
  used from the start;
* the full nonvanishing/functional-equation conclusion of the reference;
* a theorem `IsSpread` over every complex subspace;
* a family of twists at all possible places, **provided** a bounded list
  of places sufficient for the determinant certificate is first proved.

The remaining theorem must still be uniform in the natural input
parameters of the PRA sentence. Checking any one numeral instance, even
an enormous one, does not produce that uniform derivation.

The reference theorem uses `q0=18480*q`. For the RH specialization the
finite tables and auxiliary arithmetic must still implement the full
level `18480`; they cannot simply be replaced by the trivial character
at modulus one. The far `R_1` term is a separate signed term, not a
replacement for the left modulus.

## 3. Gain support is already finite

`ShortAndEnough.eventually_gainBudget_le` has an apparently eventual
conclusion, but its proof explicitly uses

\[
\mathcal P=\{p<x_1:p\text{ prime and nonsplit}\}\cup\{N_{\rm level}\}.
\]

The exponents vanish at every other prime. A valid explicit stabilization
bound is

\[
M_0=1+\max(\lceil x_1\rceil,N_{\rm level}).
\]

For every `M>=M0` the relevant finite prime sum equals the sum on
`mathcal P`. The rounding loss is bounded by `b` using the explicit
estimate `ceil(x1)*x1+log N_level <= b`. Thus this particular use of
`eventually` is not an essential non-effective node.

For integer `a>=1`, elementary logarithms have a particularly simple
primitive-recursive rational interval. Set `h=2^p` and `M=(a-1)h` and use

\[
L_p(a)=\sum_{j=1}^{M}\frac1{h+j},\qquad
U_p(a)=\sum_{j=0}^{M-1}\frac1{h+j}.
\]

Then monotonicity of `1/t` gives

\[
L_p(a)\le\log a\le U_p(a),\qquad
U_p(a)-L_p(a)=\frac{1-1/a}{h}\le2^{-p}.
\]

The number of terms and all arithmetic operations are primitive
recursive. This supplies a rate for these elementary logarithms; it
does not supply a rate for an automorphic integral or infinite amplitude
series.

## 4. The determinant product-formula support is a different issue

`New/Reduction/Lattices/Heights.lean:41` defines `HeightLe` using an
arbitrary nonzero complex multiplier `H`, real local losses `e_l`, all
automorphisms of the complex numbers, all isomorphisms from the complex
numbers to algebraic closures of p-adic fields, and an eventual sum
bound. In `HeightLe.nonneg_of_one` (lines 180--211), the proof first
derives that `H` is algebraic from uniform p-adic bounds under all such
isomorphisms. It then forms

\[
q=N_{\mathbb Q(H)/\mathbb Q}(H),\quad
M=N_0+|\operatorname{num}(q)|+\operatorname{den}(q)+1
\]

and applies a finite rational product formula. The final product formula
is finitary, but the supplied interface has no bound for the degree of
`H`, the numerator/denominator of its norm, or the stabilization index
`N0` in terms of the selected inputs.

In particular the far cutoff `x1` bounds the gain primes. It does not
bound the prime factors of this unrelated multiplier norm. Limiting all
local work to `p<=x1` would omit a premise of the actual product-formula
argument.

There is a precise information-loss obstruction: **a numerical height
bound cannot by itself bound the algebraic degree.** Primitive roots of
unity have all archimedean conjugates of absolute value one, are units
at every finite place, and have height zero; their degrees are unbounded.
Therefore no degree bound follows from the numerical height constants
alone. A bound may still follow from the structural construction of the
specific multiplier. That construction must be retained before passing
to the abstract `HeightLe` proposition.

A sufficient finite replacement is a coefficient packet with:

1. a natural code for the number field containing every required
   multiplier and determinant;
2. exact nonzero coordinates for them in that field;
3. a primitive-recursive degree/height bound, or an explicitly supplied
   finite field presentation and complete factorization certificates;
4. a complete list of conjugate and local norm bounds for the resulting
   finite support;
5. rational interval budgets for the logarithms with a stated rounding
   reserve.

Each verification is a formula about natural-number codes. A uniform
PRA derivation additionally needs a construction of such packets with
provable bounds at the selected parameters. The reference does not
provide that construction at this interface. This is a concrete
obstruction to a mechanical translation, not a proof of unprovability
of the scalar inequality in PRA.

A fixed coefficient-field packet alone does not justify dropping the
remaining ratios of the family `theta : PrimePadicIso -> MFoldTwist`.
Those ratios depend on the independently chosen twist at each place.
One must either prove the omitted-prime and tail estimates for that
family, or replace the global `HeightLe` argument by a different finite
product-formula certificate for the one fixed scalar, using local
twists only at the explicitly covered primes. A mere field-degree or
denominator bound for one scalar is not automatically a support theorem
for every family-dependent local term.

## 5. Priorities for an honest finite port

The shortest defensible route visible in this slice is to work backward
from the finite terminal rows and preserve structural coefficient data:

1. Use the strengthened lower-eight arithmetic comparison from
   `constant_ten.md` and the stronger guard `2*levelNumerator<=U`.
2. Produce only the bounded greedy rank sequence actually consumed by
   the selection module. Exact finite matrix/rank certificates are the
   first new mathematical input.
3. Produce a finite short-column packet and the finite local carrying
   matrices for the same selected columns. The same family must be used
   throughout; independent existence assertions cannot be silently
   combined.
4. Replace `HeightLe` by a product-formula certificate carrying an
   explicit algebraic field, norm support, and all required local
   denominator bounds. Use only the finite list of twists needed by
   that packet.
5. Prove the exact natural numerator readback to `leftAmount`,
   `rightAmount`, and `lossUnit` at the selected configuration.

Steps 2--4 remain hard production lemmas. The completed arithmetic
reductions do not construct their witnesses. The source gives no
established basis for claiming this route is globally shortest, only
that it avoids porting stronger uniform statements which the selected
PRA consumer does not use.
