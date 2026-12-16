# Independent proof review: polynomial torsion endpoint

Reviewer: analytic_direction subagent. Source reviewed at ProveIt commit
`ef7dd0cf7be1ded73d26ec52e8b00e030a50c792`, especially
`Article/sections/tors.tex`, root model and positive-tolerance subsection.

## Finding

The proposed weighted-greedy selection and modified product potential prove the
missing upper bound `H_n(B, delta) = O(B^n)` for each fixed positive tolerance.
Together with the source's late-block construction this gives `Theta(B^n)`.
The proof has no RH/GRH input. Its source dependence is finite root reduction,
the elementary cyclotomic distance formula, and the already proved lower-bound
construction. The finite upper-bound argument is independently checkable below.

## Weighted greedy lemma, with all normalizations

Let `e_h=(p-1)p^(h-1)`, `r_h=1/e_h`. On shell `h` member `i` has at most `e_h`
root marks, counted with multiplicity. Set `w_i=m_i/e_h`, let `S_i>=0` be the
previous-shell saving, put `D_i=S_i+delta`, `A=sum_i w_i/D_i`, and
`Dmax=max_i D_i`.

Give every occurrence of a root mark of member `i` weight `1/D_i`. The total
mark weight is `e_h A`. The unit residue tree has `p-1` first branches and then
`p` children per node. At every step choose a child of least total weight.
The chosen residue class modulo `p^j` has weight at most `e_h A/e_j` for every
`1<=j<=h`.

If `A<1/Dmax`, the final leaf is unmarked: its weight is at most `A`, whereas
any marked leaf has weight at least `1/Dmax`. This remains true with repeated
marks and with members sharing a root. For the resulting unmarked residue `a`,
write `N_ij(a)` for the number of roots of member `i` congruent to `a mod p^j`.
Then exactly

    E_i(a) = r_h sum_{j=1}^{h-1} e_j N_ij(a).

Indeed, for a root residue `b != a`, the excess is
`r_h (p^ell-1)` where `ell=v_p(a-b)<h`, and
`p^ell-1=sum_{j=1}^ell e_j`. Hence

    sum_i E_i(a)/D_i <= (h-1) A.

When `A<1/max(h-1,Dmax)`, both the no-mark condition and a strict total ratio
bound hold. Each `E_i<D_i`, and

    (E_i-S_i)_+ <= delta E_i/(S_i+delta).

Therefore the total packet loss is strictly less than `delta`. Contraposition
proves that a blocked shell necessarily satisfies

    A >= 1/max(h-1,Dmax).

At `h=1` the excess sum is empty, and the same argument works: a leaf is either
marked or has zero excess. No division by `h-1` is used in this case.

## Improved potential calculation (final reviewed version)

Write `W_i=W_i(h-1)`, `w_i=w_i,h`, with `0<=w_i<=1`. Put

    alpha=(p-1)/p, c=1/(p-1), a=p/(p-1)=1/alpha=c+1.

The source root accounting gives the TWO simultaneous lower bounds

    S_i(h)>=alpha W_i,       S_i(h)>=W_i-c,

and also `S_i(h)<=W_i`. The first follows from `p^(k-h)<=1/p` for all
`k<h`. The second uses `w_i,k<=1` and the geometric sum `sum_{j>=1}p^-j=c`.
Define `M(W)=max(alpha W,W-c)` and

    f_delta(W)=(1+alpha W/delta)^(1/alpha),                  0<=W<=a;
    f_delta(W)=C_delta (W+delta-c),                         W>=a;
    C_delta=(delta+1)^c/delta^a.

Both branches agree at `a`, with value `((delta+1)/delta)^a`; their first
derivatives agree there at `C_delta`. The function is convex and increasing:
its second derivative is positive below `a`, zero above. Moreover,

    f_delta'(W)/f_delta(W)=1/(delta+M(W)).

This identity also shows that `log f_delta` is concave, because `M` is
increasing. The tangent at zero gives `f_delta(W)>=1+W/delta`.

**Key step:** use the tangent inequality for `f`, not an integral of `log f`.
An integral of the latter would not preserve the helpful denominator bound.
Convexity gives

    f_delta(W_i+w_i)/f_delta(W_i)
        >=1+w_i f_delta'(W_i)/f_delta(W_i)
        =1+w_i/(delta+M(W_i))
        >=1+w_i/(delta+S_i(h)).

Set `P_h=prod_i f_delta(W_i(h))`. Then expansion of this product gives

    P_h/P_(h-1)>=prod_i(1+w_i/(S_i+delta))>=1+A.

This is stronger for the intended induction than the original exponential
constant argument, and uses no transcendental comparison beyond the explicit
positive real powers in the potential.

## Linear lower bound for the product

Let `K=max(h0-1,delta+1)`. Induct on blocked shells to obtain `P_h>=h/K`.
The initial value `P_(h0-1)=1` is at least `(h0-1)/K`.

* If `h<=delta+1`, simply use `P_h>=1>=h/K`.
* Otherwise, if `Dmax<=h-1`, the greedy lemma gives `A>=1/(h-1)`, so
  `P_h/P_(h-1)>=1+1/(h-1)=h/(h-1)`.
* In the remaining case `Dmax>h-1`, some member has `W_i+delta>h-1`, using
  `S_i<=W_i`. Thus

      P_h>=P_(h-1)>=f_delta(W_i)>=1+W_i/delta
          >(h-1)/delta>=h/(delta+1)>=h/K.

  The penultimate inequality is exactly `h>=delta+1`, already ensured in
  this case. There is no division by `h-1` at `h=1`, since that shell falls
  in the first case. All starting-index and small-shell cases are covered.

Finally, concavity of `log f_delta`, monotonicity, and `sum_i W_i(H)<=B` give

    P_H<=f_delta(B/n)^n.

Consequently every blocker through shell `H` obeys the explicit bound

    H<=K f_delta(B/n)^n.

For the endpoint `H_n`, the safe bound is `floor(K f_delta(B/n)^n)+1`.
This is automatically at least `h0`: `K>=h0-1`, and equality at the floor
still yields `h0`. At zero budget the bound is valid though not necessarily
sharp.

For `B>=na`, the right side is

    K C_delta^n (B/n+delta-c)^n,

hence of order `B^n` with fully explicit constants. At `p=2`, `delta=1`,
`h0=1`, one has `K=2`, `a=2`, `C_delta=2`, and `f_delta(W)=2W` for `W>=2`.
Thus every blocker with `B>=2n` satisfies `H<=2(2B/n)^n`.

## Unequal tolerances and budgets

For `delta_i>0`, call a shell blocked when
`sum_i (v(g_i(z))-t_i)_+/delta_i >1` everywhere. Replace `D_i` by
`S_i+delta_i` and each factor by `f_(delta_i)`. The scalar loss inequality is

    (E_i-S_i)_+/delta_i<=E_i/(S_i+delta_i).

All previous steps survive. Let `delta_max=max_i delta_i` and
`K=max(h0-1,1+delta_max)`. A shell `h<=1+delta_max` has `P_h>=1>=h/K`.
In the irregular case, choose the member witnessing `Dmax>h-1` and use

    P_(h-1)>=1+W_i/delta_i>(h-1)/delta_i
           >=(h-1)/delta_max>=h/(1+delta_max).

With individual root budgets `B_i`, any blocker through `H` therefore obeys

    H<=K prod_i f_(delta_i)(B_i).

This yields one torsion point satisfying the normalized total-loss bound,
which in particular satisfies every separate tolerance. Inverting the bound
requires an integer strictly greater than its right side.

## Immediate sharpened large-tolerance plateau

Let `Hstar=h0+floor(B)` and `U_h=h-1-c+r_h`. Then

    H_n(B,delta)=Hstar whenever delta>=U_(Hstar).

The lower bound is one polynomial containing every root on the first
`floor(B)` shells, with cost `floor(B)`; it vanishes identically at the tested
points on those shells. To prove the upper bound, among the `floor(B)+1`
shells from `h0` through `Hstar`, the total root mass `w_h=sum_i w_i,h` is
strictly less than one on some shell. Its total number of marks is an integer
`m<e_h`. Unweighted greedy selection gives simultaneously
`N_j<=floor(m/e_j)` and an unmarked leaf. Therefore

    sum_i E_i <= r_h sum_{j=1}^{h-1} e_j floor(m/e_j)
              <=r_h sum_{j=1}^{h-1} e_j (e_h/e_j-1)
              =h-1-c+r_h=U_h.

The exact saving of each member is nonnegative, so total positive loss is at
most `sum_i E_i`. Since `U_(h+1)-U_h=1-p^-h>0`, this is at most
`U_(Hstar)<=delta`. At `h=1`, the sum is empty and `U_1=0`. This argument is
valid for every member count and provides an exact plateau rather than an
asymptotic estimate. It is a sufficient range, not a classification of all
parameter triples on which the plateau occurs.

## Uniform growing-tolerance regime

The new upper bound and the source's explicit lower construction also imply

    H_n(B,delta)=Theta_{p,h0,n}(B^n/delta^(n-1))

uniformly for `delta>=1` and `B>=8n(delta+4)`. Indeed, write
`k0=max(h0-1,2)`. In this range `K<=k0 delta`,
`C_delta<=2^c/delta`, and `B/n+delta-c<=(9/8)B/n`, whence every blocker obeys

    H<=k0 (2^c * 9/8)^n B^n/(n^n delta^(n-1)).

The source lower bound is

    H_n(B,delta)>= B^n/[2n (4n(delta+3))^(n-1)]
                 >= B^n/[2n (16n delta)^(n-1)].

The additive integer correction in the upper bound is absorbed uniformly
in this range. This does not resolve the different joint limit
`delta -> 0` with `B -> infinity`.

## Full uniform regime for every tolerance at least one

The proposed strengthened phase statement is correct. For all primes `p`,
all `rho>=r_(h0)`, every `B>=64n`, and every `delta>=1`,

    c_n B(1+B/delta)^(n-1) <= H_n(B,delta)
        <= C_(n,h0) B(1+B/delta)^(n-1),

with the explicit choices

    c_n=1/[2n(32n)^(n-1)],
    C_(n,h0)=1+(h0+1)(1+2/n)^n.

These constants are independent of `p`, `delta`, `rho`, coefficient-field
ramification, and polynomial degrees.

For the upper bound, `c=1/(p-1)<=1` and `delta>=1` imply
`C_delta=delta^-1(1+delta^-1)^c<=2/delta`. The derivative of the convex-then-
affine potential increases up to `C_delta` and remains there. Thus
`f_delta(x)<=1+2x/delta`. For `1<=delta<=B`, put `x=B/delta>=1` and use

    K f_delta(B/n)^n
      <=(h0+1)delta(1+2x/n)^n
      <=(h0+1)(1+2/n)^n B x^(n-1).

The integer endpoint correction costs at most one, absorbed in the displayed
constant because the target scale is at least `B>=1`. For `delta>B`,
monotonicity gives `H_n(B,delta)<=H_n(B,B)`, to which the same estimate applies;
the target scale still dominates `B`.

For the lower bound, if `delta<=B/(16n)`, the assumptions imply
`B>=8n(delta+4)`: the two terms on its right are at most `B/2` each.
The late-block lower bound and `delta+3<=4delta` give

    H_n(B,delta)>=B^n/[2n(16n delta)^(n-1)]
                >=c_n B(1+B/delta)^(n-1),

where the last inequality uses `1+B/delta<=2B/delta`. If
`delta>B/(16n)`, the full-shell construction gives `H_n(B,delta)>=B`, while
`1+B/delta<1+16n`. The same `c_n` remains valid because
`2n(32n)^(n-1)>=(1+16n)^(n-1)`. This covers `n=1` as well: the denominator
then equals `2`, and all powers with exponent zero are one.

## Scope and remaining limitations

The result removes logarithmic losses from the order exponent, not from the
torsion order `p^H`. Constants grow as tolerances tend to zero; the improved potential gives polynomial, rather than exponential, dependence in the fixed-cardinality bound. It determines
the correct order, not a leading asymptotic constant. No independently checked
Lean proof or global publication-priority claim follows from this review.
