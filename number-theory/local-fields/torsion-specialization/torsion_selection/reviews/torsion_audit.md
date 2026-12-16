# Independent mathematical review: fixed-cardinality torsion selection

Review date: 2026-11-29. Repository inspected at
`ef7dd0cf7be1ded73d26ec52e8b00e030a50c792`.

This is an internal mathematical review of the proposed argument, not a Lean
formalization, a kernel replay, or external peer review. The argument below is
unconditional: it does not use RH or GRH. No assertion of worldwide priority has
been established.

## 1. Exact repository question and reusable inputs

The explicit question is `cost:q:cardinality`, part (b), in
`Analysis/GeneralizedRiemannHypothesis/Article/sections/cost.tex`.
It asks whether, for fixed positive tolerance and fixed packet cardinality,
`H_n(B,delta) = Theta(B^n)`. The current result,
`tors:thm:cardpos` in `Article/sections/tors.tex`, gives a lower bound
`c B^n` and an upper bound `C B^n (log B)^2 log log B`.

The following repository ingredients suffice, and can all be reproved in the
new paper:

* `cost:lem:cardmodel`: root counts, cumulative costs, and inter-shell slack.
* `cost:thm:cardfinite`: reduction of a blocking packet to monic polynomials
  with roots on the tested torsion shells, at most one full shell of roots per
  member per level, and Gauss thresholds.
* `cost:lem:metric`: the cyclotomic/Lubin--Tate tree metric.
* `cost:lem:shell`: the least-occupied branch argument for an unweighted
  multiset of roots.
* `tors:lem:lateblock`: inexpensive blockers on a late consecutive block.

The genuinely additional argument reviewed here consists of (i) assigning
different positive weights to the roots of different packet members, (ii)
using the minimum individual root weight to ensure the selected leaf is
unmarked, and (iii) a convex, logarithmically concave potential with a linear
tail. These remove both the capped-average error and the delayed-potential
loss.

## 2. Reduced root model

Let `q >= 2` be a prime power (take `q=p` in the cyclotomic case), and put

```
e_h = (q-1) q^(h-1),    r_h = 1/e_h.
```

For member `i` let `m_{i,h}` count its roots on level `h`, with multiplicity,
after the finite reduction. Define

```
w_{i,h} = m_{i,h}/e_h,                 0 <= w_{i,h} <= 1,
W_i(h) = sum_{k=h0}^h w_{i,k},
S_i(h) = sum_{k=h0}^{h-1} (1-q^(k-h)) w_{i,k}.
```

The cumulative total obeys `sum_i W_i(H) <= B`. At a point `z` of shell `h`,
the excess above the Gauss threshold of member `i` equals
`E_i(z)-S_i(h)`, where `E_i` is the sum of its on-shell root excesses.
Thus the packet loss is `sum_i (E_i-S_i)_+`. Roots of later shells make zero
contribution to this difference; earlier shells give precisely the negative
slack.

The root reduction is valid at positive as well as zero tolerance. Each root
on a tested radius can be projected to a nearest torsion point; ultrametricity
shows that this increases its on-shell excess. Deleting roots on other radii
and dropping the leading coefficient, while resetting the threshold to the
new Gauss valuation, cannot reduce the positive loss on any tested shell.
If a member has more than `e_h` roots on shell `h`, replacing that collection
by the whole shell makes its loss infinite there and only improves the
comparison on every other shell. Its cost decreases. This explains why the
per-shell cap `w_{i,h} <= 1` is available.

## 3. Weighted tree lemma

Fix a shell `h`, and positive numbers `D_i`. Give every root mark of member
`i` weight `1/D_i`, including each repeated occurrence. Set

```
A = sum_i w_{i,h}/D_i,       Dmax = max_i D_i.
```

The total weight of all marks is `M=e_h A`. Unit residue classes at depth
`j` have cardinality `e_j`; the tree first splits into `q-1` branches and
then into `q` children at each subsequent step. Recursively choose a child
whose weighted mass is no larger than the average of its siblings. If
`M_j` is the weight in the selected depth-`j` class, induction gives

```
M_j <= M/e_j,       1 <= j <= h.
```

If `A < 1/Dmax`, the final selected leaf has weighted mass less than every
individual root mark. It is therefore unmarked. At that leaf, the exact
tree metric gives

```
sum_i E_i(z)/D_i
  = (1/e_h) sum_{j=1}^{h-1} e_j M_j
  <= (h-1) A.
```

Repeated roots cause no difficulty: every occurrence has a positive weight
at least `1/Dmax`, and the same strict inequality excludes all of them.
Empty lists also cause no difficulty. For `h=1`, the last sum is empty and
equals zero; the first branching alone selects an unmarked leaf under the
same hypothesis. This includes the one-point shell `q=2,h=1`.

Now take `D_i=S_i(h)+delta`, where `delta>0`. If all ratios `E_i/D_i` sum
to at most one, each `E_i <= D_i`, and

```
(E_i-S_i)_+ <= delta E_i/(S_i+delta).
```

Consequently the packet loss is at most `delta`. Since blocking means
strictly greater loss at every leaf, the contrapositive proves the necessary
condition

```
A >= 1 / max(h-1, Dmax).                     (WG)
```

For `h=1`, the denominator is just the positive number `Dmax`. Strictness is
handled correctly: to contradict blocking one assumes `A` strictly below
the stated threshold, obtains an unmarked leaf, and a loss strictly below
`delta` for `h>=2` (zero for `h=1`). Equality in (WG) is allowed.

## 4. Slack bounds and the potential

Write

```
alpha = (q-1)/q,       c = 1/(q-1),       a = q/(q-1) = c+1.
```

For `W=W_i(h-1)` the two lower bounds

```
S_i(h) >= alpha W,
S_i(h) >= W-c
```

hold. The first follows because each earlier level has `q^(k-h)<=1/q`.
The second follows from `w_{i,k}<=1` and
`sum_{k<h} q^(k-h) <= 1/(q-1)`. They also hold at the initial level when
`W=S=0`.

Define the positive function on `W>=0`

```
f(W) = (1+alpha W/delta)^(1/alpha),                  W <= a,
f(W) = C (W+delta-c),                               W >= a,
C = (delta+1)^(1/(q-1)) / delta^(q/(q-1)).
```

The branches have equal values and first derivatives at `a`, because
`alpha a=1` and `a-c=1`. On the first branch, `f'` increases; on the second,
it is the constant `C`. Thus `f` is convex. Moreover

```
(log f)'(W) = 1/[delta+max(alpha W,W-c)],
```

which is nonincreasing. Thus `log f` is concave. Finally `f(0)=1` and
`f'(0)=1/delta`, so convexity gives `f(W)>=1+W/delta`.

For a nonnegative increment `w`, convexity gives

```
f(W+w)/f(W) >= 1+w f'(W)/f(W)
             >= 1+w/[S_i(h)+delta].
```

The second inequality uses the lower bounds for `S_i(h)`. No finite-step
approximation or asymptotic estimate occurs here. The restriction `w<=1`
was needed for the additive slack estimate, not for this tangent inequality.

For the product potential `P_h=product_i f(W_i(h))`, it follows that

```
P_h/P_{h-1} >= 1+sum_i w_{i,h}/[S_i(h)+delta] = 1+A.
```

Logarithmic concavity and the total cost bound give the complementary upper
bound

```
P_H <= f((sum_i W_i(H))/n)^n <= f(B/n)^n.       (PU)
```

This is Jensen's inequality for `log f`; convexity of `f` itself would give
the wrong direction, so the distinction should be explicit in the paper.

## 5. The endpoint induction, including boundary cases

Let `K=max(h0-1,delta+1)`. For every blocked level in a consecutive blocked
range, the induction proves `P_h >= h/K`.

Before the first level `P_{h0-1}=1 >= (h0-1)/K`. At a blocked level `h`:

* If `Dmax<=h-1`, then `h>=2`. By (WG),
  `P_h/P_{h-1}>=1+1/(h-1)=h/(h-1)`, which advances the induction.
* If `Dmax>h-1` and `h<=delta+1`, then `P_h>=1>=h/K`.
* If `Dmax>h-1` and `h>delta+1`, choose a member attaining `Dmax`.
  Since `Dmax<=delta+W_i(h-1)`,

  ```
  P_h >= P_{h-1} >= f(W_i(h-1))
      >= 1+W_i(h-1)/delta > (h-1)/delta
      >= h/(delta+1) >= h/K.
  ```

The comparison `(h-1)/delta >= h/(delta+1)` is exactly `h>=delta+1`.
In particular `h=1` always falls in the second case. No division by `h-1`
occurs in that case.

Combining with (PU), every blocking endpoint satisfies

```
H <= K f(B/n)^n.                              (UB)
```

The guaranteed selector endpoint therefore satisfies

```
H_n(B,delta) <= floor(K f(B/n)^n)+1.
```

This integer is automatically at least `h0`, because `K>=h0-1` and
`f(B/n)>=1`. For `B/n>=a` the right side of (UB) is an explicit polynomial
of degree `n` in `B`. In particular, for `q=2,delta=1,h0=1` and `B>=2n`,
`f(B/n)=2B/n`, and every blocker obeys `H<=2(2B/n)^n`.

Together with the repository's constructive lower bound, this proves
`H_n(B,delta)=Theta(B^n)` for each fixed `q,h0,n,delta>0` and
`C_n(H,delta)=Theta(H^(1/n))` as `H` tends to infinity. It settles the
order-of-growth part of the cited question. It does not determine a leading
asymptotic constant or settle all regimes where `delta` varies with `B`.

## 6. Lubin--Tate extension and matching lower bound

For a finite extension `K0/Q_p` with uniformizer `pi` and residue field size
`q`, normalize the valuation by `v(pi)=1`. Primitive `pi^h` torsion of a
one-dimensional Lubin--Tate formal module has `e_h` elements of valuation
`r_h`, and its ordinary coordinate difference has valuation

```
v([u]t_h-[v]t_h)-r_h = (q^j-1)/e_h
```

when `j=v_pi(u-v)<h`. This is the cited metric lemma. Therefore the entire
upper proof transfers verbatim with `q` replacing `p`. The valuation
normalization must be stated: conversion to `v(p)=1` rescales both the
budget and tolerance by the ramification index.

The lower construction also transfers. Choose representatives for the
residue field, and list unit residues by mixed-radix digits: the first digit
has `q-1` nonzero choices, and each later digit has `q` choices. Use the
least significant digit first. In the first `m` entries of this list, each
depth-`j` residue class occurs at least `floor(m/e_j)` times. Thus, for all
`m<e_h`, the same shell capacity

```
U_h(m) = (1/e_h) sum_{j=1}^{h-1} e_j floor(m/e_j)
```

is attained at every unmarked leaf up to the corresponding lower bound,
and the greedy lemma supplies equality at some leaf. This establishes the
analogue of `cost:lem:shell(iii)` for Lubin--Tate shells; it does not require
a distinguished ordering of the residue field, only any fixed digit system.

Now the late-block construction is identical. On levels `a,...,b`, place
`ceil(c e_h)` initial marks, where `c=(delta+3)/(a-1)<1`. If this fills a
shell, the excess is infinite. Otherwise the capacity and floor estimate
give on-shell excess at least `(h-1)c-1`; previous roots contribute slack
at most `c(h-a)+1`. The total excess is at least `delta+1`, and the cost
is at most `c(b-a+1)+1`. Here
`1/(q-1)<=1` and `sum_{h>=a}r_h<=1` for `a>=2` give the same uniform
constants as in the cyclotomic argument.

The first member fills an initial block of about `B/n` complete shells.
Each later member extends the endpoint by a factor comparable to `B/n`,
using the late-block construction. For `B>=8n(delta+4)` the source proof
gives the explicit lower bound

```
H_n(B,delta) >= B^n / [2n (4n(delta+3))^(n-1)].
```

All roots belong to a finite Lubin--Tate torsion extension; their monic
products have integral algebraic coefficients. This proves the same sharp
growth exponent and removes logarithmic losses for Lubin--Tate packets.
It addresses the fixed-positive-tolerance portion of question (d), not
every formal group with overlapping torsion valuations.

## 7. Series and several variables

For one-variable integral power series, fix the finite claimed endpoint
`H`. Truncate far enough that every omitted term has valuation greater
than `max_i(t_i+delta)` at every tested point (possible because `r_H>0`),
and preserve each Gauss valuation. A good point for the truncated packet
has each truncated value of valuation at most `t_i+delta`, so
ultrametricity gives the same valuation for the complete series. Thus the
upper bound is unchanged.

For a fixed number `d` of variables, sequential substitution with tolerance
`delta/d` per coordinate gives an endpoint of order `B^n`, with constants
depending on `d`. Track total positive excess across each step; the total
threshold budget can grow by at most `delta` over the process. A lower
bound of order `B^n` follows by using the one-variable obstruction in the
first coordinate alone. This proves the sharp exponent for every fixed
dimension, but does not give a dimension-independent constant at positive
tolerance. The separate multivariable leading-constant question in the
repository remains open.

## 8. Other source-status observations

The local GRH package's `Statements.lean` and `Main.lean` express the usual
Mathlib RH and four Dirichlet-L statements. A static scan of its 805 source
files (466,668 lines at this pin) found no proof `sorry`, `sorryAx`, extra
line-level `axiom` declarations, `unsafe`, `run_tac`, or `native_decide`.
This scan is not a proof build or an axiom-dependency replay.

The local `New/Reduction/MainInequality.lean` currently proves
`m*remainder <= 11*f*a*(log b)^4`. The merged article still describes an
older, weaker logarithmic budget. The new torsion argument above does not
depend on that discrepancy or on the full RH proof.
