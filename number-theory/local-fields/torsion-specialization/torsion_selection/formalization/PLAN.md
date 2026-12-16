# Formalization blueprint: sharp fixed-cardinality torsion selection

## Status and exact target

This is a proof-development plan, not a Lean proof. No new Lean source is
included or represented as compiled. The ordinary mathematical argument received
two independent mathematical reviews within this research session; those
reviews do not substitute for a kernel-checked formalization.
The repository snapshot used for the interfaces below is
`ef7dd0cf7be1ded73d26ec52e8b00e030a50c792`.

Fix a prime `p`, an initial shell `h0 >= 1`, a member bound `n >= 1`, a real
budget `B >= 0`, and a real tolerance `delta > 0`. Normalize the valuation by
`v(p)=1`, and put

    e_h = (p-1) p^(h-1),    r_h = 1/e_h,
    Z_h = {zeta-1 : zeta has exact order p^h}.

Let `rho >= r_h0`. A packet consists of at most `n` nonzero integral
polynomials `g_i`, finite real thresholds `t_i >= G_rho(g_i)`, and
`sum_i t_i <= B`. Its loss at `z` is

    L(z) = sum_i max(v(g_i(z))-t_i, 0),

where a zero value of a polynomial has valuation and loss `infinity`.
The desired new theorem produces a shell `h0 <= h <= H` and a point
`z in Z_h` with `L(z) <= delta`, for the explicit endpoint below.

With `q=p`, define

    alpha=(q-1)/q, c=1/(q-1), a=q/(q-1),
    C_delta=(delta+1)^c / delta^a,

    f_delta(W) = (1+alpha W/delta)^(1/alpha)  if 0 <= W <= a,
                 C_delta (W+delta-c)         if W >= a,

    K = max(h0-1, delta+1),
    H = floor(K f_delta(B/n)^n)+1.

The abstract finite argument works for every integer `q >= 2`. Prime-power
and valuation hypotheses enter only when constructing the actual shells.

## 1. Existing Lean interfaces to reuse

The relevant source is

`Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Congruences/Selmer/RootsOfUnity.lean`.

Its namespace is `New.Selmer`. The following names are present in the inspected
source; their complete types and dependencies must be checked when implementation
begins.

| Existing declaration | Intended use |
| --- | --- |
| `rootRadius` | Existing rational radius `1 / totient(p^h)`. |
| `ellVal_sub_one_eq_rootRadius` | Valuation of a primitive torsion point. |
| `rootRadius_injOn` | Disjoint root-radius classes for positive shell indices. |
| `eventually_rootRadius_le` | Choosing an initial admissible shell from `rho > 0`. |
| `rootsOfValuation` | Multiplicity-preserving roots on one radius. |
| `ellVal_eval_add_card_mul` | Evaluation versus Gauss valuation, expressed without subtraction of infinities. |
| `sum_card_rootsOfValuation_mul_le` | Total root-radius cost bounded by a Gauss valuation. |
| `exists_isPrimitiveRoot_pow` | Nonemptiness of the cyclotomic shell. |
| `eval_freeCoordinate` | Converting one coordinate of a multivariable polynomial into a univariate polynomial. |
| `exists_ellVal_eval_update_le_add` | Reference design for the one-coordinate bridge; its existing harmonic estimate is not the new bound. |
| `exists_ellVal_eval_piecewise_le_add` | Reference design for iterating coordinates. |

The existing top-level theorem
`exists_rootsOfUnity_ellVal_eval_le_add` establishes a degree-independent
existence statement. It does not already certify the new fixed-cardinality
polynomial endpoint. The present argument should be added as a separate theorem,
with the old API preserved until a successful dependent build justifies changes.

## 2. Finite weighted tree lemma

First implement an arithmetic-free finite theorem. Represent the leaves of a
depth-`h` shell by tuples with a first digit in `Fin (q-1)` and `h-1` further
digits in `Fin q`. Prefixes of length `j` have exactly `e_j` possible values.
Use multisets for the root marks: roots repeated within a member or shared by
members must remain separate occurrences.

For positive denominators `D_i`, assign each occurrence from member `i` the
weight `1/D_i`. Write `m_i` for its mark count and

    A = sum_i (m_i/e_h)/D_i,    Dmax = max_i D_i.

Prove the following obligations in order.

1. A finite family of nonnegative child masses has a child of mass at most
   their average. This is the only choice used by the greedy construction.
2. There is one nested sequence of prefixes whose masses `M_j` satisfy
   `M_j <= e_h A/e_j` simultaneously for all `1 <= j <= h`.
3. If `A < 1/Dmax`, its terminal leaf is unmarked, since every individual
   mark weighs at least `1/Dmax`.
4. At an unmarked leaf define the finite real excess

       E_i = (1/e_h) sum_{j=1}^{h-1} e_j N_ij,

   where `N_ij` is the number of member `i` marks with the same prefix of
   length `j`. Then `sum_i E_i/D_i <= (h-1) A`.
5. For `S_i >= 0` and `D_i=S_i+delta`, prove

       max(E_i-S_i,0) <= delta E_i/(S_i+delta)

   whenever `E_i <= S_i+delta`. Thus a shell blocked at every leaf has

       A >= 1/max(h-1,Dmax).

At `h=1` the excess sum is empty. Handle this case without dividing by
`h-1`. At `q=2,h=1` there is one leaf; the strict mass hypothesis correctly
forces that leaf to have no mark. A packet with fewer than `n` members may be
padded by empty mark multisets, making the maximum and product index type
nonempty without changing any loss or cost.

Keep finite real excesses separate from marked leaves of infinite excess.
The weighted selection lemma chooses an unmarked leaf before any real
division or subtraction is performed.

## 3. Real potential and finite endpoint induction

The potential theorem is independent of polynomials and valued fields. Assume
finite arrays `w_i,h` for `h0 <= h <= H` with `0 <= w_i,h <= 1`. Define

    W_i(h) = sum_{k=h0}^h w_i,k,
    S_i(h) = sum_{k=h0}^{h-1} (1-q^(k-h)) w_i,k.

For formalization, express `q^(k-h)` as the reciprocal of the natural power
`q^(h-k)`, so truncated natural subtraction cannot reverse the exponent.
Establish

    0 <= S_i(h) <= W_i(h-1),
    S_i(h) >= alpha W_i(h-1),
    S_i(h) >= W_i(h-1)-c.

The second lower bound needs the cap `w_i,k <= 1` and the finite geometric
sum. The first uses only that every earlier shell is at least one level away.

For the piecewise real function `f_delta`, establish positivity, continuity,
matching first derivatives at `a`, monotonicity, convexity on `[0,infinity)`,
and concavity of its logarithm. The useful exact identity is

    f_delta'(W)/f_delta(W)
      = 1/(delta+max(alpha W,W-c)).

Also prove `f_delta(0)=1` and `f_delta(W)>=1+W/delta`. All bases of real
powers are positive. The join requires both the value and derivative
calculation; proving convexity on the two intervals alone is insufficient.

The key finite-step estimate comes from the tangent inequality for the
convex function `f_delta`:

    f_delta(W_i+w_i)/f_delta(W_i)
       >= 1+w_i/(S_i+delta).

Do not replace this step by an integral estimate for `log f_delta`, which
does not give the needed denominator inequality. For
`P_h=product_i f_delta(W_i(h))`, expansion of a product of nonnegative
increments yields `P_h/P_(h-1) >= 1+A`.

Assuming every shell through `H` is blocked, prove by induction
`P_h >= h/K`. The three cases are `h <= delta+1`, `Dmax <= h-1`, and the
remaining case. In the last case one factor alone gives

    P_h >= 1+W_i(h-1)/delta > (h-1)/delta >= h/(delta+1).

The second case can occur only for `h>=2`. Finally use concavity of
`log f_delta`, not convexity of `f_delta`, to obtain

    P_H <= f_delta((sum_i W_i(H))/n)^n <= f_delta(B/n)^n.

This proves that every blocked endpoint satisfies `H <= K f_delta(B/n)^n`.
The selector must use the integer strictly above that real number, namely
`floor(...) + 1`. Verify that this integer is at least `h0`.

## 4. Root-model bridge

This is the principal valuation-specific proof obligation. The article's
`cost:lem:cardmodel` and reduction in `cost:thm:cardfinite` are mathematical
inputs to reprove or formalize, not existing Lean declarations merely because
they appear in the article.

For a finite tested range, prove the following reduction from any blocking
packet to one of no greater cost:

1. Project each root of valuation `r_h` to a nearest point of `Z_h`. The shell
   is finite and nonempty, so a maximizer of the valuation of the difference
   exists. Ultrametricity proves that projection cannot decrease its on-shell
   excess at any shell point.
2. Delete roots on other radii and remove the scalar leading contribution,
   then reset thresholds to the Gauss values of the new monic polynomials.
   Prove the comparison of positive losses, with infinite evaluations handled
   in extended nonnegative reals.
3. If a member has more than `e_h` roots at a level, replace them by one copy
   of the entire shell. The loss there becomes infinite, other-shell positive
   loss cannot decrease, and the cost decreases.
4. Obtain `w_i,h=m_i,h/e_h in [0,1]`, `sum_i W_i(H)<=B`, and the exact reduced
   identity `v(g_i(z))-t_i=E_i(z)-S_i(h)` at unmarked points.
5. Prove the cyclotomic metric in the unit-residue coordinates:

       v(z_a-z_b)-r_h = (p^j-1)/e_h,

   where `j=v_p(a-b)<h`. The identity
   `p^j-1=sum_{s=1}^j e_s` supplies the finite tree excess formula.

The cost accounting may reuse the existing Gauss/root declarations above.
The cross-shell slack, nearest-root projection, per-shell cap, and full
weighted metric estimate need their own explicit proofs.

For Lubin--Tate torsion, abstract the bridge as finite shell cardinality,
radius, difference metric, and inter-shell valuation hypotheses. Prove those
hypotheses for a one-dimensional Lubin--Tate module over a finite extension
with residue cardinality `q`, normalized by `v(pi)=1`. Do not silently reuse
the normalization `v(p)=1` in a ramified extension.

## 5. Sharpness, inverse costs, and the tolerance phase

Formalize the constructive lower bound separately from the upper theorem.
The digit enumeration of a shell must give at least `floor(m/e_j)` marks in
each prefix class; hence every unmarked leaf has excess at least

    (1/e_h) sum_{j=1}^{h-1} e_j floor(m/e_j).

Use this estimate to implement the late-block construction. Its budget and
strict blocking inequalities must both be verified, including shells filled
completely by rounded-up mark counts. The source provides, when
`B >= 8n(delta+4)`,

    H_n(B,delta) >= B^n / [2n (4n(delta+3))^(n-1)].

Combine it with the potential bound to prove `H_n(B,delta)=Theta(B^n)` for
fixed positive `delta`. The inverse assertion
`C_n(H,delta)=Theta(H^(1/n))` additionally requires the finite reduction's
attainment theorem before using
`C_n(H,delta)<=B` if and only if `H<H_n(B,delta)`.

For all `delta>=1` the full uniform phase is

    H_n(B,delta)=Theta_(q,h0,n)(1+B+B^n/delta^(n-1)).

Prove monotonicity in budget and tolerance first. In the range
`B>=8n(delta+4)`, use the explicit bounds directly. If `B>=64n` and this
inequality fails, set `delta'=B/(16n)<=delta`; then
`B>=8n(delta'+4)` and the upper bound at `delta'` is `O(B)`. For `B<64n`,
compare to the fixed parameters `(64n,1)`. The universal lower bound
`H_n(B,delta)>=h0+floor(B)` and the large-budget lower construction give the
matching lower bound. Constants must be uniform in both `B` and `delta`.

The optional exact plateau follows from the separate finite shell capacity
estimate: if `Hstar=h0+floor(B)` and
`delta>=Hstar-1-c+r_Hstar`, then `H_n(B,delta)=Hstar`.

## 6. Series and several variables

An unrestricted integral power series must be evaluated in a complete valued
overfield such as `C_p`, or come with a convergence hypothesis. The algebraic
closure underlying the existing `intQpBar` API is not itself complete.

At a fixed finite endpoint `H`, choose a truncation so that every omitted
term has valuation strictly greater than `max_i(t_i+delta)` at every tested
shell; `r_H>0` gives such a truncation. Prove preservation of the necessary
Gauss bounds. The selected truncated values have valuation at most
`t_i+delta`, so ultrametricity identifies them with the full-series valuations.
This proves transfer of the upper bound, not a general convergence theorem.

For `d>=1` variables, use tolerance `delta/d` at each coordinate and budget
`B+delta` uniformly throughout the iteration. The new packet theorem controls
the sum of positive increments at each step. Its aggregate control gives both
the total budget bound and the telescoping bound on final positive losses.
Separate bounds on each member alone would introduce an erroneous factor of
`n`. Reuse the source's `freeCoordinate` evaluation identity. The lower bound
uses a univariate blocker depending only on the first coordinate.

## Acceptance criteria

The first meaningful formal milestone is the abstract finite endpoint theorem,
compiled with no `sorry` and no additional axioms. The second is the cyclotomic
root-model bridge and the resulting theorem with the explicit endpoint. Lower
bounds, inverse costs, the full tolerance phase, and series/Lubin--Tate bridges
are distinct later milestones. Each claim of machine verification must name
the proved declarations, Lean/Mathlib revisions, build command, and successful
build log. Numerical checks of the formulas do not discharge any of these
universal proof obligations.
