# New finite parameters and refined transfer

This note records the mathematical contribution developed for the current
paper. The finite theorem is established by a new complete 125-root traversal.
Every root passed, and `audit_records.py` accepted all source, parameter,
coverage, log-hash, terminal-status, and tree-accounting checks. The new
forest has 20,295,723 nodes, maximum depth 35, and zero unresolved cases.
The transfer inequalities have also been checked exactly.

## Fixed proposed target

- `theta = 82121/50000 = 1.64242`.
- Analytic authorization: `D_orig > Gamma = 12929/6250 = 2.06864`.
- Finite threshold `theta_0 = 821/500 = 1.642`.
- Retained depth `D_0 = 4235/2048 = 2.06787109375`.
- `kappa = D_0/Gamma = 1890625/1891328`.
- `h_kappa = (1-kappa)/3 = 703/5673984`.
- `R = 1769780208273/500000000000` is an outward cube-root bound for
  `(27 theta)^(1/3)`.
- `G = 106313870089/50000000000` is an outward bound for
  `4 sqrt(theta)-3`.

The resulting enclosure endpoint is

    U = (36450000/82121)^(1/3)
      = 7.628065867668199070122276417108130124907905512519323035285665...

## New algebraic finite theorem

The source is byte-for-byte the enriched source supplied with the cubic
amplification report. Its SHA256 is

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

Invocation tuple:

    FIRST LAST 821 500 16940 8192 16940

The algebraic statement has exactly the same depth, row-sum, row-cap,
minimum-coordinate chamber, corner, and positive-defect definitions as the
supplied finite theorem, with the new constants:

- `R_0 = 35393/10000`.
- `Rhat_0 = 1855613/524288`.
- `tau_0 = 6389431511359831397/3891110078048108544
  = 1.6420587912447215890330863306577...`.
- `C_0 = 471429/1000000`.
- `R_0-1-D_0 = 603429/1280000 = 0.47142890625`.
- `C_0-(R_0-1-D_0) = 3/32000000 = 0.00000009375`.

The five cap rectangles, over denominator `10^6`, are

    (642000,514089), (514089,642000),
    (602450,562722), (562722,602450), (562900,562900).

The generic inherited arithmetic auditor accepts these new exact parameters.
Its complete integer bounds still give the principal absolute term bound
`189936 * 10^6 * Q * S^3 < 2^126`, where `Q=2^20`, `S=6Q`.
No finite assertion relies on floating-point arithmetic.

## Mixed-measure individual excursion lemma

Let `K` be in minimum-enclosure position, `P` the facet-centroid tetrahedron,
`r=|K|/|P|`, `D=sum alpha_i`, and `L=1+D`. Let `b` be an individual paired
excursion and choose a point `q` attaining it. Put `Q=conv(P,q)`.
The inherited pair-grouping construction assigns the ordinary facet measure
`S(Q,Q,.)` to four groups, whose coefficient matrix differs from identity in
one `2 by 2` block and has quotient determinant `1+b`.

For `0<t<=1`, take the nonnegative weighted sum

    (1-t) S(P,P,.) + t S(Q,Q,.)

with the same labels. The four resultant normal vectors sum to zero and
have determinant `(9/2)|P|^2 (1+t b)`. By sublinearity and mixed-volume
monotonicity, their support budget is at most

    3 |P| [(1-t)L+t r].

The four-normal enclosing tetrahedron formula and `m(K)=27|P|` therefore give

    27(1+t b) <= [(1-t)L+t r]^3.                 (A)

This is stronger than using the common upper budget `r` for both measures.
The statement includes `b=0`, when the inequality follows from `L>=3`.

## Keeping the actual depth in the reflected individual cap

Fix `t=37/40` and an outward `R` satisfying `r<R`. For variable depth `D`, set

    H(D) = t R + (1-t)(1+D),
    B(D) = (H(D)^3/27-1)/t,
    Phi(D) = (D_0/D)(B(D)+1/3)-1/3.

Under reflected interpolation with `lambda=D_0/D`, equation (A) and
`b#=(lambda b-(1-lambda)/3)_+` give

    b# <= max(0,Phi(D)).

Crucially, `B(D)` is not replaced by `B(Gamma)` before its dependence on
`D` has been treated. Put `k=1-t` and `c=tR+k`. Differentiation yields

    Phi'(D) = D_0 / (27 t D^2) * N(D),
    N(D) = (2kD-c)(c+kD)^2 + 27-9t,
    N'(D) = 6k^2 D(c+kD) >= 0.

Since `Gamma<D<=r-1<R-1`, it suffices to check

    N(R-1) = [3(1-t)(R-1)-R] R^2 + 27-9t < 0.  (B)

Thus `Phi` decreases throughout the admissible depth interval, and

    b# <= max(0,Phi(D)) <= max(0,Phi(Gamma)).

The checked value `Phi(Gamma)` is positive. Since `D>Gamma` and the
monotonicity is strict, one may additionally conclude `b#<Phi(Gamma)`
at these parameters; the displayed non-strict chain is valid generally.

At the proposed target, `-N(R-1)>18.5115` and

    theta_0-1-Phi(Gamma) > 0.0004782.

Consequently every reflected excursion is below `theta_0-1=0.642`.

A separate, less sharp check in the code splits at `D=207/100`, using
`L<=307/100` below the split and the inherited individual excursion cap
above it. It passes independently of the derivative calculation, but this
extra split is unnecessary in the manuscript's main proof.

## Direct transfer into the five rectangles

One should not require the entire transformed complementary-excursion
function to be bounded by `theta_0`: that scalar requirement discards useful
information. The finite theorem needs only membership in the five explicit
rectangles.

Put `s=0.5629`, `m=0.60245`, `c_m=0.562722`, `c_o=0.514089`, and
`M=0.642`. The cover is the central square `[0,s]^2`, the two orientations
of `[0,m] x [0,c_m]`, and the two orientations of `[0,M] x [0,c_o]`.
The individual-axis result already gives `b#,c#<=M`.

To rule out the two remaining gaps in this cover, use the corner pairs

    (X,Y)=(s,c_m), (m,c_o).

If `b#>X` and `c#>Y`, then the exact clipping relation gives

    b > (X+h_lambda)/lambda >= (X+h_kappa)/kappa = x,
    c > (Y+h_lambda)/lambda >= (Y+h_kappa)/kappa = y,

because `(X+h_lambda)/lambda=(X+1/3)/lambda-1/3` decreases with `lambda`.
For any fixed `u in [0,1]`, the original complementary-excursion inequality
says `(1+u b)(1+(1-u)c)<theta`. Thus the cap gap is excluded whenever

    (1+u x)(1+(1-u)y) >= theta.                (C)

The manuscript uses the simple rational weights `u=1/2` and
`u=643/1000` for the two respective gaps; both pass. The corresponding
margins are approximately `0.0000070680325885` and
`0.00000092398159686`. The supplementary optimal rational test weight is

    u = 1/2 + (x-y)/(2xy),

which is strictly between zero and one for both pairs here. Every quantity
in (C) is rational. The first and second cap-gap margins at the proposed
target are approximately `0.0000070931` and `0.00000099156308` respectively.
The exact fractions are in `refined_transfer_final.json`.

Coverage proof: if both reflected excursions are at most `s`, use the
central square. Otherwise orient the larger one as `b#`. If it is at most
`m`, the first gap exclusion gives `c#<=c_m`; if it exceeds `m`, the second
exclusion gives `c#<=c_o`. Closed inequalities retain every boundary case.

## Sharper row-cap transfer using the original depth

Let `alpha` be the original supporting depth of a contact and `n` one of
its off-diagonal coordinates. The original one-contact corner bound gives

    n <= min(1,theta/(1+alpha)),
    0 <= alpha <= sqrt(3theta)-1.

After reflection,

    a=lambda alpha,  N=lambda n+(1-lambda)/3.

For fixed `lambda`, maximize the following upper bound:

    F(alpha)=(1+lambda alpha)
             [lambda min(1,theta/(1+alpha))+(1-lambda)/3].

For `alpha<=theta-1`, it increases with `alpha`. For `alpha>=theta-1`,
its derivative is

    lambda(1-lambda) [1/3-theta/(1+alpha)^2] <= 0.

The maximum therefore occurs at `alpha=theta-1`. Since the resulting
expression increases with `lambda`,

    (1+a)N <= [1+lambda(theta-1)](1+2lambda)/3
             < [1+kappa(theta-1)](1+2kappa)/3.   (D)

The right side is below `theta_0` by more than `0.0002257`.
Also `N<=lambda+(1-lambda)/3<=1`. Thus the exact finite row cap follows.
Summing the three row caps gives `(1+a)^2<=3theta_0` as before.

## Remaining transfer inequalities

The inherited reflected-volume and pair-defect arguments apply unchanged.
The exact margins are

    27 theta_0 - [kappa R+(1-kappa)G]^3
       = 0.008401178257791913... > 0,

    R_0-1-D_0 - [kappa^2(R-1)+D_0(1-2kappa)]
       = 0.00008988313444106026... > 0.

These exclude both alternatives of the finite theorem once the analytic
certificate has established `D_orig>Gamma`.

## Reproduction locations

- `verify_contacts.cpp`: unchanged primary finite source.
- `run_finite.py`: generic inherited driver, accepts all five new parameters.
- `full_1642/`: completed 125-root forest records and PASS manifest.
- `full_1642_audit.json`: successful complete source/record audit.
- `finite_result.json`: compact constants, aggregate counts, and hashes.
- `audit_finite_parameters.py`: inherited generic native-arithmetic auditor.
- `arithmetic_audit_1642.json`: successful exact parameter/range audit.
- `audit_records.py`: inherited generic full-record auditor; the new complete
  forest has passed its checks.
- `verify_refined_transfer.py`: new exact scalar transfer checker.
- `refined_transfer_final.json`: successful proposed-target scalar receipt.

Selected exploratory finite roots at three stronger parameter pairs also
passed; they are not used as a complete theorem and are not needed in the
final package.
