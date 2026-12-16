# A single explicit root-product query suffices

This is a concrete selected-instance weakening of the current
`TerminalJoinCeiling.archimedeanRootCap` contract. It is separate from the
unproved construction of the terminal determinant.

## Precise finite statement

Let `A` be a coded Gaussian-rational square matrix of positive dimension `m`,
`z=GaussianScalarDeterminant.scalarDet A m`, and let `U,V,K` be natural terms
with `1<=V`. Let `d=GaussianRationalL1.rawDen z`, and define

```
c = K+1
t* = 2*U*c*V*d^2 + c^2*V^2*d^2.
```

The existing primitive-recursive term for this is

```
GaussianRationalSlackRemoval.precision z U V (succ K).
```

Let `P_t=GaussianCharacteristicDeterminantProduct.rootProduct A m t`.
The **single** finite inequality

```
bounded P_(t*) (U*2^(t*) + K*V) (V*2^(t*))
```

implies

```
bounded z U V.
```

Here `bounded z A B` is the repository's rational Euclidean norm bound
`|z|<=A/B`, encoded with natural-number arithmetic. No limit or universal
precision assumption is needed by this consumer.

### Proof

1. The existing theorem `GaussianCharacteristicDeterminantProduct.determinant_product`
   gives `|z-P_t|<=1/tolerance(A,m,t)`. Its explicit root schedule already
   proves `2^t<=tolerance(A,m,t)`.
2. Hence the assumed query gives `|z|<=U/V+(K+1)/2^t`.
3. The existing `GaussianRationalSlackRemoval.slack_removal_at` applies at
   the displayed `t*`. Its proof clears the actual component denominators
   of z and squares the bound. Write

```
S = V^2 * normSq(rawGaussian z)
R = U^2 * d^2
P = 2*U*c*V*d^2 + c^2*V^2*d^2.
```

   The squared estimate implies `2^P*S <= 2^P*R + P`. If `S>=R+1`, it would
   imply `2^P<=P`, contradicting `P+1<=2^P`. Thus `S<=R`, which is precisely
   the exact original rational norm bound. This is the repository's
   object-language integer-gap proof; there is no invocation of an
   Archimedean axiom or a standard-model limit.

The query may be enormous: it uses the full, computed raw denominator of
the literal determinant. Its size is explicit and primitive recursive;
no claim of practical efficiency is made.

## Exact reference locations

All paths are relative to `pra/Derivations/Lean/IPRADerivations/` at commit
`161683ec208cf08df64e35d3e159e0d74dd7407f`.

* `Analysis/Polynomials/RootFinding/Characteristic/GaussianCharacteristicDeterminantProduct.lean`:
  `rootProduct` (91–92), `tolerance` (94–95), `determinant_product` (100–127),
  `rootProductBounds` (131–133), private `determinant_with_slack` (142–158),
  `determinant_bound` (162–177).
* `Analysis/RationalArithmetic/OrderBounds/SlackRemoval/GaussianRationalSlackRemoval.lean`:
  `precision`, `slack`, `allSlack` (32–35); `slack_removal_at` (76–83),
  `slack_removal` (87–90).

The exact line ranges in the declaration inventory take priority over prose
line ranges if a future source version differs.

## Propagation to the height inequality

The proposed file `TerminalFiniteRootCap.lean` carries this weakening all the
way to `TerminalLongFormBudget.heightBudget`, rather than merely replacing
one lemma's name. It includes these declarations:

1. `query`, `capAt`: the exact term and the single finite cap formula.
2. `determinant_with_slack`: the source's private finite step reproduced as
   a public lemma, with the same proof.
3. `determinant_bound_of_single_cap`, plus `single_query_closed`: the finite
   query consumer and its closed object-language statement.
4. `cleared_bound`, `norm_power_bound_of_single_cap`: the literal rational
   determinant and its power receive the same archimedean cap.
5. `norm_height_of_single_cap`: finite local place certificates and the
   single root cap imply the rational product-formula inequality.
6. `height_budget_of_single_root_cap`: full rank, the finite prime
   certificates, the single root cap, and one paid logarithm sample imply
   the required additive height row.

For completeness, the last theorem's finite hypotheses are as follows.
Use fresh symbols `F,G,Tcap,Wcert,C,S,m,Ucap,Vcap,K,p,D` and the terminal terms
`N,b,ell,r,v,H,loss,vp,vm,gp,gm,idx,err`; these fresh cap symbols are not the
terminal remainder T,W or loss U. Put

```
A = RationalMonicScalarNorm.embeddedMatrix F G m
nu = RationalMonicScalarNorm.norm F G m
Pplus = numeratorProduct(powerCaps Tcap C m, C)
Pminus = denominatorProduct(powerCaps Tcap C m, C)
Rplus = Ucap^S * Pplus
Rminus = Vcap^S * Pminus
Delta = vp + 2idx + completionCost(N,b,ell,r,v) + v(ell+loss) + 2r gm
        - (vH+2r gp+vm).
```

Required:

```
1<=m, 1<=S, 1<=Vcap, 1<=D;
rank(A,m,m)=m;
denominatorOf(nu^S)<C;
forall prime p0<C, placeCertificate(F,G,Wcert[p0],p0,S,m,signedCap(Tcap,p0));
capAt(A,m,Ucap,Vcap,K);
D + E*unit(p) <= (m*S*err)*unit(p);
upper(realPart(sample(p,Rplus,Rminus)), normalize((m*S)*Delta,D), E,D).
```

The conclusion is the exact arithmetic `heightBudget`:

```
vH+2r gp+vm
 <= vp+2idx+completionCost(N,b,ell,r,v)+v(ell+loss)+2r gm+err.
```

`upper(a,b,E,D)` is the finite arithmetic assertion `a<=b+E/D`, encoded as
`D*crossLeft(a,b) <= D*crossLeft(b,a)+E*denominator(a)*denominator(b)` in
`Analysis/RationalArithmetic/OrderBounds/RationalValueBounds.lean:34–35`.
`sample` is the existing primitive-recursive rational logarithm program.

The prime certificate is also explicit: its record contains two matrices
and their respective integral inverse certificates, a count and a local
row sequence; `placeCertificate` checks the degree, both inverse
certificates, the multiplication-matrix profile, positive ramification,
and the signed local bound. See
`Analysis/Polynomials/CompanionMatrices/RationalMonicFiniteHeight.lean:52–64,83–86`.

## What has and has not been removed

At the level of the displayed finite height contract, the universal root
cap schema has been replaced completely by one actual root-product query.
The universal named-logarithm order has also been replaced in the final
consumer by the one finite reading it uses. The last theorem is a direct
variant of `TerminalCompletionNormHeight.height_budget_of_full_rank_norm`,
not a claim that an isolated finite sample proves the old universal schema.

The derivation still depends on the existing deterministic root
approximation and logarithm foundations. They were source-read but not
rebuilt. To obtain this contract from the reference proof one must still
construct the same global scalar, prove its finite local certificates and
the specified root-product cap, and prove the finite logarithm reading with
the stated numerical allowance. The construction and bounds are the open
mathematics. A producer that returns `archimedeanRootCap` can trivially be
specialized to the finite query; the finite-query contract in general does
not return that universal schema.

## Validation status

The source has no `sorry` or new axiom. Existing source declarations and
their types were compared while writing each wrapper, including the
distinction between a nonzero Gaussian determinant and positivity of the
rational numerator. The environment has no Lean/lake executable, so the
new module has **not been elaborated**. Its Lean 4.32 compilation remains a
mandatory check before calling the new declarations kernel-checked.
