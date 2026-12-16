# PRA endpoint and closure interfaces

Source snapshot: `VladimirReshetnikov/RH`, commit
`161683ec208cf08df64e35d3e159e0d74dd7407f`.

All source paths below are relative to
`pra/Derivations/Lean/IPRADerivations/AnalyticNumberTheory/GRH/` unless stated
otherwise. The source was read; no repository Lean build was run. In particular,
the repository's word “Checked” in `GRH-CLAIMS.md` is a source status report,
not a fresh validation claim by this review.

## 1. A real constant distinction

`Completion/TerminalScalarReduction.lean` proves:

* `terminal_of_scalar` (lines 133–140): `T <= W + 10 U` implies the terminal
  formula at `r=dim=1`, `H=gp=gm=eu=el=0`, `vp=W+U`, `vm=T`.
* `scalar_of_terminal` (lines 144–154): the terminal formula, `1<=r<=dim`,
  `1<=N` and `5<=level`, implies `T <= W + 11 U`.
* `near_bound_of_scalar` (lines 159–191): the ten-unit inequality, at the
  selected arguments, is sufficient for the cofinal near power bound.

These are two one-way statements with different constants. They do not prove
an equivalence between the general terminal formula and the ten-unit target.
The existing joins in `TerminalJoinComparison`, `TerminalJoinNearBound` and
`TerminalJoinCeiling` give eleven, although they do already feed the cofinal
bound directly through the terminal formula. Therefore proving the requested
ten-unit target and closing the present terminal-based cofinal route are
slightly different tasks.

The distinction is substantive at this abstract interface. Let
`E=2 N^2 level >= 10` and take

```
r=E, dim=E+1, H=W=gp=gm=eu=el=0,
U=E, T=10E+9, vp=E^2, vm=E(10E+9).
```

The rank fraction and both volume rows hold with equality; the rounding
reserve holds; every rank/scale guard holds. Nevertheless `T-(W+10U)=9`.
Thus an arbitrarily large selected cutoff alone does not repair the generic
constant implication. This does not assert that the counterexample comes
from the actual prime remainders.

Even full rank does not suffice when the permitted rounding error is retained:
`r=dim=1`, `U=10`, `T=101`, `W=H=gp=gm=el=0`, `eu=1`, `vp=11`, `vm=101` satisfy
the rows and reserve, but fail `101<=100`.

## 2. Exact selected endpoint and three different modulus roles

Fix `s : PrimeRemainderPairedSourceConfiguration.Inputs`, and natural-number
terms `n,t,M`. The exact substitutions in `TerminalJoinNearBound.lean`
(lines 76–111) are

```
config = atNear s n t
u = length (fixedPlaces s n t)
c = totalPlaceCount n
N = selectedCutoff config u c
Q = conductor s.leftModulus n
b = weightBase Q N
Lden = logDenominator M N
Lnum = logNumerator M Q N
m = nearRank n
T = leftAmount config u c n m Lden
W = rightAmount config u c n m Lden
U = lossUnit config u c n Lnum.
```

The public guards are the two `source` judgments, `cutoffWithPlaces s t <= n`,
and `1<=M`. The selected-cutoff guards `2<=N`, `1<=Q<=N`, the appropriate
weight-base bounds and the logarithm inequality are already derived from
these guards; see `SpreadWeightLogNear.far_cutoff_guards` (112–123),
`near_log_enough` (139–147), and
`TerminalJoinNearBound.far_cutoff_and_base` (266–276).

Do not conflate:

1. the original RH modulus, which is 1 before inflation;
2. the inflated source level, `q0=18480*q`, which is 18480 even for RH;
3. the conductor `Q` used to choose the weight base, which is larger again.

In fact `Primes/Windows/PrimeRemainderAdmissibleConductor.lean:25–27` defines

```
Q = q0 * (3 * placePeriod(fieldExponent n) * 2^(fieldExponent n)).
```

The loss unit uses the totient of the near **source modulus**, not the
conductor `Q`. `nearSource` changes the cutoff of the left source, and the
source construction preserves its input modulus. The general `Inputs` and
terminal formulas contain no assertion `18480 | s.leftModulus`; that must be
retained in a reference specialization. Explicit such guards occur in
`FinalLevelCofinalPower.lean:83,192,260` and `FinalLevelCofinalLog.lean:54,105`.

The remainder formulas are literal natural terms. Write `x=var 0`,
`y=pairT N x`, `f=originalSource config config.leftModulus`,
`g=originalSource config config.rightModulus`, and
`near=nearSource config n`. Put

```
D = remainderDen near x
F = remainderDen (atCutoff f.arithmetic) y
G = remainderDen (atCutoff g.arithmetic) y
J = u * (m * Lden^4).
```

Then `TerminalScalarReduction.lean:58–104` defines

```
T = J * (u*F*G*nearPos + D*(u*G*farFNeg + c*F*farGPos))
W = J * (u*F*G*nearNeg + D*(u*G*farFPos + c*F*farGNeg))
U = (phi(q0)*c*Lnum^4) * (D*u*F*G).
```

Here the signed remainder evaluations have the exact center substitutions in
`signedAmount`: `nearPos` uses the left negative center, `nearNeg` the left
positive center, `farFNeg` the left positive center, `farFPos` the left
negative center, `farGPos` the right negative center, and `farGNeg` the right
positive center. The apparently reversed names in `T` are literal: one must
not replace this expression with an informally remembered “near minus far.”

## 3. Smallest useful arithmetic closure interface

At the selected terms above write `v=dim`, `H=height`, `ell=levelNumerator`,
`tau=translates`, `dR=dimR`, and put

```
E = 2*N^2*b
C = (E+1)*(v monus r)*ell
A = phi(q0)*c
Z = D*u*F*G
idx = tau*dR*(A*Lnum^3*Lden)*Z.
```

The existing `TerminalJoinRows.rows` is precisely

```
E*v <= (E+1)*r
10*(eu+el) <= r*U
vp + r*T + 2*r*gm <= vm + r*H + r*W + r*U + 2*r*gp + eu
v*H + 2*r*gp + vm <= vp + 9*v*U + 2*r*gm + el.
```

The general height route replaces the last row by:

```
r <= v
ell <= U
tau*dR*Lden <= 3*v*Lnum
v*H + 2*r*gp + vm <= vp + 2*idx + C + v*(ell+U) + 2*r*gm + el.
```

The final formula is `heightBudget`; the other three pay its allowances.
The literal definitions are `TerminalLongFormBudget.lean:20–23,45–47` and
`EffectiveIndexPayment.lean:45–56`. `index_charge_pay` derives
`idx<=3vU` directly from the translate count, without additional positivity
guards. `completion_budget` gives `C<=v*ell` from the rank fraction and
`r<=v`. The ordinary allowance `ell<=U` then produces the nine-unit long row.

There is a shorter equivalent height interface. Set

```
vp = r*H + r*W + r*U + 2*r*gp + eu
vm = r*T + 2*r*gm.
```

The upper row is now an identity. The height budget becomes the single
natural-number inequality

```
v*H + r*T <= r*H + r*W + r*U + 2*idx + C + v*(ell+U) + eu+el.
```

This is `TerminalJoinRows.retainedBudget` (73–75).
`height_of_retained` and `retained_of_height` (84–99) derive both directions.
Furthermore arbitrary common halves with the upper row and height budget
give this retained formula (`retained_of_upper_and_height`, 103–112).

Consequently the exact non-tautological finite contract for the existing
cofinal route consists of rank fraction, positive bounded rank, translate
count, rounding reserve, level allowance, and this retained inequality.
There is no need to instantiate a covolume name merely to state that contract.
The hard mathematical content has moved into the retained inequality; it has
not disappeared.

### A sufficient stronger interface for the requested constant ten

Strengthen just the level allowance to `2*ell<=U`. The same height budget and
the existing completion/index payments give

```
v*H + 2*r*gp + vm <= vp + 8*v*U + 2*r*gm + el.
```

Indeed the allowances total `2*idx + C + v*(ell+U) <= 6vU + 2v*ell + vU <= 8vU`.
Together with the upper row, `1<=r<=v`, the original rank fraction, `1<=N`,
`5<=b`, and the unchanged rounding reserve, this proves `T<=W+10U`.

For complete arithmetic detail, let every assumption's slack mean RHS-LHS.
Then

```
10*r*(W+10*U-T)
 = 10*upperSlack + 10*lower8Slack
   + 10*H*(v-r) + 8*U*(11*r-10*v)
   + (r*U-10*(eu+el)) + r*U.
```

Every term on the right is nonnegative. The factor `10r` is positive, so it
cancels in PRA. `original_rank_budget` already derives `10v<=11r` from the
original rank fraction and guards. This gives a five-theorem proposed Lean
module, `TerminalScalarTen.lean`, and the exact certificate checker
`verify_scalar_ten.py`. The checker passes; the Lean source is explicitly
uncompiled. No derivation of `2ell<=U` at actual parameters is being claimed.

A different exact sufficient guard retains the old lower row and pays its
codimension slack:

```
r*H + 9*v*U + eu+el <= v*H + 9*r*U.
```

Adding this to the two rows immediately gives `rT<=r(W+10U)`. This form can be
useful if the main height supplies the spare allowance. It is not automatic.

## 4. Spread selection: precisely what is still missing

Use `rho(k)=inst2 rho k x`, for an actual primitive-recursive term
`rho : PTm 2`. At

```
E = 2*N^2*b
K = floor(3*v*Lnum/(dR*Lden)),
```

the two substantive rank schemas are:

```
rankSequence:
  forall k, (k<=K -> rho(k)<=v) and
            (k<K -> rho(k)<=rho(k+1));

spreadDecay:
  forall k<K, (E+1)*rho(k)<E*v ->
    5*v*rho(k) + 2*dR*v <= 5*v*rho(k+1) + 2*dR*rho(k).
```

An earlier source-compatible statement is `spreadShare`:

```
forall k<K, (E+1)*rho(k)<E*v ->
  32*(E+1)*v*(rho(k)+dR)
    <= 32*(E+1)*v*rho(k+1)
       + (16*(E+1)*(v+rho(k))+3*v)*dR.
```

The schemas are encoded using `.all` plus guards; for fixed inputs only the
indicated bounded range has content. Sources:
`SpreadSelectionDecay.lean:100–116`,
`SpreadSelectionCount.lean:60–65`,
`SpreadSelectionShare.lean:62–71`. `spread_decay_of_share` (73–99) derives the
weaker step inequality. `geometric_decay` is already a PRA quantifier-free
induction, and its consumers derive the final rank fraction.

The required power inequality is

```
(E+1)*(5*v monus 2*dR)^K <= (5*v)^K.
```

This is **already derived at the selected parameters**, under `1<=v`,
`1<=dR`, `2dR<=5v`, by `SpreadWeightLogNear.near_decay_enough` (151–162).
The arithmetic logarithm inequality that makes it work is

```
(8*(E+1))^(5*Lden) * 3^(6*Lnum)
  <= 8^(6*Lnum) * 3^(5*Lden).
```

`near_log_enough` proves it from the public guards. Its rational base is
8/3; it is not obtained by simply treating an ordinary real logarithm as the
same primitive-recursive term. The source comments in earlier modules saying
`decayEnough` remains open are superseded by these later theorems and the
last paragraph of the `GRH-CLAIMS.md` spread-selection row (line 2850).

The rate condition `2dR<=5v` can be replaced by one-step instances of
`rankSequence`, `spreadDecay` and `rho(0)=0`.
`SpreadWeightLogRate.rate_of_first_step` (45–78), `start_of_zero` (82–90) and
`SpreadWeightLogNear.near_selection_of_first_step` (188–211) perform the
reduction. The one-step instances are stated at cutoff 1, separately from K,
to avoid assuming `1<=K` before proving the rate guard.

The resulting `selection` formula is exactly

```
E*v <= (E+1)*r and 1<=r and r<=v and tau*dR*Lden<=3*v*Lnum,
```

at `r=rho(K)`, `tau=K`; see `SpreadSelectionFamily.lean:47–49`.

There remains an essential identification obligation. These formulas do not
say that `rho(k)` is the rank of a particular matrix. An artificially constant
sequence `rho(k)=v` makes the spread antecedent false. Such a sequence cannot
be advertised as progress on the geometric theorem unless the same selected
columns satisfy the short and long estimates. A sound constructive plan must
produce a bounded table of candidate maps, define a bounded greedy search,
identify its ranks with the concrete Gaussian-rational rank routine, prove
`rho(0)=0`, and connect those columns to the determinant and prime-remainder
budgets. Rank monotonicity by itself is routine; the bounded good-map theorem
is the genuine second-moment input.

## 5. What the ceiling route asks for

`TerminalJoinCeiling.long_height_budget_of_ceiling` (149–168) derives the
actual long height budget from twelve judgments (three positivity guards
plus nine named conditions). In this paragraph use fresh polynomial/scalar
symbols `Fpoly,Gscalar`, a degree `d`, a local-cap table `Tcap`, a witness
table `Wcert`, prime cutoff `Cprime`, positive exponent `S`, slack `Kroot`,
common denominator `Dc`, completion dimension `k`, precisions `p,pCap`, and
signed exponents `a,e`. They must not be confused with the remainder terms
T,W or their denominator factors F,G.

1. `1<=d`, `1<=S`, `1<=Dc`.
2. `scalarFullRank`: the Gaussian-rational rank of the embedded
   multiplication matrix of `Gscalar` in the monic algebra defined by
   `Fpoly`, of degree d, equals d.
3. `denominatorCoverage`: the denominator of
   `norm(Fpoly,Gscalar,d)^S` is less than `Cprime`.
4. `primeCertificates Fpoly Gscalar Tcap Wcert Cprime S d`: at every prime
   below `Cprime`, the stated place table and two integral inverse
   certificates satisfy the signed local cap.
5. `finiteCapsPositive`: the numerator and denominator products of the
   degree-powered local caps are positive.
6. `archimedeanRootCap`: the root products of the multiplication matrix's
   characteristic polynomial are bounded, with slack `Kroot`, by the dth
   power of the rational ceiling of `exp((r*a+(k monus r)*e)/Dc)` at pCap.
7. `finitePlaceBudget`: the named logarithm of the local-cap product is at
   most `[d*S*Delta - S*d*(r*a+(k monus r)*e+capError)]/Dc`, with
   `Delta = vp + 2idx + C + v(ell+U) + 2r gm - (vH+2r gp+vm)`.
8. `ceilingPrecision`: `ceilingLogCost(Dc,completionExponent)*Dc
   <= capError*unit(pCap)`.
9. `readingPrecision`: `2Dc <= readError*unit(p)`.
10. `errorPrecision`: `Dc+readError*unit(p) <= d*S*el*unit(p)`.

The exact declarations are `TerminalJoinCeiling.lean:84–144` and are included
in the machine-readable interface inventory. The code does not produce any
of the polynomial, scalar or certificate terms, nor does it identify them
with the completion of the selected family. That is a construction problem,
not a missing reassociation of already-built proof terms.

The root cap and finite-place budget are represented by arithmetic schemas
for named approximations, not by bare inequalities on a single stored
floating-point approximation. Their definitions quantify over approximation
parameters. They are arithmetized, but a claim that only one finite precision
is needed requires a further consumer-specific reduction and its error
budget. The three precision payments do not by themselves manufacture the
missing cap or a modulus of continuity for an arbitrary supplied name.

## 6. Alternative named-covolume/short-column interface

`TerminalJoinNamedCovolume.lean:64–75` asks for a lower and an upper bound on
the **same** name `vol`, point and positive common denominator:

```
exp((vH+2r gp-9vU-2r gm-el)/Dc)
 <= vol(point)
 <= exp((rH+rW+rU+2r gp+eu-rT-2r gm)/Dc).
```

Together with rank and reserve this produces the terminal rows. This is an
alternative to the height-budget route, not a second independent source of
the long inequality. No producer of the covolume floor is present at terminal
data. In particular the floor for the stacked determinant cannot be attached
to the different projected observer without a proved identification.

`ShortSideCapBudget.lean:115–119` reduces the column budget to four signed
arithmetic comparisons:

```
main <= H,
T-W <= remainder,
lossNum <= U,
gain-err-bNum <= gp-gm.
```

For `a=main-remainder+lossNum+2(gain-err-bNum)`, they imply

```
r*a <= rH+rW+rU+2r gp+eu-rT-2r gm.
```

This is `shortBudget`; it supplies the only place where the abstract
per-column cap is identified with the actual near/far remainder expressions.
There are currently no concrete terms satisfying `columnIdentification`.

The two cap alternatives are:

* Exact class-coordinate tables: `ShortSideCapClass.classCaps`, plus the loss
  payment and column budget, imply the cap on `constantF(stackedDet(...))`.
  `classCaps` says that every selected column's class-summed squared norm is
  at most the exponential of its intermediate exponent.
* An approximated projected packet: `ShortSideCapNative.chainCaps`,
  `packetBounds`, `packetDistances`, chain/final exponent readbacks,
  `nativeLoss`, class/group count bounds and bounded filling entries imply
  the cap on `projectedVolume(a)(projectedPoint(...))`.

The named native predicates are defined in `ShortSideCapNative.lean:98–154`.
The complete input signature in `ShortSideCapProjected.lean:64–95` is an
exact checklist; merely citing “seesaw” does not discharge its uniform
precision, group coefficient, local loss or readback requirements.

## 7. Size and honesty of the proposed next steps

The following are estimates of implementation effort, not proof-theoretic
lower bounds or measured proof-object bytes:

| Item | Nature | Suggested effort estimate |
|---|---|---|
| Eight-unit lower row and ten-unit arithmetic comparator | Finite arithmetic, supplied proposed code | 129 source lines including documentation at delivery; arithmetic certificates checked; Lean build pending |
| Wrapper at selected cutoff using `index_charge_pay` | Mechanical substitution | Tens to low hundreds of Lean lines |
| `2*ell<=U` at actual common denominator | A real new guard; reference may have spare level/loss room | Unknown until ell is actually constructed; not justified by term naming |
| `rho` from a bounded list of rational matrices | Finite arithmetic once candidate table/bounds exist | Hundreds to a few thousand lines using existing rank APIs |
| Bounded good-map/spread statement | Substantive second-moment theorem | No defensible small estimate from current PRA code |
| Column identification and common scalar/volume construction | Substantive synchronization of all finite data | No defensible estimate before finite certificates and bounds are fixed |
| Precision/index/completion bookkeeping after those inputs | Already largely formalized | Mostly existing consumers and wrapper lemmas |

An honest result of this audit is a short explicit list of arithmetic
obligations and a concrete repair of the ten-versus-eleven interface. It is
not an unconditional proof of the scalar inequality and not a proof that PRA
cannot derive it. Non-effective syntax in the reference does not alone imply
non-finitary necessity; a bounded certificate extraction theorem would have
to supply the actual terms and bounds.
