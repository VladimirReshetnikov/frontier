# Final interface and source-hypothesis audit

Snapshot: `161683ec208cf08df64e35d3e159e0d74dd7407f`.
All formulas below are intended as object-level derivations except the explicit Lean quantifier over the length term `L`. Code snippets describe the integration contract; they are not a compiled module. See the paper for the proofs and the distinction between source-reported and new candidate derivations.

## 1. Exact fine-column antecedent

`FinePositionVertical.fine_vertical_margin` expects (within its ambient context, with the same object programs as the margin producer):

```lean
bounds : Γ ⊢[PRAAx] twoSidedSchema (vertPoint J S a1)
  (closedNum a D
    (transferNum (succ (count q)) one S (closeNum (num 16) q J B) Ek Gn S)
    (transferDen S Ek S) (num 16) one S
    (pw (charCap q J) (succ (count q))))
  (closedDen D (transferDen S Ek S) S)
  q J k kp N Dn Nm x
```

For the mirror formula use `mirrorPoint J S a1` and the corresponding `fine_mirror_margin` theorem. In the proposed design `D = D_r`, `Gn = G`, `N = G` evaluated at the outer datum, `Dn = one`. `B` here is the reciprocal factor margin budget (not the real-foot transport disk cap). The consequent `twoSidedStage` is the `bounded` formula on the root sum of `append (untwistedRoots ...) (PrincipalTaylorSplit.roots ...)` at the current mesh point. The antecedent of `twoSidedSchema` is exactly `allBelow` of the table values on the *outer* mesh with these margin programs. The internal refinement is private to the construction of this consequent. In particular, do not pass the refined path to `VerticalSchemaLift.verticalSchema` unchanged: it requires its chain to have the same centres as the outer mesh.

### Named arguments of the column consumer

| Name | Requirement | Source / proposed discharge |
|---|---|---|
| `hj` | j ≤ Nm | bound variable in column introduction |
| `hq` | q = succ (pred q) | q = 18480 |
| `hk` | 550 ≤ k | nonprincipal stage chosen after uniform floor |
| `hsp` | principal status = 1 | report-stage success with length guards |
| `hD`, `hEk`, `hB`, `ha`, `hU` | respective positivity | arithmetic envelopes |
| `eS` | S = 2*t*(Gn+1) | choose common multiple |
| `ht` | 2048*U*M^(count q+1)*D*4^(U*(Gn+1)) ≤ t | lower-only mesh payment |
| `hNmS` | Nm ≤ U*S | Nm = (J+2)*S |
| `ed` | 2*a1 = S+d | lo = S/2 |
| `hr` | a1 ≤ 4*S | hi < S |
| `hUJ` | U² ≤ 127*(J+12)² | U = J+2 |
| `start` | real-foot margin a/D | existing conditional real segment |
| `hEk1`, `hEk2` | Ek ≤ 2^(k+1), 2^(kp+1) | split stage / eventual length |
| `hBfloor` | D*2*4^(U*(Gn+1))*M^(count q) ≤ B | choose B_s=2 D_v M^c, also pays interior refinement |
| `small` | 2*B ≤ Ek | lower-only Ek |
| `hEkN` | (count q+1)*closeNum(16,q,J,B) ≤ Ek | lower-only Ek |
| `hDn`, `hN` | 1 ≤ Dn, N ≤ Gn*Dn | Dn=1, N=Gn |
| `bounds` | exact two-sided schema above | new continuation; not proved |

The conclusion for every `j ≤ Nm` is margin `a/(D*2*4^(U*(Gn+1)))`.

## 2. Grid and closed judgment

For each cutoff `y = cutoff` or `two*cutoff`, let `J = reportJT one y`, and keep `L0 k S lo hi a Dv : PTm 1` fixed over the meta-level length term. Required output:

```lean
upper : ∀ L : PTm 1, (unitContext ⊢[PRAAx] le L0 L) →
  (unitContext ⊢[PRAAx] gridMargin towerLevel J k
    (reportSplitStage towerLevel J L) S lo hi ((J+two)*S) a Dv)
mirror : ∀ L : PTm 1, (unitContext ⊢[PRAAx] le L0 L) →
  (unitContext ⊢[PRAAx] gridMarginMirror towerLevel J k
    (reportSplitStage towerLevel J L) S lo hi ((J+two)*S) a Dv)
```

Side conditions, written for a generic cutoff y (`T = reportLT cutoff`, `gap = gapDenominator T`, `M = charCap towerLevel J`, `c = count towerLevel`):

```lean
hSg : unitContext ⊢[PRAAx] le (num 40) S
hD  : unitContext ⊢[PRAAx] le one Dv
hlo : unitContext ⊢[PRAAx] le
  ((num 16*T)*(gap*lo+num 15*S))
  ((num 8*T+one)*(gap*S)+(num 16*T)*gap)
hhi : unitContext ⊢[PRAAx] le
  (stripWidth one J (J+num 8)*S)
  (stripWidth one J (J+num 8)*hi+S)
room : unitContext ⊢[PRAAx] le
  (two*((num 8*(num 10*M)*two)*(Dv*pw M c))) (a*S)
```

The paper chooses `lo=S/2`, `hi=S-S/(N+1)` with divisibility guards and `N+1 ≥ stripWidth one J (J+num 8)`. `hlo` follows from `16*T*15 ≤ gap`, the consumer's own cut-gap payment. `room` is `320*M^(c+1)*Dv ≤ a*S`. After constructing both signs at both cutoffs with their side conditions, invoke `StripGridFinal.rh_of_strip_grid_eventually`. If only the precise `stripLength y Dv` stage is available, use `rh_of_strip_grid_at` instead; no length-independent grid constants may be chosen using that stage. The grid formula is exactly `gridLower (characterTable ...) ...` and its mirror; use `GridCoverSchema.grid_of_columns` and `grid_mirror_of_columns` (with `column_of_rows`/`column_mirror_of_rows` if needed).

## 3. Real engine hypotheses, not discharged here

`HeadGermAgreement.headed_agreement`: `srcF`, `srcG`, `clock`, `unitAtNodes`, `scalar` (node-source and cofinal near bounds); `hA`, `path` (`headedPathInputs`); `overlap` (headed stage one vs the stage-zero actual window, not supplied by a generic pole-chart overlap); `hu`, `hv`, `hw`, `final`, `room`, `hT`, `margin`, `hc1`. The output is `innerAgreement` at `P_r ∸ (d+1)`.

`SegmentContinuationJoin.continuationStage` includes these premises and additionally:
- Last headed and anchor `diskCap` at radius `R`, with `2 ≤ R`; external cutoff `L_h+1 ≤ externalCutoff`; head `kernelCap`.
- Negative real anchor rate equation, `1 ≤ Rk`, `1 ≤ Bk`, `Ak ≤ Rk*Bk`, `1 ≤ pk`, initial scalar positivity, `1 ≤ ll,ld`, final scalar lower bound. The needed lower bound must hold uniformly as `P_r` is raised, or replace it with direct relative precision payments.
- `1 ≤ e,F`, `2 ≤ Jg`, centre canonicity, `polarApart`, `polarBounds`; two `logMean` identifications of `q0` and `κ` at `r0` and `chartOne r0`; `weightsFrom` for both pole lists; both lists apart from `r0` and `chartOne r0`; centre apart from `chartOne r0`.
- Factor-number canonicity, positivity and upper/lower bounds, separate regular-part separations and coefficient bounds, equality of final centre with real mesh point, real geometry, two error payments `(p1),(p2)`, `hratio`, `hBm`; actual list identification `eRu` and real twisted bound `twisted`.
- The source `continuationSchema` supplies this conjunction under real `allBelow` only. To obtain foot agreement at the last real index (or start), prove the corresponding separate real engine instance using the completed real margins; the real margin induction itself does not supply that endpoint agreement.

New `RealFootNormalized` obligations: uniform real margin, `character_close_schema` (all `hq,hk,hsp,hx,hxρ,hDc,hD,hB,hEk,hEk1,hEk2,caps,low,floor,small` plus summed-error payment), product logarithmic derivative and canonical root sum; uniform real twisted, regular, factor and **both** head masses, not only negative head; positive anchor normalization and relative error. Uniformity required in `L`, in all grid feet, and in real precision where appropriate. Head kernel guard, external cutoff, and source clock conditions remain analytic/arithmetic input obligations.

## 4. Vertical stage audit and replacement

The old `VerticalSchemaStage.verticalStage` conjunction is tied to the same-mesh per-node cap format. We propose to replace the window supplier and the same-mesh lift, not merely instantiate that conjunction with different numbers. Here are its exact groups, and their required counterparts:

| Source conjuncts / group | Replacement or remaining condition |
|---|---|
| `1 ≤ e,F`, `e*F0 ≤ F`, `polarBounds`, radius reaches `U*2*2F ≤ e*V`, `U*3*2F ≤ 4eV`, `2 ≤ Jg`, `U*Jg*F ≤ 8eV`, `polarCap ≤ Ag` | Choose local fixed chart geometry and common separation after outer mesh and L. The untwisted separation is derived from past margins using `FinePositionApart`; the rest is independent input. |
| `1 ≤ R,Wd`, `Kp(x) = anchorDegree R qd`, head `summandsBounded` at radius R, bounds on κ, `1 ≤ Λ`, head/anchor caps involving `3^(2R)` | Use separate fixed radii for head/anchor caps, common R only in addition law. Positive head masses and phase powers provide stage caps; upper and lower anchor powers required. |
| `2*(Ag+Am+Ap+Ah) ≤ unit b` | choose before phase precision |
| `1 ≤ Wdw`, window arguments bounded by R | mass format and selected prefix; no node-count cap |
| `verticalInputs` | replace with mass-side inputs whose cap is proved by the real moment majorant; keep finite overlap error |
| `vertRestInputs` | pole, head, anchor and product overlaps at the actual stage demands, with separated radii; all chart length and step equations |
| `clockInputs` | conservative PR horizon, prove actual inequalities; phase precision ≥ fixed square threshold |
| initial `innerAgreement` at `horizon D i P zero x` | normalized rescaled tail, degree-down and turn; `P_r` lower bounds only |
| `binaryLength(Kp+1) ≤ P`, `1 ≤ Bd`, `i ≤ 2^qd`, window `positiveTerms`, `imaginaryTerms`, stage-zero centre bound | Kp fixed after phase precision, terminal demand with exit bits, pure imaginary turn, phase guard and B0 from real margin; retained mass ≤ original |
| `1 ≤ Bpd,Bmd`, final head centre bounds | `3 H_r^+`, `3 H_r^-` from positivity and phase powers |
| `1 ≤ ll,ld`, final anchor lower bound | normalized starting scalar 1, new finite lower power ≥1/2 |
| `restApart`, `logMean` identities at r0 and chartOne, `weightsFrom` both sides, both lists apart from r0 and chartOne, centre apart from chartOne | unchanged actual pole dictionary identities, separations, explicit pole clearance |
| `1 ≤ kl,kv,Bcd`, `bounded regular Bcn Bcd`, `lower factor kl kv`, `1 ≤ Btd`, `bounded twisted root sum Btn Btd` | fixed outer regular/twisted bounds and inverse factor cap; no dependence on future margin |
| cleared `twoSidedNum*Dn ≤ N*twoSidedDen` | Proposition 4.2 of paper, choose G before mesh |
| outer `apart`, `steps`, `eRu` of `two_sided_stage_of_vertical` | refined path apartness for centres only through current outer index; exact coordinate and list identifications |

The old `verticalStage` uses `i` for both the outer index and the transport stage count. The replacement uses `T_j = j*S_i/S`, then maps the final centre back to the exact external point. For the internal chain apply `VerticalMassAgreement.mass_centre_agreement`/`VerticalAgreementCentre` with the modified side suppliers. Use `VerticalBoundAbstract.window_two_sided` and the root-list equality, then return `twoSidedStage` at the **outer** index. New bound and schema wrappers have not been elaborated.

## 5. Acceptance criteria

1. `root_modulus_of_log_margin` and `forward_window_bound` elaborate as judgments over arbitrary terms; no axioms or semantic shortcuts.
2. The real source and margin supplier produces all required fixed envelopes. This is a distinct analytic gate.
3. The scaled tail and degree-down theorem is valid for every degree `d >= K_v`, without `d-K_v` in the right-hand precision guard.
4. Uniform normalized window cap B0 and fixed transport cap B are different quantities. Neither future mesh size nor local pole separation is used to define G.
5. The vertical degree is fixed before real precision; all stage guard proofs use actual PR terms and bounded object-level schemas. No proof relies on numeric tests.
6. Both grid formulas have terms independent of the arbitrary principal length L. The final RH theorem is invoked only after these and all stated side conditions are derivations.
