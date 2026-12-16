import IPRADerivations.AnalyticNumberTheory.GRH.Terminal.Comparison.TerminalCompletionNormHeight

/-!
# One finite root-product query for the determinant and height consumers

Proposed extension against RH commit
161683ec208cf08df64e35d3e159e0d74dd7407f; NOT elaborated in this environment.
The proofs reproduce the relevant finite steps of the existing modules and
replace the universal `rootProductBounds` premise by its one actual query.

The determinant-approximation theorem `determinant_product` remains a
dependency. This does not construct the arithmetic completion or establish
the single root-product cap at the terminal data.

The last theorem also exposes the actual finite logarithm reading required
by the height consumer. It does not claim that an arbitrary supplied real
name can be replaced by a sample without its proved error estimates.
-/

set_option autoImplicit false

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalFiniteRootCap

open_ipra
open LeanProofs.IPRA.Analysis
open LeanProofs.IPRA.Foundations.GapDecision (zabs zabs_sq)
open GaussianCharacteristicDeterminantProduct (rootProduct tolerance determinant_product)
open GaussianRationalHorner (positive_product)
open GaussianRationalMetric (bounded bounded_to_cleared)
open GaussianRationalDistanceOrder (distance_radius_mono norm_from_distance_same)
open GaussianRationalReciprocal (bound_congr bounded_power)
open GaussianScalarDeterminant (scalarDet)
open GaussianRationalSlackRemoval (slack precision slack_removal_at)
open RationalMonicScalarNorm (norm norm_embedding embeddedMatrix multiplicationMatrix norm_nonzero_of_full_rank)
open RationalGaussianEmbedding (embed embed_represents native)
open RationalScalarPowerGaussianEmbedding (power power_embedding)
open RationalSupMetric (numeratorOf denominatorOf)
open RationalPrimeValuation (nonzero)
open RationalMonicFiniteHeight (primeCertificates norm_finite_height)
open ComplexLogarithmRemainder (normSq normSq_eval)
open GaussianCoefficientNameBounds (unit)
open GaussianPositiveRationalLogarithm (sample)
open RationalIntegerNormalization (normalize)
open RationalValueBounds (upper)
open LeanProofs.IPRA.AnalyticNumberTheory.RationalPrimeProductHeight
  (capDenominator subst_capDenominator powerCaps numeratorProduct denominatorProduct)
open TerminalLongFormBudget (heightBudget completionCost)
open TerminalCompletionNormHeight
  (normHeightNumerator normHeightDenominator completionHeightDifference paid_log_nonnegative)

variable {n : ℕ} {Γ : List (Fm PTm n)}

/-- The actual finite query. For z=det(A), d=rawDen(z), it is
`2*U*(K+1)*V*d^2+(K+1)^2*V^2*d^2`. -/
def query (A m U V K : PTm n) : PTm n :=
  precision (scalarDet A m) U V (succ K)

/-- Only one root-product estimate, at the explicit integer-gap query. -/
def capAt (A m U V K : PTm n) : Fm PTm n :=
  slack (rootProduct A m (query A m U V K)) U V K (query A m U V K)

/-- The finite determinant/root-product approximation increases the slack
coefficient by one. This reproduces the source's private finite lemma. -/
theorem determinant_with_slack (A m U V K t : PTm n)
    (hm : Γ ⊢[PRAAx] le one m) (hv : Γ ⊢[PRAAx] le one V)
    (hb : Γ ⊢[PRAAx] slack (rootProduct A m t) U V K t) :
    Γ ⊢[PRAAx] slack (scalarDet A m) U V (succ K) t := by
  let X := scalarDet A m
  let P := rootProduct A m t
  let T := tolerance A m t
  let D := pw two t
  have dt : Γ ⊢[PRAAx] le D T :=
    GaussianFactorBudget.power_monotone_length _ _ _ (le_succ_self one)
      (GaussianRootSchedule.precision_ge_index _ _ _ hm)
  have dp : Γ ⊢[PRAAx] le one D := GaussianFactorBudget.power_positive _ _ (le_succ_self one)
  have tp : Γ ⊢[PRAAx] le one T := GaussianRootSchedule.tolerance_positive _ _ _
  have common := positive_product V D hv dp
  have closeness := distance_radius_mono X P one T V (V*D) tp common
    (le_congr (one_mul _).eqSymm (.eqRefl _) (mul_le_mul_left V dt))
    (determinant_product A m t hm)
  have joined : Γ ⊢[PRAAx] bounded X (V+(U*D+K*V)) (V*D) :=
    norm_from_distance_same common closeness hb
  exact bound_congr (.eqRefl _) (by ipra_ring) (.eqRefl _) joined

/-- The universal root-product schema is not needed by this consumer. -/
theorem determinant_bound_of_single_cap (A m U V K : PTm n)
    (hm : Γ ⊢[PRAAx] le one m) (hv : Γ ⊢[PRAAx] le one V)
    (h : Γ ⊢[PRAAx] capAt A m U V K) :
    Γ ⊢[PRAAx] bounded (scalarDet A m) U V :=
  slack_removal_at (scalarDet A m) U V (succ K) hv
    (determinant_with_slack A m U V K (query A m U V K) hm hv h)

/-- The closed object-language version of the one-query determinant rule. -/
theorem single_query_closed : ([] : List (Fm PTm 0)) ⊢[PRAAx] univ 5
    (le one (var 1) ⟶ le one (var 3) ⟶
      capAt (var 0) (var 1) (var 2) (var 3) (var 4) ⟶
      bounded (scalarDet (var 0) (var 1)) (var 2) (var 3)) :=
  closeUniv 5 (.impI (.impI (.impI
    (determinant_bound_of_single_cap _ _ _ _ _ hyp2 Prf.hyp1 Prf.hyp0))))

/-- Clear a rational norm bound. The proof is copied from the source's
private `RationalMonicArchimedeanBound.cleared_bound`. -/
theorem cleared_bound (q U V : PTm n) (hv : Γ ⊢[PRAAx] le one V)
    (h : Γ ⊢[PRAAx] bounded (embed q) U V) :
    Γ ⊢[PRAAx] le (V*zabs (numeratorOf q)) (U*denominatorOf q) := by
  have e : Γ ⊢[PRAAx] normSq (native (numeratorOf q)) ≐
      zabs (numeratorOf q)*zabs (numeratorOf q) := by
    apply deriveNat
    rw [normSq_eval,zabs_sq]
    simp only [native,ComplexLogarithmRemainder.eval_re_code,
      ComplexLogarithmRemainder.eval_im_code,ZT.toZ_ofNat,Q.mk_zero,map_zero]
    ring
  have hs := bounded_to_cleared _ _ _ _ _ (RationalArgmin.denominator_positive q)
    hv (embed_represents q) h
  have lhs : Γ ⊢[PRAAx] (V*V)*normSq (native (numeratorOf q)) ≐
      (V*zabs (numeratorOf q))*(V*zabs (numeratorOf q)) :=
    (congrMul (.eqRefl _) e).eqTrans (by ipra_ring)
  exact Common.le_of_sq_le (le_congr lhs (by ipra_ring) hs)

/-- The one-query determinant bound supplies the exact norm-power cap. -/
theorem norm_power_bound_of_single_cap (F G m S U V K : PTm n)
    (hm : Γ ⊢[PRAAx] le one m) (hv : Γ ⊢[PRAAx] le one V)
    (h : Γ ⊢[PRAAx] capAt (embeddedMatrix F G m) m U V K) :
    Γ ⊢[PRAAx] le (pw V S*zabs (numeratorOf (power (norm F G m) S)))
      (pw U S*denominatorOf (power (norm F G m) S)) := by
  have rootBound := determinant_bound_of_single_cap _ _ _ _ _ hm hv h
  have normBound := bound_congr (norm_embedding F G m).eqSymm (.eqRefl _) (.eqRefl _) rootBound
  have powerBound := bounded_power _ _ _ S hv normBound
  exact cleared_bound _ _ _ (GaussianFactorBudget.power_positive _ _ hv)
    (bound_congr (power_embedding (norm F G m) S).eqSymm (.eqRefl _) (.eqRefl _) powerBound)

/-- The finite product formula now needs only the one-query root cap. -/
theorem norm_height_of_single_cap (F G T W C S m U V K : PTm n)
    (hm : Γ ⊢[PRAAx] le one m) (hv : Γ ⊢[PRAAx] le one V)
    (hx : Γ ⊢[PRAAx] nonzero (norm F G m))
    (coverage : Γ ⊢[PRAAx] lt (denominatorOf (power (norm F G m) S)) C)
    (places : Γ ⊢[PRAAx] primeCertificates F G T W C S m)
    (roots : Γ ⊢[PRAAx] capAt (embeddedMatrix F G m) m U V K) :
    Γ ⊢[PRAAx] le (pw V S*denominatorProduct (powerCaps T C m) C)
      (pw U S*numeratorProduct (powerCaps T C m) C) :=
  norm_finite_height F G T W C S m (pw U S) (pw V S) hx coverage places
    (norm_power_bound_of_single_cap F G m S U V K hm hv roots)

private theorem denominator_product_positive (T C : PTm n) :
    Γ ⊢[PRAAx] le one (denominatorProduct T C) := by
  let f : PTm 2 := capDenominator (var 1) (var 0)
  refine prod_one_le_bounded f T C (.allI (.impI ?_))
  simpa only [f,inst2,subst_capDenominator,Syn.subst_var,Matrix.cons_val_one,
    Matrix.cons_val_zero,capDenominator,PTm.subst_succ,subst_sndT,
    LeanProofs.IPRA.Foundations.MasterCertificate.subst_entry] using
    Common.one_le_succ (sndT (LeanProofs.IPRA.Foundations.MasterCertificate.entry
      (Syn.shift T) (var 0)))

/-- A fully finite lower-height contract: one root-product estimate, a
bounded prime-certificate schema, and one explicit logarithm reading.
The remaining hypotheses are exactly the algebraic/full-rank and error
conditions used in the original height consumer. -/
theorem height_budget_of_single_root_cap
    (F G T W C S m U V K p D N level ell r v H loss vp vm gp gm idx E err : PTm n)
    (hm : Γ ⊢[PRAAx] le one m) (hs : Γ ⊢[PRAAx] le one S)
    (hv : Γ ⊢[PRAAx] le one V) (hD : Γ ⊢[PRAAx] le one D)
    (rank : Γ ⊢[PRAAx]
      GaussianRationalRankNullityCriterion.rank (embeddedMatrix F G m) m m ≐ m)
    (coverage : Γ ⊢[PRAAx] lt (denominatorOf (power (norm F G m) S)) C)
    (places : Γ ⊢[PRAAx] primeCertificates F G T W C S m)
    (roots : Γ ⊢[PRAAx] capAt (embeddedMatrix F G m) m U V K)
    (pay : Γ ⊢[PRAAx] le (D+E*unit p) (((m*S)*err)*unit p))
    (read : Γ ⊢[PRAAx]
      upper (fstT (sample p (normHeightNumerator T C S m U) (normHeightDenominator T C S m V)))
        (normalize (ZT.ofNat (m*S)*completionHeightDifference N level ell r v H loss vp vm gp gm idx) D)
        E D) :
    Γ ⊢[PRAAx] heightBudget N level ell r v H loss vp vm gp gm idx err := by
  have mass := RationalDeterminantPrimeProduct.determinant_numerator_positive (multiplicationMatrix F G m) m
    (norm_nonzero_of_full_rank F G m rank)
  have product := norm_height_of_single_cap F G T W C S m U V K hm hv mass coverage places roots
  have positive : Γ ⊢[PRAAx] le one (normHeightDenominator T C S m V) :=
    Common.one_le_mul _ _ (pw_one_le hv S) (denominator_product_positive (powerCaps T C m) C)
  have sign := paid_log_nonnegative (normHeightNumerator T C S m U) (normHeightDenominator T C S m V)
    p D (m*S) E err _ positive product hD (Common.one_le_mul m S hm hs) pay read
  unfold heightBudget
  change Γ ⊢[PRAAx] le (zero+(v*H+two*r*gp+vm+zero))
    (vp+two*idx+completionCost N level ell r v+v*(ell+loss)+two*r*gm+err+zero) at sign
  exact le_congr (by ipra_ring) (by ipra_ring) sign

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalFiniteRootCap
