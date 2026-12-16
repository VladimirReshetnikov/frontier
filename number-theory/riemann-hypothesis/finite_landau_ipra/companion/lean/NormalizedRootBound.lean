import IPRADerivations.Analysis.RationalArithmetic.Complex.GaussianFieldTactics
import IPRADerivations.Analysis.RationalArithmetic.OrderBounds.GaussianRationalLowerBounds
import IPRADerivations.Analysis.Polynomials.Horner.GaussianReciprocalHorner

/-!
# Root-sum bound from a normalized positive transform

Research companion, source revision 161683ec208cf08df64e35d3e159e0d74dd7407f.
STATUS: kernel-checked with Lean 4.32.0, compiler commit
8c9756b28d64dab099da31a4c09229a9e6a2ef35. Printed theorem dependencies
are propext, Classical.choice, and Quot.sound; no sorryAx or additional
axiom occurs. See the accompanying build logs.

The normalized positive transform V already incorporates the positive
head: V = W/lam + Hp. Its agreement is with G+Hm. Consequently only Hm
needs a modulus cap. This file deliberately makes no assumption bounding
Hp and never divides by lam.

For readability the caps are nonnegative integer radii. Rational radii
can first be enlarged to integer caps. The lower factor kl/kv remains
fully rational.
-/

set_option autoImplicit false
set_option maxHeartbeats 1600000

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.NormalizedRootBound

open_ipra
open LeanProofs.IPRA.Analysis
open GaussianRationalHorner (qadd qmul canonical)
open GaussianRationalMetric (qsub bounded distanceBounded qsub_canonical)
open GaussianRationalReciprocal (bound_congr bounded_sum bounded_difference_one
  bounded_product reciprocal)
open GaussianRationalLowerBounds (lower inverse_bound reciprocal_identity_of_lower)

variable {n : Nat} {Γ : List (Fm PTm n)}

private theorem add_bound (z w A B : PTm n)
    (hz : Γ ⊢[PRAAx] bounded z A one) (hw : Γ ⊢[PRAAx] bounded w B one) :
    Γ ⊢[PRAAx] bounded (qadd z w) (A+B) one :=
  bound_congr (.eqRefl _) (by ipra_ring) (by ipra_ring)
    (bounded_sum z w A one B one (le_refl one) (le_refl one) hz hw)

private theorem from_distance (z w A E : PTm n)
    (hc : Γ ⊢[PRAAx] canonical z)
    (hw : Γ ⊢[PRAAx] bounded w A one)
    (he : Γ ⊢[PRAAx] distanceBounded z w E one) :
    Γ ⊢[PRAAx] bounded z (A+E) one :=
  bound_congr (by ipra_gauss_eq with [hc]) (.eqRefl _) (.eqRefl _)
    (add_bound w (qsub z w) A E hw he)

/-- A real normalized-transform cap from the already bounded real model.
Positivity is used later for phase domination; the cap itself is a
triangle inequality and contains no positive-head modulus. -/
theorem real_transform_bound (V Gr Hm Cr Bm Er : PTm n)
    (hV : Γ ⊢[PRAAx] canonical V)
    (hGr : Γ ⊢[PRAAx] bounded Gr Cr one)
    (hHm : Γ ⊢[PRAAx] bounded Hm Bm one)
    (agree : Γ ⊢[PRAAx] distanceBounded V (qadd Gr Hm) Er one) :
    Γ ⊢[PRAAx] bounded V (Cr+Bm+Er) one :=
  from_distance V (qadd Gr Hm) (Cr+Bm) Er hV
    (add_bound Gr Hm Cr Bm hGr hHm) agree

/-- The normalized model has a cap without a cap on the positive head. -/
theorem germ_bound (V Hm G Bv Bm Eo : PTm n)
    (hG : Γ ⊢[PRAAx] canonical G)
    (hV : Γ ⊢[PRAAx] bounded V Bv one)
    (hHm : Γ ⊢[PRAAx] bounded Hm Bm one)
    (agree : Γ ⊢[PRAAx] distanceBounded G (qsub V Hm) Eo one) :
    Γ ⊢[PRAAx] bounded G (Bv+Bm+Eo) one :=
  from_distance G (qsub V Hm) (Bv+Bm) Eo hG
    (bounded_difference_one hV hHm) agree

private theorem product_identity (G C k Su St : PTm n) :
    Γ ⊢[PRAAx]
      qadd (qsub (qsub G (qsub C (qmul k (qsub Su St)))) G) C ≐
        qmul (qsub Su St) k := by
  ipra_gauss_eq

private theorem cancel_lower (d k A kl kv : PTm n)
    (hd : Γ ⊢[PRAAx] canonical d)
    (hkl : Γ ⊢[PRAAx] le one kl) (hkv : Γ ⊢[PRAAx] le one kv)
    (low : Γ ⊢[PRAAx] lower k kl kv)
    (prod : Γ ⊢[PRAAx] bounded (qmul d k) A one) :
    Γ ⊢[PRAAx] bounded d (A*kv) kl :=
  bound_congr
    ((GaussianReciprocalHorner.qmul_associative _ _ _).eqTrans
      ((GaussianRationalSyntheticDivision.qmul_congr (.eqRefl d)
        (reciprocal_identity_of_lower k kl kv hkl hkv low)).eqTrans
          (GaussianReciprocalHorner.qmul_one_right d hd)))
    (.eqRefl _) (by ipra_ring)
    (bounded_product _ _ A one kv kl (le_refl one) hkl prod
      (inverse_bound k kl kv hkl hkv low))

/--
`|Su| <= Bt + (E2+Bv+Bm+Eo+Bc)*kv/kl`.

The hypotheses are explicit normalized-transform bound and agreement,
negative-head bound, pole-model agreement, regular-part and twisted-root
bounds, and a lower bound on the factor. There is no positive-head cap,
no sign inference off the axis, and no root-count factor.
-/
theorem normalized_two_sided (V Hm G C k Su St Bv Bm Eo E2 Bc Bt kl kv : PTm n)
    (hG : Γ ⊢[PRAAx] canonical G) (hSu : Γ ⊢[PRAAx] canonical Su)
    (hkl : Γ ⊢[PRAAx] le one kl) (hkv : Γ ⊢[PRAAx] le one kv)
    (hV : Γ ⊢[PRAAx] bounded V Bv one)
    (hHm : Γ ⊢[PRAAx] bounded Hm Bm one)
    (agree : Γ ⊢[PRAAx] distanceBounded G (qsub V Hm) Eo one)
    (model : Γ ⊢[PRAAx] distanceBounded G (qsub C (qmul k (qsub Su St))) E2 one)
    (low : Γ ⊢[PRAAx] lower k kl kv)
    (regular : Γ ⊢[PRAAx] bounded C Bc one)
    (twisted : Γ ⊢[PRAAx] bounded St Bt one) :
    Γ ⊢[PRAAx] bounded Su
      (Bt*kl+(E2+(Bv+Bm+Eo)+Bc)*kv) kl := by
  have bG := germ_bound V Hm G Bv Bm Eo hG hV hHm agree
  have bK : Γ ⊢[PRAAx] bounded (qmul (qsub Su St) k)
      (E2+(Bv+Bm+Eo)+Bc) one :=
    bound_congr (product_identity G C k Su St) (.eqRefl _) (.eqRefl _)
      (add_bound _ _ _ _ (bounded_difference_one model bG) regular)
  have bD := cancel_lower (qsub Su St) k (E2+(Bv+Bm+Eo)+Bc) kl kv
    (qsub_canonical Su St) hkl hkv low bK
  exact bound_congr (by ipra_gauss_eq with [hSu]) (by ipra_ring) (by ipra_ring)
    (bounded_sum St (qsub Su St) Bt one _ kl (le_refl one) hkl twisted bD)

#print axioms real_transform_bound
#print axioms germ_bound
#print axioms normalized_two_sided

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.NormalizedRootBound
