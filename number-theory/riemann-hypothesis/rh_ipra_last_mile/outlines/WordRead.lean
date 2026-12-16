import IPRADerivations.Algebra.FiniteSeries.WordProjection
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaJetWords
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaComparison

/- Candidate code based on ec9cf1353279. Not elaborated in the RH project.
   The original jet identity, weighted expansion, and coefficient integrality
   must be supplied separately. The transfer below is used before applying
   the outer common normalization, so it has no denominators. -/
set_option autoImplicit false
set_option maxHeartbeats 4500000
set_option maxRecDepth 9400

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalNullFrame.LiftSubst.Theta

open_ipra
open LeanProofs.IPRA.Analysis
open LeanProofs.IPRA.Algebra.FiniteSeries
open LeanProofs.IPRA.Foundations.KroneckerDegrees (word)
open LeanProofs.IPRA.Foundations.MasterCertificate (entry)
open LeanProofs.IPRA.Foundations.SequenceComposition (entry_congr)
open LeanProofs.IPRA.Foundations.ModelCompleteness (PRAModel)
open LeanProofs.ConciseIPRA
open Primes (prime)
open TerminalJetExponential (scales)
open HeckeColengthResidueSums (scalarVector)
open TerminalContext (Uses close)
open TerminalModelGuard (theory maximal)
open TerminalRateAccount (prepend item)
open MinorSubst (degreeWord volume)
open GaussianRationalSyntheticBounds (natCode)
open RationalArithmetic (multiply)
open RationalDeterminantPrimeIntegral (integral)

variable {n : ℕ} {Γ : List (Fm PTm n)}

-- First move the perturbation, then read the resulting series by the raw word.
theorem word_transfer_at_plain (p k F R S X U D I C d L W A E j : PTm n)
    (hp : Γ ⊢[PRAAx] prime p) (hs : Γ ⊢[PRAAx] scales p D I C)
    (hq : Γ ⊢[PRAAx] le two (pw p k)) (hF : Γ ⊢[PRAAx] le one F)
    (hR : Γ ⊢[PRAAx] lt R (pw (pw p k) F))
    (root : Γ ⊢[PRAAx] monicPower (pw p k) F R S X D ≐ scalarVector (pw p k) F p U)
    (sA : Γ ⊢[PRAAx] jetSupport wordMask (pairT d L) (pw p k) F (wordLength d L) A)
    (sE : Γ ⊢[PRAAx] jetSupport wordMask (pairT d L) (pw p k) F (wordLength d L) E)
    (hA : Γ ⊢[PRAAx] wordOrder d L (pw p k) F A two)
    (hE : Γ ⊢[PRAAx] wordOrder d L (pw p k) F E two)
    (hj : Γ ⊢[PRAAx] word d L j d) (hd : Γ ⊢[PRAAx] le d d) :
    let q := pw p k
    let N := wordLength d L
    let m := quo d two
    let B := jetPerturbation p k F R S X I N E
    let T := jetCorrection p k F R S X U C N E m
    let left := jetMul q F R S N W (jetExponential p k F R S X d N (jetAdd q F N A B) m)
    let right := jetMul q F R S N (jetMul q F R S N W T) (jetExponential p k F R S X d N A m)
    Γ ⊢[PRAAx] entry left (wordIndex d L j d) ≐ entry (wordProjection d L right) j := by
  intro q N m B T left right
  have tr := word_transfer_prefactor p k F R S X U D I C d L W A E hp hs hq hF hR root sA sE hA hE
  exact (entry_congr tr (.eqRefl (wordIndex d L j d))).eqTrans
    (word_projection_read d L right j d hj hd).eqSymm

-- Combine the two independent equalities and their transferred middle term.
-- Use Q0 for the normalized original jet, Q1 for the normalized corrected jet.
-- Each returns one term for a plain word j and an algebra coordinate l.
theorem comparison_of_readouts {M : PRAModel} {x : M.V}
    (a : FamilyNetwork 1) (b D d : PTm 1) (G : PTm 2)
    (hi : ∀ j : PTm 1, degreeWord d (volume a.Q b a.m) j d ∈ theory M x →
      integral a.p (multiply (natCode (pw a.p (d+d))) (inst2 G j (var 0))) ∈ theory M x)
    (positive : le one d ∈ theory M x →
      ∃ (F R S X U V W Λ : PTm 1) (Q0 Q1 : PTm 1 → PTm 1 → PTm 1),
        let q := pw a.p (d+d)
        le one F ∈ theory M x ∧ lt R (pw q F) ∈ theory M x ∧
        (monicPower q F R S X D ≐ scalarVector q F a.p U) ∈ theory M x ∧
        (monicMul q F R S U V ≐ unit (monicPacket q F R S)) ∈ theory M x ∧
        ∀ j l : PTm 1, degreeWord d (volume a.Q b a.m) j d ∈ theory M x →
          lt l F ∈ theory M x →
          (Q0 j l ≐ entry (target a.p d F R S (inst2 G j (var 0))) l) ∈ theory M x ∧
          (Q0 j l ≐ Q1 j l) ∈ theory M x ∧
          (Q1 j l ≐ coefficient a b D d F R S X V W Λ j l) ∈ theory M x) :
    comparison a (theory M x) b D d G := by
  refine ⟨hi, ?_⟩
  intro hd
  obtain ⟨F,R,S,X,U,V,W,Λ,Q0,Q1,hF,hR,root,inv,rows⟩ := positive hd
  refine ⟨F,R,S,X,U,V,W,Λ,hF,hR,root,inv,?_⟩
  intro j l hj hl
  obtain ⟨orig,move,read⟩ := rows j l hj hl
  have nil : Uses (theory M x) [] := by simp [Uses]
  have ctx := prepend read (prepend move (prepend orig nil))
  exact close (maximal M x) ctx
    ((item ctx 0).eqSymm.eqTrans ((item ctx 1).eqSymm.eqTrans (item ctx 2)))

#print axioms word_transfer_at_plain
#print axioms comparison_of_readouts
end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalNullFrame.LiftSubst.Theta
