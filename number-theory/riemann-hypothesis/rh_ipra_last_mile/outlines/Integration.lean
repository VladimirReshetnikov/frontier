import IPRADerivations.AnalyticNumberTheory.GRH.Completion.OrdinaryQueryLocalNorms
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaJetProduct
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaSelector
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingFiniteSelector

/- Candidate integration proofs against 3e8473d9eeee. NOT elaborated with the project.
   This is deliberately outside the repository. No unconditional RH theorem is claimed. -/
set_option autoImplicit false
set_option maxHeartbeats 3500000
set_option maxRecDepth 9000

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH
namespace TerminalNullFrame.LiftSubst.Theta

open_ipra
open LeanProofs.IPRA.Analysis
open LeanProofs.IPRA.Algebra.FiniteSeries
open Primes (prime)
open TerminalJetExponential (scales)
open HeckeColengthResidueSums (scalarVector)

variable {n : ℕ} {Γ : List (Fm PTm n)}

def stride (d u : PTm n) := pw (succ d) u
def address (d u j t : PTm n) := j + stride d u * t
def storage (d u : PTm n) := stride d u * succ d

-- The floor-division lemma may be separated from the ring calculation.
-- hd follows from d = m+m or d = succ (m+m).
theorem storage_bound (d u m : PTm n)
    (hd : Γ ⊢[PRAAx] le (succ d) (two * succ m)) :
    Γ ⊢[PRAAx] le (storage d u) (two * stride d u * succ m) := by
  unfold storage
  ipra_le 𝔞 (stride d u) * sl hd

theorem packed_transfer (W p k F R S X U D I C d u A E m : PTm n)
    (hp : Γ ⊢[PRAAx] prime p) (hs : Γ ⊢[PRAAx] scales p D I C)
    (hq : Γ ⊢[PRAAx] le two (pw p k)) (hF : Γ ⊢[PRAAx] le one F)
    (hR : Γ ⊢[PRAAx] lt R (pw (pw p k) F))
    (root : Γ ⊢[PRAAx] monicPower (pw p k) F R S X D ≐ scalarVector (pw p k) F p U)
    (hm : Γ ⊢[PRAAx] le (m+m) d)
    (hd : Γ ⊢[PRAAx] le (succ d) (two * succ m))
    (hA : Γ ⊢[PRAAx] jetVanish (pw p k) F (storage d u) A (two * stride d u))
    (hE : Γ ⊢[PRAAx] jetVanish (pw p k) F (storage d u) E (two * stride d u)) :
    let q := pw p k
    let N := storage d u
    let B := jetPerturbation p k F R S X I N E
    Γ ⊢[PRAAx] jetMul q F R S N W (jetExponential p k F R S X d N (jetAdd q F N A B) m) ≐
      jetMul q F R S N (jetMul q F R S N W (jetCorrection p k F R S X U C N E m))
        (jetExponential p k F R S X d N A m) :=
  jet_transfer_prefactor W p k F R S X U D I C d (storage d u) A E (two * stride d u) m
    hp hs hq hF hR root hm hA hE (storage_bound d u m hd)

#print axioms storage_bound
#print axioms packed_transfer
end TerminalNullFrame.LiftSubst.Theta

namespace TerminalDeterminantProduct
open_ipra
open LeanProofs.IPRA.Analysis

variable {n : ℕ} {Γ : List (Fm PTm n)}

-- Target for the row computation. k, e, t, g, q here are SIGNED values
-- (gain, carry cost, auxiliary-adjusted row cost, metric order, Gram order).
def stackFee (H S h r m X L : PTm n) (k e t g : ZT n) :=
  ZT.ofNat (h*r)*(ZT.ofNat (m*X*H)-ZT.ofNat L-ZT.ofNat (two*S*H)*k) +
  ZT.ofNat (H*S)*(ZT.ofNat two*(e+t)-g)

theorem principal_of_stack (H S h r m X L : PTm n) (k e t g q : ZT n)
    (hv : Γ ⊢[PRAAx] zle (g + ZT.ofNat two*(ZT.ofNat (h*r)*k-e-t)) q) :
    Γ ⊢[PRAAx] principalBound (h*H) r m X H L S h q
      (stackFee H S h r m X L k e t g) := by
  unfold principalBound stackFee
  ipra_zle 𝔞 (H*(S*(h*H))) * zsl hv

#print axioms principal_of_stack
end TerminalDeterminantProduct

namespace OrdinaryInvolutionBounded
open_ipra
open LeanProofs.IPRA.Analysis
open RHEndpointUnit (cutoff)

-- Explicitly conditional. The producer at the two cutoffs is the main open problem.
theorem close_two_queries
    (supply : ∀ y : PTm 1, (y = cutoff ∨ y = two * cutoff) → localNorms y) :
    ([] : List (Fm PTm 0)) ⊢[PRAAx] Riemann.RiemannIPRA.RH :=
  rh_of_local_norms (supply _ (.inl rfl)) (supply _ (.inr rfl))

#print axioms close_two_queries
end OrdinaryInvolutionBounded
end LeanProofs.IPRA.AnalyticNumberTheory.GRH
