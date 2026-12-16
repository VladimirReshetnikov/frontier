import Std

/- Arithmetic of the filtered determinant estimate, tariff and rank recurrence.
   The linear algebra and realization hypotheses are dealt with separately in the paper. -/
set_option autoImplicit false
set_option maxHeartbeats 1500000
namespace LastMile

theorem filtered_mono (e e' t t' : Int) (image : e' - e ≤ t - t') :
    e' + t' ≤ e + t := by omega

theorem filtered_quotient (ordJ ordT ordDY ordS t : Int)
    (proj : ordJ = ordDY + ordS) (cost : t = ordT - ordS) :
    ordDY - t = ordJ - ordT := by omega

theorem defect_nonneg (ordB ordT ordTY ordN ordS : Int)
    (proj : ordT + ordB = ordTY + ordN) (incl : ordS ≤ ordN) :
    ordTY - (ordT - ordS) ≤ ordB := by omega

theorem tariff (a b c w k v : Int) (a0 : 0 < a)
    (lhs : a * ((k - 1) + w) + b < c)
    (est : c ≤ a * (v + w) + b) : k ≤ v := by
  apply Classical.byContradiction
  intro h
  have bad := Int.mul_le_mul_of_nonneg_left
    (show v+w ≤ k-1+w by omega) (show 0 ≤ a by omega)
  omega

theorem contract (gap : Nat → Nat) (a b v : Nat)
    (zero : gap 0 = v) (step : ∀ j, b * gap (j+1) ≤ (b-a) * gap j) (j : Nat) :
    b^j * gap j ≤ (b-a)^j * v := by
  induction j with
  | zero => simp [zero]
  | succ j ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_assoc]
    refine Nat.le_trans (Nat.mul_le_mul_left _ (step j)) ?_
    rw [← Nat.mul_assoc, Nat.mul_comm (b^j), Nat.mul_assoc, Nat.mul_comm ((b-a)^j),
      Nat.mul_assoc]
    exact Nat.mul_le_mul_left _ ih

theorem rankFraction (g b a j K v r : Nat) (hb : 0 < b)
    (gs : g + r = v) (c : b^j * g ≤ (b-a)^j * v)
    (stop : (K+1) * (b-a)^j ≤ b^j) :
    K*v ≤ (K+1)*r := by
  have h := Nat.le_trans (Nat.mul_le_mul_left (K+1) c)
    (by rw [← Nat.mul_assoc]; exact Nat.mul_le_mul_right v stop :
      (K+1)*((b-a)^j*v) ≤ b^j*v)
  rw [← Nat.mul_assoc, Nat.mul_comm (K+1), Nat.mul_assoc] at h
  have h' := Nat.le_of_mul_le_mul_left h (Nat.pow_pos hb)
  rw [← gs, Nat.mul_add, Nat.add_mul, Nat.one_mul]
  rw [Nat.add_mul, Nat.one_mul] at h'
  omega

#print axioms filtered_mono
#print axioms filtered_quotient
#print axioms defect_nonneg
#print axioms tariff
#print axioms contract
#print axioms rankFraction
end LastMile
