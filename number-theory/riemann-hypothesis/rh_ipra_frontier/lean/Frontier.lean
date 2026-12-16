import Std

/-! Small independent checks for the follow-up paper.  This file has no project
imports. In particular, its theorems are not object-language PRA derivations. -/
namespace Frontier

def partners (u v : Nat) := if (3*u+v)%5 = 0 then 1 else 0

-- Constant residue of a weighted sum of diagonal fourth powers in F_3.
def cell (a : Nat → Nat) (l : Nat → Nat → Nat) (n u v : Nat) : Nat :=
  (List.range n).foldl (fun s i => (s + a i * (l i u % 3) * (l i v % 3)) % 3) 0

theorem diagonal_symmetric (a : Nat → Nat) (l : Nat → Nat → Nat) (n u v : Nat) :
    cell a l n u v = cell a l n v u := by
  unfold cell
  have h : (fun s i => (s + a i * (l i u % 3) * (l i v % 3)) % 3) =
      (fun s i => (s + a i * (l i v % 3) * (l i u % 3)) % 3) := by
    funext s i
    rw [Nat.mul_right_comm (a i)]
  rw [h]

theorem no_four_cycle (a : Nat → Nat) (l : Nat → Nat → Nat) (n : Nat) :
    ¬ (cell a l n 1 2 = partners 1 2 ∧ cell a l n 2 1 = partners 2 1) := by
  rintro ⟨h,k⟩
  have e := h.symm.trans ((diagonal_symmetric a l n 1 2).trans k)
  revert e
  decide

theorem cube_residue (x : Nat) : x^3 % 3 = x % 3 := by
  rw [Nat.pow_mod]
  have h : x%3=0 ∨ x%3=1 ∨ x%3=2 := by omega
  rcases h with t|t|t <;> rw [t] <;> decide

-- r and s are remainders over a common positive denominator t.
-- F and G are integer parts. floor(A-B) vs floor(A)-ceil(B).
theorem split_gap (F G r s t : Int) (hr : 0 ≤ r) (hr' : r < t)
    (hs : 0 ≤ s) (hs' : s < t) :
    let exact := F - G + (r-s)/t
    let split := F - (G + if s = 0 then 0 else 1)
    exact - split = if 0 < s ∧ s ≤ r then 1 else 0 := by
  dsimp only
  have ht : 0 < t := by omega
  have h : (r-s)/t = if s ≤ r then 0 else -1 := by
    split
    · exact Int.ediv_eq_zero_of_lt (by omega) (by omega)
    · exact Int.ediv_eq_neg_one_of_neg_of_le (by omega) (by omega)
  rw [h]
  split <;> split <;> split <;> omega

-- Identity for the top-slot construction with H already fixed.
theorem top_slot (D H : Nat) (h : 0 < D) :
    let k := (H+D-1)/D
    let r := (H+D-1)%D
    H+(D-1) = D*k+r ∧ r < D := by
  dsimp only
  exact ⟨by rw [Nat.div_add_mod]; omega, Nat.mod_lt _ h⟩

#print axioms no_four_cycle
#print axioms cube_residue
#print axioms split_gap
#print axioms top_slot
end Frontier
