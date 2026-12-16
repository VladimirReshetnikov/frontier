import Std
/- Standard arithmetic underlying the proposed PRA word address.
   No dependency on Mathlib or the RH repository. -/
set_option autoImplicit false
namespace LastMile.Packing

def mass : List Nat → Nat
  | [] => 0
  | x::xs => x + mass xs

def code (b : Nat) : List Nat → Nat
  | [] => 0
  | x::xs => x + b * code b xs

inductive Plus : List Nat → List Nat → List Nat → Prop
  | nil : Plus [] [] []
  | cons {xs ys zs : List Nat} (x y : Nat) (t : Plus xs ys zs) :
      Plus (x::xs) (y::ys) ((x+y)::zs)

theorem mass_plus {x y z : List Nat} (t : Plus x y z) :
    mass z = mass x + mass y := by
  induction t with
  | nil => rfl
  | cons x y _ ih => simp only [mass, ih]; omega

theorem code_plus (b : Nat) {x y z : List Nat} (t : Plus x y z) :
    code b z = code b x + code b y := by
  induction t with
  | nil => rfl
  | cons x y _ ih => simp only [code, ih, Nat.mul_add]; omega

theorem bound (d : Nat) (x : List Nat) (h : mass x ≤ d) :
    code (d+1) x < (d+1)^x.length := by
  induction x with
  | nil => simp [code]
  | cons a x ih =>
    simp only [mass] at h
    have low := Nat.mul_le_mul_left (d+1) (show code (d+1) x + 1 ≤ (d+1)^x.length from ih (by omega))
    rw [Nat.mul_add, Nat.mul_one] at low
    rw [code, List.length_cons, Nat.pow_succ, Nat.mul_comm ((d+1)^x.length)]
    omega

theorem uniqueDigits (d : Nat) (x y : List Nat) (hx : mass x ≤ d) (hy : mass y ≤ d)
    (hl : x.length = y.length) (he : code (d+1) x = code (d+1) y) : x = y := by
  induction x generalizing y with
  | nil => simpa using hl.symm
  | cons a x ih =>
    cases y with
    | nil => simp at hl
    | cons b y =>
      simp only [mass] at hx hy
      simp only [List.length_cons, Nat.succ.injEq] at hl
      simp only [code] at he
      have e := congrArg (fun n => n % (d+1)) he
      have hab : a = b := by
        simpa only [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (show a < d+1 by omega),
          Nat.mod_eq_of_lt (show b < d+1 by omega)] using e
      subst b
      have p := Nat.eq_of_mul_eq_mul_left (Nat.succ_pos d) (Nat.add_left_cancel he)
      rw [ih y (by omega) (by omega) hl p]

def addr (d u : Nat) (x : List Nat) := code (d+1) x + (d+1)^u * mass x

theorem addAddr (d u : Nat) {x y z : List Nat} (t : Plus x y z) :
    addr d u z = addr d u x + addr d u y := by
  simp only [addr, code_plus _ t, mass_plus t, Nat.mul_add]
  omega

theorem keep_iff (d : Nat) (x : List Nat) :
    addr d x.length x < (d+1)^x.length * (d+1) ↔ mass x ≤ d := by
  let B := (d+1)^x.length
  change code (d+1) x + B * mass x < B * (d+1) ↔ _
  constructor
  · intro e
    by_cases h : mass x ≤ d
    · exact h
    · have := Nat.mul_le_mul_left B (show d+1 ≤ mass x by omega)
      omega
  · intro h
    have h₁ : code (d+1) x < B := bound _ _ h
    have h₂ := Nat.mul_le_mul_left B h
    rw [Nat.mul_add, Nat.mul_one]
    omega

theorem uniqueAddr (d u : Nat) (x y : List Nat) (hx : mass x ≤ d) (hy : mass y ≤ d)
    (lx : x.length = u) (ly : y.length = u) (eq : addr d u x = addr d u y) : x = y := by
  let B := (d+1)^u
  have xB : code (d+1) x < B := by unfold B; rw [← lx]; exact bound _ _ hx
  have yB : code (d+1) y < B := by unfold B; rw [← ly]; exact bound _ _ hy
  apply uniqueDigits d x y hx hy (lx.trans ly.symm)
  have e := congrArg (fun n => n % B) eq
  change (code (d+1) x + B * mass x) % B = (code (d+1) y + B * mass y) % B at e
  simpa only [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt xB, Nat.mod_eq_of_lt yB] using e

theorem vanishing (d u : Nat) (x : List Nat) (hx : 2 ≤ mass x) :
    2 * (d+1)^u ≤ addr d u x := by
  unfold addr
  rw [Nat.mul_comm 2]
  exact Nat.le_trans (Nat.mul_le_mul_left _ hx) (Nat.le_add_left _ _)

theorem jet_guards (d B : Nat) :
    d/2 + d/2 ≤ d ∧ B*(d+1) ≤ (2*B)*(d/2+1) := by
  refine ⟨by omega, ?_⟩
  have h := Nat.mul_le_mul_left B (show d+1 ≤ 2*(d/2+1) by omega)
  rwa [← Nat.mul_assoc, Nat.mul_comm B 2] at h

#print axioms keep_iff
#print axioms uniqueAddr
#print axioms addAddr
#print axioms vanishing
#print axioms jet_guards
end LastMile.Packing
