import Mathlib.Tactic.NormNum.Prime

/-! Exact finite certificate for the two-bit example. Euler's criterion
converts the eight modular powers into the quadratic-character table
in the paper. The analytic path-law theorem is proved in the manuscript. -/

namespace ObservationHorizon

theorem auxiliary_primes : Nat.Prime 281 ∧ Nat.Prime 241 := by norm_num

theorem conductor_value : 281 * 241 = 67721 := by decide

def eulerValue (p q : Nat) : Nat := p ^ ((q - 1) / 2) % q

theorem first_factor :
    [2, 3, 5, 7].map (fun p => eulerValue p 281) = [1, 280, 1, 1] := by
  decide

theorem second_factor :
    [2, 3, 5, 7].map (fun p => eulerValue p 241) = [1, 1, 1, 240] := by
  decide

end ObservationHorizon
