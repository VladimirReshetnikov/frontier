import Mathlib.RingTheory.PowerSeries.Log

/-!
# Formal exponential and logarithm are inverse under substitution

These are algebraic identities of formal power series over a characteristic-zero
field. No convergence or topology is used.
-/

namespace Surreal.FormalPowerSeries

open PowerSeries
open scoped PowerSeries

noncomputable section

variable (K : Type*) [Field K] [CharZero K]

/-- The formal logarithmic derivative is the inverse of `1 + X`. -/
theorem derivative_log_mul_one_add_X :
    derivative (log K) * (1 + X) = 1 :=
  PowerSeries.derivative_log_mul_one_add_X

/-- `log(exp(X)) = X` as a formal substitution identity. -/
theorem log_subst_exp_sub_one : (log K).subst (exp K - 1) = X :=
  PowerSeries.subst_log_exp_sub_one K

/-- `exp(log(1+X)) = 1+X` as a formal substitution identity. -/
theorem exp_subst_log : (exp K).subst (log K) = 1 + X :=
  PowerSeries.subst_exp_log K

end
end Surreal.FormalPowerSeries
