import Std

/- Standard integer checks of the derived interface. No valuations are
   postulated as axioms. The hypotheses are explicit arithmetic inequalities. -/
set_option autoImplicit false
set_option maxHeartbeats 2000000
namespace LastMile

def principal (A r m X H L S h valuation R : Int) : Prop :=
  h * (A*r*(m*X*H-L)-H*R) ≤ H*(S*A)*valuation

def fee (H S h r m X L k e t n : Int) :=
  h*r*(m*X*H-L-2*S*H*k) + H*S*(2*(e+t)-n)

theorem principal_of_stack (H S h r m X L k e t n q : Int)
    (hh : 0 ≤ h) (hH : 0 ≤ H) (hS : 0 ≤ S)
    (b : n + 2*(h*r*k-e-t) ≤ q) :
    principal (h*H) r m X H L S h q (fee H S h r m X L k e t n) := by
  unfold principal fee
  have g := Int.mul_le_mul_of_nonneg_left b
    (Int.mul_nonneg hH (Int.mul_nonneg hS (Int.mul_nonneg hh hH)))
  exact Int.le_trans (Int.le_of_eq (by grind)) g

theorem bound_of_minor (u k e mu beta n detB q : Int)
    (carried : u*k ≤ mu + detB + e + beta)
    (gram : q = n + 2*detB) :
    n + 2*(u*k-e-(mu+beta)) ≤ q := by omega

theorem change_of_basis (mu beta n change : Int) :
    2*(mu+change+beta)-(n+2*change) = 2*(mu+beta)-n := by omega

theorem fee_mono (H S h r m X L k e t t' n : Int)
    (hh : 0 ≤ H) (hs : 0 ≤ S) (le : t ≤ t') :
    fee H S h r m X L k e t n ≤ fee H S h r m X L k e t' n :=
  Int.add_le_add_left (Int.mul_le_mul_of_nonneg_left (by omega)
    (Int.mul_nonneg hh hs)) _

theorem optimal_stack (mu mu' beta beta' enlargement : Int)
    (incl : mu = mu' + enlargement)
    (cost : beta' ≤ beta + enlargement) : mu' + beta' ≤ mu + beta := by omega

theorem scalar_eleven (v r main loss gains amount : Int)
    (rp : 0 < r) (cover : 10*v ≤ 11*r)
    (rv : r ≤ v) (positive : 0 ≤ main + loss) (hl : 0 ≤ loss)
    (long : v * (main - 3*loss) + 2*r*gains ≤
        r*(main-amount+loss+2*gains) + 2*(v*(3*loss))) :
    amount ≤ 11*loss := by
  have p := Int.mul_le_mul_of_nonneg_right rv positive
  have q := Int.mul_le_mul_of_nonneg_right cover hl
  have s : r*amount ≤ r*(11*loss) := by
    have e₁ : r*(main-amount+loss+2*gains) + 2*(v*(3*loss))
        - (v*(main-3*loss)+2*r*gains)
        = r*(main+loss)-v*(main+loss) + 10*v*loss-r*amount := by grind
    have e₂ : r*(11*loss) = 11*r*loss := by grind
    omega
  exact Int.le_of_mul_le_mul_left s rp

/-- Finite version of the final price assembly. The three upper bounds
    must be instantiated on the very same mesh, with F = horizon factorial. -/
theorem net_of_split (E F D P r m c J a l A W L U B G : Int)
    (he : 0 ≤ E) (hf : 0 ≤ F) (hp : 0 ≤ P)
    (arch : A ≤ U) (prices : D*W ≤ P*F*B)
    (room : E*(U+B-L) ≤ G) (target : F*G ≤ D*r*(m*c*J-E*a*c*l)) :
    E*(P*F*(A-L)+D*W) ≤ D*P*r*(m*c*J-E*a*c*l) := by
  have h₁ := Int.mul_le_mul_of_nonneg_left (Int.sub_le_sub_right arch L) (Int.mul_nonneg hp hf)
  have h₂ := Int.mul_le_mul_of_nonneg_left (Int.add_le_add h₁ prices) he
  have h₃ := Int.mul_le_mul_of_nonneg_left room (Int.mul_nonneg hp hf)
  have h₄ := Int.mul_le_mul_of_nonneg_left target hp
  refine Int.le_trans h₂ (Int.le_trans (Int.le_of_eq ?_) (Int.le_trans h₃
    (Int.le_trans (Int.le_of_eq ?_) (Int.le_trans h₄ (Int.le_of_eq ?_)))))
  all_goals grind

#print axioms principal_of_stack
#print axioms bound_of_minor
#print axioms change_of_basis
#print axioms fee_mono
#print axioms optimal_stack
#print axioms scalar_eleven
#print axioms net_of_split
end LastMile
