import Std

/- The two velocities are r and s. w and v denote completed-square
coordinates. This polynomial proof does not use a division operation. -/
namespace Frontier
open Lean.Grind

def cubic {R : Type} [CommRing R] (a x : R) := x^3+a*x^2+x

theorem theta_denominator {R : Type} [CommRing R] (a x u w v r s : R)
    (hx : w^2 = cubic a x) (hu : v^2 = cubic a u) :
    let D := 1-x*u
    let N := (1+x*u)*(x+u)+2*a*x*u
    let d := -2*(r*w*u+s*v*x)
    let dd := -2*r^2*(3*x^2+2*a*x+1)*u-2*s^2*(3*u^2+2*a*u+1)*x-8*r*s*w*v
    dd*D-d^2 = (2*r^2*x+2*s^2*u)*D^2-(r+s)^2*(N+2*w*v)-(r-s)^2*(N-2*w*v) := by
  dsimp only
  unfold cubic at hx hu
  grind

theorem wronskian_step {R : Type} [CommRing R] (L R0 dL dR ddL ddR : R)
    (h : (ddL*L-dL^2)*R0^2 = (ddR*R0-dR^2)*L^2) :
    (L*R0)*(ddL*R0-L*ddR) = (dL*R0+L*dR)*(dL*R0-L*dR) := by
  grind

theorem norm_parallelogram {R : Type} [CommRing R] (u v a b d : R) :
    ((u+a)^2+d*(v+b)^2) + ((u-a)^2+d*(v-b)^2) =
      2*(u^2+d*v^2) + 2*(a^2+d*b^2) := by
  grind

theorem fee_invariance {R : Type} [CommRing R] (e t g j : R) :
    2*(e+(t+j))-(g+2*j) = 2*(e+t)-g := by
  grind

#print axioms theta_denominator
#print axioms wronskian_step
#print axioms norm_parallelogram
#print axioms fee_invariance
end Frontier
