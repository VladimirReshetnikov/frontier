"""Symbolic checks for the Kerr--Newman curvature matching rule."""
import sympy as sp

r, M, Q, L = sp.symbols("r M Q L", positive=True)
y = sp.symbols("y", real=True)
Sigma = r**2 + y**2
p = -(M - Q**2 / (r + sp.I * y)) / (r - sp.I * y)**3
F = (48 * ((M*r-Q**2)**2 + M**2*y**2) + 4*Q**4) / Sigma**4
assert sp.simplify(48*p*p.conjugate() + 4*Q**4/Sigma**4 - F) == 0
Fe = F.subs(y,0)
poly = 18*(M*r)**2 - 42*M*r*Q**2 + 26*Q**4
assert sp.simplify(sp.diff(Fe,r) + 16*poly / r**9) == 0
assert sp.discriminant(poly,r) == -108*M**2*Q**4
A = sp.Matrix([[48,-48],[-48,52]])
assert set(A.eigenvals()) == {50-2*sp.sqrt(577),50+2*sp.sqrt(577)}
r0 = (48*M**2*L**4)**sp.Rational(1,6)
tau = 2*r0**sp.Rational(3,2)/(3*sp.sqrt(2*M))
assert sp.simplify(tau-(sp.Rational(2,3)*12**sp.Rational(1,4))*L) == 0
print("PASS: type-D invariant, equatorial monotonicity, uniform bounds, and matching time")
