"""Check  sum_{f reduced} log(omega_f) = sqrt(D) L(1,chi_D)/2  in double precision for every
fundamental discriminant D < N, with L(1,chi_D) = -(1/sqrt D) sum_{0<r<D} chi_D(r) log sin(pi r/D)
computed independently of the reduced forms."""
import sys, math
import numpy as np
sys.path.insert(0,'.')
from ref_small import is_fund, kron
from test_inequality import forms_fast
N = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
worst = 0.0; n = 0
for D in range(5, N):
    if not is_fund(D): continue
    n += 1
    chi = np.array([kron(D, r) for r in range(1, D)], dtype=float)
    r = np.arange(1, D)
    L1 = -np.sum(chi*np.log(np.sin(np.pi*r/D)))/math.sqrt(D)
    lhs = sum(math.log((b+math.sqrt(D))/(2*a)) for a,b,c in forms_fast(D))
    worst = max(worst, abs(lhs - math.sqrt(D)*L1/2))
print("fundamental discriminants below %d: %d ; largest |LHS-RHS| = %.2e" % (N, n, worst))
