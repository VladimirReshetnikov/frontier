"""Numerical evaluation of the closed-form inequalities used for q >= 10^6
(Lemma 4.2, Proposition 5.4 and Sections 6-7 of the paper).  Nothing here depends on q beyond
elementary functions; the script only confirms the decimal values quoted in the paper.
"""
import math
from common import harmonic, psi_star, g_U, rho, B_analytic, C_X

Q0 = 10 ** 6
U = 260

# --- constants ---------------------------------------------------------------------------
gmin = min((g_U(u), u) for u in range(4, 2001, 2))
print('min over even U<=2000 of g_U: %.6f at U=%d' % gmin)
print('U=260: H_130=%.6f  loglog130=%.6f  Psi*(260)=%.6f  g_260=%.6f'
      % (harmonic(130), math.log(math.log(130)), psi_star(260), g_U(260)))

# --- rho(q,4q^2) <= 0.1294 for q >= 10^6 ---------------------------------------------------
L0 = math.log(C_X) + 2 * math.log(Q0)
lead = (1 + 1 / L0) / (4 * math.sqrt(C_X))
grid = [Q0 * 10 ** (k / 4) for k in range(0, 1200)]
rmax = max(rho(q) for q in grid)
print('rho: leading bound (1+1/L0)/(4 sqrt c) = %.6f ; max of rho on a grid up to 10^306: %.6f'
      % (lead, rmax))
assert rmax < 0.1294 and lead < 0.1294

# --- Theorem 1.3(a) for q >= 10^6:  D(q) = loglog q - B(q) > 0 --------------------------------
def D_lower(q):
    """Lower bound for loglog q - B(q) using rho <= 0.1294; increasing in q."""
    return (math.log(math.log(q)) - math.log(math.log(2 * q)) - 1 / math.log(2 * q)
            - g_U(U) - 1.15 / q - (q + 1) / (2 * q * math.log2(q - 1)) - 0.1294)

print('D_lower(10^6) = %.6f' % D_lower(Q0))
prev = D_lower(Q0)
mono = True
for k in range(1, 1200):
    cur = D_lower(Q0 * 10 ** (k / 4))
    mono &= cur >= prev
    prev = cur
print('D_lower nondecreasing on the grid:', mono, '; limit value -g_260-0.1294 = %.6f' % (-g_U(U) - 0.1294))
assert D_lower(Q0) > 0.11 and mono

# --- Theorem 1.2 for q >= 10^6:  f(q) = (1/2)log q - log(2 pi) + 1/2 - 1/(2q^2) - 2 loglog(2q) > 0
def f(q):
    return 0.5 * math.log(q) - math.log(2 * math.pi) + 0.5 - 0.5 / q ** 2 - 2 * math.log(math.log(2 * q))

print('f(10^6) = %.6f ;  f\'(q) = (1/(2q))(1 - 4/log(2q)) + 1/q^3 > 0 for log(2q) > 4' % f(Q0))
assert f(Q0) > 0.21

# --- table of B(q) --------------------------------------------------------------------------
print('\n   q        loglog q    B(q)      loglog q - B(q)')
for e in (6, 7, 8, 10, 12, 15, 20, 30, 50, 100):
    q = 10 ** e
    print('  10^%-4d  %9.5f  %9.5f  %9.5f' % (e, math.log(math.log(q)), B_analytic(q), math.log(math.log(q)) - B_analytic(q)))
print('ANALYTIC CHECKS PASSED')
