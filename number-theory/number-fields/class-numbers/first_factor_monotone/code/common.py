"""Shared definitions for the certificates of the paper
'The first factor of the class number of the p-th cyclotomic field is increasing'.

Notation (as in the paper).  q is an odd prime, m=(q-1)/2,
  G(q)   = 2q (q/(4 pi^2))^((q-1)/4),
  R(q)   = h_1(q)/G(q),   r(q) = log R(q),
  x      = 4 q^2,  X = x/(2q) = 2q,
  v_x(n) = 1 - n log n/(x log x).
"""
import math

EULER_GAMMA = 0.5772156649015329
C_X = 4.0           # x = C_X * q^2 throughout


def primitive_root(q):
    phi = q - 1
    fs, n, d = [], phi, 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        fs.append(n)
    g = 2
    while True:
        if all(pow(g, phi // f, q) != 1 for f in fs):
            return g
        g += 1


def log_G(q):
    return math.log(2 * q) + (q - 1) / 4 * math.log(q / (4 * math.pi ** 2))


def harmonic(n):
    return math.fsum(1.0 / i for i in range(1, n + 1))


def psi_star(U):
    """Psi*(U) = sum_{j>=2} 1/max(j(j-1)/2, U)   (Lemma 5.2, analytic range)."""
    s, j = 0.0, 2
    while j * (j - 1) // 2 <= U:
        s += 1.0 / U
        j += 1
    return s + 2.0 / (j - 1)          # sum_{i>=j} 2/(i(i-1)) = 2/(j-1)


def psi_tail(U, J=200000):
    """Upper bound for Psi_U = sum_{j>=2} 1/(U + j(j-1)/2)   (Lemma 5.2, tail form)."""
    s = math.fsum(1.0 / (U + j * (j - 1) / 2) for j in range(2, J))
    return s + 2.0 / (J - 1)          # sum_{j>=J} 2/(j(j-1)) = 2/(J-1)


def rho(q, c=C_X):
    """The bound rho(q,x), x=c q^2, of Proposition 4.1 (formula (4)) for |R(q,x)|.
    Evaluated in a scale-free way so that huge q do not overflow."""
    q = float(q)
    m = (q - 1) / 2
    L = math.log(c) + 2 * math.log(q)                 # log x
    ell = math.log(q / math.pi) - EULER_GAMMA
    xi = 1.0 / (math.sqrt(c) * q)                     # x^{-1/2}
    x1 = xi * xi                                      # 1/x
    d1 = L / 2 * (1 + math.log(c * q + 1 / q))        # (log x/2)(1+log((x+1)/q))
    mT2 = m * 0.51 * x1 * x1
    mT1 = m * 0.26 * x1 * x1 / L
    A = (d1 + m * ell * (xi + x1) + mT2) / (1 - 2 * xi)
    Z = m * ell + 2 * A
    return ((1 + 1 / L) * xi * Z + (A + m * ell) * x1 + (mT1 + mT2)) / L


def tau(q, U, c=C_X):
    """tau_U(q): bound for each of the two tails beyond n = qU (Proposition 5.3)."""
    X = c * q / 2
    return (math.log(math.log(X)) + 1 / math.log(X) - math.log(math.log(U / 2))
            + 0.5 * psi_tail(U) + 0.9 / q + 0.51 / (U * math.log2(q * U)))


def g_U(U):
    return harmonic(U // 2) / 4 - 0.25 - math.log(math.log(U / 2)) + 0.5 * psi_star(U)


def B_analytic(q, U=260, c=C_X):
    """B(q): the fully analytic bound for |r(q)| (Proposition 5.4)."""
    X = c * q / 2
    return (math.log(math.log(X)) + 1 / math.log(X) + g_U(U) + 1.15 / q
            + (q + 1) / (2 * q * math.log2(q - 1)) + rho(q, c))
