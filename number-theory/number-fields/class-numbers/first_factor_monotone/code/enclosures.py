"""Certified enclosures of r(q) = log(h_1(q)/G(q)) for all primes QLO <= q <= next_prime(QHI)
(Proposition 5.3 of the paper):

    | r(q) - (S^+_U(q) - S^-_U(q)) |  <=  tau_U(q) + rho(q),

where, with m=(q-1)/2, x=4q^2 and lam(n)=1/j if n=p^j (p prime, j>=1), lam(n)=0 otherwise,

    S^b_U(q) = m * sum_{k=1}^{U} lam(kq+b) v_x(kq+b)/(kq+b),      b = +1, -1.

The only inputs are a table of primes below U*q_max and elementary arithmetic.
Checks performed:
  (A) |S| + tau + rho < log log q                      (Theorem 1.3(a) in this range)
  (B) log G(q') - log G(q) + lo(q') - hi(q) > 0  for consecutive primes q<q'   (Theorem 1.2)
Writes data/enclosures.csv.gz.
"""
import sys, os, math, gzip, time
import numpy as np
from common import C_X, EULER_GAMMA, psi_tail

QLO = int(sys.argv[1]) if len(sys.argv) > 1 else 500
QHI = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 6
U = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
OUT = os.path.join(os.path.dirname(__file__), '..', 'data', 'enclosures.csv.gz')
assert U % 2 == 0 and 4 <= U < C_X * QLO


def odd_sieve(N):
    """s[i] is True iff 2i+1 is prime, for 2i+1 <= N."""
    n = N // 2 + 1
    s = np.ones(n, dtype=np.bool_)
    s[0] = False
    r = int(math.isqrt(N))
    for i in range(1, r // 2 + 1):
        if s[i]:
            p = 2 * i + 1
            s[(p * p) // 2::p] = False
    return s


def main():
    t0 = time.time()
    small = odd_sieve(QHI + 1000)
    allp = 2 * np.nonzero(small)[0] + 1
    first_above = int(allp[allp > QHI][0])
    qs = allp[(allp >= QLO) & (allp <= first_above)].astype(np.int64)
    Nmax = U * int(qs[-1]) + 2
    isp = odd_sieve(Nmax)
    print(f'{len(qs)} primes in [{QLO}, {first_above}]; sieve to {Nmax} done in {time.time()-t0:.0f}s',
          flush=True)
    # proper prime powers p^j, j>=2, up to Nmax
    pp, pj = [], []
    for p in [2] + [int(v) for v in (2 * np.nonzero(isp[: int(math.isqrt(Nmax)) // 2 + 2])[0] + 1)]:
        n, j = p * p, 2
        while n <= Nmax:
            pp.append(n); pj.append(j)
            n *= p; j += 1
    order = np.argsort(pp)
    pp = np.array(pp, dtype=np.int64)[order]
    pj = np.array(pj, dtype=np.float64)[order]

    qf = qs.astype(np.float64)
    m = (qf - 1) / 2
    x = C_X * qf * qf
    xlx = x * np.log(x)
    S = {1: np.zeros(len(qs)), -1: np.zeros(len(qs))}
    for k in range(1, U + 1):
        for b in (1, -1):
            n = k * qs + b
            lam = np.zeros(len(qs))
            if k % 2 == 0:                     # n odd
                lam[isp[n >> 1]] = 1.0
            idx = np.searchsorted(pp, n)
            idx[idx >= len(pp)] = len(pp) - 1
            hit = pp[idx] == n
            lam[hit] = 1.0 / pj[idx[hit]]
            nf = n.astype(np.float64)
            S[b] += m * lam * (1.0 - nf * np.log(nf) / xlx) / nf
    Sdiff = S[1] - S[-1]

    # tau_U(q) and rho(q)  (same formulas as common.tau / common.rho, vectorised)
    X = C_X * qf / 2
    tau = (np.log(np.log(X)) + 1 / np.log(X) - math.log(math.log(U / 2))
           + 0.5 * psi_tail(U) + 0.9 / qf + 0.51 / (U * np.log2(qf * U)))
    L = np.log(x)
    ell = np.log(qf / math.pi) - EULER_GAMMA
    xi = 1 / np.sqrt(x)
    x1 = 1 / x
    d1 = L / 2 * (1 + np.log((x + 1) / qf))
    mT2 = m * 0.51 * x1 * x1
    mT1 = m * 0.26 * x1 * x1 / L
    A = (d1 + m * ell * (xi + x1) + mT2) / (1 - 2 * xi)
    Z = m * ell + 2 * A
    rho = ((1 + 1 / L) * xi * Z + (A + m * ell) * x1 + (mT1 + mT2)) / L
    w = tau + rho
    lo, hi = Sdiff - w, Sdiff + w

    with gzip.open(OUT, 'wt') as f:
        f.write('q,S_plus,S_minus,tau,rho,lo,hi\n')
        for i in range(len(qs)):
            f.write(f'{qs[i]},{S[1][i]:.12f},{S[-1][i]:.12f},{tau[i]:.12f},{rho[i]:.12f},'
                    f'{lo[i]:.12f},{hi[i]:.12f}\n')

    # (A)
    ll = np.log(np.log(qf))
    slackA = ll - np.maximum(np.abs(lo), np.abs(hi))
    iA = int(np.argmin(slackA))
    print(f'(A) min over {QLO}<=q<={first_above} of loglog q - max|enclosure| = {slackA[iA]:.6f} at q={qs[iA]}')
    selA = qs < 10 ** 4
    if selA.any():
        j = int(np.argmin(np.where(selA, slackA, np.inf)))
        print(f'    restricted to q<10^4: {slackA[j]:.6f} at q={qs[j]}')
    # (B)
    logG = np.log(2 * qf) + (qf - 1) / 4 * np.log(qf / (4 * math.pi ** 2))
    margin = (logG[1:] - logG[:-1]) + lo[1:] - hi[:-1]
    iB = int(np.argmin(margin))
    print(f'(B) min over consecutive primes of logG(q\')-logG(q)+lo(q\')-hi(q) = {margin[iB]:.6f} '
          f'at q={qs[iB]}, q\'={qs[iB+1]}')
    print(f'    largest half-width tau+rho = {w.max():.6f}; max |S| = {np.abs(Sdiff).max():.6f}')
    ok = slackA.min() > 1e-6 and margin.min() > 1e-6
    print(('ENCLOSURE CHECKS PASSED' if ok else 'ENCLOSURE CHECKS FAILED') + f'  ({time.time()-t0:.0f}s)')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
