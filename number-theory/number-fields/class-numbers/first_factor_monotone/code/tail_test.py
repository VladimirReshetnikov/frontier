"""Empirical test (NOT part of the proof) of Propositions 5.3 and 5.4: for all primes
QLO<=q<QHI the full sums M^+-(4q^2) are computed by brute force and compared with
  (i)  S^+-_U(q) + tau_U(q)          (Prop. 5.3, U = 4q-capped 1000)
  (ii) the analytic bound of Prop. 5.4 without rho (U=260).
Usage: tail_test.py [QLO] [QHI]
"""
import sys, math
import numpy as np
from common import C_X, tau, g_U

QLO = int(sys.argv[1]) if len(sys.argv) > 1 else 300
QHI = int(sys.argv[2]) if len(sys.argv) > 2 else 6000


def sieve(N):
    s = np.ones(N + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s


def main():
    isp = sieve(int(C_X * QHI * QHI) + 10)
    primes = np.nonzero(isp[:QHI])[0]
    small = [int(p) for p in np.nonzero(isp[: int((C_X * QHI * QHI) ** 0.5) + 2])[0]]
    worst53, worst54, n = 1e9, 1e9, 0
    for q in primes:
        q = int(q)
        if q < QLO: continue
        U = min(1000, 2 * (int(C_X * q) // 2))
        x = C_X * q * q; m = (q - 1) / 2; xlx = x * math.log(x)
        M = {}; S = {}
        for b in (1, -1):
            nn = np.arange(q + b, int(x) + 1, q)
            nn = nn[nn > 1]
            pr = nn[isp[nn]]
            w = m * (1 - pr * np.log(pr) / xlx) / pr
            M[b] = float(w.sum()); S[b] = float(w[pr <= q * U + 1].sum())
        for p in small:
            if p == q or p * p > x: continue
            nq = p * p; j = 2
            while nq <= x:
                rr = nq % q
                if rr == 1 or rr == q - 1:
                    b = 1 if rr == 1 else -1
                    w = m * (1 - nq * math.log(nq) / xlx) / (j * nq)
                    M[b] += w
                    if nq <= q * U + b: S[b] += w
                nq *= p; j += 1
        t = tau(q, U)
        A54 = (math.log(math.log(2 * q)) + 1 / math.log(2 * q) + g_U(260) + 1.15 / q
               + (q + 1) / (2 * q * math.log2(q - 1)))
        for b in (1, -1):
            worst53 = min(worst53, S[b] + t - M[b])
            assert M[b] >= S[b] - 1e-12
            if C_X * q >= 260: worst54 = min(worst54, A54 - M[b])
        n += 1
    print(f'{n} primes in [{QLO},{QHI}): min slack in Prop 5.3 = {worst53:.4f}, in Prop 5.4 = {worst54:.4f}')
    print('TAIL TEST PASSED' if worst53 > 0 and worst54 > 0 else 'TAIL TEST FAILED')

if __name__ == '__main__':
    main()
