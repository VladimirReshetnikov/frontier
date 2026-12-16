"""Same independent check as check_tierB.py, with numpy, on a range where the certificate needs
A > 4096 (so that the Jacobi-symbol branch of tierB for primes >= 4096 is exercised)."""
import sys, subprocess, re
import numpy as np
from math import isqrt
sys.path.insert(0,'.')
from ref_small import is_fund
def first_A(D, M):
    alim = isqrt(D-1)//2; s = 0
    for a in range(1, alim+1):
        beta = np.arange(2*a, dtype=np.int64)
        s += int(np.count_nonzero((beta*beta - D) % (4*a) == 0))
        if s > M: return a
    return None
X0, B, M = 300000000, 300000080, 2500
chk = n = cert = maxA = 0
for D in range(X0+1, B+1):
    if not is_fund(D): continue
    n += 1; A = first_A(D, M)
    if A is None: continue
    cert += 1; chk = (chk + D*A) % 2**64; maxA = max(maxA, A)
out = subprocess.run(['./tierB',str(X0),str(B),str(M),'/tmp/unc_chk.txt'],capture_output=True,text=True).stdout
n2 = int(re.search(r'\(X0,B\]: (\d+)',out).group(1)); c2 = int(re.search(r'> M with 4A\^2 < D\): (\d+)',out).group(1))
m2 = int(re.search(r'largest A used: (\d+)',out).group(1)); k2 = int(re.search(r'2\^64: (\d+)',out).group(1))
print("python: n=%d cert=%d maxA=%d chk=%d ;  C agrees: %s" % (n,cert,maxA,chk,(n,cert,maxA,chk)==(n2,c2,m2,k2)))
