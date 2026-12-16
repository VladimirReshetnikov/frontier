"""Independent check of tierB: recompute, by brute force and without multiplicativity,
r_D(a) = #{beta mod 2a : beta^2 = D mod 4a}, the first A with sum_{a<=A} r_D(a) > M,
and the checksum sum(D*A) mod 2^64 printed by tierB, on a small range."""
import sys, subprocess, re
from math import isqrt
sys.path.insert(0,'.')
from ref_small import is_fund
def rD(D, a):
    m = 4*a
    return sum(1 for beta in range(2*a) if (beta*beta - D) % m == 0)
def run(X0, B, M):
    chk = 0; n = 0; cert = 0; maxA = 0; unc = []
    for D in range(X0+1, B+1):
        if not is_fund(D): continue
        n += 1
        alim = isqrt(D-1)//2
        s = 0; A = None
        for a in range(1, alim+1):
            s += rD(D, a)
            if s > M: A = a; break
        if A is None: unc.append((D, s))
        else: cert += 1; chk = (chk + D*A) % 2**64; maxA = max(maxA, A)
    return n, cert, maxA, chk, unc
for (X0,B,M) in ((1000,40000,30),(2000000,2001500,100)):
    n, cert, maxA, chk, unc = run(X0,B,M)
    out = subprocess.run(['./tierB',str(X0),str(B),str(M),'/tmp/unc_chk.txt'],capture_output=True,text=True).stdout
    n2 = int(re.search(r'\(X0,B\]: (\d+)',out).group(1)); c2 = int(re.search(r'> M with 4A\^2 < D\): (\d+)',out).group(1))
    m2 = int(re.search(r'largest A used: (\d+)',out).group(1)); k2 = int(re.search(r'2\^64: (\d+)',out).group(1))
    u2 = [tuple(map(int,l.split())) for l in open('/tmp/unc_chk.txt')]
    ok = (n,cert,maxA,chk)==(n2,c2,m2,k2) and sorted(unc)==sorted(u2)
    print("range (%d,%d] M=%d: python (n=%d cert=%d maxA=%d chk=%d unc=%d)  C agrees: %s" % (X0,B,M,n,cert,maxA,chk,len(unc),ok))
