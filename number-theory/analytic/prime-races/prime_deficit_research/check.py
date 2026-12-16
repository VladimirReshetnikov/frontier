#!/usr/bin/env python3
"""Numerical/algebraic consistency checks. Not a verification of the limsup or GRH.
Requires Python 3, mpmath, sympy. Run from any working directory.
"""
from pathlib import Path
import csv, math, random
import mpmath as mp
import sympy as sp

mp.mp.dps = 45
HERE = Path(__file__).resolve().parent

def w(h,u):
    return 2*mp.sinh(max(h-abs(u),mp.mpf(0))/2)

def k(h,t):
    if t == mp.j/2 or t == -mp.j/2:
        return 2*h*mp.sinh(h/2)
    return 2*(mp.cosh(h/2)-mp.cos(h*t))/(mp.mpf(1)/4+t*t)

def J(h,a):
    c=mp.mpf(1)/4+mp.mpf(a)/2
    b=w(h,0)
    def low(u):
        if u==0: return mp.cosh(h/2)/2
        diff=4*mp.cosh(h/2-u/8)*mp.sinh(u/8)
        return mp.exp(-c*u)*diff/(-mp.expm1(-u))
    def tail(u): return b*mp.exp(-c*u)/(-mp.expm1(-u))
    return b*mp.digamma(c)+mp.quad(low,[0,2*h])+mp.quad(tail,[2*h,1,mp.inf] if 2*h<1 else [2*h,mp.inf])

def U(h): return (J(h,0)+J(h,1))/2-w(h,0)*mp.log(mp.pi)

def parity(h): return h-2*mp.coth(h/2)*mp.log(mp.cosh(h/2))

def profile(h,ell,d,r,eps):
    return U(h)+w(h,0)*(ell+mp.mpf(2)*h/d+mp.mpf(2)*r/d*mp.tanh(h/4)-mp.mpf(eps)/2*parity(h))

def independent_formula(h,ell,d,r,eps):
    return (w(h,0)*(ell-mp.log(mp.pi))+4*h*mp.sinh(h/2)/d
            +(J(h,0)+J(h,1))/2+mp.mpf(eps)/2*(J(h,0)-J(h,1))
            +4*mp.mpf(r)/d*(mp.cosh(h/2)-1))

def close(x,y,tol=mp.mpf('1e-35')):
    assert abs(x-y)<tol*max(1,abs(x),abs(y)), (x,y,abs(x-y))

def phi(n): return int(sp.totient(n))

def ellq(q):
    return mp.log(q)-sum((mp.log(p)/(p-1) for p in sp.factorint(q)),mp.mpf(0))

# Check the actual compact support localization for arbitrary signed weights.
rng=random.Random(361)
for trial in range(100):
    h=mp.mpf(rng.randrange(1,30))/20
    v=mp.mpf(rng.randrange(-20,110))/20
    delta=mp.mpf(rng.randrange(-10,11))/7
    coeff={n:mp.mpf(rng.randrange(-100,101))/13 for n in range(1,35)}
    def B(t):
        return mp.exp(t/2)*(sum(a*max(1/mp.mpf(n)-mp.exp(-t),0) for n,a in coeff.items())-delta*t)
    lhs=2*mp.cosh(h/2)*B(v)-B(v+h)-B(v-h)
    rhs=2*delta*h*mp.sinh(h/2)*mp.exp(v/2)-sum(a/mp.sqrt(n)*w(h,v-mp.log(n)) for n,a in coeff.items())
    close(lhs,rhs)
print('PASS: 100 signed-weight localization identities')

for h in map(mp.mpf,['0.01','0.2','0.6','1.25']):
    for t in [0,mp.mpf('0.7'),7,23,mp.j/2,-mp.j/2]:
        close(mp.quad(lambda u:w(h,u)*mp.exp(mp.j*t*u),[-h,0,h]),k(h,t))
    close(J(h,0)-J(h,1),-w(h,0)*parity(h))
    close(mp.quad(lambda u:w(h,u),[-h,0,h]),8*(mp.cosh(h/2)-1))
print('PASS: Fourier integrals (including removable values), gamma parity and square factor')

# Independent enumeration of primitive conductor counts using divisor inversion.
# Number of characters modulo q of exact conductor f = sum_{b|f} mu(f/b)*phi(b).
for q in range(1,251):
    divs=sp.divisors(q)
    counts={f:sum(int(sp.mobius(f//b))*phi(b) for b in sp.divisors(f)) for f in divs}
    assert all(c>=0 for c in counts.values()) and sum(counts.values())==phi(q)
    ell=sum((c*mp.log(f) for f,c in counts.items()),mp.mpf(0))/phi(q)
    close(ell,ellq(q))
    if q%2: close(ellq(q),ellq(2*q))
print('PASS: conductor mean formula by independent divisor inversion, q=1..250')

# Taylor coefficient inversion (exact symbolic arithmetic).
h=sp.symbols('h')
assert sp.series(2*sp.tanh(h/4),h,0,7).removeO()==h/2-h**3/96+h**5/3840
assert sp.series(h-2*sp.coth(h/2)*sp.log(sp.cosh(h/2)),h,0,7).removeO()==h/2-h**3/48+h**5/960
D,R,E,L=sp.symbols('D R E L') # D=1/d, R=r/d
b1=2*D+R/2-E/4; b3=(E-R)/96; b5=(R-2*E)/3840
E1=-96*b3-3840*b5; R1=E1-96*b3; D1=(b1-R1/2+E1/4)/2
assert all(sp.simplify(a-b)==0 for a,b in [(E1,E),(R1,R),(D1,D)])
print('PASS: exact Taylor expansions and symbolic inverse')

# Example table. h and field are fixed first; values are exact-formula numerical
# evaluations, NOT measured or certified maxima of a finite prime search.
examples=[]
for q in [1,3,4,5,8,12,15,21,24,60]:
    d=phi(q)
    r=sum(1 for a in range(q) if math.gcd(a,q)==1 and (a*a-1)%q==0)
    examples.append((f'Q(zeta_{q})',ellq(q),d,r,int(q<=2)))
examples.append(('Q(sqrt(5))',mp.log(5)/2,2,2,1))
widths=list(map(mp.mpf,['0.10','0.30','0.60']))
with (HERE/'examples.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['field','degree','two_torsion','totally_real','root_discriminant','h','M_K(h)'])
    for name,ell,d,r,eps in examples:
        for width in widths:
            val=profile(width,ell,d,r,eps)
            close(val,independent_formula(width,ell,d,r,eps))
            writer.writerow([name,d,r,eps,mp.nstr(mp.exp(ell),20),str(width),mp.nstr(val,20)])
        # For nonreal fields, recover from three positive widths.
        if eps==0:
            A=mp.matrix([[1,2*t,2*mp.tanh(t/4)] for t in widths])
            y=mp.matrix([(profile(t,ell,d,r,eps)-U(t))/w(t,0) for t in widths])
            ell1,D1,R1=mp.lu_solve(A,y)
            close(ell1,ell);close(D1,mp.mpf(1)/d);close(R1,mp.mpf(r)/d)
        # Small-width law: error after dividing by h is O(h); this numerical
        # test uses a loose bound to detect wrong signs/constants, not prove O().
        small=mp.mpf('0.00001')
        val=profile(small,ell,d,r,eps)
        rd_est=2*mp.pi*mp.exp(mp.euler-1)*small*mp.exp(val/small)
        assert abs(rd_est/mp.exp(ell)-1)<mp.mpf('0.0001')
print('PASS: exact formula cross-check, three-width inversion, small-width root discriminant test')
print('Wrote examples.csv (33 rows).')
