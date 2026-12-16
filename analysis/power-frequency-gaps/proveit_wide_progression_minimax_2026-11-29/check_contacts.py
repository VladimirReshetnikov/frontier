"""Sine minimax and finite contact checks (not rigorous interval arithmetic).

Uses NumPy/SciPy to initialize, then mpmath for 55-digit contact solves.
The theorem is analytic; the grid is only a numerical diagnostic.
"""
import mpmath as m
import numpy as np
from scipy.optimize import linprog
from numpy.polynomial import chebyshev as ch

m.mp.dps = 55
pi=m.pi

def approx(k,a):
    v=np.linspace(0,a,601)
    V=np.sin(v[:,None]*np.arange(1,k+1))
    A=np.concatenate((np.c_[V,-np.ones(len(v))],np.c_[-V,-np.ones(len(v))]))
    y=np.concatenate((-v,v))
    z=linprog([0]*k+[1],A_ub=A,b_ub=y,bounds=[(None,None)]*k+[(0,None)],method='highs')
    assert z.success
    return z.x

def contact(k,phi):
    lo,hi=float(phi),np.pi
    for _ in range(22):
        a=(lo+hi)/2
        p=approx(k,a)
        if p[-1] < float(phi):
            lo=a
        else:
            hi=a
    a=(lo+hi)/2
    p=approx(k,a)
    roots=ch.chebroots([1]+[j*p[j-1] for j in range(1,k+1)])
    v=sorted(np.arccos(roots[(roots>-1)&(roots<1)]))
    assert len(v)==k
    sg=[(-1)**(k-i) for i in range(k+1)]
    def eq(*z):
        b,v=z[:k],z[k:]
        return [x+sum(B*m.sin(j*x) for j,B in enumerate(b,1))-S*phi for S,x in zip(sg,v)]+[
            1+sum(j*B*m.cos(j*x) for j,B in enumerate(b,1)) for x in v[:-1]]
    sol=m.findroot(eq,list(map(float,p[:-1]))+list(map(float,v))+[a])
    assert max(map(abs,eq(*sol)))<m.mpf('1e-45')
    return list(sol[:k]),list(sol[k:]),sg

def finite(k,b,u,phi,r):
    s=1/r
    def f(B,x):
        return m.sin(s*x)/s+sum(bj*m.sin((j+s)*x-j*phi) for j,bj in enumerate(B,1))
    def fp(B,x):
        return m.cos(s*x)+sum((j+s)*bj*m.cos((j+s)*x-j*phi) for j,bj in enumerate(B,1))
    def eq(*z):
        B,U=z[:k],z[k:]
        return [f(B,x) for x in U]+[fp(B,x) for x in U[:-1]]
    sol=m.findroot(eq,b+u)
    assert max(map(abs,eq(*sol)))<m.mpf('1e-45')
    B,U=sol[:k],sol[k:]
    A=m.matrix([[1]*(k+1)]+[[m.sin((j+s)*x-j*phi) for x in U] for j in range(1,k+1)])
    w=m.lu_solve(A,m.matrix([1]+[0]*k))
    assert min(w)>0 and abs(sum(wi*m.sin(s*x) for wi,x in zip(w,U)))<m.mpf('1e-45')
    C=m.matrix([[m.cos((j+s)*x-j*phi) for x in U] for j in range(k+1)])
    assert abs(m.det(C))>m.mpf('1e-20')
    assert min(f(B,list(U)[-1]+(25-list(U)[-1])*i/240) for i in range(241))>m.mpf('-1e-45')
    return -list(U)[-1]

for k in (1,2,3):
    for num,den in ((1,7),(1,4),(1,2),(3,4)):
        phi=pi*num/den
        b,v,sg=contact(k,phi)
        assert all(0<x<=v[-1]<pi for x in v)
        u=[phi-S*x for S,x in zip(sg,v)]
        c=v[-1]-phi
        w=[1/(m.sin(x)*m.fprod(abs(m.cos(x)-m.cos(y)) for h,y in enumerate(v) if h!=i)) for i,x in enumerate(v)]
        ga=1+sum(j*B*m.cos(j*v[-1]) for j,B in enumerate(b,1))
        d=sum(ww*x*sum(B*m.cos(j*(x-phi)) for j,B in enumerate(b,1)) for ww,x in zip(w,u))/(w[-1]*ga)
        errors=[]
        for even in (80,320,1280):
            r=m.mpf(even)+2*phi/pi
            cf=finite(k,b,u,phi,r)
            errors.append(abs(r*(cf-c)-d))
        assert errors[-1]<m.mpf('.01')
        assert all(e * r0 < 8 for e, r0 in zip(errors, (80, 320, 1280)))
        print(f'K={k} phase/pi={num}/{den}: C/pi={m.nstr(c/pi,15)}; D={m.nstr(d,12)}; '
              'errors in r(c_r-C): '+', '.join(m.nstr(x,5) for x in errors))
print('36 finite-ratio comparisons passed (positive null masses, both blocks full rank, sampled positivity, convergence to D).')
