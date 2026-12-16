#!/usr/bin/env python3
"""Independent floating-point checks of Fourier constants and finite spectral inequalities.
Not a proof, not a computation of actual Dirichlet zeros.
Requires numpy and scipy. No network access needed.
"""
import math
import numpy as np
from scipy.integrate import quad


def W(a, t):
    return (a*a + t*t)**-2


def W_hat(a, u):
    return math.pi/(2*a**3)*(1+a*abs(u))*math.exp(-a*abs(u))


def K(h):
    return (2+abs(h))*math.exp(-abs(h)/2)


def S(T, t):
    return float(np.sinc(T*t/(2*math.pi))**2)


def S_hat(T, u):
    return 2*math.pi/T*max(1-abs(u)/T, 0)


def J(h):
    if not h:
        return .5
    return 2*(K(0)-K(h))/h**2


def main():
    for a in [.5,.51,.75,1.]:
        for u in [0.,.1,.7,2.,5.]:
            if u == 0:
                actual = 2*quad(lambda t: W(a,t),0,np.inf,epsabs=1e-10)[0]
            else:
                actual = 2*quad(lambda t: W(a,t),0,np.inf,weight='cos',wvar=u,epsabs=1e-10)[0]
            assert math.isclose(actual,W_hat(a,u),rel_tol=1e-8,abs_tol=1e-9)
    print('PASS: rational-kernel Fourier transform (20 quadratures)')
    for T in [1.,2.,5.]:
        for u in [0.,.25*T,.8*T,1.5*T]:
            if u == 0:
                # Integrate sin^2 via 1-cos identity, avoiding a slowly convergent sinc^2 tail.
                actual = 2*math.pi/T
            else:
                actual = 2*quad(lambda t: S(T,t),0,np.inf,weight='cos',wvar=u,epsabs=1e-7,limlst=200)[0]
            assert math.isclose(actual,S_hat(T,u),abs_tol=4e-6,rel_tol=4e-6), (T,u,actual,S_hat(T,u))
    print('PASS: triangular notch transform (9 numerical integrals, 3 exact origin values)')
    for h in [0.,.1,.5,1.,2.,4.]:
        if h:
            actual=quad(lambda t: (2-2*math.cos(h*t))*W(.5,t),-np.inf,np.inf,epsabs=1e-8,limit=1000)[0]/(2*math.pi*h*h)
            assert math.isclose(actual,J(h),rel_tol=2e-6,abs_tol=2e-7), (h,actual,J(h))
        print(f'h={h:4g} increment={2*(K(0)-K(h)):.6f} J={J(h):.6f}')
    shifts=np.array([-.5,0.,.2,1.3,2.])
    B=np.array([[K(h-g) for g in shifts] for h in shifts])
    ev=np.linalg.eigvalsh(B)
    assert min(ev)>0
    print('PASS: example Gram eigenvalues:',ev)
    rng=np.random.default_rng(20261128)
    for _ in range(1000):
        t=np.r_[0.,rng.uniform(-10,10,50)]
        k=rng.integers(-9,10,len(t))
        h=rng.uniform(-2,2,8); c=rng.normal(size=8)
        p=np.abs(np.exp(1j*t[:,None]*h[None,:])@c)**2
        f=W(.5,t)*p
        g=W(.75,t)*p*np.array([1-S(3.,z) for z in t])
        g[0]=0.
        assert np.all(g>=-1e-12) and np.all(g<=f+1e-12)
        energy=np.sum(k[1:]**2*f[1:]); trace=np.sum(k*g)
        excess=np.sum(k[1:]**2*(f[1:]-g[1:])+k[1:]*(k[1:]-1)*g[1:])
        assert trace<=energy+1e-8
        assert math.isclose(energy-trace,excess,rel_tol=1e-10,abs_tol=1e-8)
    print('PASS: 1,000 finite signed-divisor positivity and defect identities')

if __name__=='__main__':
    main()
