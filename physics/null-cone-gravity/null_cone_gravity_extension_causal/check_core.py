"""Reproduce dimensionless diagnostics for the two stationary core models.

Run with Python 3. The assertions sample the exact identities proved in the text.
Uses only the Python standard library.
"""
import math


def profile(s):
    if s >= 1.0:
        return 0.0
    return math.exp(-s*s / (1.0-s*s))


def slope(s):
    if s >= 1.0:
        return 0.0
    return -2.0*s*profile(s) / (1.0-s*s)**2


def integrate(function, high, panels=1024):
    step = high / panels
    even = sum(function(i*step) for i in range(2, panels, 2))
    odd = sum(function(i*step) for i in range(1, panels, 2))
    return step*(function(0) + 4*odd + 2*even + function(high))/3


def cutoff(r, b):
    def switch(x):
        return math.exp(-1/x) if x > 0 else 0.0
    return switch(r/b-1) / (switch(r/b-1) + switch(2-r/b))


def sphere():
    integral = integrate(lambda s: s*s*profile(s), 1.0)
    phi = (1 + math.sqrt(5))/2
    D = 2*phi*(1+phi)*math.exp(-phi)
    bound = 20 + max(2, 3*D)**2
    assert bound < 46

    def mean(s):
        if s == 0:
            return 1.0
        if s >= 1:
            return 3*integral/s**3
        return 3*integrate(lambda u: u*u*profile(s*u), 1)

    maximum = 0.0
    # Sample f'/r and f'' analytically with ell_c set to one.
    for i in range(1025):
        s = 2*i/1024
        B = mean(s)
        first = B - 3*profile(s)
        second = -2*B - 3*s*slope(s)
        K = second**2 + 4*first**2 + 4*B**2
        assert K <= bound
        assert -2-1e-12 <= first <= 1+1e-12
        maximum = max(maximum, K)
        if i == 0:
            assert abs(K-24) < 1e-12

    # Independently finite-difference f(s) = 1 - R_c^2 s^2 B(s).
    radius = 5.0
    def f(s):
        return 1-radius**2*s*s*mean(s)

    ds = 1e-4
    for s in (0.15, 0.5, 0.8, 0.98, 1.1):
        B = mean(s)
        first = (f(s+ds)-f(s-ds))/(2*ds*radius**2*s)
        second = (f(s+ds)-2*f(s)+f(s-ds))/(ds*radius)**2
        assert abs(first - (B-3*profile(s))) < 1e-6
        assert abs(second - (-2*B-3*s*slope(s))) < 3e-6

    print(f'Spherical profile integral I = {integral:.10f}')
    print(f'Analytic bound on ell_c^4 K = {bound:.7f}')
    print(f'Largest sampled ell_c^4 K = {maximum:.7f}')


def rotating():
    mass, spin, charge, b = 1.0, 0.60, 0.20, 0.30
    horizon = mass + math.sqrt(mass**2-spin**2-charge**2)
    assert charge**2/(2*mass) <= b < horizon/2
    assert cutoff(b, b) == 0.0 and cutoff(2*b, b) == 1.0
    for r in (b*1.01, b*1.4, b*1.99, horizon, horizon+1):
        H = cutoff(r, b)*(mass*r-charge**2/2)/r**2
        assert H >= 0
        # On x=r, y=a, z=0, k=dt+dx.  Check g^{tt} and the t,x block determinant.
        kx = (r*r+spin*spin)/(r*r+spin*spin)
        ky = (r*spin-spin*r)/(r*r+spin*spin)
        assert kx == 1.0 and ky == 0
        gtt, gtx, gxx = -1+2*H, 2*H, 1+2*H
        assert abs(gtt*gxx-gtx*gtx+1) < 1e-12
        assert abs(gtt-2*gtx+gxx) < 1e-12
        assert gxx/(gtt*gxx-gtx*gtx) <= -1

    # Demonstrate an E for which the allowed annulus in the flat equator exists.
    energy = 3
    s_min = spin*energy/math.sqrt(energy**2-1)
    assert spin < s_min < math.hypot(spin, b)
    assert abs(energy**2-1-(spin*energy/s_min)**2) < 1e-12
    print(f'Kerr-Newman example (M=1): r_+ = {horizon:.7f}, b = {b:.1f}')
    print(f'For E = {energy}, |a| = {spin:.2f}, s_min = {s_min:.7f}')

    # Ring-reaching example in the input report. Regularized radial law at E=1.
    source_charge = 4.902e-22
    attraction, b = 1.0, 0.04
    def radial(r):
        chi = cutoff(r, b)
        return (2*(mass+attraction)*r-source_charge**2)*chi + attraction**2*chi**2-spin**2
    lo, hi = b, 2*b
    assert radial(lo) < 0 < radial(hi)
    for _ in range(55):
        mid = (lo+hi)/2
        if radial(mid) > 0:
            hi = mid
        else:
            lo = mid
    turn = (lo+hi)/2
    horizon = mass+math.sqrt(mass**2-spin**2-source_charge**2)
    delta = 1e-8
    deriv = (radial(turn+delta)-radial(turn-delta))/(2*delta)
    def regular_time_integrand(u):
        if u == 0:
            return 2*turn/math.sqrt(deriv)
        r = turn+u**2
        return 2*u*r/math.sqrt(radial(r))
    duration = integrate(regular_time_integrand, math.sqrt(horizon-turn), 4096)
    assert abs(turn-0.0598427) < 1e-7
    assert abs(duration-0.732165) < 1e-6
    print(f'Ring-reaching preparation with b/M = {b}: r_t/M = {turn:.8f}')
    print(f'Outer horizon to turn in proper time: {duration:.8f} M')


if __name__ == '__main__':
    sphere()
    rotating()
