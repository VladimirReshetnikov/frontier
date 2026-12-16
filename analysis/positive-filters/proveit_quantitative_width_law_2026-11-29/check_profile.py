"""Independent arbitrary-precision checks of geometric formulas, not a proof.

Requires mpmath. Does not sample zeros or test the critical-line hypothesis.
"""
import mpmath as mp

mp.mp.dps = 75
pi = mp.pi


def bisect(f, a, b):
    a, b = mp.mpf(a), mp.mpf(b)
    fa, fb = f(a), f(b)
    if not fa * fb < 0:
        raise ValueError((a, b, fa, fb))
    for _ in range(240):
        m = (a + b) / 2
        fm = f(m)
        if not fm:
            return m
        if fm * fa > 0:
            a, fa = m, fm
        else:
            b = m
    return (a + b) / 2


def extra(u, r=None):
    if not (0 < u < pi):
        return mp.mpf(0)
    y = bisect(
        lambda y: mp.tan(y) - (u+y if r is None else r*mp.tan((u+y)/r)),
        0, pi/2 - mp.mpf('1e-60'),
    )
    z = bisect(
        lambda z: mp.sin(u+z) - z*mp.cos(y)*(
            1 if r is None else mp.sinc(z/r)/mp.cos((u+y)/r)
        ),
        0, pi-u,
    )
    return 2*z


peak = mp.atan(2/pi)
C = 2/pi * mp.sqrt(2*(pi/2)**3) / (1+(pi/2)**2)
assert abs(extra(peak) - pi) < mp.mpf('1e-65')
print("upper-edge C =", mp.nstr(C, 32))
for e in [mp.mpf(10)**(-k) for k in (2, 4, 6, 10)]:
    lo = bisect(lambda u: extra(u) - pi + e, 0, peak)
    hi = bisect(lambda u: extra(u) - pi + e, peak, pi)
    ratio = (hi-lo)/pi/mp.sqrt(e)
    assert abs(ratio - C) < e
    print("deficit", mp.nstr(e, 3), "tail/sqrt(deficit)", mp.nstr(ratio, 24))

worst = mp.mpf(0)
left = mp.mpf(0)
for n in (3, 11, 101, 1001):
    for u in [mp.mpf(10)**(-j) for j in (3, 9, 18, 30)] + [
        peak, pi/2, pi*mp.mpf(4)/5
    ] + [pi-mp.mpf(10)**(-j) for j in (3, 9, 18, 30)]:
        r = n+2*u/pi
        scaled = abs(extra(u, r)-extra(u)) * r**2
        worst = max(worst, scaled)
        if u < mp.mpf('0.01'):
            left = max(left, scaled/u**(mp.mpf(1)/3))
    u = mp.mpf('1e-30')
    r = n+2*u/pi
    expected = 4*(3/(1-1/r**2))**(mp.mpf(1)/3)
    assert abs(extra(u, r)/mp.root(u, 3)-expected) < mp.mpf('1e-17')
assert worst < 2 and left < 3
print("44 finite-ratio comparisons across both seams and the interior")
print("largest r^2*error =", mp.nstr(worst, 14))
print("largest r^2*error/u^(1/3) at left seam =", mp.nstr(left, 14))
