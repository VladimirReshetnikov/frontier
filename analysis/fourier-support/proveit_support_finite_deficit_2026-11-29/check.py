#!/usr/bin/env python3
"""Exact rational certificates for the full-range profile proof."""
from fractions import Fraction as R
from math import factorial

def atan_bounds(x, n=16):
    s=sum((-1)**j*x**(2*j+1)/R(2*j+1) for j in range(n))
    return s,s+x**(2*n+1)/R(2*n+1)

al,au=atan_bounds(R(1,5))
bl,bu=atan_bounds(R(1,239))
pl,pu=16*al-4*bu,16*au-4*bl
assert R('3.14159265358979323846') < pl < pu < R('3.14159265358979323847')
# Use shorter decimal bounds to keep the arithmetic fast.
pl,pu=R('3.14159265358979323846'),R('3.14159265358979323847')

def sc(x, shift):
    s=sum((-1)**i*x**(2*i+shift)/factorial(2*i+shift) for i in range(12))
    return s,s+x**(24+shift)/factorial(24+shift)

def sl(x): return sc(R(x),1)[0]
def su(x): return sc(R(x),1)[1]
def cl(x): return sc(R(x),0)[0]
def cu(x): return sc(R(x),0)[1]

def hl(x): return R(x)/(1-cl(x))
def hu(x): return R(x)/(1-cu(x))
def Flo(x):
    x=R(x)
    return 1+R(1,9)-(pu/2)**2*(x**-2+(2*pl-x)**-2)
def Fhi(x):
    x=R(x)
    return 1+R(1,9)-(pl/2)**2*(x**-2+(2*pu-x)**-2)

assert sl('2.34') > R('.71') and su('2.2') < R('.82')
assert cu('2.2') < -R('.58') and cl('2.34') > -R('.70')
assert (1-cl('2.34')-R('2.34')*sl('2.34')) / R('1.58')**2 < R('.01')
assert hl('2.2') > hu('2.34')
assert cu('.4') < R('.93') and sl('2.74') > R('.38') and sl('1.8') > R('.38')
assert cl('.5')/su('.5') > R('1.8')
assert sl((pl-R('2.34'))*R('.88')) > R('.6')
assert (R('1.8')/R('.82')-R('2.34')/R('1.58')) > R('.7')
assert R('.58')*(1-R('.93'))*R('.7')/2 > R('.0014')
assert R('4.4')/R('2.34')-1 > R('.88')
assert 1-cl('2.331')-R('2.331')*sl('2.331') < 0
assert 1-cu('2.34')-R('2.34')*su('2.34') > 0
assert Flo('2.331') > R('.499')
assert Fhi('2.331') < R('.5') < Flo('2.34')
assert 1-(pu/2/R('2.331'))**2 > R('.5')
assert 2*pu-R('2.331')+R('.1') < R('4.06')
assert 5*pl/2-R('.1') > R('7.7')
assert 2*(pl/2)**2*(R('4.06')**-3-R('7.7')**-3) > R('.05')
assert R('.71')/R('1.7')**2/(2*(pu/2)**2/R('2.331')**3) > R('.6')

# A lower bound on 3 sin(k)(k^-4+l^-4)-(2+cos(k))(k^-3-l^-3),
# with l=2 pi-k. The mesh is rational and endpoints are evaluated
# by alternating Taylor bounds. On the first bin sin is unimodal,
# hence its minimum is still at one of the two endpoints.
minimum=1
for j in range(15700,23400):
    a,b=R(j,10000),R(j+1,10000)
    ll,lu=2*pl-b,2*pu-a
    lower=3*min(sl(a),sl(b))*(b**-4+lu**-4)-(2+cu(a))*(a**-3-lu**-3)
    minimum=min(minimum,lower)
assert minimum>R('0.0002')
print('All rational bounds verified; minimum mesh lower bound:',float(minimum))

a,b=R('2.33410650074370'),R('2.33410650074372')
assert Fhi(a)<R('.5')<Flo(b)
Clo,Chi=2*(1-1/(1-cu(a))),2*(1-1/(1-cl(b)))
assert R('.8174895655924')<Clo<Chi<R('.8174895655925')
print('Certified linear constant: 0.8174895655924 < C < 0.8174895655925')
