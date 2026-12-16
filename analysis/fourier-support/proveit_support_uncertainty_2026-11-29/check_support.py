"""Numerical checks, not interval certificates."""
import mpmath as mp
mp.mp.dps=100
pi=mp.pi
zero=mp.besseljzero(0,1)
def F(n,t,a):
    return sum(mp.cos(t*mp.cos(a-j*pi/n)) for j in range(n))/n
for n in (2,3,4,5,6,8,12,16,24):
    a=mp.mpf(0) if n%2 else pi/(2*n)
    lo,hi=mp.mpf(0),pi
    for _ in range(345):
        t=(lo+hi)/2
        if F(n,t,a)>0: lo=t
        else: hi=t
    t=(lo+hi)/2
    vals=[F(n,t,j*pi/(24*n)) for j in range(25)]
    assert abs(F(n,t,a))<mp.mpf('1e-97')
    assert min(vals)>-mp.mpf('1e-95')
    assert F(n,t,a+pi/(2*n))>0
    if n==3:
        assert abs(t-2*mp.acos((mp.sqrt(3)-1)/2))<mp.mpf('1e-98')
    asym=2*(zero/2)**(2*n)/mp.factorial(2*n)/mp.besselj(1,zero)
    print(n,'R at unit lengths:',mp.nstr(t/(2*pi),21),'asymptotic gap ratio:',mp.nstr((zero-t)/asym,12))
for d in map(mp.mpf,('1e-4','1e-6','1e-8')):
    q=mp.sin(pi*d/2)/(1+mp.sin(pi*d/2))
    D1=1-(1+d)**-2
    D2=D1+mp.mpf(1)/9-(3-d)**-2
    assert abs(q/D1-pi/4)<d
    assert abs(q/D2-27*pi/104)<d
    print('delta',mp.nstr(d),'W1/D1',mp.nstr(q/D1,15),'W1/D2',mp.nstr(q/D2,15))
