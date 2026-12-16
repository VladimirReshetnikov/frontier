"""Exact checks for the constants in the paper. Python 3, standard library."""
from fractions import Fraction as Q
from math import factorial
if not __debug__:
    raise RuntimeError("Run without optimization so that assertions are checked")

# Theorem 1. The last coefficient is decreasing in the corner distance.
d = Q(1,350)
assert Q(1,8)-38*d-48*d*d > Q(1,70)
print('PASS: local stability coefficient')

# Proposition 9. Alternating Taylor bounds. The two input bounds for pi
# follow from the Machin identity with alternating rational series.
def atan_bounds(x):
    p = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(8))
    return p, p+x**17/17
a0,a1 = atan_bounds(Q(1,5))
b0,b1 = atan_bounds(Q(1,239))
pi0,pi1 = Q(31415926,10**7),Q(31415927,10**7)
assert pi0 < 16*a0-4*b1 < 16*a1-4*b0 < pi1
def series(x,start,N):
    return sum((-1)**k*x**(2*k+start)/factorial(2*k+start)
               for k in range(N))
for degree,lo,hi in [(40,76604,76605),(20,93969,93970)]:
    assert Q(lo,100000) < series(degree*pi1/180,0,6)
    assert series(degree*pi0/180,0,5) < Q(hi,100000)
assert Q(17364,100000)<series(pi0/18,1,4)
assert series(pi1/18,1,5)<Q(17365,100000)
a0,a1=Q(17364,76605),Q(17365,76604)
assert Q(4,3)*(1-a1)*(Q(76604,100000)+a0*Q(93969,100000))>Q(1009,1000)
print('PASS: nonagon obstruction')

# Section 11. Expand 64 D V - (3+V)^3 at both endpoints.
def add(*ps):
    return [sum(p[i] for p in ps if i<len(p)) for i in range(max(map(len,ps)))]
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            r[i+j]+=a*b
    return r
def cube(p): return mul(p,mul(p,p))
def P(v):
    return add(mul(mul([4,-2],mul([4,1],[4,1])),v),
               mul([-1],cube(add([3],v))))
assert P([1,1])==[0,16,-24,-15,-2]
coef=[12288,-13824,-24768,-14496,-4416,-872,-144,-18,-1]
assert mul([512],P(cube([1,Q(1,2)])))==[0]+coef
assert sum(z*Q(2,5)**j for j,z in enumerate(coef))>0
assert Q(128,27)<Q(168,100)**3
print('PASS: cyclic symmetry polynomials')

# Section 12. Values in the table, in hundredths, units of 1e-5 and 1e-4.
rows=[
    (140,144,110396,120394,9525,9748,9889),
    (144,148,111140,122040,9383,9744,9922),
    (148,152,111827,123634,9263,9770,9980),
    (152,164,111623,122316,9270,9958,9893),
    (164,168,114003,121800,8686,9335,8871),
]
last=140
for i,j,a,c,*bounds in rows:
    assert i==last and i<j
    last=j
    l,h=Q(i,100),Q(j,100)
    D=(3-h)*(3+h)**2/32
    computed=[]
    for V,z in [(l,a),(min(Q(2),((1+h)/2)**3),c)]:
        assert z**3<=10**15*D*V<(z+1)**3 and 4*z>300000
        b=V/(4*Q(z,100000)-3)
        S=V/l
        values=(4*b/(3*l),(4*b+2*S)**3/(162*V),4*(b+S)**3/(27*V))
        computed.append([int(10000*v)+1 for v in values])
    assert list(map(max,zip(*computed)))==bounds and max(bounds)<10000
    print('PASS:',l,h,*bounds)
assert last==168

R=Q(4911033519345857,1125899906842624)
assert R-Q(2700,619)==Q(683,696932042335584256)
assert R==Q(0x11728f186690c1,2**50)
print('PASS: target comparison')
