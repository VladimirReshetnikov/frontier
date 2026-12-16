#!/usr/bin/env python3
"""Exact standard-library certificate for the averaged-star polytope.
No floating-point geometry or external packages enter the checks.
"""
if not __debug__:
    raise SystemExit("Run this verifier without Python optimization (-O).")

from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import prod

V=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
A=((0,0,0),(422,39,39),(39,422,39),(39,39,422))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def orbit(a):
    return {tuple(p[i]*s[i] for i in range(3)) for p in permutations(a) for s in V}
W={tuple(-sum(v[k]*a[k] for v,a in zip(V,choice)) for k in range(3)) for choice in product(A,repeat=4)}
reps=(((1,1,1),1266),((-1,-1,-1),1532),((461,39,39),389084),((383,39,-39),323252),((211,211,-39),257376))
facets={(n,b) for nr,b in reps for n in orbit(nr)}
assert len(W)==159 and len(facets)==44
assert all(dot(n,x)<=b for n,b in facets for x in W)
# Enumerate all vertices of the bounded halfspace intersection by exact Cramer arithmetic.
# Boundedness follows already from the first two normal orbits (+/- V).
vertices=set()
for (n1,b1),(n2,b2),(n3,b3) in combinations(facets,3):
    c23=cross(n2,n3);det=dot(n1,c23)
    if det==0:continue
    c31=cross(n3,n1);c12=cross(n1,n2)
    x=tuple(F(b1*c23[k]+b2*c31[k]+b3*c12[k],det) for k in range(3))
    if all(dot(n,x)<=b for n,b in facets):vertices.add(x)
assert len(vertices)==42 and vertices<=W
assert vertices==(orbit((844,0,0))|orbit((766,383,-383))|orbit((805,422,39)))
# The preceding tests establish the complete H- and V-representations of W.

def polygon(points,n):
    drop=next(i for i,c in enumerate(n) if c)
    axes=[i for i in range(3) if i!=drop]
    pts=sorted({(x[axes[0]],x[axes[1]],x) for x in points})
    def orient(p,q,r):return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
    lower=[]
    for p in pts:
        while len(lower)>=2 and orient(lower[-2],lower[-1],p)<=0:lower.pop()
        lower.append(p)
    upper=[]
    for p in reversed(pts):
        while len(upper)>=2 and orient(upper[-2],upper[-1],p)<=0:upper.pop()
        upper.append(p)
    return [p[2] for p in lower[:-1]+upper[:-1]],drop

rows=[]
for n,b in reps:
    ps,drop=polygon([x for x in vertices if dot(n,x)==b],n)
    twice_area_vector=(0,0,0)
    for p,q in zip(ps,ps[1:]+ps[:1]):twice_area_vector=add(twice_area_vector,cross(p,q))
    c=abs(F(twice_area_vector[drop],2*n[drop])) # Euclidean area / norm(n)
    assert all(abs(F(twice_area_vector[k],2))==c*abs(n[k]) for k in range(3))
    N=len(orbit(n));h=max(dot(n,v) for v in V)
    rows.append((n,b,N,c,h))
    print('facet',n,'b',b,'multiplicity',N,'area/norm',c,'h_P',h,'polygon_vertices',len(ps))
volW_over_P=sum(F(N)*c*b/8 for n,b,N,c,h in rows)
assert volW_over_P==F(965762459,1)
assert volW_over_P*F(432*383,500)/4596**3==F(2521573,766000)
# Optional exact central-asymmetry check.
s0=max(F(max(dot(n,tuple(-a for a in x)) for x in vertices),b) for n,b in facets)
assert s0==F(766,633)

# The final rational inner scaling used by the paper.
eta=F(345839,50000)
q=F(91,100)
t=q*eta/4596
assert eta**3<F(432*383,500)
assert t*844>1 # all edge midpoints of P lie in t W
visible=[row for row in rows if t*row[1]<row[4]]
assert [r[0] for r in visible]==[(1,1,1),(461,39,39),(211,211,-39)]
# Since the P-edge midpoints lie in tW, hull is union of tW with four
# non-overlapping exterior vertex caps. Sum visible-facet pyramid volumes.
Vratio=sum(F(N)*c*t*t*max(t*b,h)/8 for n,b,N,c,h in rows)
C2=sum(F(N)*c*h/8 for n,b,N,c,h in visible)
C3=sum(F(N)*c*b/8 for n,b,N,c,h in rows if (n,b,N,c,h) not in visible)
assert C2==F(5019981,4) and C3==279710645
assert Vratio==C2*t*t+C3*t**3
assert Vratio>F(61389,20000) # 3.06945
print('vertices',len(vertices),'facets',len(facets),'Wvolume/P',volW_over_P)
print('central asymmetry',s0)
print('t',t,'C2',C2,'C3',C3)
print('hull volume/P',Vratio,float(Vratio))
print('margin over R',Vratio-F(61389,20000))
print('All exact polytope certificates passed.')


# Six-vector width comparison, computed directly from rational matrices.
def matmul(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3))
                       for j in range(3)) for i in range(3))
def matvec(A,x):
    return tuple(dot(row,x) for row in A)
def gauge(x):
    return max(sum(max(a,0) for a in x),sum(max(-a,0) for a in x))
alpha=F(39,500)
sigma=1-3*alpha
c0=alpha/sigma
A1=tuple(tuple(F(i==j)+c0 for j in range(3)) for i in range(3))
Ainv=tuple(tuple(F(i==j)-alpha for j in range(3)) for i in range(3))
D0=((-1,0,0),(0,-1,0),(0,0,1))
T0=matmul(matmul(Ainv,D0),A1)
roots=((1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,0,-1),(0,1,-1))
expected=(F(49396,47875),)*3+(F(1),F(211,125),F(211,125))
assert matmul(Ainv,A1)==((1,0,0),(0,1,0),(0,0,1))
for w,g in zip(roots,expected):
    image=matvec(T0,w)
    assert gauge(image)==g and gauge(tuple(-x for x in image))==g
    assert g<F(7,4)
    print('root',w,'image',image,'gauge',g)
kappa_bound=F(121,448)*(1+F(766,633))**2
assert kappa_bound==F(236821321,179508672)<F(4,3)
print('quadratic width factor',kappa_bound,'< 4/3')

# Parameters of the final two-case argument. Decimal strings are exact.
R=F('3.06945')
b=F('4.6243')
E0=F('0.104791')
G0=F('0.019624')
eta=F('6.91678')
D=F('0.00036')
Es=F('0.026')
q=F('0.91')
M=1+4*D
Cs2=4*(M+1+1/M)/(27*(1-Es))
def Cmax(e):return 4/((1+3*e)*(2-3*e)**2)
Hb=(1-2*alpha)*b+3-9*alpha+3*alpha*R
Jb=(F(1,3)+E0-2*G0)*b-(3*E0-2*G0)*R
z=q*eta/4596
Phi=F(5019981,4)*z**2+279710645*z**3
assert 3<R<b<6 and R**3<32 and R**4<108
assert 0<alpha<F(1,3) and 0<Es<F(1,6) and 0<E0<F(1,6)
assert 0<G0<E0 and G0+F(2,3)-E0>0
assert F(1,3)+E0-2*G0>0 and 3*E0-2*G0>0
assert b-3*R<0 and R-b<0
assert D>0 and M>1 and Cs2>0 and 0<q<1 and Hb>0 and eta>0
assert Phi==Vratio
margins={
 'minimum star sum minus rational cube':432*sigma-eta**3,
 'mean support-sum budget':eta*(1+D)-Hb,
 'uniform star contact ceiling':Cmax(Es)-M**3,
 'averaged contraction':(1-q)**2-48*Cs2*D,
 'forced hull volume minus R':Phi-R,
 'opposite-contact error ceiling':Cmax(E0)-(R/3)**3,
 'gamma ceiling after positive-sided squaring':9*(1+3*E0)*(G0+F(2,3)-E0)**2-4,
 'endpoint mixed-volume bracket minus one':Jb-1,
}
for label,value in margins.items():
    assert value>0,(label,value)
    print(label+':',value,'=',format(float(value),'.16g'),'> 0')
upper=27/R
previous=F(67500,7673)
other=F(270000,30691)
lower=F(9,2)
assert upper==F(60000,6821)
assert lower<upper<F('8.7964')<previous<other<9
assert previous-upper==F(37500,52337533)
print('NEW UPPER ENDPOINT:',upper,'=',format(float(upper),'.16g'))
print('Decrease from stronger attachment:',previous-upper,'=',format(float(previous-upper),'.16g'))
print('New interval width:',upper-lower,'=',format(float(upper-lower),'.16g'))
print('Interval-width reduction (%):',format(float(100*(previous-upper)/(previous-lower)),'.12g'))
print('ALL EXACT GEOMETRIC AND PARAMETER CHECKS PASSED.')
