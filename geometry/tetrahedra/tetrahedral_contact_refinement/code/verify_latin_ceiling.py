#!/usr/bin/env python3
"""Exact arithmetic over Q(sqrt(10)) for a limitation of a relaxed contact family.

No third-party dependencies. Proves the common threshold of (i) every triangle
formed by independently interpolating a contact c_i toward any vertex v_w,
w != i, with arbitrary real interpolation coefficients in [0,1]; (ii) all
65 partitions of six whole normal-arc sums into four nonempty groups; and
(iii) every real complementary-pair mixing weight. It also checks that the
pairwise-volume-defect bound excludes this example geometrically at that
threshold. This is a limitation of the named relaxation, NOT a lower bound
for the universal tetrahedral enclosure constant.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb
import json

@dataclass(frozen=True)
class Q:
    a:F=F(0)
    b:F=F(0)
    def __post_init__(self):
        object.__setattr__(self,'a',F(self.a));object.__setattr__(self,'b',F(self.b))
    def __add__(self,o):
        o=q(o);return Q(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return Q(-self.a,-self.b)
    def __sub__(self,o):return self+-q(o)
    def __rsub__(self,o):return q(o)+-self
    def __mul__(self,o):
        o=q(o);return Q(self.a*o.a+10*self.b*o.b,self.a*o.b+self.b*o.a)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=q(o);d=o.a*o.a-10*o.b*o.b
        if not d:raise ZeroDivisionError()
        return self*Q(o.a/d,-o.b/d)
    def __pow__(self,n):
        assert n>=0
        r=Q(1)
        for _ in range(n):r=r*self
        return r
    def sign(self):
        a,b=self.a,self.b
        if not b:return (a>0)-(a<0)
        if not a:return (b>0)-(b<0)
        if a>0 and b>0:return 1
        if a<0 and b<0:return -1
        d=a*a-10*b*b
        assert d!=0 # 10 is nonsquare; rational nonzero a,b cannot cancel.
        return ((d>0)-(d<0)) if a>0 else -((d>0)-(d<0))
    def __eq__(self,o):
        try:o=q(o)
        except (TypeError,ValueError):return False
        return self.a==o.a and self.b==o.b
    def __gt__(self,o):return (self-o).sign()>0
    def __ge__(self,o):return (self-o).sign()>=0
    def __lt__(self,o):return (self-o).sign()<0
    def __le__(self,o):return (self-o).sign()<=0
    def __float__(self):return float(self.a)+float(self.b)*10**.5
    def exact(self):return f'({self.a}) + ({self.b}) sqrt(10)'
def q(x):return x if isinstance(x,Q) else Q(x)
Z=(0,0,0)
def const(x):return {Z:q(x)}
def plus(a,b):
 c=a.copy()
 for k,v in b.items():c[k]=c.get(k,Q())+v
 return {k:v for k,v in c.items() if v!=Q()}
def neg(a):return {k:-v for k,v in a.items()}
def mul(a,b):
 c={}
 for i,u in a.items():
  for j,v in b.items():
   k=tuple(x+y for x,y in zip(i,j));c[k]=c.get(k,Q())+u*v
 return {k:v for k,v in c.items() if v!=Q()}
def times(*args):
 r=const(1)
 for p in args:r=mul(r,p)
 return r
S=[{tuple(int(j==i) for j in range(3)):Q(1)} for i in range(3)]
keys=tuple(product(range(3),repeat=3))
def bernstein(p):
 assert all(max(k)<=2 for k in p)
 out={}
 for k in keys:
  out[k]=sum((v*q(F(comb(k[0],j[0])*comb(k[1],j[1])*comb(k[2],j[2]),comb(2,j[0])*comb(2,j[1])*comb(2,j[2]))) for j,v in p.items() if all(j[d]<=k[d] for d in range(3))),Q())
 return out
def split(B,axis):
 L={};R={};other=[d for d in range(3) if d!=axis]
 for a,b in product(range(3),repeat=2):
  line=[]
  for c in range(3):
   k=[0]*3;k[other[0]]=a;k[other[1]]=b;k[axis]=c;line.append(B[tuple(k)])
  u,v,w=line;mid=(u+2*v+w)/4
  left=[u,(u+v)/2,mid];right=[mid,(v+w)/2,w]
  for c in range(3):
   k=[0]*3;k[other[0]]=a;k[other[1]]=b;k[axis]=c;L[tuple(k)]=left[c];R[tuple(k)]=right[c]
 return L,R
stats={'bernstein_nodes':0,'bernstein_leaves':0,'maximum_subdivision_depth':0}
def verify(B,depth=0):
 stats['bernstein_nodes']+=1;stats['maximum_subdivision_depth']=max(stats['maximum_subdivision_depth'],depth)
 if all(v.sign()>=0 for v in B.values()):stats['bernstein_leaves']+=1;return
 assert depth<24,'unresolved tensor Bernstein box'
 L,R=split(B,depth%3);verify(L,depth+1);verify(R,depth+1)
def det3(M):
 return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
x=Q(F(13,18),F(-2,9));half=Q(F(1,2))
assert 0<x<half
assert 36*x*x-52*x+1==Q()
t=Q(F(3,2))+2*x-2*x*x
b=half-x
assert t==(1+b/2)**2
N=[[-half,x,half,1-x],[x,-half,1-x,half],[half,1-x,-half,x],[1-x,half,x,-half]]
assert all(sum(row,Q())==1 for row in N)
# The Klein four group acts transitively on omitted roles and preserves N.
automorphisms=[]
for p in permutations(range(4)):
 if all(N[p[i]][p[j]]==N[i][j] for i in range(4) for j in range(4)):automorphisms.append(p)
assert len(automorphisms)==4 and {p[0] for p in automorphisms}==set(range(4))
# Continuous triangles. All gaps are nonnegative because diagonal coordinates
# are <=0 and all off-diagonal coordinates are >=0. Every Q lies in H.
roles=[1,2,3]
for ws in product(*[[w for w in range(4) if w!=i] for i in roles]):
 Qrows=[]
 for k,i in enumerate(roles):
  Qrows.append([plus(mul(S[k],const(N[i][j])),mul(plus(const(1),neg(S[k])),const(int(ws[k]==j)))) for j in range(4)])
 G=[[plus(Qrows[k][j],neg(Qrows[l][j])) for l,j in enumerate(roles)] for k in range(3)]
 T=plus(times(G[0][1],G[1][2],G[2][0]),times(G[0][2],G[2][1],G[1][0]))
 verify(bernstein(plus(const(t),neg(T))))
 # Full contact at s=(1,1,1) attains the threshold.
 assert sum(T.values(),Q())==t
# Every nonempty partition of the six full arc sums.
E=list(combinations(range(4),2));arcs=[]
for i,j in E:
 v=[Q() for _ in range(4)];v[i]=N[i][j]+half;v[j]=N[j][i]+half
 arcs.append([v[k]-v[3] for k in range(3)])
assert all(sum((v[k] for v in arcs),Q())==0 for k in range(3))
partitions=0;attaining=0
for p in product(range(4),repeat=6):
 if set(p)!=set(range(4)) or p[0]!=0 or not(p.index(1)<p.index(2)<p.index(3)):continue
 W=[[sum((arcs[e][k] for e in range(6) if p[e]==g),Q()) for k in range(3)] for g in range(3)]
 d=det3(W);d=d if d.sign()>=0 else -d
 assert d<=t
 partitions+=1;attaining+=d==t
assert partitions==65 and attaining>0
# True excursions of H=conv(P,c_i): minima occur at a generating point.
points=[[Q(int(i==j)) for j in range(4)] for i in range(4)]+N
exc=[]
for i,j in E:exc.append(-min(p[i]+p[j] for p in points))
assert exc==[b,Q(),Q(),Q(),Q(),b]
# Hence the only nontrivial complementary score is (1+lambda b)(1+(1-lambda)b),
# whose maximum t occurs at lambda=1/2: difference b^2(lambda-1/2)^2 >=0.
# The pairwise-volume-defect estimate already excludes this relaxed example:
R=3+2*(half*half-x*x)
assert R==Q(F(7,2))-2*x*x
assert R**3/27>t
stats.update({'verified':True,'interpolation_vertex_choices':27,'omitted_roles_covered_by_symmetry':4,'whole_arc_partitions':partitions,'whole_arc_partitions_attaining_threshold':attaining,'x_exact':x.exact(),'x_decimal':float(x),'threshold_exact':t.exact(),'threshold_decimal':float(t),'volume_lower_exact':R.exact(),'volume_lower_decimal':float(R),'volume_score_lower_decimal':float(R**3/27)})
print(json.dumps(stats,indent=2))
