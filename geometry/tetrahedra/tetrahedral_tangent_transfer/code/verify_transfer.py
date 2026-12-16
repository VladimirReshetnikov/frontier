#!/usr/bin/env python3
"""Exact small depth-gap certificate and analytic transfer constants.
No floating-point arithmetic enters a proof decision. Python 3, stdlib only.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, prod
import json

TH = F(162139, 100000)
TH0 = F(81, 50)
E = F(708, 10000)
EL = F(67, 1000)
D = 2 + F(555, 8192)
R0 = F(881, 250)
R = F(7049, 2000)
L0, L1 = 3 + EL, 3 + E
CAP = (F(185,100),) + (F(221,100),)*3
VAR = (F(179,100),) + (F(249,100),)*3
FLOOR = (F(11,10000),) + (F(8,10000),)*3
TANGENT_M = (F(105,100),) + (F(104,100),)*3
A = (1-E)**3
B = 2*E-2*E*E/3
T = (F(0),F(1,25),F(2,25),F(3,25),F(4,25),F(1,5))
TARGET = (TH/2)**4
M_SCALE = 100000
SQ_SCALE = 10000000


def ceil_sqrt(x):
    assert x >= 0
    n = x.numerator*SQ_SCALE**2
    d = x.denominator
    k = isqrt(n//d)
    if k*k*d < n:
        k += 1
    assert k*k*d >= n
    return F(k,SQ_SCALE)


def product_at(m,h):
    return m*(3+h-m)**2/4


@lru_cache(None)
def max_x(h):
    """Upper bound from product >= 1 and sum <= 3+h."""
    assert 0 <= h <= E
    s = 3+h
    lo = (s*M_SCALE/3).__floor__()
    hi = 3*M_SCALE//2
    assert F(hi,M_SCALE) > s/3 and product_at(F(hi,M_SCALE),h)<1
    while hi-lo>1:
        mid=(hi+lo)//2
        m=F(mid,M_SCALE)
        if m>s/3 and product_at(m,h)<1:
            hi=mid
        else:
            lo=mid
    m=F(hi,M_SCALE)
    assert m>s/3 and m<s and product_at(m,h)<1
    return m


def constants():
    margins={}
    def positive(name,x):
        assert x>0, (name,x)
        margins[name]=str(x)
    assert 0 < EL < E <= F(9,100)
    positive('small_depth_gap',2*(1-EL)**3-TH)
    positive('global_minimum_X',1-product_at(F(7,10),E))
    a=(1-EL)**3; b=2*EL-2*EL**2/3
    positive('small_gap_factor_monotonicity',3*a-b*(F(3,2)-EL)-4*b*EL)
    positive('global_maximum_X',1-product_at(F(3,2),E))
    positive('row_product_positivity',A-B*E)
    positive('universal_contact_cap',CAP[1]**2-3*TH)
    # Largest-alpha row: min(alpha,L-1-alpha)+min(1,theta/(1+alpha)).
    # The maximum is bounded by max(theta, H+theta/(1+H)), H=(2+E)/2.
    h=(2+E)/2
    assert h>TH-1 and TH>1
    positive('large_depth_row_cap_1',CAP[0]-TH)
    positive('large_depth_row_cap_2',CAP[0]-(h+TH/(1+h)))
    for i in (0,1):
        c,v,f,m=CAP[i],VAR[i],FLOOR[i],TANGENT_M[i]
        assert c<L0<=L1<2*c
        for label,l in [('lo',L0),('hi',L1)]:
            positive(f'variance_{i}_{label}',v-(c*c+(l-c)**2-l*l/3))
        assert m>(3+f)/3
        positive(f'tangent_coordinate_bound_{i}',1-product_at(m,f))
        x=L0*EL/3-L1*f/3
        assert x>0
        positive(f'tangent_squared_margin_{i}',x*x-v*2*m*f)
    k=D/(2+E); d=TH-1
    g=1+d+2*(TH/(1+d/2)-1)
    gamma=k-(1-k)/(3*d)
    assert 0<gamma<k<1
    positive('original_volume_ceiling',R**3-27*TH)
    positive('reflected_budget_below_ceiling',R-g)
    positive('normalized_excursion_margin',TH0-1-gamma*d)
    positive('normalized_elementary_margin',TH0-k*TH-(1-k)/3)
    positive('normalized_corner_cubic_margin',27*TH0-(k*R+(1-k)*g)**3)
    positive('normalized_defect_budget_margin',R0-(1+k*k*(R-1)+2*(1-k)*D))
    positive('lambda_interval_nonempty',k-D/(R-1))
    return margins


@lru_cache(None)
def row_data(h,i):
    m=max_x(h)
    u=L1*(1-E+h/3)+ceil_sqrt(VAR[i]*2*m*h)
    return m,u,A-B*h


def scores(l,h):
    base=F(1); us=[]; hs=[]; ps=[]
    for i in range(4):
        m,u,a=row_data(h[i],i)
        js=tuple(j for j in range(4) if j!=i)
        assert m>E and a>0
        base*=a*prod(1+l[j]/(m-E) for j in js)
        us.append(u+CAP[i]*sum(h[j] for j in js))
        hs.append(m-E+max(h[j] for j in js))
        ps.append(CAP[i]*(L0-CAP[i]))
    for t in T:
        rho=t/(1-t)
        yield base*(1-t)**12*prod(1+rho*L0**2/u+rho*rho*p/hh**2 for u,p,hh in zip(us,ps,hs))


def verify():
    stack=[(list(FLOOR),[E]*4,0)]
    nodes=split=empty=0; hits=[0]*len(T); maxdepth=0; minmargin=None
    while stack:
        l,h,depth=stack.pop(); nodes+=1; maxdepth=max(maxdepth,depth)
        assert depth<=80 and nodes<=1000000, 'unresolved certificate'
        # Among rows 1,2,3, symmetry permits descending delta order.
        for i in (1,2):
            l[i]=max(l[i],l[i+1]);h[i+1]=min(h[i+1],h[i])
        if any(a>b for a,b in zip(l,h)):
            empty+=1;continue
        for j,v in enumerate(scores(l,h)):
            if v>=TARGET:
                hits[j]+=1
                margin=v-TARGET
                minmargin=margin if minmargin is None else min(minmargin,margin)
                break
        else:
            i=max(range(4),key=lambda j:h[j]-l[j])
            assert h[i]>l[i], 'unresolved point'
            m=(h[i]+l[i])/2
            hh=h.copy();hh[i]=m
            ll=l.copy();ll[i]=m
            stack.append((ll,h.copy(),depth+1));stack.append((l.copy(),hh,depth+1))
            split+=1
    assert nodes==1+2*split==split+empty+sum(hits)
    assert minmargin is not None and minmargin>0
    return {'status':'PASS','theta':str(TH),'depth_gap_e':str(E),'nodes':nodes,
            'binary_splits':split,'empty':empty,'accepted_by_t':{str(t):n for t,n in zip(T,hits)},
            'max_depth':maxdepth,'min_margin_floor_1e12':(minmargin*10**12).__floor__(),
            'cached_row_data':row_data.cache_info().currsize}

if __name__=='__main__':
    print(json.dumps({'exact_constants':constants(),'depth_gap_certificate':verify()},indent=2))
