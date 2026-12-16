#!/usr/bin/env python3
"""Exact scalar checker for the refined transfer to a completed finite theorem.

This verifies transfer inequalities, not the analytic depth authorization or
finite traversal. All acceptance decisions use integers and fractions.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
import argparse,json,hashlib


def ceil(q):
    q=F(q)
    return -(-q.numerator//q.denominator)


def root_ceiling(q,degree,scale):
    """Least n with (n/scale)**degree >= q, by integer bisection."""
    q=F(q)
    lo,hi=0,scale
    while hi**degree*q.denominator<q.numerator*scale**degree:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**degree*q.denominator>=q.numerator*scale**degree:
            hi=mid
        else:
            lo=mid
    assert hi**degree*q.denominator>=q.numerator*scale**degree
    assert (hi-1)**degree*q.denominator<q.numerator*scale**degree
    return F(hi,scale)


def cover(theta0):
    CD=10**6
    largest=ceil(CD*(theta0-1))
    central=ceil(20000*(root_ceiling(theta0,2,10**18)-1))*100
    # Recompute central by exact comparisons instead of trusting over-rounding.
    while (1+F(central-100,2*CD))**2>=theta0:
        central-=100
    while (1+F(central,2*CD))**2<theta0:
        central+=100
    rectangles=[None]*5
    derivations=[]
    for j in range(2):
        lo=central+(largest-central)*j//2
        hi=central+ceil(F((largest-central)*(j+1),2))
        candidates=[(largest,None)]
        for q in range(1,1000):
            t=F(q,1000)
            candidates.append((ceil(CD*(theta0/(1+t*F(lo,CD))-1)/(1-t)),t))
        cap,t=min(candidates,key=lambda x:x[0])
        if t is not None:
            assert (1+t*F(lo,CD))*(1+(1-t)*F(cap,CD))>=theta0
        idx=2*(1-j)
        rectangles[idx]=[F(hi,CD),F(cap,CD)]
        rectangles[idx+1]=[F(cap,CD),F(hi,CD)]
        derivations.append(dict(lower=lo,upper=hi,cap=cap,weight=str(t)))
    rectangles[4]=[F(central,CD)]*2
    assert rectangles[0][0]==theta0-1, 'This transfer uses the exact axis endpoint.'
    assert rectangles[2][0]<rectangles[0][0]
    assert rectangles[0][1]<rectangles[2][1]<=rectangles[4][0]<rectangles[2][0]
    return rectangles,derivations


def check(theta,gamma,theta0,D0):
    theta,gamma,theta0,D0=map(F,[theta,gamma,theta0,D0])
    assert 1<theta0<theta<2
    assert D0<gamma<=F(207,100)
    kappa=D0/gamma
    h=(1-kappa)/3
    R=root_ceiling(27*theta,3,10**12)
    G=4*root_ceiling(theta,2,10**12)-3
    R0=root_ceiling(27*theta0,3,10000)
    assert R>G>0 and R>=1+gamma
    rects,derivations=cover(theta0)
    endpoint=theta0-1
    cut=F(207,100)
    weight=F(37,40)
    H=(1-weight)*(1+cut)+weight*R
    B=(H**3/27-1)/weight
    assert B>=0
    small_cap=kappa*B-h
    large_cap=D0/cut*(theta-F(2,3))-F(1,3)
    # Main route: the mixed-measure cap stays coupled to the actual D.
    # Phi(D)=D0/D * (B(D)+1/3)-1/3, H(D)=tR+(1-t)(1+D).
    # Its derivative has sign N(D)=[3(1-t)D-H(D)]H(D)^2+27-9t.
    # N'(D)=6(1-t)^2 D H(D)>=0, and D<R-1, so N(R-1)<0
    # proves monotonic decrease over the whole required depth interval.
    endpoint_derivative=(3*(1-weight)*(R-1)-R)*R**2+27-9*weight
    H_gamma=(1-weight)*(1+gamma)+weight*R
    B_gamma=(H_gamma**3/27-1)/weight
    monotone_cap=kappa*B_gamma-h
    assert B_gamma>0 and monotone_cap>0
    holes=[]
    for X,Y,t in [(rects[4][0],rects[2][1],F(1,2)),
                  (rects[2][0],rects[0][1],F(643,1000))]:
        x=(X+h)/kappa;y=(Y+h)/kappa
        assert 0<t<1
        phi=(1+t*x)*(1+(1-t)*y)
        assert phi>=theta
        optimal_t=F(1,2)+(x-y)/(2*x*y)
        assert 0<optimal_t<1
        optimal_phi=(1+optimal_t*x)*(1+(1-optimal_t)*y)
        assert optimal_phi>=phi
        holes.append(dict(X=str(X),Y=str(Y),original_x=str(x),original_y=str(y),
                          weight=str(t),threshold=str(phi),margin=str(phi-theta),
                          decimal_margin=float(phi-theta),
                          optimal_weight=str(optimal_t),optimal_threshold=str(optimal_phi),
                          optimal_margin=str(optimal_phi-theta)))
    row=(1+kappa*(theta-1))*(1+2*kappa)/3
    corner=(kappa*R+(1-kappa)*G)**3
    defect=kappa*kappa*(R-1)+D0*(1-2*kappa)
    margins={
        'monotonicity':-endpoint_derivative,
        'monotone_axis':endpoint-monotone_cap,
        'small_depth_axis':endpoint-small_cap,
        'large_depth_axis':endpoint-large_cap,
        'row':theta0-row,
        'corner':27*theta0-corner,
        'defect':R0-1-D0-defect,
        'cube_root':R**3-27*theta,
        'square_root':(G+3)**2-16*theta,
    }
    assert all(x>0 for x in margins.values()),margins
    upper_cubed=F(729,1)/theta
    upper_hi=root_ceiling(upper_cubed,3,10**15)
    upper_lo=upper_hi-F(1,10**15)
    assert upper_lo**3<upper_cubed<upper_hi**3
    with localcontext() as context:
        context.prec=70
        upper_decimal=str((Decimal(upper_cubed.numerator)/Decimal(upper_cubed.denominator))**(Decimal(1)/3))
    return dict(status='PASS',scope='Refined scalar transfer only; requires separately proved depth authorization and complete finite theorem.',
        theta=str(theta),gamma=str(gamma),theta0=str(theta0),D0=str(D0),
        kappa=str(kappa),h=str(h),R=str(R),G=str(G),R0=str(R0),
        depth_cut=str(cut),mixing_weight=str(weight),mixed_support=str(H),
        individual_original_cap=str(B),individual_transferred_cap=str(small_cap),
        mixed_support_at_gamma=str(H_gamma),individual_cap_at_gamma=str(B_gamma),
        monotone_transferred_cap=str(monotone_cap),derivative_endpoint=str(endpoint_derivative),
        rectangles=[[str(x) for x in row] for row in rects],cap_derivations=derivations,
        holes=holes,margins={k:str(v) for k,v in margins.items()},
        decimal_margins={k:float(v) for k,v in margins.items()},
        upper_cubed=str(upper_cubed),upper_decimal=upper_decimal,
        upper_lower=str(upper_lo),upper_upper=str(upper_hi))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--theta',required=True)
    p.add_argument('--gamma',required=True)
    p.add_argument('--base-theta',default='821/500')
    p.add_argument('--base-depth',default='4235/2048')
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    rec=check(a.theta,a.gamma,a.base_theta,a.base_depth)
    data=json.dumps(rec,indent=2)+'\n'
    if a.output:a.output.write_text(data)
    print(data,end='')

if __name__=='__main__':main()
