#!/usr/bin/env python3
"""Independent exact audit of the new depth-cap tetrahedral certificate.

No primary proof module is imported. The envelope numerator is evaluated
directly at six rational nodes; exact Bernstein interpolation recovers its
entire degree-five polynomial. The script also checks all local variance
steps, three diagonal duals, the forced deficit, amplification, and transfer.
The geometric lemmas and the separate inherited finite theorem are premises.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import comb,isqrt
from pathlib import Path
import json

BETA=F(5,2); E=F(7,100); W0=F(571801,100000)
ELL=F(629373,1000000); U=F(1496491,1000000)
THETA=F(216324158,132203125)
E_LOCAL=F(1369,20000); DG=F(626243,10000000)
DL=F(124129,2000000); DS=F(15097,250000)
CUT=F(1393,1250); MG=F(277,125); ML=F(2643,1250); MS=F(8641,5000)
A=F(81753,100000); B=F(53,50); Z=F(1,250); ZETA=F(22363,10000000)
ABASE=1+BETA; CBASE=ABASE*(1+2*BETA); DBASE=ABASE**3-BETA**3


def solve(matrix,values):
    a=[list(row)+[v] for row,v in zip(matrix,values)]
    n=len(values)
    for i in range(n):
        pivot=next(j for j in range(i,n) if a[j][i])
        a[i],a[pivot]=a[pivot],a[i]
        divisor=a[i][i];a[i]=[v/divisor for v in a[i]]
        for j in range(n):
            if j!=i:
                c=a[j][i]
                a[j]=[v-c*w for v,w in zip(a[j],a[i])]
    return [row[-1] for row in a]


def bernstein_interpolation(function,lo,hi,degree):
    nodes=[F(j,degree) for j in range(degree+1)]
    matrix=[[F(comb(degree,k))*t**k*(1-t)**(degree-k)
             for k in range(degree+1)] for t in nodes]
    values=[function(lo+(hi-lo)*t) for t in nodes]
    coefficients=solve(matrix,values)
    # Distinct additional node; the degree assertion is supplied algebraically.
    t=F(2,2*degree+3)
    recovered=sum((c*comb(degree,k)*t**k*(1-t)**(degree-k)
                   for k,c in enumerate(coefficients)),F(0))
    assert recovered==function(lo+(hi-lo)*t)
    return coefficients


def variance_coefficient(H):
    assert 0<=H<=F(1,2)
    den=CBASE-DBASE*H/3
    assert den>0
    return 2*ABASE**3/den


def ceil_fraction(x,den):
    return F(-(-x.numerator*den//x.denominator),den)


def ceil_sqrt(x,den):
    n=isqrt(x.numerator*den*den//x.denominator)
    if F(n,den)**2<x:n+=1
    r=F(n,den)
    assert r*r>=x and (n==0 or (r-F(1,den))**2<x)
    return r


def fresh_bootstrap(G,den=10**10):
    assert 0<=G<=E
    w=W0;records=[]
    for _ in range(6):
        H=ceil_sqrt(F(2,3)*w*G,den)
        if H>F(1,2):H=U-1
        new=ceil_fraction(variance_coefficient(H),den)
        records.append([str(w),str(H),str(new)])
        w=min(w,new)
    return w,records


def audit_bootstrap(records,G,den,fallback):
    assert len(records)==6 and 0<=G<=E
    w=W0;margins=[]
    for rec in records:
        if isinstance(rec,dict):
            old,H,new=(F(rec[k]) for k in ('w_old','H','w_new'))
        else:
            old,H,new=map(F,rec)
        assert old==w
        sqrt_target=F(2,3)*w*G
        rounded=ceil_sqrt(sqrt_target,den)
        expected=U-1 if fallback and rounded>F(1,2) else rounded
        assert H==expected and 0<=H<=F(1,2)
        if H*H<sqrt_target:
            assert fallback and H==U-1  # Global coordinate bound replaces sqrt.
        direct=variance_coefficient(H)
        assert new==ceil_fraction(direct,den) and new>=direct
        margins.append(str(new-direct));w=min(w,new)
    return w,margins


def check_mean_variance():
    assert CBASE-DBASE/6==F(395,24)>0
    assert 1-F(1,2)/3>0 and ABASE>BETA>0
    records=[]
    for H in (F(0),F(1,2)):
        def quotient(t):
            if t==0:
                dA3=3*BETA*ABASE**2
                dC=dA3+ABASE**3-BETA**3
                return (3*ABASE**3*(dC-dA3*H/3)
                        -(3*dA3+3*ABASE**3)*(CBASE-DBASE*H/3))
            m=1+t;aa=1+BETA*m
            c=aa**3*m-BETA**2*aa;dd=aa**3-BETA**3
            return (3*ABASE**3*(c-dd*H/3)
                    -aa**3*(m*m+m+1)*(CBASE-DBASE*H/3))/t
        cs=bernstein_interpolation(quotient,F(0),E/3,4)
        assert min(cs)>0
        records.append({'H':str(H),'bernstein':[str(c) for c in cs]})
    return records


def check_global_bounds():
    maxsum=3+E;mean=maxsum/3
    def barrier(p):
        other=(maxsum-p)/2
        return (1+BETA*mean)**3*p*other**2/((1+BETA*p)*(1+BETA*other)**2)
    assert 0<ELL<mean<U<maxsum
    assert barrier(ELL)<1 and barrier(U)<1
    assert U-1<F(1,2)
    # The sharper mean lemma already proves the looser bootstrap start W0.
    assert W0>variance_coefficient(U-1)
    assert ELL>DG>0
    return {'lower_barrier_margin':str(1-barrier(ELL)),
            'upper_barrier_margin':str(1-barrier(U)),
            'initial_variance_margin':str(W0-variance_coefficient(U-1)),
            'positive_shifted_coordinate':str(ELL-DG)}


def loss_derivative(w):
    # D'(m) N(m)-D(m) N'(m), polynomial degree four in t=m-1.
    def value(t):
        m=1+t;aa=1+BETA*m
        den=aa**3-BETA**3
        num=BETA**3*(m*m+m+1)/3+BETA**2*w/2
        dd=3*BETA*aa**2;dn=BETA**3*(2*m+1)/3
        return dd*num-den*dn
    nodes=list(map(F,range(5)))
    coefficients=solve([[t**k for k in range(5)] for t in nodes],
                       [value(t) for t in nodes])
    assert min(coefficients)>0
    t=F(2,7)
    assert sum((c*t**k for k,c in enumerate(coefficients)),F(0))==value(t)
    return coefficients


def check_diagonals(data):
    records=data.get('diagonals',data)
    assert F(data['e'])==E_LOCAL and F(data['cut'])==CUT
    assert F(data['zeta'])==ZETA
    result=[]
    for name,d,M in [('general',DG,MG),('low',DL,ML),('special',DS,MS)]:
        row=records[name]
        assert (F(row['e']),F(row['d']),F(row['M']))==(E_LOCAL,d,M)
        q=E_LOCAL-d
        assert F(row['q'])==q and 0<d<E_LOCAL<=E
        assert (3+E_LOCAL)/2<M<3
        w,margins=audit_bootstrap(row['bootstrap'],q,10**12,False)
        assert F(row['w'])==w
        cs=loss_derivative(w)
        assert cs==list(map(F,row['product_derivative']))
        c1=(BETA**3+BETA**2*w/2)/DBASE
        assert F(row['c1'])==c1
        P=1-c1*q;assert P==F(row['P']) and P>0
        x,y,mu=(F(row[k]) for k in ('x','y','mu'))
        assert x>0 and y>0 and mu>0
        c=P/(x*y);a1=c/x;a2=c/y
        assert (c,a1,a2)==tuple(F(row[k]) for k in ('c','a1','a2'))
        assert a1*a2*P==c**3 and 0<a1<1 and 0<a2<1
        assert (1-a2)*mu<3-M
        b1,b2=F(row['b1']),F(row['b2'])
        assert b1>=0 and b2>=0
        r1=(1-a1)*mu*M;r2=(1-a2)*mu*(3+E_LOCAL-M)
        assert b1*b1<=r1 and b2*b2<=r2
        bound=(3+E_LOCAL+3*mu-3*c-2*b1-2*b2)/(1+BETA*mu)
        assert bound==F(row['bound']) and d-bound==F(row['margin'])>0
        result.append({'name':name,'diagonal':str(d),'cap':str(M),
                       'dual_margin':str(d-bound),'product_coefficient':str(c1),
                       'product_derivative_power_coefficients':[str(c) for c in cs],
                       'bootstrap_rounding_margins':margins})
    assert MG**2>3*THETA
    assert ML==1+CUT and CUT>THETA-1
    special_cap=2+E_LOCAL-CUT+THETA/(1+CUT)
    assert special_cap<MS
    assert ZETA==min(4*(DG-DL),DG-DS)>0
    return {'rows':result,'global_cap_margin':str(MG**2-3*THETA),
            'special_cap_margin':str(MS-special_cap),'forced_deficit':str(ZETA)}


def envelope_numerator(g,w,kind,q):
    s=3+g
    den=(1+BETA*s/3)**3-BETA**3
    pair=s*s/3-w*g/2
    line=A if kind=='constant' else A-B*(g-q)
    return 1+BETA*s+BETA**2*pair+den*(-DG*pair+DG**2*s-DG**3-line)


def check_envelope(data):
    expected={'beta':BETA,'E':E,'W0':W0,'e':E_LOCAL,'d':DG,'A':A,'b':B}
    assert {k:F(v) for k,v in data['params'].items()}==expected
    q=E_LOCAL-DG;assert F(data['q'])==q
    denmax=(1+BETA*(1+E/3))**3-BETA**3
    assert denmax>0 and BETA**2-DG*denmax>0
    cells=data['cells'];assert cells and data['leaf_count']==len(cells)
    cursor=F(0);minimum=None;coefficient_count=0;summary=[]
    for i,cell in enumerate(cells):
        lo,hi=F(cell['lo']),F(cell['hi']);kind=cell['kind']
        assert lo==cursor and lo<hi<=E
        if kind=='constant':assert hi<=q
        else:assert kind=='linear' and lo>=q
        w,margins=audit_bootstrap(cell['bootstrap'],hi,10**10,True)
        assert F(cell['W'])==w
        cs=bernstein_interpolation(lambda g:envelope_numerator(g,w,kind,q),lo,hi,5)
        assert cs==list(map(F,cell['bernstein'])) and min(cs)>0
        minimum=min(cs) if minimum is None else min(minimum,min(cs))
        coefficient_count+=len(cs)
        summary.append({'index':i,'lo':str(lo),'hi':str(hi),'kind':kind,
                        'variance':str(w),'bernstein':[str(c) for c in cs],
                        'minimum':str(min(cs))})
        cursor=hi
    assert cursor==E
    assert F(data['minimum_bernstein_coefficient'])==minimum
    assert any(F(c['hi'])==q for c in cells)
    return {'leaf_count':len(cells),'coefficient_count':coefficient_count,
            'minimum_coefficient':str(minimum),'positive_substitution_margin':str(BETA**2-DG*denmax),
            'cells':summary}


def amplification_and_transfer():
    q=E_LOCAL-DG;h=U-DG
    assert 0<ZETA<=Z<DG and A-B*DG>0 and 3*A>B*(h+4*DG)
    w,bootstrap=fresh_bootstrap(q+Z)
    H=ceil_sqrt(F(2,3)*w*(q+Z),10**10)
    uz=1+(q+Z)/3+H;hz=uz-DG
    assert 0<hz<=h and 3*A>B*(hz+4*Z)
    lower_global=A**3*(A-B*Z)*(1+Z/h)**3
    lower_local=A**3*(A-B*ZETA)*(1+ZETA/hz)**3
    margin_global=16*lower_global-THETA**4
    margin_local=16*lower_local-THETA**4
    assert margin_global>0 and margin_local>0
    theta0=F(327,200);D0=F(8461,4096);Gamma=2+E_LOCAL;kappa=D0/Gamma
    R0=F(35343,10000);Rhat0=F(3705983,1048576);C0=F(468627,1000000)
    # Exact integer bisection for the outward rational cube root.
    scale=10**6;lo=3*scale;hi=4*scale
    assert F(lo,scale)**3<27*THETA<=F(hi,scale)**3
    while hi-lo>1:
        mid=(lo+hi)//2
        if F(mid,scale)**3>=27*THETA:hi=mid
        else:lo=mid
    R=F(hi,scale);G=ceil_sqrt(16*THETA,scale)-3
    assert R**3>=27*THETA and (G+3)**2>=16*THETA
    assert 0<kappa<1 and R>G and R-1>Gamma
    paired=theta0-(F(2,3)+kappa*(THETA-F(2,3)))
    assert paired==0  # Actual lambda<kappa provides the strict inequality.
    row=theta0-THETA*(1+2*kappa)/3
    corner_budget=kappa*R+(1-kappa)*G
    defect_budget=kappa*kappa*(R-1)+D0*(1-2*kappa)
    corner=27*theta0-corner_budget**3
    defect=R0-1-D0-defect_budget
    assert row>0 and corner>0 and defect>0
    assert corner_budget**3<Rhat0**3 and defect_budget<C0
    assert THETA==F(2,3)+(theta0-F(2,3))*Gamma/D0
    old_theta=F(81809,50000)
    assert THETA>old_theta
    newcube=729/THETA;oldcube=729/old_theta
    assert newcube<oldcube
    return {'amplification':{'q':str(q),'h':str(h),'h_local':str(hz),
                'u_local':str(uz),'local_variance':str(w),'local_H':str(H),
                'local_bootstrap':bootstrap,'z':str(Z),'zeta':str(ZETA),
                'positive_row_product_margin':str(A-B*DG),
                'global_monotonicity_margin':str(3*A-B*(h+4*DG)),
                'local_monotonicity_margin':str(3*A-B*(hz+4*Z)),
                'global_fourth_power_margin':str(margin_global),
                'local_fourth_power_margin':str(margin_local)},
            'transfer':{'theta':str(THETA),'Gamma':str(Gamma),'kappa':str(kappa),
                'R':str(R),'G':str(G),'pair_margin':str(paired),'row_margin':str(row),
                'corner_margin':str(corner),'defect_margin':str(defect),
                'actual_corner_margin':str(Rhat0**3-corner_budget**3),
                'actual_defect_margin':str(C0-defect_budget)},
            'endpoint':{'new_cube':str(newcube),'input_cube':str(oldcube),
                        'cube_improvement':str(oldcube-newcube)}}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verification',type=Path,required=True)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    dp=args.verification/'diagonal_parameters.json'
    ep=args.verification/'envelope_certificate.json'
    diagonal=json.loads(dp.read_text());envelope=json.loads(ep.read_text())
    result={'status':'PASS','scope':'Independent exact check of new scalar certificates; inherited finite theorem and geometric lemmas remain separate premises.',
            'source_files':{p.name:sha256(p.read_bytes()).hexdigest() for p in (dp,ep)},
            'mean_variance':check_mean_variance(),'global_bounds':check_global_bounds(),
            'diagonals':check_diagonals(diagonal),'envelope':check_envelope(envelope),
            **amplification_and_transfer()}
    text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    print(json.dumps({'status':result['status'],'envelope_cells':result['envelope']['leaf_count'],
                     'envelope_coefficients':result['envelope']['coefficient_count'],
                     'minimum_envelope_coefficient':result['envelope']['minimum_coefficient'],
                     'amplification':result['amplification'],'transfer':result['transfer'],
                     'endpoint':result['endpoint']},indent=2))

if __name__=='__main__':main()
