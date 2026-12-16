#!/usr/bin/env python3
"""Independent exact interpolation certificate for retained-mean variance.

No imports from the primary polynomial code. The displayed cross-product J
has degree at most five in t=m-1 and zero constant coefficient, so J/t has
degree at most four. Recover its Bernstein coefficients by exact evaluation
and a rational linear solve. Positivity on [0,E/3] then proves the complete
interval, not only the interpolation nodes. Dependence on H is affine.
"""
from fractions import Fraction as F
from math import comb
import argparse
import json
from pathlib import Path

BETA=F(5,2)
E=F(7,100)
LIMIT=E/3
A0=1+BETA
C0=A0*(1+2*BETA)
D0=A0**3-BETA**3


def quotient(t,H):
    if not t:
        dA3=3*BETA*A0**2
        dC=dA3+A0**3-BETA**3
        dD=dA3
        return 3*A0**3*(dC-dD*H/3)-(3*dA3+3*A0**3)*(C0-D0*H/3)
    m=1+t
    A=1+BETA*m
    C=A**3*m-BETA**2*A
    D=A**3-BETA**3
    J=3*A0**3*(C-D*H/3)-A**3*(m*m+m+1)*(C0-D0*H/3)
    return J/t


def solve(matrix,values):
    a=[list(row)+[v] for row,v in zip(matrix,values)]
    n=len(values)
    for i in range(n):
        p=next(j for j in range(i,n) if a[j][i])
        a[i],a[p]=a[p],a[i]
        divisor=a[i][i]
        a[i]=[x/divisor for x in a[i]]
        for j in range(n):
            if j!=i:
                c=a[j][i]
                a[j]=[x-c*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    assert C0-D0/6>0
    # Denominator derivative is positive for every m>=1, 0<=H<=1/2:
    # 3 beta A^2 (m-H/3)+A^3-beta^3>0.
    assert 1-F(1,2)/3>0 and A0>BETA>0
    records=[]
    nodes=[F(j,4) for j in range(5)]
    matrix=[[F(comb(4,k))*z**k*(1-z)**(4-k) for k in range(5)] for z in nodes]
    for H in (F(0),F(1,2)):
        values=[quotient(z*LIMIT,H) for z in nodes]
        coefficients=solve(matrix,values)
        assert min(coefficients)>0
        # An additional value checks endpoint-derivative reconstruction.
        z=F(2,7)
        recovered=sum((c*comb(4,k)*z**k*(1-z)**(4-k)
                       for k,c in enumerate(coefficients)),F(0))
        assert recovered==quotient(z*LIMIT,H)
        records.append({'H':str(H),'bernstein_coefficients':[str(c) for c in coefficients],
                        'minimum_coefficient':str(min(coefficients))})
    result={'status':'PASS','beta':str(BETA),'E':str(E),
            'm_interval':['1',str(1+E/3)],'H_interval':['0','1/2'],
            'minimum_denominator':str(C0-D0/6),'records':records,
            'scope':'Independent rational-interpolation check of the new mean-retention variance inequality.'}
    text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    print(text,end='')

if __name__=='__main__':main()
