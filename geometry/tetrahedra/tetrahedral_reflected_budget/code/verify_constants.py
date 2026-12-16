#!/usr/bin/env python3
"""Exact rational checks and completeness/accounting of the recorded forests."""
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal as D, getcontext
import re
ROOT = Path(__file__).resolve().parent.parent
PARAMS = [
    ('uniform', F(317,200), F(149,2000), F(34979,10000), F(20377,10000),
     (5180,5348,5515,5683,5850), (5179,4994,4765,4453), (4525299,2251472,11542,27)),
    ('faces', F(319,200), F(363,5000), F(35052,10000), F(20536,10000),
     (5259,5432,5604,5777,5950), (5259,5068,4833,4514), (7715605,3845346,12821,30)),
]
for name, theta,e,R,G,levels,small,expected in PARAMS:
    k=2/(2+e); eps=(1-k)/3
    A=(1-e)**3
    B=1-e*(3+e)**2/3+e**2*(3+e)-e**3
    b=(A-B)/e; c=(F(7,10)-e)**2
    assert 0<e<F(7,10)
    assert F(7,10)*(3+e-F(7,10))**2/4<1
    assert B>0 and b>0 and 3*c*B>b*(A+3*c*e)
    assert 2*A>theta
    assert R**3>27*theta and R>3+e
    d=theta-1
    assert G>=1+d+2*(theta/(1+d/2)-1) and G<R
    assert 2/(R-1)<k<1
    if name=='uniform':
        assert ((k*R+(1-k)*G)/3)**3<F(15149,10000)
    assert levels[-1]==10000*d
    assert (1+F(levels[0],20000))**2>=theta
    assert all(a<b for a,b in zip(levels,levels[1:]))
    for j,w in enumerate((F(1,2),F(56,100),F(63,100),F(74,100))):
        assert F(small[j],10000)>=(theta/(1+w*F(levels[j],10000))-1)/(1-w)
    # Check the executable's literal parameter and cap arrays match this table.
    s=(ROOT/'code'/f'verify_{name}.cpp').read_text()
    def number(var):
        m=re.search(r'\b'+var+r'\s*=\s*(\d+)\b',s)
        assert m, var
        return int(m.group(1))
    assert F(number('theta'),10000)==theta
    assert F(number('kn'),number('kd'))==k
    assert F(number('en'),number('kd'))==eps
    if name=='faces':
        assert F(number('Rnum'),10000)==R and F(number('Gnum'),10000)==G
    else: assert number('target')==15149
    pairs=[tuple(map(int,p)) for p in re.findall(r'\{(\d+),(\d+)\}',s.split('caps[nc][2]=')[1].split(';')[0])]
    want=[]
    for j in range(3,-1,-1):
        a,v=levels[j+1],small[j]; want.extend([(a,v),(v,a)])
    want.append((levels[0],levels[0])); assert pairs==want
    # Every case exactly once, complete binary tree identities, and aggregate counts.
    records={}
    for lo in (0,146,292,438,584):
        rows=[]
        for line in (ROOT/'verification'/f'{name}_{lo}.txt').read_text().splitlines():
            i,n,p,z,h=map(int,line.split()); assert n==2*(p+z)-1
            assert n>0 and p>=0 and z>=0 and 0<=h<45 and i not in records
            records[i]=(n,p,z,h); rows.append(i)
        assert rows==list(range(lo,min(lo+146,729)))
    assert sorted(records)==list(range(729))
    totals=tuple(sum(r[j] for r in records.values()) for j in range(3))+(max(r[3] for r in records.values()),)
    assert totals==expected
    assert totals[0]==2*(totals[1]+totals[2])-729
    print(name, 'exact constants, cap coverage, code literals and all 729 case records: PASS', totals)
getcontext().prec=50
old=D(9)/(D(31)/20)**(D(1)/3); new=D(9)/(D(319)/200)**(D(1)/3)
print('upper endpoint:',new)
print('decrease:',old-new)
print('interval-width reduction (%):',(old-new)/(old-D('4.5'))*100)
