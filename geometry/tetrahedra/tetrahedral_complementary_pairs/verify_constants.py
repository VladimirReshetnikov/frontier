#!/usr/bin/env python3
"""Exact rational parameter checks and decimal brackets; standard library."""
from fractions import Fraction as F
from math import ceil

def require(x):
    if not x:
        raise ArithmeticError('exact check failed')

def bracket(t, digits=40):
    # U^3 = 729/t. Return adjacent rational grid points enclosing U.
    scale=10**digits
    target=F(729,t)*scale**3
    lo,hi=0,9*scale+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**3<=target: lo=mid
        else: hi=mid
    require(lo**3<=target<hi**3)
    def fmt(x):
        return str(x//scale)+'.'+str(x%scale).zfill(digits)
    return fmt(lo),fmt(hi)

for tau,s,h in [(F(61,40),F(47,100),F(57,50)),(F(303,200),F(231,500),F(57,50))]:
    require(0<s<=tau-1 and (1+s/2)**2>tau and (1+h)**2>3*tau and h<2)
    require(tau>F(3,2))
    print('tau',tau,'upper bracket',bracket(tau))
tau=F(61,40)
cuts=[F(470,1000),F(488,1000),F(507,1000),F(525,1000)]
require(cuts[0]==F(47,100) and cuts[-1]==tau-1 and sorted(set(cuts))==cuts)
small=[470000]+[ceil(min(cuts[0],4*tau/(2+x)-2)*10**6) for x in cuts[:-1]]
require(small==[470000,469636,451769,433188])
require(F(4374,1250)**3>27*tau)
print('small cap numerators',small)
for n,p,e,b,g in [(7543587,3770020,24018,3727305,22244),(7415311,3706936,22683,3663729,21963),(360729,179464,901,(360729-1)//2,0),(353125,175725,838,(353125-1)//2,0)]:
    require(n==1+2*b+4*g and p+e==1+b+3*g)
print('ALL EXACT CHECKS PASSED')
