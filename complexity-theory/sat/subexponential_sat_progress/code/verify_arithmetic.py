#!/usr/bin/env python3
"""Exact coefficient-packing checks; no claim about Python's multiplier."""
import json
from pathlib import Path
import random
ROOT=Path(__file__).resolve().parent.parent

def packed_product(a,b,p):
    ell=len(a)
    if ell<1 or len(b)!=ell or p<1:raise ValueError('invalid length or precision')
    if any(not 0<=v<1<<p for v in a+b):raise ValueError('noncanonical coefficient')
    w=2*p+(ell-1).bit_length()
    aa=sum(v<<(i*w) for i,v in enumerate(a))
    bb=sum(v<<(i*w) for i,v in enumerate(b))
    cc=aa*bb
    return [(cc>>(i*w))&((1<<p)-1) for i in range(ell)]

def reference(a,b,p):
    return [sum(a[j]*b[i-j] for j in range(i+1))%(1<<p) for i in range(len(a))]

def main():
    rng=random.Random(20261214);count=0
    for p in [1,2,3,7,16,31,64]:
        for ell in [1,2,3,4,7,8,15,16,31,32]:
            for kind in range(8):
                if kind==0:a=b=[(1<<p)-1]*ell
                elif kind==1:a=b=[0]*ell
                else:
                    a=[rng.randrange(1<<p) for _ in range(ell)]
                    b=[rng.randrange(1<<p) for _ in range(ell)]
                assert packed_product(a,b,p)==reference(a,b,p),(p,ell,kind)
                count+=1
    bad=(3+3*4)**2
    assert [(bad>>(2*i))&3 for i in range(2)]!=reference([3,3],[3,3],2)
    result={'status':'passed','exact_products':count,'negative_carry_control':'detected',
            'scope':'Packing identity only; Python multiplication is a finite semantic oracle.'}
    (ROOT/'results/arithmetic_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
if __name__=='__main__':main()
