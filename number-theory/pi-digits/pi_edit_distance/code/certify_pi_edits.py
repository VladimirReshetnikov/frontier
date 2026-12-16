#!/usr/bin/env python3
"""Exact pi digit enclosure and finite vocabulary/edit certificates.

No numerical computation in this file proves an asymptotic assertion.
"""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]

def atan_interval(q, scale):
    lo=hi=0
    power=q
    j=0
    while True:
        den=(2*j+1)*power
        if den>scale:
            return lo-1,hi+1,j
        t=scale//den
        if j%2:
            lo-=t+1
            hi-=t
        else:
            lo+=t
            hi+=t+1
        power*=q*q
        j+=1

def certified_bits(n):
    guard=80
    scale=1<<(n+guard)
    a,A,ta=atan_interval(5,scale)
    b,B,tb=atan_interval(239,scale)
    lo,hi=16*a-4*B,16*A-4*b
    left=(lo-3*scale)>>guard
    right=(hi-3*scale)>>guard
    assert left==right
    bits=format(left,f'0{n}b')
    assert len(bits)==n
    return bits,dict(method='Machin formula; outward integer rounding',
        n_bits=n,guard_bits=guard,terms_5=ta,terms_239=tb,
        width_in_scale_units=hi-lo,identical_floors=True,
        sha256=hashlib.sha256(bits.encode()).hexdigest())

def vocab(s,k):
    return len({s[i:i+k] for i in range(len(s)-k+1)})

def ceildiv(a,b):
    return -((-a)//b)

def stats(s):
    vv=[]
    for k in range(1,min(128,len(s))+1):
        v=vocab(s,k)
        vv.append((k,v))
        if v==len(s)-k+1:
            return dict(N=len(s),longest_repeat=k-1,vocabulary=vv)
    raise AssertionError('increase exact search limit')

def certificate(s,Cs,min_cell=16,kmax=28):
    def visit(a,z):
        m=z-a
        segment=s[a:z]
        kv=[(k,vocab(segment,k)) for k in range(1,min(kmax,m)+1)]
        ans={}
        for C in Cs:
            score,negk,v=max((max(0,ceildiv(v-C*k,k)),-k,v) for k,v in kv)
            ans[C]=(score,[(a,z,-negk,v,score)] if score else [])
        if m>=2*min_cell:
            mid=(a+z)//2
            L,R=visit(a,mid),visit(mid,z)
            for C in Cs:
                total=L[C][0]+R[C][0]
                if total>ans[C][0]:
                    ans[C]=(total,L[C][1]+R[C][1])
        return ans
    result=visit(0,len(s))
    for C,(score,intervals) in result.items():
        last=0
        for a,z,k,v,e in intervals:
            assert last<=a<z<=len(s)
            assert v==vocab(s[a:z],k)
            assert e==max(0,ceildiv(v-C*k,k))
            last=z
        assert score==sum(t[-1] for t in intervals)
    return {str(C):dict(edit_lower_bound=t[0],cell_count=len(t[1]),intervals=t[1])
            for C,t in result.items()}

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 65536
    bits,cert=certified_bits(n)
    out=ROOT/'checks'
    out.mkdir(exist_ok=True)
    (out/'pi_binary.txt').write_text(bits+'\n')
    rows=[]
    for N in (1024,4096,16384,65536):
        if N>n: continue
        r=stats(bits[:N])
        r['dyadic_certificates']=certificate(bits[:N],[2,8,32,128])
        r['sturmian_single_window']=max(max(0,ceildiv(v-k-1,k))
                                          for k,v in r['vocabulary'])
        rows.append(r)
        print(json.dumps(dict(N=N,longest_repeat=r['longest_repeat'],
             edit_lower_bounds={C:t['edit_lower_bound'] for C,t in r['dyadic_certificates'].items()},
             sturmian_single_window=r['sturmian_single_window'])),flush=True)
    report=dict(digit_certificate=cert,finite_only=True,
        model_condition='p_v(k)<=C*k for all k>=1; arbitrary finite target length',rows=rows)
    (out/'pi_edit_certificates.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(cert),flush=True)

if __name__=='__main__': main()
