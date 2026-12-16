#!/usr/bin/env python3
"""Construct exact noiseless optimal F4 cubic designs using O(n^3) points.

Usage: python3 verify_optimal_design.py --max-n 10 --out-dir ../evidence
The method uses binary points of Hamming weight <=3, selects the ordinary
trace-row basis, then extends it by omega trace rows. It does NOT enumerate
4^n candidate points. Reconstruction is tested on every coefficient-basis
message, which certifies the linear inverse for all messages.
"""
import argparse,itertools,json,math
from pathlib import Path
from f4 import BinaryBasis,exponents,trace_row,invert_binary,matvec

def candidates(n,d):
    for k in range(min(2*n,d)+1):
        for S in itertools.combinations(range(2*n),k):
            x=[0]*n
            for b in S:x[b//2]|=1<<(b%2)
            yield tuple(x)

def make_design(n,d=3):
    exps=exponents(n,d);B=2*len(exps);w=(n+1)**2
    points=list(candidates(n,d));basis=BinaryBasis();queries=[]
    for x in points:
        r=trace_row(x,1,exps)
        if basis.add(r):queries.append((x,1,r))
    h=len(basis)
    assert h==B-w,(n,h,B-w)
    for x in points:
        r=trace_row(x,2,exps)
        if basis.add(r):queries.append((x,2,r))
    assert len(basis)==len(queries)==B
    masked=sum(mask==2 for _,mask,_ in queries)
    assert masked==w
    rows=[r for _,_,r in queries]
    inverse=invert_binary(rows)
    for j in range(B):
        observation=matvec(rows,1<<j)
        reconstructed=matvec(inverse,observation)
        assert reconstructed==1<<j,(n,j)
    result=dict(n=n,degree=d,unknown_bits=B,candidate_points=len(points),ordinary_queries=h,masked_queries=masked,total_queries=len(queries),full_rank=True,basis_messages_reconstructed=B)
    detail=dict(**result,coefficient_monomials=exps,coefficient_field_basis=[1,2],query_field_encoding='0,1,w,1+w -> 0,1,2,3',observed_bit='Tr(mask*f(point)); noise is uniform on {0,1}',queries=[dict(point=x,mask=mask,row_bits=hex(r)) for x,mask,r in queries],inverse_row_bits=[hex(r) for r in inverse])
    return result,detail

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-n',type=int,default=10)
    ap.add_argument('--out-dir',type=Path,default=Path(__file__).resolve().parents[1]/'evidence')
    args=ap.parse_args();assert args.max_n>=3
    args.out_dir.mkdir(parents=True,exist_ok=True)
    checks=[]
    for n in range(1,args.max_n+1):
        result,detail=make_design(n);checks.append(result)
        if n==3:(args.out_dir/'optimal_f4_cubic_n3_design.json').write_text(json.dumps(detail,indent=2)+'\n')
    result=dict(field='F2[w]/(w^2+w+1), encoding 0,1,2,3',noise='Uniform {0,1}',algorithm='Hamming-weight<=3 candidates, ordinary basis then omega extension',checks=checks,passed=len(checks),total_basis_messages_checked=sum(r['basis_messages_reconstructed'] for r in checks))
    p=args.out_dir/'optimal_design_checks.json';p.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(passed=len(checks),basis_messages=result['total_basis_messages_checked'],path=str(p)),indent=2))
if __name__=='__main__':main()
