#!/usr/bin/env python3
"""Verify a TETCERT3 binary tree, with arbitrary-precision integers only.
No floating-point arithmetic is used. Run: python3 verify.py certificate.bin.xz
The tree is a covering of real boxes, NOT a discretization of contact data.
"""
import itertools
import lzma
import struct
import sys
from collections import Counter
from pathlib import Path

S = 2**24
# Index for the two explicit off-diagonal coordinates of each contact row.
IDX = [{j:3+2*i+k for k,j in enumerate(j for j in range(3) if j!=i)} for i in range(3)]
OTH = [tuple(j for j in range(4) if j!=i) for i in range(4)]
STRATEGIES = []
for novel in (0,1):
    for m in (3,2,1,0):
        roles = OTH[m]
        for opts in itertools.product(range(16), repeat=3):
            if sum(o>=7 for o in opts)!=novel: continue
            if any(i==3 and o not in (1,2,3) for i,o in zip(roles,opts)): continue
            STRATEGIES.append((roles, opts))
assert len(STRATEGIES)==3241


def contract(l,h,n,d):
    # All lower/upper endpoints are integers, with denominator S.
    # Closed relaxation of necessary conditions for r < n/d.
    cap=((n-d)*S+d-1)//d
    tn,td=n**3,27*d**3
    def upper(a):
        den=td*(S+a)
        return min(S,(tn*S*S+den-1)//den)
    for _ in range(4):
        if any(x>y for x,y in zip(l,h)): return None
        for i in range(3): l[i]=max(l[i],0)
        for i in (1,2): h[i]=min(h[i],h[i-1])
        for i in (1,0): l[i]=max(l[i],l[i+1])
        sl=sum(l[:3]); sh=sum(h[:3])
        if sl>cap or sh<3*S//2 or sh+h[2]<2*S: return None
        for i,w in enumerate((1,1,2)):
            need=2*S-(sh+h[2]-w*h[i])
            if need>0: l[i]=max(l[i],need//w) # floor: sound for real points!
        for i in range(3):
            h[i]=min(h[i],cap-sl+l[i])
            l[i]=max(l[i],3*S//2-sh+h[i])
        for i in range(3):
            if l[i]>h[i]: return None
            up=upper(l[i]); h[i]=min(h[i],3*up-S)
            for j,v in IDX[i].items():
                h[v]=min(h[v],up)
                l[v]=max(l[v],-h[j],S+l[i]-2*up)
            v=3+2*i; w=v+1
            bot=max(-h[2],sl-cap,S+l[i]-2*up)
            low,high=S+l[i]-up,S+h[i]-bot
            l[v]=max(l[v],low-h[w]); l[w]=max(l[w],low-h[v])
            h[v]=min(h[v],high-l[w]); h[w]=min(h[w],high-l[v])
            h[i]=min(h[i],h[v]+h[w]+up-S)
            l[i]=max(l[i],l[v]+l[w]+bot-S)
    if any(x>y for x,y in zip(l,h)): return None
    sl=sum(l[:3]);
    if sl>cap: return None
    A=[[0]*4 for _ in range(3)]; B=[[0]*4 for _ in range(3)]
    for i in range(3):
        for j,v in IDX[i].items(): A[i][j],B[i][j]=l[v],h[v]
        v=3+2*i; w=v+1
        A[i][3]=max(-h[2],sl-cap,S+l[i]-h[v]-h[w])
        B[i][3]=min(upper(l[i]),S+h[i]-l[v]-l[w])
        if A[i][3]>B[i][3]: return None
        A[i][i],B[i][i]=-h[i],-l[i]
    return A,B


def mul_upper(x,X,y,Y): return max(x*y,x*Y,X*y,X*Y)


def gap_ok(l,h,ext,n,d):
    A,B=ext
    total=0
    for i,j in ((0,1),(0,2),(1,2)):
        gl,gh=max(0,A[i][j]+l[j]),B[i][j]+h[j]
        hl,hh=max(0,A[j][i]+l[i]),B[j][i]+h[i]
        if gl>gh or hl>hh:return True
        vals=[0,l[i]*l[j]-mul_upper(A[i][j],B[i][j],A[j][i],B[j][i])]
        for k in range(3):
            u,w=B[k][i],B[k][j]
            vals.append(-u*(gh if u>=0 else gl)-w*(hh if w>=0 else hl))
        total+=max(vals)
    return (max(3*S,S+sum(l[:3]))*S+total)*d>=n*S*S


def point(ext,i,o):
    # Coordinates scaled by 8*S; weights on the vertex, not the contact.
    if 1<=o<=3:
        p=[8*S*int(j==OTH[i][o-1]) for j in range(4)]
        return p,p
    assert i<3
    if o==0: w=0; vert=-1
    else:
        block,k=divmod(o-4,3)
        w=(4,1,2,6)[block]; vert=OTH[i][k]
    return tuple([(8-w)*ext[b][i][j]+w*S*int(j==vert) for j in range(4)] for b in (0,1))


def corner_ok(ext,s,n,d):
    if not 0<=s<len(STRATEGIES): return False
    roles,opts=STRATEGIES[s]
    p=[point(ext,i,o) for i,o in zip(roles,opts)]
    G=[[0]*3 for _ in range(3)]
    for x in range(3):
        for y in range(3):
            if x!=y:
                G[x][y]=p[x][0][roles[y]]-p[y][1][roles[y]]
                if G[x][y]<0:return False
    T=G[0][1]*G[1][2]*G[2][0]+G[0][2]*G[2][1]*G[1][0]
    return 27*d**3*T>=n**3*(8*S)**3


def main():
    p=Path(sys.argv[1] if len(sys.argv)>1 else 'certificate.bin.xz')
    raw=lzma.open(p,'rb').read() if p.suffix=='.xz' else p.read_bytes()
    magic,n,d=struct.unpack_from('<8sqq',raw)
    assert magic==b'TETCERT3' and d>0 and 3*d<n and n**3<36*d**3
    assert (len(raw)-24)%2==0
    tokens=struct.iter_unpack('<H',memoryview(raw)[24:])
    stack=[([0]*3+[-S]*6,[S]*9,0)]
    counts=Counter(); depth=0
    for pos,(t,) in enumerate(tokens,1):
        assert stack, ('unused token',pos)
        l,h,dep=stack.pop(); depth=max(dep,depth)
        e=contract(l,h,n,d)
        if t==60000:
            assert e is None, ('empty leaf',pos);counts['empty']+=1
        elif t==60001:
            assert e is not None and gap_ok(l,h,e,n,d), ('gap leaf',pos);counts['gap']+=1
        elif t>=1000:
            assert e is not None and corner_ok(e,t-1000,n,d), ('corner leaf',pos);counts['corner']+=1
        else:
            assert e is not None and 0<=t<9 and l[t]<h[t], ('split',pos)
            m=(l[t]+h[t])//2;assert l[t]<=m<=h[t]
            ll=l.copy();hh=h.copy();ll[t]=m;hh[t]=m
            stack.append((ll,h,dep+1));stack.append((l,hh,dep+1));counts['split']+=1
    assert not stack, 'incomplete tree'
    assert counts['empty']+counts['gap']+counts['corner']==counts['split']+1
    from fractions import Fraction
    print('R =',Fraction(n,d),'  tau =',Fraction(n**3,27*d**3))
    print('strategies:',len(STRATEGIES),'  maximum depth:',depth)
    print('nodes:',sum(counts.values()),'  counts:',dict(sorted(counts.items())))
    print('upper endpoint:',Fraction(27*d,n))
    print('ALL EXACT CHECKS PASSED')

if __name__=='__main__': main()
