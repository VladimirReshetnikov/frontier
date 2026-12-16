#!/usr/bin/env python3
"""Exact checks of the sparse compiler. Python >=3.9, standard library only.
Each layer is either a list of disjoint weighted additions, or a free map.
The program tests the factorization, not the fast binary tensor subroutine.
"""
from itertools import product
from random import Random
from math import prod
from check_paths import identity, times

def pivots(a,p):
    b = [row[:] for row in a]
    order = list(range(len(a)))
    cols = []
    for j in range(len(a[0])):
        h = len(cols)
        k = next((u for u in range(h,len(b)) if b[u][j]%p),None)
        if k is None:
            continue
        cols.append(j)
        b[k],b[h] = b[h],b[k]
        order[k],order[h] = order[h],order[k]
        b[h] = [(v*pow(b[h][j],-1,p))%p for v in b[h]]
        for i in range(h+1,len(b)):
            b[i] = [(v-b[i][j]*w)%p for v,w in zip(b[i],b[h])]
    return order[:len(cols)],cols

def inverse_word(word,p):
    out = []
    for kind,data in reversed(word):
        if kind=='add':
            out.append(('add',[(u,v,-a%p) for u,v,a in data]))
        else:
            tmp = {v:(u,pow(a,-1,p)) for u,(v,a) in data.items()}
            assert len(tmp)==len(data) and tmp.keys()==data.keys()
            out.append(('free',tmp))
    return out

def fan(triples,p):
    """(destination,source,coefficient) with distinct destinations disjoint from sources."""
    by = {}
    for u,v,a in triples:
        if a%p:
            by.setdefault(v,[]).append((u,a%p))
    # Balanced pair rounds construct R e_rep = weighted target vector / a_rep.
    rounds=[]
    while any(len(row)>1 for row in by.values()):
        pairs=[]
        for v,row in by.items():
            for j in range(0,len(row)-1,2):
                u,a=row[j]
                w,b=row[j+1]
                pairs.append((w,u,b*pow(a,-1,p)%p))
            by[v]=row[::2]
        rounds.append(('add',pairs))
    r=rounds[::-1]
    centre=[(row[0][0],v,row[0][1]) for v,row in by.items()]
    return inverse_word(r,p)+[('add',centre)]+r

def matching(a):
    owner={}
    def find(i,seen):
        for j,x in enumerate(a[i]):
            if x and j not in seen:
                seen.add(j)
                if j not in owner or find(owner[j],seen):
                    owner[j]=i
                    return True
        return False
    for i in range(len(a)):
        assert find(i,set())
    return {i:j for j,i in owner.items()}

def square(a,labels,p):
    if not labels:
        return []
    n=len(a)
    pi=matching(a)
    pre=('free',{labels[i]:(labels[pi[i]],1) for i in range(n)})
    diag=[a[i][pi[i]] for i in range(n)]
    post=('free',{labels[i]:(labels[i],diag[i]) for i in range(n)})
    t=[[a[i][pi[j]]*pow(diag[i],-1,p)%p for j in range(n)] for i in range(n)]
    adj=[{j for j in range(n) if i!=j and (t[i][j] or t[j][i])} for i in range(n)]
    live=set(range(n))
    independent=[]
    while live:
        i=min(live,key=lambda u:(len(live&adj[u]),u))
        assert len(live&adj[i])<=2
        independent.append(i)
        live-=adj[i]|{i}
    rest=sorted(set(range(n))-set(independent))
    assert 3*len(rest)<=2*n
    def links(rows,cols):
        return [(labels[i],labels[j],t[i][j]) for i in rows for j in cols if t[i][j]]
    residual=[[(t[i][j]-sum(t[i][h]*t[h][j] for h in independent))%p
               for j in rest] for i in rest]
    assert all(sum(map(bool,row))<=2 for row in residual)
    return ([pre]+fan(links(independent,rest),p)+square(residual,[labels[i] for i in rest],p)
            +fan(links(rest,independent),p)+[post])

def compile_matrix(a,p):
    n=len(a)
    ii,jj=pivots(a,p)
    r=len(ii)
    rows=ii+sorted(set(range(n))-set(ii))
    cols=jj+sorted(set(range(n))-set(jj))
    b=[[a[i][j] for j in cols] for i in rows]
    w=square([row[:r] for row in b[:r]],list(range(r)),p)
    side=[(i,j,b[i][j]) for i in range(r) for j in range(r,n) if b[i][j]]
    assert len(side)==len({i for i,_,_ in side})
    out=[('free',{i:(j,1) for i,j in enumerate(cols)})]+w+fan(side,p)+inverse_word(w,p)
    out.append(('free',{i:(i,0) for i in range(r,n)}))
    extra=[[j for j in range(r) if b[i][j]] for i in range(r,n)]
    for k in range(2):
        out+=fan([(i,row[k],b[i][row[k]]) for i,row in enumerate(extra,r) if len(row)>k],p)
    out+=w+[('free',{i:(j,1) for j,i in enumerate(rows)})]
    return out

def check(a,p):
    n=len(a)
    b=identity(n)
    for kind,data in compile_matrix(a,p):
        if kind=='free':
            old=b[:]
            for i,(j,c) in data.items():
                b[i]=[c*z%p for z in old[j]]
        else:
            assert len({z for u,v,_ in data for z in (u,v)})==2*len(data)
            for u,v,c in data:
                b[u]=[(x+c*y)%p for x,y in zip(b[u],b[v])]
    assert a==b,(p,a,b)

def batches(shapes):
    # One side at a time, with starting counts for contractions and ending
    # counts for expansions. The padded size of a batch is also recorded.
    for sign in [1,-1]:
        cur=prod(x if sign==1 else y for x,y in shapes)
        start=cur
        ratios=[(max(x,y),min(x,y)) for x,y in shapes if sign*(x-y)>0 or (x==y and sign==1)]
        p=q=1
        for a,b in ratios:
            if p*a>2*q*b and p!=1:
                yield sign,start,cur
                start=cur
                p=q=1
            cur=cur*b//a
            p*=a
            q*=b
            if p>2*q:
                yield sign,start,cur
                start=cur
                p=q=1
        if start!=cur or (ratios and ratios[-1][0]==ratios[-1][1]):
            yield sign,start,cur

def main():
    cnt=0
    for p,n in [(2,3),(3,3),(5,2)]:
        rows=[a for a in product(range(p),repeat=n) if sum(map(bool,a))<=2]
        for a in product(rows,repeat=n):
            check([list(row) for row in a],p)
            cnt+=1
    print("Exhaustive sparse matrices (3x3 mod 2,3 and 2x2 mod 5):",cnt)
    rng=Random(14832)
    for _ in range(500):
        p=rng.choice((2,3,5,7,101))
        n=rng.randrange(3,22)
        a=[[0]*n for _ in range(n)]
        for i,row in enumerate(a):
            row[i]=rng.randrange(1,p)
            row[rng.randrange(n)]=rng.randrange(1,p)
        check(a,p)
    for _ in range(1000):
        shapes=[(rng.randint(1,200),rng.randint(1,200)) for _ in range(rng.randint(1,80))]
        for sign in (1,-1):
            weights=[x for s,x,y in batches(shapes) if s==sign]
            assert all(x>2*y for x,y in zip(weights,weights[2:]))
            assert sum(weights)<=4*prod(x if sign==1 else y for x,y in shapes)
    print("PASS  500 further sparse matrices and 1000 rectangular schedules")

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O to keep the checks enabled.')
    main()
