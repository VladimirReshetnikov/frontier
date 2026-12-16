#!/usr/bin/env python3
"""Exact finite-field and cyclotomic checks of the moment-rank manuscript.
Only Python's standard library is needed.  These are examples, not a proof.
"""
from collections import Counter
from itertools import combinations, product
from math import comb, gcd
import random
import json
from pathlib import Path


def dot(a,b,p):
    return sum(x*y for x,y in zip(a,b))%p


def det(A,p):
    A=[list(r) for r in A]; n=len(A); out=1
    for j in range(n):
        k=next((k for k in range(j,n) if A[k][j]%p),None)
        if k is None: return 0
        if k!=j: A[k],A[j]=A[j],A[k]; out=-out
        a=A[j][j]%p; out=out*a%p; ia=pow(a,-1,p)
        for k in range(j+1,n):
            c=A[k][j]*ia%p
            for l in range(j+1,n): A[k][l]=(A[k][l]-c*A[j][l])%p
            A[k][j]=0
    return out%p


def rank(A,p):
    A=[list(r) for r in A]
    if not A: return 0
    r=0
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]%p),None)
        if k is None: continue
        A[k],A[r]=A[r],A[k]
        a=pow(A[r][j]%p,-1,p)
        A[r]=[(a*x)%p for x in A[r]]
        for k in range(r+1,len(A)):
            c=A[k][j]%p
            A[k]=[(x-c*y)%p for x,y in zip(A[k],A[r])]
        r+=1
        if r==len(A): break
    return r


def proj(p,d):
    for j in range(d):
        for rest in product(range(p),repeat=d-j-1):
            yield (0,)*j+(1,)+rest


def signclasses(V,p,q=2):
    roots=[a for a in range(1,p) if pow(a,q,p)==1]
    return Counter(min(tuple(a*x%p for x in v) for a in roots)
                   for v in V if any(v))


def depth(V,u,p,q=2):
    z=[pow(dot(v,u,p),q,p) for v in V]
    for j in range(1,len(V)+1):
        if sum(pow(a,j,p) for a in z)%p: return j
    raise AssertionError('all moments vanished in nonzero direction')


def moments(V,p,q=2):
    d=len(V[0]); h=Counter(depth(V,u,p,q) for u in proj(p,d))
    return min(h),dict(sorted(h.items()))


def primitive(p,n):
    assert (p-1)%n==0
    return next(x for x in range(1,p) if pow(x,n,p)==1 and
                all(pow(x,k,p)!=1 for k in range(1,n)))


def blocks(p,d,s,r=0,q=2,simple=False):
    V=[]
    for i in range(d):
        h=s+(r if simple and i==d-1 else 0)
        g=primitive(p,q*h)
        for j in range(h):
            V.append(tuple(pow(g,j,p) if i==k else 0 for k in range(d)))
    if not simple: V += [(0,)*d]*r
    return V


def poly_mul(A,B,p):
    C=[0]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B): C[i+j]=(C[i+j]+a*b)%p
    return C


def prod_factors(factors,p):
    P=[1]
    for f in factors: P=poly_mul(P,f,p)
    return P


def eval_poly(P,z,p):
    a=0
    for c in reversed(P): a=(a*z+c)%p
    return a


def matrix_sum(W,c,L,p,q,k=None,z=None,hessian_log=False):
    d=len(W[0]); out=[[0]*d for _ in range(d)]
    for v,cv,l in zip(W,c,L):
        if hessian_log: w=cv*pow(l*l%p,-1,p)%p
        elif k is not None: w=cv*pow(l,q*(k+1)-2,p)%p
        else: w=cv*pow(l,q-2,p)*pow((1-z*pow(l,q,p))%p,-1,p)%p
        for i in range(d):
            for j in range(d): out[i][j]=(out[i][j]+w*v[i]*v[j])%p
    return out


def check_det(V,p,t,q,rng):
    C=signclasses(V,p,q); W=list(C); c=list(C.values()); d=len(V[0]); a=len(W)
    assert a>=d*t
    found=0; checked=0
    # At most 8 samples with no zero projection. The theorem is generic,
    # so a specialization may have lower degree; do not assume every one is good.
    for _ in range(80):
        u=tuple(rng.randrange(p) for _ in range(d)); L=[dot(v,u,p) for v in W]
        if not all(L): continue
        weights=[ci*pow(l,q-2,p)%p for ci,l in zip(c,L)]
        f=[(1,-pow(l,q,p)%p) for l in L]
        D=prod_factors(f,p); P=[0]*(a-d+1)
        for I in combinations(range(a),d):
            delta=det([W[i] for i in I],p)
            coeff=delta*delta%p
            if not coeff: continue
            for i in I: coeff=coeff*weights[i]%p
            R=prod_factors((f[i] for i in range(a) if i not in I),p)
            for j,x in enumerate(R): P[j]=(P[j]+coeff*x)%p
        for k in range(t-1):
            assert all(not x for row in matrix_sum(W,c,L,p,q,k=k) for x in row)
        A=matrix_sum(W,c,L,p,q,k=t-1); rho=rank(A,p)
        assert all(x==0 for x in P[:d*(t-1)+d-rho])
        H=matrix_sum(W,c,L,p,q,hessian_log=True); h=det(H,p)
        prodL=1
        for l in L: prodL=prodL*pow(l,q,p)%p
        assert P[-1]==(-1)**(a+d)*prodL*h%p
        if h: found+=1
        if a==d*t:
            assert P[-1]==det(A,p)
        for z in range(min(p,5)):
            dd=eval_poly(D,z,p)
            if dd:
                assert eval_poly(P,z,p)==dd*det(matrix_sum(W,c,L,p,q,z=z),p)%p
        checked+=1
        if checked==8: break
    return {'specializations':checked,'nonzero_log_hessian':found}


def quotient_check_rank3(V,p,t,q=2):
    count=0
    for u in proj(p,3):
        # Quotient by plane ker(u): a one-dimensional quotient.
        assert len(signclasses([(dot(u,v,p),) for v in V],p,q))>=t
        # Quotient by the line spanned by u, represented by two independent
        # annihilating linear functionals. u has a pivot equal to one.
        j=next(i for i,x in enumerate(u) if x)
        Q=[]
        for v in V:
            Q.append(tuple((v[k]-u[k]*v[j])%p for k in range(3) if k!=j))
        assert len(signclasses(Q,p,q))>=2*t
        count+=2
    return count


def val(x,p):
    assert x
    n=0
    while x%p==0: x//=p; n+=1
    return n


def exact_cyclotomic_order(V,a,p,h):
    """Integer polynomial at pi=zeta-1, reduced by Phi_{p^h}(1+T).
    Eisenstein gives v_pi exactly as min_j(e*v_p(c_j)+j).
    No moment or truncated exponential formula is used here.
    """
    N=p**h; e=N-N//p
    # Phi_{p^h}(1+T) = sum_{k=0}^{p-1}(1+T)^(k*p^(h-1)).
    phi=[sum(comb(k*(N//p),j) for k in range(p) if j<=k*(N//p))
         for j in range(e+1)]
    assert phi[-1]==1 and phi[0]==p and all(x%p==0 for x in phi[:-1])
    P=[0]*N; P[0]=2*len(V)
    for v in V:
        a0=sum(x*y for x,y in zip(a,v))%N
        for b in (a0,(-a0)%N):
            for j in range(b+1): P[j]-=comb(b,j)
    for j in range(N-1,e-1,-1):
        c=P[j]
        for k in range(e+1): P[j-e+k]-=c*phi[k]
    assert not any(P[e:])
    return min(e*val(c,p)+j for j,c in enumerate(P[:e]) if c)


def primitive_orbits(p,d,h):
    # Unit-scalings have a unique first unit pivot equal to 1.
    N=p**h
    for j in range(d):
        for left in product(range(0,N,p),repeat=j):
            for right in product(range(N),repeat=d-j-1):
                yield left+(1,)+right


def exact_graph(V,p,n,A):
    d=len(V[0]); shell=[]
    for h in range(1,n+1):
        exact=0
        for u in primitive_orbits(p,d,h):
            o=exact_cyclotomic_order(V,u,p,h)
            assert o==2*depth(V,tuple(x%p for x in u),p)
            exact+=o
        assert exact==A*p**((d-1)*(h-1))
        shell.append(exact)
    return sum(shell)-d*n,shell


def bareiss(M):
    M=[r[:] for r in M]; n=len(M); prev=1; sign=1
    for k in range(n-1):
        j=next((j for j in range(k,n) if M[j][k]),None)
        if j is None: return 0
        if j!=k: M[j],M[k]=M[k],M[j]; sign=-sign
        pivot=M[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                a=M[i][j]*pivot-M[i][k]*M[k][j]
                assert a%prev==0
                M[i][j]=a//prev
            M[i][k]=0
        prev=pivot
    return sign*M[-1][-1]


def cofactor(V,p,n):
    N=p**n; d=len(V[0]); verts=list(product(range(N),repeat=d)); idx={v:i for i,v in enumerate(verts)}
    M=[[0]*len(verts) for _ in verts]
    for i,u in enumerate(verts):
        for v in V:
            M[i][i]+=2
            for eps in (1,-1):
                j=idx[tuple((x+eps*y)%N for x,y in zip(u,v))]; M[i][j]-=1
    return bareiss([r[1:] for r in M[1:]])


def isotropic_even_rank(p,d):
    assert d%2==0
    a,b=next((a,b) for a,b in product(range(p),repeat=2) if (a*a+b*b+1)%p==0)
    A=[[0]*d for _ in range(d)]
    for k in range(0,d,2):
        A[k][k]=a; A[k][k+1]=b; A[k+1][k]=-b%p; A[k+1][k+1]=a
    I=[tuple(int(i==j) for i in range(d)) for j in range(d)]
    return I+[tuple(A[i][j] for i in range(d)) for j in range(d)]


def main():
    rng=random.Random(20261129)
    examples=[('rank3_depth2',13,blocks(13,3,2),2,2,1),
              ('rank3_depth3',19,blocks(19,3,3),2,3,1),
              ('rank4_depth3',31,blocks(31,4,3),2,3,0),
              ('simple_padding',17,blocks(17,3,2,r=2,simple=True),2,2,0),
              ('nonsplit_minus_one_but_even_rank',19,isotropic_even_rank(19,4),2,2,0),
              ('cube_moments',19,blocks(19,3,2,q=3),3,2,0),
              ('repeat_and_zero',11,[(1,0),(10,0),(0,1),(0,0)],2,1,0),
              ('two_level_torus',5,[(1,0),(0,1)],2,1,2)]
    rows=[]
    for name,p,V,q,expected,h in examples:
        d=len(V[0]); m=len(V); assert p>q*m and rank(V,p)==d
        t,hist=moments(V,p,q); assert t==expected
        assert d*t<=len(signclasses(V,p,q))
        info={'name':name,'p':p,'d':d,'m':m,'q':q,'steps':V,'t':t,'histogram':hist,
              'determinant_checks':check_det(V,p,t,q,rng)}
        if d==3: info['quotient_checks']=quotient_check_rank3(V,p,t,q)
        if q==2:
            A=2*sum(k*v for k,v in hist.items()); info['A']=A
            N=sum(p**i for i in range(d)); assert A>=2*t*N
            assert A<=2*t*N+2*(m-t)*((2*t*p**(d-1)-1)//(p-1))
            if h:
                v,shell=exact_graph(V,p,h,A); info.update(exact_graph_n=h,exact_graph_v=v,exact_shells=shell)
            if name=='two_level_torus':
                k=cofactor(V,p,1); info['exact_integer_tree_count_n1']=str(k); assert val(k,p)==A-d
        if name in ('rank3_depth2','rank3_depth3','rank4_depth3'):
            s=t; Z=[sum(all(sum(pow(x,2*s*k,p) for x in u)%p==0 for k in range(1,j+1))
                       for u in proj(p,d)) for j in range(d)]
            assert info['A']==2*s*sum(Z); info['complete_intersection_counts']=Z
        rows.append(info)
        print(name,'p=',p,'d=',d,'m=',m,'t=',t,'hist=',hist,'A=',info.get('A'),
              'exact v=',info.get('exact_graph_v'),'det=',info['determinant_checks'])
    # Generic, deterministic pseudorandom tests (not exhaustive).
    for trial in range(20):
        p=23; d=3; m=6
        while True:
            V=[tuple(rng.randrange(p) for _ in range(d)) for _ in range(m)]
            if rank(V,p)==d: break
        t,hist=moments(V,p); assert 3*t<=len(signclasses(V,p))
        check_det(V,p,t,2,rng)
    out={'status':'PASS','cases':rows,'random_determinant_trials':20,'note':'Exact arithmetic examples; not a proof or exhaustive search.'}
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS: all exact checks and 20 additional deterministic random trials')

if __name__=='__main__': main()
