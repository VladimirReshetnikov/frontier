"""Exact arithmetic checks for the prescribed-field root counts."""
from fractions import Fraction as F
from math import comb, lcm
import json

def vp(x,p):
    x=F(x)
    assert x
    n,d=x.numerator,x.denominator
    k=0
    while n%p==0: n//=p; k+=1
    while d%p==0: d//=p; k-=1
    return k

def formula(p,t,d):
    if d==1:
        if t%p**2==0 or (t+1)%p**2==0: return t+1
        if t%p==0 or t%p**2==1: return t
    if d==2 and t%p**2==0: return t
    return t-1

def check_caps():
    counts=[0,0,0]
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53):
        B=p**3
        for d in (1,2,3):
            w=[0]
            for k in range(1,B+1):
                w.append(w[-1]+d-vp(k,p))
            # Every k>B has w(k)>w(B) by digit sum; no need to scan the tail.
            min_suffix=w.copy()
            for k in range(B-1,-1,-1): min_suffix[k]=min(w[k],min_suffix[k+1])
            end=B-3-int(p==3) if d==1 else B-1
            cap=0
            high=-1
            for t in range(2,end+1):
                high=max(high,w[t-1])
                while cap<B and min_suffix[cap+1]<=high:
                    cap+=1
                assert cap==formula(p,t,d),(p,t,d,cap)
                counts[d-1]+=1
    return counts

def convolution(f,g):
    a=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g): a[i+j]+=x*y
    return a

def coeffs(n,u,v):
    return F(n*(u+v-1),u*v), F(n*(n-1),u*v)

def mod(x,p):
    return x.numerator*pow(x.denominator,-1,p)%p

def congruence_checks():
    tests=0
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53):
        for ell in range(1,p):
            n=p*p*ell
            A,C=coeffs(n,1,p+ell)
            assert mod(A/p,p)==0 and mod(C/p**2,p)==p-1
            tests+=1
            if p==3 and n==9: continue
            opts=[(2,8)] if p==3 else [(2+p*j,p-1) for j in range(p)]
            rows=[]
            for u,v in opts:
                A,C=coeffs(n+1,u,v)
                a,b=mod(A/p,p),mod(C/p**2,p)
                rows.append((a,b))
            assert len(set(b for a,b in rows))==1
            assert p==3 or len(set(a for a,b in rows))==p
            assert any(sum((x*x+a*x+b)%p==0 for x in range(p))==2 for a,b in rows)
            tests+=1
    return tests

def base(xs):
    f=[1]
    for x in xs: f=convolution(f,[-1-x,1])
    return f

def missing(xs,i,j):
    g=base(xs)
    gz=convolution(g,[-1,1])
    gz2=convolution(gz,[-1,1])
    det=gz[i]*g[j]-gz[j]*g[i]
    a=F(gz2[j]*g[i]-gz2[i]*g[j],det)
    c=F(gz[j]*gz2[i]-gz[i]*gz2[j],det)
    f=[v+a*(gz[k] if k<len(gz) else 0)+c*(g[k] if k<len(g) else 0) for k,v in enumerate(gz2)]
    assert [k for k,x in enumerate(f) if not x]==[i,j]
    return a,c,f

def example():
    for j in range(1,65):
        s=27*j
        A,C,_=missing([0]*7+[s],5,8)
        assert A==F(9*(s+4),s+6) and C==F(18*(s+3),s+6)
        assert A*A-4*C==F(9*s*s,(s+6)**2)
    for k in range(3,16):
        xs=[3**k*j for j in range(1,8)]+[27]
        A,C,f=missing(xs,5,8)
        roots=[F(-3),F(-60,11)]
        data=[]
        for z in roots:
            h=z*z+A*z+C
            hp=2*z+A
            if not hp or not h: break
            dv=vp(hp,3)
            v=vp(h,3)
            if v<=2*dv or v-dv<=3: break
            data.append((v,dv,v-dv))
        if len(data)==2: break
    assert len(data)==2 and k>3
    assert all(vp(z,3)==1 for z in roots) and vp(roots[0]-roots[1],3)==3
    D=lcm(*(F(c).denominator for c in f))
    A0=[int(c*D) for c in f]
    assert len(A0)==11 and sum(v!=0 for v in A0)==9
    spec=dict(k=k,Z_integer_roots=xs,quadratic=[str(C),str(A),'1'],
      quadratic_Hensel_seeds=[str(z) for z in roots],
      valuations_of_value_derivative_and_correction=data,
      coefficients_ascending=A0)
    with open('witness-p3-t9.json','w') as out: json.dump(spec,out,indent=2); out.write('\n')
    return k,data

if __name__=='__main__':
    print('Scalar budget checks at depths 1, 2, 3:',check_caps())
    print('Split quadratic congruence checks:',congruence_checks())
    print('64 exceptional identities; explicit split witness:',example())
