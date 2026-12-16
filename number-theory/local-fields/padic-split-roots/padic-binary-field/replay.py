"""Binary field-local root-count certificate (standard library only)."""
from fractions import Fraction as F
from math import comb, factorial, prod

def w(k,d): return (d-1)*k+k.bit_count()

def cap(t,d):
    W=max(w(k,d) for k in range(t))
    return max(k for k in range(W//(d-1)+1) if w(k,d)<=W)

def rem(a,p):
    while a.bit_length()>=p.bit_length():
        a^=p<<(a.bit_length()-p.bit_length())
    return a

def gf2(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
    return r

def pair_checks():
    surviving=0; hard=[]; active=[]
    for t in range(2,64):
        C=cap(t,3); K=cap(t,2)
        W=max(w(j,2) for j in range(t))
        if K>C: active.append(t)
        for a in range(1,t):
            b=t-a
            pp=[1]; r=1
            for l in range(1,b+1):
                r=gf2(r,3); pp.append(r)
            modulus=pp[b]<<a
            I=0
            for l in range(b):
                if comb(a+l-1,l)%2:I^=pp[l]<<a
            assert I%(1<<a)==0 and rem(I^1,pp[b])==0
            m=[1]; proj=[I]
            for _ in range(W):
                m.append(rem(m[-1]<<1,modulus))
                proj.append(rem(proj[-1]<<1,modulus))
            def parity(row,vec): return (row&vec).bit_count()%2
            for k in range(C+1,K+1):
                for alpha in range(w(k,2),W+1):
                    coords=[i for i in range(t) if w(i,2)>=alpha]
                    for mask in range(1,1<<len(coords)):
                        vec=sum(1<<i for j,i in enumerate(coords) if mask>>j&1)
                        if parity(m[k],vec)!=(w(k,2)==alpha): continue
                        if any(parity(m[j],vec) for j in range(W+1)
                              if w(j,2)<alpha or (w(j,2)==alpha and j>k)): continue
                        surviving+=1
                        j=next((j for j in range(W+1) if w(j,2)+1<alpha and parity(proj[j],vec)),None)
                        if j is None: hard.append((t,a,k,alpha,vec)); continue
                        T=w(j,2)+1
                        assert k+max(i for i in range(T+1) if w(i,2)<=T)<=2*C
    assert surviving==378 and len(active)==21
    assert hard==[(33,1,33,36,1<<31),(33,32,33,36,1<<31)]
    assert all(w(j,2)<=34 for j in range(33) if j!=31)
    assert w(33,2)==35 and max(j for j in range(3) if w(j,2)<=2)==1
    print('Parity states:',surviving,'of which two need the mod-four argument')
    print('Nontrivial term budgets:',active)

def val(x):
    n,d=F(x).as_integer_ratio()
    assert n
    return ((n&-n).bit_length()-(d&-d).bit_length())

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def quadratic(lifts,omit):
    g=[1]
    for z in lifts:g=mul(g,[-1-z,1])
    f1=mul(g,[-1,1]); f2=mul(f1,[-1,1])
    g+=[0,0]; f1+=[0]
    i,j=omit
    det=f1[i]*g[j]-f1[j]*g[i]
    A=F(f2[j]*g[i]-f2[i]*g[j],det)
    C=F(f1[j]*f2[i]-f1[i]*f2[j],det)
    P=[c+A*(f1[k] if k<len(f1) else 0)+C*(g[k] if k<len(g) else 0)
       for k,c in enumerate(f2)]
    assert [k for k,c in enumerate(P) if c==0]==list(omit)
    return A,C

def split_witness(N,omit,roots,d):
    A,C=quadratic([0]*(N-2),omit)
    assert A==-sum(roots) and C==roots[0]*roots[1]
    sep=val(roots[0]-roots[1])
    for s in range(max(map(val,roots))+1,50):
        A,C=quadratic([j*2**s for j in range(1,N-1)],omit)
        vals=[]
        for x in roots:
            f=x*x+A*x+C; df=2*x+A
            if not f or not df:break
            v,v1=val(f),val(df)
            if v<=2*v1 or v-v1<=sep:break
            vals.append((v,v1))
        if len(vals)==2:
            assert all(val(r)==d for r in roots)
            print('Split model degree, lift power, Hensel valuations:',N,s,vals)
            return
    assert False

def geometric_model(N,nodes):
    h=len(nodes)
    def H(k): return prod(1-F(k,u) for u in nodes)
    A=[]
    for j in range(h+1):
        e=sum((-1)**(j-k)*comb(j,k)*H(k) for k in range(j+1))/factorial(j)
        A.append((-1)**j*prod(range(N-j+1,N+1))*e)
        assert not A[-1] or val(A[-1])>=2*j
    assert all(H(k)==0 for k in nodes)
    assert all(H(k)!=0 for k in range(N+1) if k not in nodes)
    t=N+1-h
    assert cap(t,2)==N
    assert all(cap(s,2)<N for s in range(1,t//2+1))
    print('Geometric quotient model degree, nodes, top Z coefficients:',N,nodes,A)

if __name__=='__main__':
    pair_checks()
    for d in range(3,8):
        for t in range(2,64):
            assert cap(t,d)==(64 if (t,d)==(63,3) else t-int(t%2**d!=0))
    for t in range(2,16):
        assert cap(t,2)==(16 if t==15 else t-int(t%4!=0))
    split_witness(64,(55,63),(-8,-56),3)
    split_witness(16,(11,15),(-4,-12),2)
    geometric_model(4,(1,))
    geometric_model(32,(1,3,5))
