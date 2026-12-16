"""Computer-assisted enclosures of B_* and C_* using parameter derivatives.
Run with Python 3.10+, without -O. See the paper for the initialization,
the interval Taylor method, and the error after x=16.
"""
from critical import D, I, one, zero, data, phi_and_power, exp_iv, exact, F, prod, isqrt

def variational(x,g,p,h,k,order):
    # p=g', h=partial_t g, k=h', V=exp(g)/sinh^2(x)
    e,a,b=data(x,g)
    E,A,B,G,P,H,K,V=[e],[a],[b],[g],[p],[h],[k],[e*a]
    for i in range(order):
        d=i+1
        G.append(P[i].div(d))
        P.append((V[i]-A[i]).div(d))
        E.append(prod(P,E,i).div(d))
        A.append(prod(A,B,i).scale(-2).div(d))
        B.append((-A[i]).div(d))
        H.append(K[i].div(d))
        K.append(prod(V,H,i).div(d))
        V.append(prod(A,E,d))
    return G,P,H,K

def advance(x,g,p,h,k,step,m):
    assert min(g.lo,p.lo,h.lo,k.lo)>0
    ptop=I(p.hi).scale(2)
    ktop=I(k.hi).scale(2)
    gtop=I(g.hi)+ptop*step
    htop=I(h.hi)+ktop*step
    a=data(x,g)[1]
    assert (p+step*a*(exp_iv(gtop)-one)).hi<ptop.lo
    assert (k+step*a*exp_iv(gtop)*htop).hi<ktop.lo
    base=variational(x,g,p,h,k,m-1)
    whole=variational(I(x.lo,(x+step).hi),I(g.lo,gtop.hi),
                      I(p.lo,ptop.hi),I(h.lo,htop.hi),I(k.lo,ktop.hi),m)
    result=[x+step]
    for coeffs,bounds in zip(base,whole):
        out=bounds[m]
        for val in reversed(coeffs):
            out=out*step+val
        result.append(out)
    return result

def sqrt_iv(x):
    assert x.lo>=0
    return I(isqrt(x.lo*D),isqrt(x.hi*D)+1)

def enclose(j0=27,m=20,steps=40):
    assert __debug__
    t=I(exact("0.51186587697").lo,exact("0.51186587699").hi)
    ph,u=phi_and_power(j0)
    x=one.div(2**j0)
    gap=I(-D,D)*u*u
    g=t*u+gap
    p=(ph*(t*u+gap.scale(2))).scale(2**j0)
    h=u+gap.scale(2)
    k=(ph*(u+gap.scale(4))).scale(2**j0)
    for j in range(-j0,4):
        step=exact(F(2)**j/steps)
        for _ in range(steps):
            x,g,p,h,k=advance(x,g,p,h,k,step,m)
    assert x.lo==x.hi==16*D
    e,a,b=data(x,g)
    wprime=p-b.scale(2)
    v=e*a
    assert wprime.hi<0 and v.hi<D//4
    tail=(h+k).scale(10)*exp_iv(x.scale(2)).inv()
    bsquare=(v*h-wprime*k).scale(2)-I(0,tail.hi)
    B=sqrt_iv(bsquare)
    C=sqrt_iv(bsquare*t*ph.div(2))
    for label,bound in [('B_*',B),('C_*',C)]:
        s=10**9
        print(label, 'bounds in billionths:',bound.lo*s//D, -((-bound.hi*s)//D))

if __name__=='__main__': enclose()
