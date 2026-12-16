"""Bounds for the two height constants. Uses only standard-library arithmetic."""
from functools import cache
from certify import I,D,exact,one,zero,exp_iv,phi_and_power,up
from pressure import normal,height

def hull(a,b):
    return I(a.lo,b.hi)

def log1to2(x):
    # 1 <= x <= 2, up to tiny endpoint roundoff.
    assert x.lo>=D-10**5 and x.hi<=2*D+10**5
    u=(x-one)*(one+x).inv()
    assert u.lo>=-10**8 and u.hi*2<=D
    s=u
    v=u*u
    for j in range(1,126):
        u=u*v
        s=s+u.div(2*j+1)
    return s.scale(2)+I(-1,1)

half=one.div(2)
rho=one.div(4)
log2=log1to2(one.scale(2))

def ph_at_power(j):
    # log((j+2)/(j+1)).
    return log1to2(one+one.div(j+1))

def known(K):
    @cache
    def data(x):
        # L_X, F_X, information toll, b_1, b_I
        if not x: return zero,rho,log2.scale(2),one,log2.scale(2)
        l,f,t,n,b=data(x[0])
        m,g,u,o,c=data(x[1:])
        den=(one-l).inv()
        a=(rho+f*m)*den
        toll=log2+log1to2((one-a).scale(2))
        return a,f*g*den,toll,n+o,b+c-u+toll
    sums=[[zero]*6 for j in range(K)]
    for i in range(1,K+1):
        for x in normal(i):
            j=height(x)
            l,f,t,n,b=data(x)
            wt=f.scale(2*(j+1)*(j+2))
            excess=(one-half+half.div(j+1))*(one-l-f).inv()-one
            row=(wt,wt*t,wt*n,wt*b,wt*n*excess,wt*b*excess)
            sums[j]=[u+v for u,v in zip(sums[j],row)]
    return sums

def bounds(K=12,B=15):
    H=2**B
    phi,hpow=phi_and_power(B)
    sums=known(K)
    # Enclose the conditional means of the information toll.
    roots=[]
    last=log2
    for j in range(H+1):
        if j>100:
            # Only the two first terms are needed in the tail.
            u=one.div(j+2)
            low=u-(u*u).div(2)
        else:
            low=ph_at_power(j+1)
        spread=hull(low,last)
        if j<K:
            mass,term=sums[j][:2]
            left=one-mass
            spread=term-log2*mass+I(max(0,left.lo),left.hi)*spread
        roots.append(log2+spread)
        last=ph_at_power(j+1) if j<=100 else one.div(j+2)
    ans=[]
    for i in range(2):
        m=one if i==0 else log2.scale(2)
        S=m.div(2)
        R=roots[0].div(2)
        for h in range(1,H+1):
            if h<=K:
                small=sums[h-1][2+i]
                excess=sums[h-1][4+i]
            else:
                small=excess=zero
            remain=m-small
            assert remain.hi>=0
            extra=excess+I(0,remain.div(h*(h+2)).hi)
            force=zero if i==0 else roots[h]-R.scale(h+1).div(h)
            m=m+extra+S.scale(h+1).div(h)+force
            S=S+m.div((h+1)*(h+2))
            R=R+roots[h].div((h+1)*(h+2))
        Z=(m+phi*S.scale(H+1))*hpow
        factor=one-one.scale(8).div(H)
        tail=zero if i==0 else hpow.scale(2*H)*(phi-one).inv()
        c=hull(Z*factor-tail,Z*factor.inv())*(one+phi*phi).inv()
        ans.append(c)
    return (*ans,ans[1]*ans[0].inv())

def shortlog(v):
    # log(1+v) using the atanh series for v >= 0 and small.
    u=v*(one.scale(2)+v).inv()
    assert u.lo>=0 and u.hi*2<=D
    w=u*u
    a=z=u
    for j in range(1,5):
        a=a*w
        z=z+a.div(2*j+1)
    return z.scale(2)+I(0,(a*w).hi)

def ln(x):
    if x.hi<D: return -ln(x.inv())
    s=zero
    while x.lo>=2*D:
        x=x.div(2)
        s=s+log2
    return s+log1to2(x)

def loggamma(x,k=12):
    # Euler's product, last sum estimated by its leading inverse-power term.
    m=2**k
    s=x*log2.scale(k)-ln(x)
    for j in range(1,m+1):
        u=x.div(j)
        s=s-(ln(one+u) if j<=100 else shortlog(u))
    a=(x+x*x).div(2)
    # Absolute error in a/j^2 <= (2x+x^3)/j^3 for each j>m.
    b=(x.scale(2)+x*x*x).div(2*m*m)
    return s+hull(a.div(m+1)-b,a.div(m)+b)

def cascade_mean():
    phi=phi_and_power(1)[0]
    # sqrt(pi) = Gamma(1/2).
    value=((one.scale(2)-phi)*log2+loggamma(half)+loggamma(phi.scale(2))
           -loggamma(phi).scale(2)-loggamma((phi-one).div(2)))
    return exp_iv(value)

if __name__=='__main__':
    assert __debug__
    l,b,ratio=bounds()
    ez=cascade_mean()
    for name,c in zip(['c_1','c_I','ratio','Eo Z','L_amplitude','I_amplitude'],
                       [l,b,ratio,ez,l*ez,b*ez]):
        print(name,'bounds in millionths',c.lo*10**6//D,up(c.hi*10**6,D))
