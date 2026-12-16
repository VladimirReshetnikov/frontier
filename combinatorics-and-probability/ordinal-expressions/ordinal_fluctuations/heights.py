"""Exact integer mode search and certified enclosures for selected rate gaps.
Only the H_* approximation and scaled ratios in the printed table use floats.
Run with Python 3.10+ in the same directory as check.py.
"""
from math import log, pi, exp, floor, comb
from check import Q, mul, plus, shift, starpair, polys

def parity_count(m,k):
    # [z^d]1/Q_k by repeated parity extraction.
    d=m-k-1
    if d<0: return 0
    p=(1,)
    q=Q(k)
    while d:
        rev=tuple((-1 if j%2 else 1)*v for j,v in enumerate(q))
        p=mul(p,rev)[d%2::2]
        if not p: return 0
        q=mul(q,rev)[::2]
        d//=2
    assert q[0]==1
    return p[0]

def path_count(m,k):
    # z=u/(1+u)^2. Change variables in the coefficient residue.
    d=m-k-1
    if d<0 or k==0: return int(d==0)
    power=2*d+k-1
    ans=0
    for j in range(d,-1,-(k+1)):
        t=comb(power,j)
        q=t*j//(power-j+1)
        ans+=t-2*q+q*(j-1)//(power-j+2)
    return ans

def mode(m):
    # Start near the maximum to improve early termination.
    best=path_count(m,round((2*pi*pi*m/log(2))**(1/3))-2)
    heights=[]
    for k in range(m):
        # The value at rho is an upper bound after multiplication by 4**m.
        if ((best*(k+1))<<(k+2)) > (1<<(2*m)): break
        # Parity extraction is efficient for short paths.
        c=parity_count(m,k) if k<=8 else path_count(m,k)
        if c>best: best,heights=c,[k]
        elif c==best: heights.append(k)
    return heights

def qsign(k,z,scale):
    # Sign of Q_k at the exact rational z / scale.
    p=Q(k)
    v=0
    t=1
    for c in reversed(p):
        v=v*z+c*t
        t*=scale
    return v

def envelope(h):
    # The rational bracket lies between first zeros of Q_{h+2}, Q_{h+1}.
    # Verify both endpoints and positivity of all required shorter Q.
    from math import cos
    s=1<<40
    left=floor(s/(4*cos(pi/(h+3))**2))
    right=floor(s/(4*cos(pi/(h+2))**2))
    assert 0<left<right<s
    assert all(qsign(k,right,s)>0 for k in range(2,h+2))
    assert qsign(h+2,left,s)>0 and qsign(h+2,left+1,s)<0
    return left,right

def gap(m,h):
    # Uses z^e Q_{h-1} and z^{m-2}, never a list with m entries.
    # Evaluate interval signs with outward rounding after each operation.
    left,right=envelope(h)
    bits=2*m+90
    s=1<<bits
    lo=left<<(bits-40)
    hi=right<<(bits-40)
    def val(z):
        def mult(a,b):
            return (a[0]*b[0])>>bits, -((-a[1]*b[1])>>bits)
        def minus(a,b): return a[0]-b[1],a[1]-b[0]
        def power(i):
            t=(s,s)
            base=(z,z)
            while i:
                if i&1: t=mult(t,base)
                i//=2
                if i: base=mult(base,base)
            return t
        # As Q_k can straddle zero, multiplication by z is done separately.
        a=b=(s,s)
        for k in range(2,h+3):
            a,b=b,minus(b,(a[0]*z>>bits,-((-a[1]*z)>>bits)))
            if k==h-1: w=b
        assert w[0]>0
        small=mult(power(m-h-1),w)
        B=minus((b[0]+small[0],b[1]+small[1]),power(m-2))
        v=power(m)
        return (B[0]+v[0],B[1]+v[1]),B
    def root(i):
        l,r=lo,hi
        assert val(l)[i][0]>0 and val(r)[i][1]<0
        # Both polynomials have unique first crossings here by the height
        # bounds, monotonicity of ell, and positivity of shorter denominators.
        # Newton's method merely proposes a small interval. Acceptance
        # requires strict certified signs at BOTH dyadic endpoints.
        from decimal import Decimal as D, localcontext
        with localcontext() as ctx:
            ctx.prec=int(0.302*bits)+25
            z=D(l)/s
            for step in range(bits.bit_length()+1):
                a=b=D(1)
                da=db=D(0)
                for k in range(2,h+3):
                    a,b,da,db=b,b-z*a,db,db-a-z*da
                    if k==h-1: w,dw=b,db
                e=m-h-1
                f=b+z**e*w-z**(m-2)
                df=db+z**(e-1)*(e*w+z*dw)-(m-2)*z**(m-3)
                if i==0:
                    f+=z**m
                    df+=m*z**(m-1)
                new=z-f/df
                if new==z: break
                z=new
            point=int(s*z)
        width=1
        while l<=point-width<point+width<=r:
            if val(point-width)[i][0]>0 and val(point+width)[i][1]<0:
                return point-width,point+width
            width*=2
        raise ArithmeticError('failed to certify')
    a,b=root(0)
    c,d=root(1)
    assert a>d
    # Return outward bounds on 4**m (1/r_upper - 1/r_lower).
    scale=s<<(2*m)
    low=scale*(a-d)//(a*d)
    high= -((-scale*(b-c))//(b*c))
    assert low>0 and high-low<=max(1,high//10**10), (m,h,low,high)
    return low,high

def run():
    assert __debug__
    for m in range(1,64):
        for k in range(m):
            assert path_count(m,k)==parity_count(m,k)
    for m in range(8,16):
        for h in range(3,m-2):
            x,y=starpair(m,h)
            p=plus(plus(Q(h+2),shift(Q(h-1),m-h-1)),shift((1,),m-2),-1)
            assert p==polys(y)[1]
            assert plus(p,shift((1,),m))==mul((1,-1),polys(x)[1])
    print('m  H_*   exact_mode_k  best_h_in_bracket  h-k  gap/E_m')
    for m in (40,100,200,500,948,1000,2000,4389,5000):
        H=(2*pi*pi*m/log(2))**(1/3)
        k,=mode(m)
        t=floor(H+1/log(2))-3
        u,v=gap(m,t),gap(m,t+1)
        assert u[1]<v[0] or v[1]<u[0]
        h=t+int(v[1]<u[0])
        scaled=min(u[0],v[0])/(4*pi*pi/H**3*exp(1.5*H*log(2)))
        print(m,round(H,5),k,h,h-k,round(scaled,7),flush=True)

if __name__=='__main__': run()
