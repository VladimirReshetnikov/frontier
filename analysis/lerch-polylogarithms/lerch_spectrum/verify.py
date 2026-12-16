"""Independent diagnostics for Uniform asymptotics for Lerch collisions.
Run with Python 3, mpmath and sympy, and with assertions enabled.
"""
from mpmath import mp
import sympy as sp
mp.dps = 70
pi = mp.pi
omega = mp.lambertw(1/mp.e)
ell = mp.log(4*mp.sqrt(2)*mp.cosh(pi/2))
bb = pi**2/8-pi/16+ell/4
alpha = -ell/2

def num(x, d=14):
    return mp.nstr(x,d)

def spectrum(j):
    # Direct moments, independent of Poisson summation. Use guard digits
    # because the largest summand grows roughly as exp(pi*j).
    with mp.workdps(2*j+68):
        n = 2*j-1
        h = mp.pi/(n+mp.log(n)/(2*mp.pi)+mp.log(2*(1+mp.exp(mp.pi)))/mp.pi+mp.mpf(1)/4)
        y = (n+mp.mpf(1)/4)*h
        for it in range(15):
            v = mp.mpf(1)
            a,b,c,d = v,mp.mpf(0),mp.mpf(0),mp.mpf(0)
            ratio, q = -mp.exp(y-h/2), mp.exp(-h)
            for r in range(1,8*j+50):
                v *= ratio
                ratio *= q
                a += v
                b += r*v
                c += r*r*v
                d += r**3*v
            if max(abs(a),abs(b)) < mp.mpf('1e-50'):
                break
            h,y = h+2*(a*c-b*b)/(c*c-b*d),y+(b*c-a*d)/(b*d-c*c)
        assert abs(v)<mp.mpf('1e-60') and max(abs(a),abs(b)) < mp.mpf('1e-49')
        assert n-mp.mpf('.5') < y/h < n+mp.mpf('.5') and c>0
        return h,y,d/c

def theta_table():
    print("Direct partial theta sums with 2j+68 working digits")
    print("predicted b =",num(bb,28), "alpha =",num(alpha,28))
    print("j   b_j   alpha_j   y/h-(2j-1)")
    for j in [1,2,5,10,20,50,100,250]:
        h,y,_=spectrum(j)
        b0=(mp.exp(-h)-1+pi/(2*j))*j*j-mp.log(j)/8
        a0=(y+h/2-pi)*j+mp.log(j)/4
        print(j,num(b0),num(a0),num(y/h-(2*j-1)))
    assert abs(b0-bb)<mp.mpf('.02') and abs(a0-alpha)<mp.mpf('.008')

def eulerian_tests():
    a,T = sp.symbols('a T')
    C = sp.Integer(1)
    print("Exact discriminants in the shift")
    for n in range(1,14):
        C=sp.expand(T*(1+T)*sp.diff(C,T)+(a+T)*C)
        if n<2:
            continue
        D=sp.Poly(sp.discriminant(C,T),a)
        deg=D.degree()
        assert deg==n*(n-1) and D.gcd(D.diff()).degree()==0
        if n<=9:
            assert D.count_roots(1,sp.oo)==n//2
        print(n,deg,"squarefree")
    for p,r in [(3,1),(5,1),(7,1),(3,2),(5,2),(3,3),(7,2),(3,4)]:
        n=p**r
        # B=v+B^p mod p truncated to degree n. Check the two sparse polynomials.
        F=[sp.Poly(1,T,modulus=p)]
        powers=[p**j for j in range(r+1)]
        for i in range(1,n+1):
            F.append(sp.Poly(T,T,modulus=p)*sum(F[i-d] for d in powers if d<=i))
        assert F[n]==sp.Poly(sum(T**j for j in range(1,n+1,p-1)),T,modulus=p)
        assert F[n-1]==sp.Poly(T**(n-1),T,modulus=p)
        if r>=2:
            deriv=F[n].diff()
            assert deriv.gcd(deriv.diff()).degree()==0
            assert (F[n]-sp.Poly(2*T,T,modulus=p)).rem(deriv).is_zero
    print("Prime-power reduction polynomials passed.")

def left_checks():
    print("Left edge: k, label, a, x, absolute errors in corrected a and x")
    for j in [1,2,4]:
        h,y,ratio=spectrum(j)
        for k in [10000,1000000]:
            a0=mp.sqrt(k/h)-ratio/3
            x0=-mp.sqrt(k*h)+y-h*ratio/3
            def system(a,x):
                f=mp.mpf(1)
                g=mp.mpf(0)
                for l in range(1,100):
                    v=(-1)**l*mp.exp(k*mp.log1p(l/a)+x*l)
                    f+=v
                    g+=l*v
                return f,g
            a,x=mp.findroot(system,(a0,x0),tol=mp.mpf("1e-50"))
            assert max(map(abs,system(a,x)))<mp.mpf('1e-40')
            assert mp.exp(k*mp.log1p(100/a)+100*x) < mp.mpf("1e-70")
            label=(k+1)*mp.arg(-x+mp.j*pi)/pi-a
            assert abs(label-(2*j-1)) < mp.mpf('0.6')
            print(k,2*j-1,num(a),num(x),num(abs(a-a0),7),num(abs(x-x0),7))
            ar,xr=left_cubic(j,k)
            assert max(abs(a-ar),abs(x-xr))<max(abs(a-a0),abs(x-x0))
            print("  cubic errors",num(abs(a-ar),8),num(abs(x-xr),8))

def eta_data(t):
    if t<2*pi:
        u=4*pi**2/t
        H,D=eta_data(u)
        return H+mp.mpf('1.5')*mp.log(2*pi/t)+t/8-u/8, -D-mp.mpf('1.5')+t/8+u/8
    H=mp.fsum(3*mp.log1p(-mp.exp(-j*t)) for j in range(1,40))
    D=mp.fsum(3*j*t/mp.expm1(j*t) for j in range(1,40))
    return H,D

def J(t):
    H,D=eta_data(t)
    return H+2*(1+omega)*D/3

def eta_checks():
    print("Dedekind and Lambert checks")
    H,D=eta_data(2*pi)
    assert abs(mp.exp(H-pi/4)-mp.gamma(mp.mpf('.25'))**3/(8*pi**mp.mpf('2.25')))<mp.mpf("1e-60")
    assert abs(D-(pi/4-mp.mpf('.75')))<mp.mpf("1e-60")
    root=mp.findroot(J,(mp.mpf('.15'),mp.mpf('.2')))
    print("t* =",num(root,35),"  m/sqrt(k) =",num((1+omega)/mp.sqrt(root),27))
    # Independent series in the original nome, with no modular inversion.
    val=mp.fsum(3*mp.log1p(-mp.exp(-n*root))+2*(1+omega)*n*root/mp.expm1(n*root)
                for n in range(1,1100))
    assert abs(val)<mp.mpf('1e-60')
    print("J(2*pi) =",num(J(2*pi),25))

def right_checks():
    print("Right edge: k, m, t, kD-log c, prediction, error, |dx|")
    for k,m in [(400,9),(1600,19),(1600,57),(6400,115),(6400,245),(25600,489), (102400,301), (409600,603), (1638400,1205), (102400,979)]:
        def D(p):
            d=m-p
            return mp.log(p/d)+m*mp.log1p(1/d)
        logc=-mp.log(m)-(m+1)*mp.log1p(mp.mpf(1)/m)
        pm=mp.findroot(D,m*omega/(1+omega))
        t=k/(m-pm)**2
        H,der=eta_data(t)
        delta=2*m*der/(3*(m-pm))
        pred=H+delta
        p0=mp.findroot(lambda p:k*D(p)-logc-pred,pm)
        x0=k*mp.log1p(1/(m-p0))+mp.log1p(mp.mpf(1)/m)-delta/m
        # Sum the original reciprocal series relative to the mth term.
        def system(p,x):
            d=m-p
            f=g=mp.mpf(0)
            for i in ([0]+list(range(max(1,m-75),m+76))):
                v=(-1)**(i-m)*mp.exp(k*mp.log(abs(i-p)/d)+(m-i)*x)
                if i<p and k%2:
                    v=-v
                f+=v
                g+=i*v
            return f,g
        p,x=mp.findroot(system,(p0,x0),tol=mp.mpf("1e-52"))
        assert max(map(abs,system(p,x)))<mp.mpf("1e-43")
        # Check omitted parts at their closest terms, in each log-concave range.
        for i in ([m+76]+([1,m-76] if m>76 else [])):
            assert k*mp.log(abs(i-p)/(m-p))+(m-i)*x < -160
        assert abs((k+1)*mp.arg(-x+mp.j*pi)/pi-1-p-(k-m))<mp.mpf(".6")
        value=k*D(p)-logc
        print(k,m,num(t,8),num(value,10),num(pred,10),num(abs(value-pred),6),num(abs(x-x0),6))
        pr,xr=improved_right(k,m,D,logc,pm,t,H,delta)
        assert abs(value-pred)<mp.mpf('.04') and abs(x-x0)<mp.mpf('.002')
        assert max(abs(p-pr),abs(x-xr))<mp.mpf('.003')
        print("  quadratic errors",num(abs(p-pr),8),num(abs(x-xr),8))


def core_checks():
    print("Middle prediction versus Taylor recurrence for the original rational function")
    print("k, n, a, x, phase offset, absolute a error, absolute x error")
    for k,n in [(80,1),(80,29),(80,71),(121,63)]:
        with mp.workdps(100):
            def scales(x):
                D=mp.hypot(x,mp.pi)
                L=mp.lambertw(x/(mp.e*D))/x if x else 1/(mp.e*D)
                phi=mp.arg(-x+mp.j*mp.pi)
                return D,L,phi,phi/mp.pi-L
            def G(x):
                return scales(x)[-1]
            def invG(v):
                lo,hi=-mp.mpf(2*k),mp.mpf(2*k)
                for _ in range(60):
                    mid=(lo+hi)/2
                    if G(mid)<v:
                        lo=mid
                    else:
                        hi=mid
                return mp.findroot(lambda x:G(x)-v,mid)
            x=invG(mp.mpf(n)/k)
            D,L,phi,_=scales(x)
            Q=(L*D**2+x)/mp.pi
            H=x+1/L
            d=mp.log(2*mp.sqrt(2*mp.pi*k)/D*(1+mp.exp(H))/mp.hypot(1,Q))/H
            s=d-(phi+mp.atan(Q))/mp.pi
            x=invG((n+s)/k)
            a=k*scales(x)[1]+d
            def predictor(a,x):
                D=mp.hypot(x,mp.pi)
                B=Bx=mp.mpf(0)
                for j in range(1,int(mp.ceil(4*mp.log(k)))+1):
                    if j>=a:
                        break
                    v=(-1)**(j-1)*mp.exp(-j*x)*(1-j/a)**k
                    B+=v
                    Bx-=j*v
                q=(a+(k+1)*x/D**2+Bx/B)*D**2/((k+1)*mp.pi)
                return (a*x+k*mp.log(a)+(k+1)*mp.log(D)-mp.log(2*mp.fac(k))+
                        mp.log(B*mp.hypot(1,q)),
                        (k+1)*mp.arg(-x+mp.j*mp.pi)/mp.pi-a-n+mp.atan(q)/mp.pi)
            aa,xx=mp.findroot(predictor,(a,x),tol=mp.mpf('1e-85'))
            ar,xr=improved_middle(k,n,scales,invG,s,d)
        # Taylor division in z, using neither Fourier poles nor a prefix
        with mp.workdps(120+2*k):
            invfact=[1/mp.fac(i) for i in range(k+3)]
            def exact(a,x):
                T=-1/(1+mp.exp(-x))
                h=[mp.mpf(1)]
                D=mp.hypot(x,mp.pi)
                z=mp.mpf(1)
                for j in range(1,k+3):
                    z*=a/j
                    h.append(z+T*mp.fdot(h,invfact[j:0:-1]))
                c=mp.exp(a*x)*D**(k+1)/(1+mp.exp(x))
                return [c*h[j] for j in (k-1,k,k+1,k+2)]
            a,x=aa,xx
            for it in range(14):
                e,f,g,h=exact(a,x)
                if max(abs(f),abs(g))<mp.mpf('1e-79'):
                    break
                A,C=e,f
                B,E=(k+1)*g-a*f,(k+2)*h-a*g
                a,x=a+(B*g-E*f)/(A*E-B*C),x+(C*f-A*g)/(A*E-B*C)
            assert max(abs(f),abs(g))<mp.mpf('1e-77')
            N=(k+1)*mp.arg(-x+mp.j*mp.pi)/mp.pi-a
            assert abs(N-n)<mp.mpf('.6')
            print(k,n,num(a),num(x),num(N-n,8),num(abs(a-aa),7),num(abs(x-xx),7))
            assert max(abs(a-aa),abs(x-xx),abs(a-ar),abs(x-xr))<mp.mpf('1e-8')
            print("  four-pole iteration errors",num(abs(a-ar),8),num(abs(x-xr),8))


def radial_checks():
    print("Arc moments from the Lambert W parametrization")
    B=1+omega
    q=omega**2
    w=1-q
    # Parameter theta = pi*u^2 removes the square-root corner.
    X,W=mp.gauss_quadrature(110,"legendre")
    values=[mp.mpf(0)]*6
    z0=mp.mpc('.43','.78')
    for x,wt in zip(X,W):
        u=(x+1)/2
        Z=-mp.lambertw(-mp.exp(-1+mp.j*pi*u*u))
        y=abs(Z)**2
        V=mp.im(Z)
        for i,v in enumerate([y**z0,1,1/y,y/(1-y),y/(1-y)**2,V**2]):
            values[i]+=wt*u*V*v*2*pi
    targets=[(1-(1+B*z0)**2*q**z0)/(z0**2*(z0+1)),B**2,2*B/omega+2*B,
             pi**2/6-1+q+2*B*mp.log(1-q)-mp.polylog(2,q),1-q-B**2*q/(1-q),
             B**2*(2-4*omega-3*omega**2)/6]
    for obs,true in zip(values,targets):
        print("value",num(obs,19),"error",num(abs(obs-true),4))
        assert abs(obs-true)<mp.mpf("1e-45")
    L=-mp.log(q)
    R=(mp.polylog(2,w)+L**2/2+(mp.mpf('.5')-1/w-1/(2*w**2))*L+mp.mpf('1.25')+
       1/(2*w)+mp.log(w/(2*mp.sqrt(pi)))/2)/(2*pi)
    def integrand(u):
        if u<mp.mpf('1e-10'):
            return mp.fsum((mp.harmonic(i+2)-1)*u**(i-1) for i in range(1,9))
        return (-mp.log1p(-u)-u)/(u**3*(1-u))-1/(2*u)
    R0=(mp.quad(integrand,[0,w/2,w])+mp.log(w/(2*mp.sqrt(pi)))/2)/(2*pi)
    assert abs(R-R0)<mp.mpf("1e-52")
    print("regularized integral R =",num(R,22))
    # F_0 at b=1, coefficients 1/n - log(1+1/n).
    # Check the interior term by a second expression for the generator.
    def coeff(n):
        return 1/mp.mpf(n)-mp.log1p(1/mp.mpf(n))
    def gen(y):
        return -mp.log1p(-y)+(1/y-1)*mp.diff(lambda s:mp.polylog(s,y),0)
    interior=gen(q)+(2*B+B**2)*q*mp.diff(gen,q)+B**2*q**2*mp.diff(gen,q,2)
    finite=mp.fsum((1+B*n)**2*q**n*coeff(n) for n in range(1,86))
    assert abs(interior-finite)<mp.mpf("1e-52")
    # The omitted unweighted tail equals gamma-H_N+log(N+1);
    # instead approximate it using independent Euler-Maclaurin coefficients.
    N=2000
    tail=mp.log1p(mp.mpf(1)/N)-1/(2*mp.mpf(N))
    tail+=mp.fsum(mp.bernpoly(2*r,0)/(2*r*N**(2*r)) for r in range(1,12))
    calc=mp.fsum((1-(1+B*n)**2*q**n)*coeff(n) for n in range(1,N+1))+tail+interior
    assert abs(calc-mp.euler)<mp.mpf("1e-52")
    print("Stieltjes check at b=1, r=0:",num(calc,24))


def left_cubic(j,k):
    """Degree-three formal solution in epsilon at a partial theta double zero."""
    h,y,_=spectrum(j)
    hs=[h]+[mp.mpf(0)]*3
    ys=[y]+[mp.mpf(0)]*3
    for order in (1,2,3):
        f=g=c=d=mp.mpf(0)
        for i in range(1,8*j+50):
            v=(-1)**i*mp.exp(i*y-i*i*h/2)
            b1=i*ys[1]-i*i*hs[1]/2+i**3*h**mp.mpf('1.5')/3
            b2=i*ys[2]-i*i*hs[2]/2+i**3*mp.sqrt(h)*hs[1]/2-i**4*h**2/4
            b3=(i**3*(mp.sqrt(h)*hs[2]/2+hs[1]**2/(8*mp.sqrt(h)))
                -i**4*h*hs[1]/2+i**5*h**mp.mpf('2.5')/5)
            val=[0,b1,b2+b1**2/2,b3+b1*b2+b1**3/6][order]*v
            f+=val
            g+=i*val
            c+=i**2*v
            d+=i**3*v
        hs[order]=2*f/c
        ys[order]=(d*hs[order]/2-g)/c
    h=mp.polyval(hs[::-1],1/mp.sqrt(k))
    y=mp.polyval(ys[::-1],1/mp.sqrt(k))
    return mp.sqrt(k/h),y-mp.sqrt(k*h)

def improved_right(k,m,D,logc,pm,t,H,delta):
    """R=2 with bilateral Gaussian moments evaluated by direct summation."""
    F=mp.exp(H)
    K=H+delta
    L=int(mp.ceil(mp.sqrt(440/t)))+3
    weights=[(l,(-1)**l*mp.exp(-t*l*(l-1)/2)) for l in range(-L,L+2)]
    for _ in range(10):
        p=mp.findroot(lambda p:k*D(p)-logc-K,pm)
        d=m-p
        V=W=mp.mpf(0)
        for l,q in weights:
            T=(l*(l-1)*(t-k/d**2)/2+k*(l**3-l)/(3*d**3)-k*(l**4-l)/(4*d**4)
               -mp.mpf(l)/m*(1-1/(2*mp.mpf(m)))+l*delta/m)
            v=q*(1+T+T**2/2)
            V+=(1+mp.mpf(l)/m)*v
            W-=l*v
        delta+=m*V/F
        K=delta+mp.log((1+mp.mpf(1)/m)*W)
    p=mp.findroot(lambda p:k*D(p)-logc-K,pm)
    return p,k*mp.log1p(1/(m-p))+mp.log1p(mp.mpf(1)/m)-delta/m

def improved_middle(k,n,scales,invG,s,d):
    """r=1. The two additional poles are the conjugate pair at +/-3 pi i."""
    def coord(s,d):
        x=invG((n+s)/k)
        D,L,phi,_=scales(x)
        return x,k*L+d,D,x+1/L,phi
    for _ in range(int(mp.ceil(3*mp.log(k,2)))):
        x,a,D,H,phi=coord(s,d)
        z=-x+3*mp.j*mp.pi
        pole=mp.exp(3*mp.j*mp.pi*a)*(D/z)**(k+1)
        E=mp.re(pole)
        J=mp.re(pole*(x+D**2/z)/mp.pi)
        B=Bx=mp.mpf(0)
        for i in range(1,int(mp.ceil(5*mp.log(k)))+1):
            if i>=a:
                break
            v=(-1)**(i-1)*mp.exp(-i*x)*(1-i/a)**k
            B+=v
            Bx-=i*v
        q=(a+(k+1)*x/D**2+Bx/B)*D**2/((k+1)*mp.pi)
        b,c=(E+q*J)/mp.hypot(1,q),(J-q*E)/mp.hypot(1,q)
        Ystar=(mp.sqrt(1-c**2)-b)/mp.hypot(1,q)
        beta=mp.atan(q)+mp.asin(c)
        U=(a*x+k*mp.log(a)+(k+1)*mp.log(D)-mp.log(2*mp.fac(k))+mp.log(B/Ystar))/H
        V=s-d+(phi+beta)/mp.pi
        s,d=s-U-V,d-U
    x,a=coord(s,d)[:2]
    return a,x


if __name__=="__main__":
    for test in (theta_table,left_checks,core_checks,right_checks,eta_checks,eulerian_tests,radial_checks):
        test()
        print()
    print("All checks passed.")

