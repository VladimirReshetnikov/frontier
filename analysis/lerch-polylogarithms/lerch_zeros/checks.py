"""Numerical cross-checks for Lerch zeros, the boundary model, and the integrals.
No output of this file is used as a zero certificate. See census.py for that.
"""
import mpmath as m

m.mp.dps = 75
pi, c, i = m.pi, 1/m.e, m.j
def check(name, got, want, tol='1e-57'):
    err = abs(got-want)/max(1,abs(want))
    print('%-32s'%name, m.nstr(got,22), 'error', m.nstr(err,4))
    assert err < m.mpf(tol)

# Negative-order numerator by polynomial recurrence in w, no elimination.
def Ak(w,a,k):
    v = [m.mpf(1)]
    for j in range(1,k+1):
        v = [(l+a)*u+(j-l+1-a)*v0 for l,(u,v0)
             in enumerate(zip(v+[0],[0]+v))]
    return m.polyval(v[::-1],w)/(1-w)**(k+1)

def locate(k,aa,th):
    def equations(a,t):
        value=Ak(m.exp(i*t),a,k)
        return m.re(value),m.im(value)
    a,t=m.findroot(equations, (aa,th),tol=m.mpf('1e-63'),verify=False)
    w=m.exp(i*t)
    p=a-1
    print('order',k, 'a =',m.nstr(a,23),'theta =',m.nstr(t,23))
    check('scaled A',Ak(w,a,k)/p**k,0,'1e-50')
    # Independent evaluation from the Lerch implementation.
    check('scaled Lerch',m.lerchphi(w,-k,a)/p**k,0,'1e-47')
    jac=k*m.re(m.conj(Ak(w,a,k-1))*Ak(w,a,k+1))
    print('Jacobian',m.nstr(jac,12))
    assert abs(jac)>1
for point in [(15,5.94585,1.27691),(20,3.74945,2.86557),
              (36,11.65743,1.32914)]:
    locate(*point)
# Exact Fourier formula at parameter pairs away from known zeros.
def Fourier(k,p,theta,s=0):
    w=m.exp(i*theta)
    u=k+1-s
    # Tail insignificant here because k is large.
    poles=m.fsum(m.exp(2*pi*i*j*p)*m.exp(i*m.sign(theta-2*pi*j)*pi*u/2)
                 /abs(theta-2*pi*j)**u for j in range(-66,67))
    shifts=m.fsum((p-j)**(k-s)*w**(-j) for j in range(int(m.ceil(p))))
    return m.exp(-i*p*theta)*m.gamma(u)*poles-shifts
for k,p,th in [(46,m.mpf('5.32'),m.mpf('3.11')),(50,m.mpf('23.4'),m.mpf('.78'))]:
    for s in (0,m.mpc('.25','-.7')):
        w=m.exp(i*th)
        check('Fourier k=%d s=%s'%(k,str(s)), Fourier(k,p,th,s),
              w*m.lerchphi(w,-k+s,1+p), '1e-44')
# Fitted phase on the modulus graph using finite k, including both poles.
# For t given below, omitted poles are smaller than working precision.
def boundary(k,t):
    th=pi*(1-t/k)
    q=(th/(2*pi-th))**(k+1)
    center=c*(k+m.log(2*pi*k)/2-m.log(pi/(1+m.exp(-pi*m.e))))
    def W(y):
        x=center+y
        p=x/th
        T=th*m.fsum((1-j/p)**k*m.exp(-i*j*th) for j in range(int(m.ceil(p))))
        H=m.exp(2*i*(pi-th)*p)
        U=(T-q*H*m.conj(T))/(1-q*q)
        return m.exp(k*m.log(x)-m.loggamma(k+1))*U
    y=m.findroot(lambda y:m.log(abs(W(y))),0)
    return y+m.arg(W(y))
def F(t):
    M=(1-m.exp((-2+2*i*c)*t))/(1-m.exp(-4*t))
    return m.arg(M)-c*m.log(abs(M))
for t in map(m.mpf, ('.04','.5','2','5')):
    errors=[abs(boundary(k,t)-F(t)) for k in (200,1000,5000)]
    print('t=', t,'phase errors',*[m.nstr(u,6) for u in errors])
    assert errors[0]>errors[1]>errors[2]
# Integrate with t=1/v on the infinite half. Evaluate powers as ratios
# of scaled exponentials so the tails do not subtract huge numbers.
def integrate(g):
    return m.quad(g,[0,1])+m.quad(lambda u:g(1/u)/(u*u),[0,1])
def kernel(n,d,v,plus=False):
    return (m.exp((n-d)*v)*(-m.expm1(-2*v))**n /
            (2**(n-1)*(1+(1 if plus else -1)*m.exp(-2*d*v))))
def moment(n,d,r,plus=False):
    return integrate(lambda v:kernel(n,d,v,plus)/v**r)
for j,want in [(2,m.log(m.mpf(27)/16)/16),
               (3,3*m.zeta(3)/(16*pi**2)),
               (4,2*m.log(2)/15-9*m.log(3)/160),
               (5,123*m.zeta(5)/(16*pi**4))]:
    check('sinh^6, power %d'%j,moment(6,6,j),want)
check('sinh^4',moment(4,4,3),7*m.zeta(3)/(4*pi**2))
check('Catalan',moment(2,3,2,True),2*m.catalan/pi)
beta=lambda s:m.dirichlet(s,[0,1,0,-1])
L8=lambda s:m.dirichlet(s,[0,1,0,1,0,-1,0,-1])
for j in [2,4]:
    val=(-1)**(j//2)*8**(j-2)*(6*beta(j)-4*m.sqrt(2)*L8(j))/pi**(j-1)
    check('conductor 8, power %d'%j,moment(4,4,j,True),val)
check('logarithmic moment',
      integrate(lambda v:kernel(6,6,v)*m.log(6*v/pi)/v**3),
      -3*m.zeta(3)/(16*pi**2)*(-11*m.log(2)+m.mpf('6.5')*m.log(3)+m.zeta(3,derivative=1)/m.zeta(3)))
# Mixed steps and nonzero b, directly using positive-order polylogarithms.
b=m.mpf('.04')
hs=list(map(m.mpf,('.09','.135','.18')))
def diff(func,x,steps):
    if not steps:return func(x)
    h=steps[0]
    return sum(t*diff(func,x+j*h,steps[1:]) for j,t in [(-1,1),(0,-2),(1,1)])
for plus in (True,False):
    r=2
    s=2*r if plus else 2*r+1
    f=lambda x:(m.im(m.polylog(s,i*m.exp(i*pi*x))+m.polylog(s,i*m.exp(-i*pi*x)))/2
                if plus else m.re(m.polylog(s,-m.exp(2*i*pi*x))))
    want=diff(f,b,hs)*(-1)**r/(pi**(2*r-1) if plus else 2*(2*pi)**(2*r))
    def g(t):
        return (m.exp((b+sum(hs)-m.mpf('.5'))*t)*(1+m.exp(-2*b*t))
                *m.fprod(m.expm1(-h*t)**2 for h in hs)/
                (2*(1+m.exp(-t) if plus else -m.expm1(-t))*t**s))
    check('mixed steps, plus='+str(plus),integrate(g),want)
# Critical points and limiting probabilities, by monotone bisection.
def critical(j):
    a,b = [u*pi/(2*c) for u in (j,j+1)]
    def fun(t):return m.tan(c*t)+(1/c if j%2 else -c)*m.tanh(t)
    for _ in range(220):
        t=(a+b)/2
        if fun(t)<0:a=t
        else:b=t
    return (a+b)/2
D=c*m.log(pi*(m.e**2+1)/(2*m.e*(1+m.exp(-pi*m.e))))/(2*pi)
print('log density, N>0:',m.nstr(D,22))
for j in range(1,4):
    a,b=critical(2*j-1),critical(2*j)
    assert F(a)>0>F(b)
    density=(F(a)-F(b))/(2*pi)
    print('log density, N >=',2*j+1,':',m.nstr(density,22))
    if j==1:assert abs(density-m.mpf('1.68466728433494208975e-6'))<m.mpf('1e-25')
print('All numerical diagnostics passed.')
