"""Large-order ratios from Lagrange reversion. Requires mpmath 1.3."""
import mpmath as m
m.mp.dps=95
a=b=m.mpf(1)/3
c=-a*b/2
R=4*m.pi**2
def L(n):
    diff=m.bernpoly(n+1,1+a+b)-m.bernpoly(n+1,1+a)-m.bernpoly(n+1,1+b)
    return m.bernoulli(n)*diff/(n*m.factorial(n+1))
S=m.sinpi(2*(a+b))-m.sinpi(2*a)-m.sinpi(2*b)
A=2*S/m.pi
lam=R*L(2)/c
def invcoef(g,n,p):
    # P(t)=(1+g(t))^p, so (1+g)P'=p g'P
    P=[m.mpf(1)]
    for j in range(1,n):
        P.append(m.fsum(((p+1)*k-j)*v*P[j-k] for k,v in g.items() if k<=j)/j)
    return P[-1]/n
coeffs={n:L(n) for n in range(2,1284,2)}
g={n-1:v/c for n,v in coeffs.items()}
h={n-2:v/L(2) for n,v in coeffs.items() if n>=4}
print('N, ordinary even N, ordinary odd N+1, centered odd N+1 (ratios to equivalents)')
for N in [20,40,80,160,320,640,1280]:
    even=invcoef(g,N,-N)/(-A/c*m.cosh(lam)*m.factorial(N-1)/R**N)
    odd=invcoef(g,N+1,-N-1)/(A/c*m.sinh(lam)*m.factorial(N)/R**(N+1))
    ctr=invcoef(h,N+1,-m.mpf(N+1)/2)/(-L(N+2)/(2*L(2)))
    print(N,*[m.nstr(z,14) for z in (even,odd,ctr)],flush=True)
assert max(abs(even-1),abs(odd-1),abs(ctr-1))<m.mpf('.045')

