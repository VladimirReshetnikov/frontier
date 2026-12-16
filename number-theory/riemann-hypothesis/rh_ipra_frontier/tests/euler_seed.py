"""Two exact identities extending the Euler addition route.
Requires cm_pade.py in this directory, SymPy 1.14.
"""
from cm_pade import s, W, x, A, tau, R, field, one, recover

def denominator_identity():
    a,t,u,w,v,r,b=s.symbols("a t u w v r b")
    W0=lambda z:z**3+a*z**2+z
    D=1-t*u
    D1=-2*(r*w*u+b*v*t)
    D2=-2*(r**2*(3*t*t+2*a*t+1)*u+b**2*(3*u*u+2*a*u+1)*t)-8*r*b*w*v
    N=(1+t*u)*(t+u)+2*a*t*u
    rhs=(2*r*r*t+2*b*b*u)*D**2-(r+b)**2*(N+2*w*v)-(r-b)**2*(N-2*w*v)
    err=s.expand(D2*D-D1**2-rhs)
    assert s.expand(err.subs({w**2:W0(t),v**2:W0(u)}))==0
    print("Euler theta denominator identity verified symbolically at arbitrary speeds.")

def mixed_seed():
    c,P,V,J=recover(tau,7)
    beta=c/(7-tau**2)
    # x(z+tau*z) = N/D^2.  J already contains division by tau.
    D=P**2-x*V
    N=(P**2+x*V)*(x*P**2+V)+2*W*J*P+2*x*V*A*P**2
    g=N.gcd(D**2)
    U=N.exquo(g)
    den=(D**2).exquo(g)
    a=1+tau
    assert den[(0,)]==one
    B=R.one
    for i in range(1,5):
        B+=x**i*((den.get((i,),R.domain.zero)-(B**2).get((i,),R.domain.zero))/field(2))
    assert B**2==den and U[(1,)]==a**2
    print("P_(1+tau) =",B.as_expr())
    T=U.diff(x)*B-2*U*B.diff(x)
    assert W*T**2==(U**3+U**2*B**2*A+U*B**4)*a**2
    assert 4*W*(B.diff(x).diff(x)*B-B.diff(x)**2)+2*W.diff(x)*B.diff(x)*B==(
        8*x+R.ground_new((8-a**2)*beta))*B**2-U*a**2
    # Recover the norm-11 denominator using ONLY the theta addition identity.
    _,P11,_,_=recover(2+tau,11)
    assert P11*P==B**2-x*U
    print("Mixed anchor and the next horizontal recurrence verified.")
if __name__=="__main__":
    denominator_identity()
    mixed_seed()
