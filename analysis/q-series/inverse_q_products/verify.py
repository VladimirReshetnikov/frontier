"""Recompute examples for Inverse branches of q-products. Requires mpmath 1.3.
The assertions are floating-point regression checks. The paper proves the claims.
"""
import mpmath as m
m.mp.dps=65
def tab(*xs):
    print("   ".join(m.nstr(x,15) if not isinstance(x,str) else x for x in xs),flush=True)
def bisect(f,a,b,n):
    a,b=m.mpf(a),m.mpf(b)
    for _ in range(n):
        u=(a+b)/2
        if f(u)>0: a=u
        else: b=u
    return (a+b)/2
def height(n,k,t):
    r=range(k-n,k)
    u=bisect(lambda x:sum(-1/m.expm1(-t*(p+x)) for p in r),0,1,79)
    return m.fprod(abs(m.expm1(t*(p+u))) for p in r)
def crossings():
    tab('n i j q signed height')
    for n in [5,7]:
        for i in range(1,n):
            for j in range(i+2,n-i,2):
                t=bisect(lambda z:height(n,i,z)-height(n,j,z),0,2,74)
                assert abs(height(n,i,t)/height(n,j,t)-1)<m.mpf('1e-18')
                tab(n,i,j,m.exp(-t),(-1)**i*height(n,i,t))
def moments():
    q=m.mpf('.5')
    F=lambda x:m.qp(1-x,q)
    c=m.findroot(lambda x:m.diff(F,x),(-.5,-.1))
    H=-F(c)
    K=m.sqrt(2*H/m.diff(F,c,2))
    tab('first fold, H, K',c,H,K)
    assert abs(c+m.mpf('.418215528224291'))<m.mpf('1e-14')
    C=m.qp(q,q)
    L=[None]+[sum(1/(m.mpf(2)**j-1)**i for j in range(1,230)) for i in range(1,161)]
    for n in [10,40,160]:
        p=[m.mpf(1)]
        for k in range(1,n):
            p.append(n*m.fdot(L[1:k+1],p[::-1])/k)
        b=p[-1]/(n*C**n)
        tab(n,2*m.sqrt(m.pi)*n**m.mpf('1.5')*H**n*b/K)
def sine_limit():
    z=m.mpf('.4')
    for k in [20,80,320]:
        t=m.log(2)/k
        q=m.exp(-t)
        F=z*m.fprod(1+t*z/(1-q**j) for j in range(1,k+1))*m.qp(q*(1+t*z),q,maxterms=200000)/m.qp(q,q,maxterms=200000)
        tab('sine',k,F,abs(F-m.sin(m.pi*z)/m.pi))
    assert abs(F-m.sin(m.pi*z)/m.pi)<m.mpf('0.00032')
def gamma():
    for q in map(m.mpf,['.05','.2','.6','.95','1','2','10','100']):
        if q==1: F=m.loggamma
        else:
            p=min(q,1/q)
            F=lambda x: (1-x)*m.log(1-p)+m.log(m.qp(p,p)/m.qp(p**x,p))+max(0,m.log(q))*(x-1)*(x-2)/2
        xi=m.findroot(lambda x:m.diff(F,x),(1.3,1.5))
        tab('q, minimizer, minimum',q,xi,m.exp(F(xi)))
    with m.workdps(115):
        for t in map(m.mpf,['2','1','.5','.25']):
            q=m.exp(-t)
            G=1/m.qgamma(m.mpf('1.5'),q)**2
            A=1/(((1-m.sqrt(q))/(1-q))**2*m.pi*(1-q)/t*m.exp(t/8))
            scaled=m.log(G/A)*m.exp(4*m.pi**2/t)
            print('scaled flat term',t,m.nstr(scaled,23),flush=True)
            assert abs(scaled-4)<100*m.exp(-4*m.pi**2/t)+m.mpf('1e-34')
def rotation():
    d=3
    t=m.mpf('1.4')
    w=m.expj(m.pi/4)
    for j in range(1,5):
        tau=2j*m.pi*j/d
        r0=(j-1)%d+1
        def integrand(u):
            b=m.exp(-1+w*u/tau)
            return w*m.exp(-w*u/t)*b**r0/((1-b**d)*tau**2)
        horizontal=sum(m.exp(-r)*t/(tau*(tau-r*t)) for r in range(r0,181,d))
        jump=2j*m.pi/(d*tau)*sum(m.exp(-tau*(1+2j*m.pi*n/d)/t+2j*m.pi*n*r0/d) for n in range(-70,0))
        rot=m.quad(integrand,[0,1,2,3,4,6,9,12,16,24,36,60,100,200])
        tab('mode, change, residual',j,rot-horizontal,abs(rot-horizontal-jump))
        assert abs(rot-horizontal-jump)<m.mpf('1e-28')
if __name__=='__main__':
    crossings()
    moments()
    sine_limit()
    gamma()
    rotation()

