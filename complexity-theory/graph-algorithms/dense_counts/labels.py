"""Character-orbit and fixed-multiplicity checks, with no fast contraction."""
from itertools import product, combinations
from math import factorial, prod
from collections import Counter
from transfer import compositions

def orbits():
    # r^2=a^f, a^d=1, r conjugates a to its inverse.
    # (i,u) represents r^i a^u.  f=2,d=4 gives the quaternion group.
    tests=0
    for d,f,p,root in [(3,0,7,2),(4,2,17,4),(4,0,17,4)]:
        def mul(x,y):
            i,u=x; j,v=y
            return ((i+j)%2, ((-1)**j*u+v+f*i*j)%d)
        group=list(product(range(2),range(d)))
        def inv(x): return next(y for y in group if mul(x,y)==(0,0))
        assert all(mul(mul(x,y),z)==mul(x,mul(y,z)) for x,y,z in product(group,repeat=3))
        for marked in group:
            Z={(k,c):sum(pow(root,c*u,p)*int((k,u)==marked) for u in range(d))%p
               for k,c in group}
            for (i,u),(j,v) in product(group,repeat=2):
                k,b=mul((i,0),inv((j,0)))
                a=0
                for c in range(d):
                    psi=c*(-1)**j%d
                    lam=pow(root,-psi*b,p)*Z[k,psi]
                    a+=pow(root,c*(v-u),p)*lam
                val=a*pow(d,-1,p)%p
                assert val==int(mul((i,u),inv((j,v)))==marked)
                tests+=1
    print("Normal-subgroup transform entries (S3, Q8, D8):",tests)

def plex(n,k,p,root):
    """All admissible margin vectors at once using explicit small polynomials."""
    # Fourier rank-one terms of sum x_i y_j z_{i+j}.
    # Expose each site's exponential separately. Coefficients with an
    # individual degree above k can be discarded because all powers are >= 0.
    zero=(0,)*(3*n)
    poly={zero:1}
    for ell in range(1,k+1):
        for t in range(n):
            factor={}
            for r in range(k*n//ell+1):
                w=pow((-1)**(ell-1)*pow(n*ell,-1,p),r,p)*pow(factorial(r),-1,p)%p
                options=[c for c in compositions(r,n) if max(c)*ell<=k]
                for a,b,c in product(options,repeat=3):
                    e=a+b+c
                    mult=factorial(r)**3//prod(map(factorial,e))
                    char=pow(root,t*sum(i*(a[i]+b[i]-c[i]) for i in range(n)),p)
                    factor[tuple(ell*x for x in e)]=w*mult*char%p
            nxt=Counter()
            for a,x in poly.items():
                for b,y in factor.items():
                    if any(i+j>k for i,j in zip(a,b)): continue
                    nxt[tuple(i+j for i,j in zip(a,b))]+=x*y
            poly={a:x%p for a,x in nxt.items() if x%p}
    brute=Counter()
    for size in range(n*k+1):
        for cells in combinations(product(range(n),repeat=2),size):
            deg=[0]*(3*n)
            for i,j in cells:
                deg[i]+=1; deg[n+j]+=1; deg[2*n+(i+j)%n]+=1
            if max(deg)<=k: brute[tuple(deg)]+=1
    assert poly=={a:x%p for a,x in brute.items() if x%p}
    print("Cyclic table",n,"cap",k,"nonzero margins",len(brute),
          "plexes",brute[(k,)*(3*n)])
if __name__=="__main__":
    if not __debug__: raise SystemExit("Assertions must be enabled")
    orbits()
    for case in [(2,2,17,16),(3,2,31,5),(4,1,17,4)]:
        plex(*case)
