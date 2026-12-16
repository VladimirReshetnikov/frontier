#!/usr/bin/env python3
"""Exact checks for 'Fibres of the Touchard polynomials'. Python 3.9+, no packages."""
from math import comb, factorial
from collections import Counter
from functools import lru_cache

def require(ok, note):
    if not ok:
        raise ArithmeticError(note)

def v(x):
    return (abs(x) & -abs(x)).bit_length() - 1 if x else 10**9

def moments(a,r,N,m):
    """First N+1 row sums via the shifted Stirling recurrence, modulo m."""
    t=[1]+[0]*N
    b=[1]
    for n in range(1,N+1):
        for j in range(n,0,-1):
            t[j]=((r+j)*t[j]+a*t[j-1])%m
        t[0]=r*t[0]%m
        b.append(sum(t[:n+1])%m)
    return b

def column(a,r,N,m):
    """Independent recurrence from the exponential generating function."""
    b=[1]
    for n in range(N):
        b.append((r*b[-1]+a*sum(comb(n,j)*x for j,x in enumerate(b)))%m)
    return b

def diff(b,i,h,j):
    return sum((-1)**(j-u)*comb(j,u)*b[i+h*u] for u in range(j+1))

def newton_data(b,i):
    w=[v(diff(b,i,12,j))-v(factorial(j)) for j in range(1,5)]
    s=min(w)
    d=max(j for j in range(1,5) if w[j-1]==s)
    return b[i]%8,s,d

def check_grid():
    # Entries record residue mod 8, minimum valuation, last minimizing degree.
    table=['231 431 442 241','442 241 631 031','631 031 042 652','042 651 231 431',
           '231 431 442 241','442 241 631 031','631 031 042 652','042 664 231 431']
    strips=['3323223233242432','2233332322333323','3353223333532233','2232335424323353',
            '3324243233232232','2233332322333323','3323423333234233','4432332342323324']
    totals=Counter()
    for a in range(1,32,2):
        for r in range(32):
            b=moments(a,r,59,1024)
            p=[newton_data(b,i) for i in range(12)]
            require(all(2<=s<=6 and ((s==2 and d==1) == (y%2==1)) for y,s,d in p),(a,r,p))
            odd=[sum(d for y,s,d in p if y%4==k) for k in (1,3)]
            even=max(sum(d for y,s,d in p if y==k) for k in (0,2,4,6))
            require(max(odd)<=6 and even==int(strips[(a%16)//2][r%16]),(a,r,odd,even))
            totals[max(odd),even]+=1
            if r==0:
                require(odd==[4,4] and all(p[i][1:] == (2,1) for i in range(12) if i%3!=2),a)
                line=' '.join(''.join(map(str,p[i])) for i in range(2,12,3))
                require(line==table[(a%16)//2],(a,line))
            if a<4 and r<4:
                w=3 if r<2 else 4
                sizes=[len(set(tuple(t%4 for t in b[i:i+h]) for i in range(12))) for h in (2,3,4)]
                require(sizes==([10,12,12] if w==3 else [8,10,12]),(a,r,sizes))
    print("512 parameter pairs checked. (odd capacity, even capacity) counts",sorted(totals.items()))

B=[(2,12,3,2),(5,12,3,4),(11,12,4,10),(8,24,5,12),(20,24,5,12)]
C=[(2,24,5,0),(14,24,5,0),(8,12,3,2),(11,12,3,4),(5,24,7,126),
   (17,48,10,254),(89,96,13,7934),(41,192,15,24318),(137,192,15,24318)]
M=[(2,12,3,6),(17,24,7,110),(53,192,16,12782),(149,384,18,78318),(341,384,18,78318)]

def balls(a,r,rows):
    b=moments(a,r,max(i+2*h for i,h,_,_ in rows),1<<24)
    v2s={1:[6,5,7,7,7],-1:[7,7,7,5,9,12,16,17,17],21:[7,9,20,20,20]}
    for (i,h,s,y),nu in zip(rows,v2s[a]):
        require(v(diff(b,i,h,2))==nu,'exact second valuation')
        require(b[i]%(1<<s)==y and v(diff(b,i,h,1))==s and v(diff(b,i,h,2))>=s+2,(i,h))
        require(3*v(h)-1>s and 4*v(h)-3>s,(s,h))
    if r:
        require(all(78318%(1<<s)==y for _,_,s,y in rows),'five discs')
        return
    odd=[(i,12,2,b[i]%4) for i in range(12) if i%3!=2]
    rows=rows+odd
    require(all(sum(n%h==i for i,h,s,y in rows)==1 for n in range(192)),'coverage')
    k=max(s for _,_,s,_ in rows)
    fib=[0]*(1<<k)
    hist=[0]*(1<<k)
    for i,h,s,y in rows:
        for j in range(y,1<<k,1<<s):
            fib[j]+=1
            hist[j]+=(3<<s)//h
    require(sum(hist)==3<<k and max(fib)==4 and max(hist)==(10 if a==1 else 1296),'histogram')
    require(any(hist[i]!=hist[i+(1<<(k-1))] for i in range(1<<(k-1))),'depth')
    # Generate one complete period independently by the Charlier matrix.
    m=1<<k
    rank=1
    while v(factorial(rank))<k: rank+=1
    w=[1]+[0]*(rank-1)
    empirical=[0]*m
    for n in range(3*m):
        empirical[w[0]]+=1
        w=[((w[j-1] if j else 0)+(j+a)*w[j]+(a*(j+1)*w[j+1] if j+1<rank else 0))%m
           for j in range(rank)]
    require(empirical==hist,'all residues in full period')
    print('Full period checked at weight',a,'with',3*m,'terms.')
    print("Weight",a,"at depth",k,"histogram of multiplicities",sorted(Counter(hist).items()))

def coeffs(b,i,h,K,J=None):
    """Power coefficients modulo 2^K. Input precision K+v_2(J!)."""
    if J is None: J=(K-1)//(v(h)-1)
    require((J+1)*(v(h)-1)+1>=K,'tail')
    # For any j>J, v_2(d_j/j!) >= (v_2(h)-1)j + s_2(j).
    c=[0]*(J+1)
    w=[1]
    m=1<<K
    z=b[i:i+h*J+1:h]
    require(len(z)==J+1,'data length')
    for j in range(J+1):
        f=factorial(j)
        g=f&-f
        require(z[0]%g==0,'nonintegral Newton coefficient')
        q=(z[0]//g)*pow(f//g,-1,m)%m
        for u,x in enumerate(w): c[u]=(c[u]+q*x)%m
        z=[y-x for x,y in zip(z,z[1:])]
        w=[x-j*y for x,y in zip([0]+w,w+[0])]
    return c

def horner(c,t,m):
    val=der=0
    for x in reversed(c):
        der=(der*t+val)%m
        val=(val*t+x)%m
    return val,der

def check_roots():
    for i,a,s,want in [(2,-1,4,[0,1,1,4]),(5,5,3,[2,3,2,0]),
                       (8,13,4,[7,0,3,4]),(11,3,3,[7,3,6,0])]:
        b=moments(a,0,100,1<<20)
        c=coeffs(b,i,12,7)
        d=coeffs(b,i+1,12,7)
        require([x%(8<<s) for x in c]==[x<<s for x in want]+[0]*3,('base',i))
        require([(y*pow(a,-1,8)-x)%8 for x,y in zip(c,d)]==[7,4,0,0,0,0,0],('partial',i))
    print("Four root expansions and weight derivatives checked.")

def critical(bits=24):
    # Solve H=0, H_t/2=0. Modulo 2, H=1+u+t^2 and H_t/2=t.
    J=bits+4
    work=bits+5+v(factorial(J))
    # Stirling row sums evaluated for each new u, with reusable coefficients.
    rows=[]; q=[1]
    for n in range(9+12*J):
        if n%12==8: rows.append(q)
        q=[0]+[(j*q[j]+q[j-1])%(1<<work) for j in range(1,len(q))]+[1]
    @lru_cache(None)
    def at(u):
        b=[horner(z,13+16*u,1<<work)[0] for z in rows]
        tmp=[0]*(12*J+1)
        tmp[::12]=b
        return coeffs(tmp,0,12,bits+5,J)
    t=0; u=0
    for k in range(bits):
        sols=[]
        for x in (u,u+(1<<k)):
            for y in (t,t+(1<<k)):
                val,der=horner(at(x),y,1<<(bits+5))
                if val%(16<<(k+1))==der%(32<<(k+1))==0: sols.append((x,y))
        require(len(sols)==1,('critical',k))
        u,t=sols[0]
    require(t==12241422 and 13+16*u==235009853,'reported critical point')
    require(((573-13-16*u)//256)*3%8==1 and (573-13-16*u)%256==0,'example')
    print("Critical point t mod 2^%d = %d, weight mod 2^%d = %d"%(bits,t,bits+4,13+16*u))

def inverse_bits(bits=128):
    # All four unresolved inverse images use the same table of moments.
    K=bits+5
    J=K-1
    b=moments(-1,0,12*J+30,1<<(K+v(factorial(J))))
    for y,i,h,s in [(0,14,24,5),(1,10,12,2),(-9,1,12,2),(-9,9,12,2)]:
        c=coeffs(b,i,h,K)
        t=0
        for k in range(bits):
            err=horner(c,t,1<<K)[0]-y
            require(err%(1<<(k+s))==0,'lifting')
            t+=((err>>(k+s))&1)<<k
        require((horner(c,t,1<<K)[0]-y)%(1<<(bits+s))==0,'endpoint')
        print("target %3d, n=%d+%dt, t mod 2^%d = %0*x"%(y,i,h,bits,bits//4,t))
        require(i+h*t>1<<126,'bound')


def modular_crosscheck():
    """Verify large-index certificates with a monic Charlier recurrence."""
    def compute(n,K):
        m=1<<K
        d=1
        while v(factorial(d))<K: d+=1
        # C_d(X;-1) = sum binom(d,j) X falling j.
        f=[0]*(d+1); w=[1]
        for j in range(d+1):
            for k,y in enumerate(w): f[k]=(f[k]+comb(d,j)*y)%m
            w=[(x-j*y)%m for x,y in zip([0]+w,w+[0])]
        require(f[-1]==1,'monicity')
        z=[1]+[0]*(d-1)
        for digit in bin(n)[2:]:
            # Square by packing coefficients into nonoverlapping byte fields.
            L=(2*K+d.bit_length()+7)//8
            pack=int.from_bytes(b''.join(x.to_bytes(L,'little') for x in z),'little')
            w=(pack**2).to_bytes(2*d*L,'little')
            q=[int.from_bytes(w[j:j+L],'little')%m for j in range(0,len(w),L)]
            if digit=='1': q=[0]+q[:-1]
            for j in range(len(q)-1,d-1,-1):
                t=q[j]%m
                if t:
                    for k,x in enumerate(f[:-1]): q[j-d+k]-=t*x
            z=[x%m for x in q[:d]]
        return sum(x*y for x,y in zip(z,column(-1,0,d-1,m)))%m
    for y,i,h,s,t in [(0,14,24,5,0x7e169ecdf9cca5fde631746c5f7ddf4d),
                       (1,10,12,2,0x05f76588ecd34bb8445836e3ade0322b),
                       (-9,1,12,2,0x40f49549a20d6dcbaa79e080a778ed56),
                       (-9,9,12,2,0x4bf9b78d46ba942438bf4e646e5e2fb7)]:
        require((compute(i+h*t,128+s)-y)%(1<<(128+s))==0,'independent certificate')
    print('All four 128-bit lifts checked by Charlier polynomial reduction.')

def small_prime_checks():
    # For p=3 the order at weight -1 is 26. For p=5 use a quotient of small rank.
    for p,a,r,d in [(3,1,0,13),(3,-1,2,26),(5,1,0,781)]:
        # Work modulo p^4, reducing by the Charlier recurrence through its tridiagonal matrix.
        rank=1
        while vprime_factorial(rank,p)<4: rank+=1
        b=[]; w=[1]+[0]*(rank-1); m=p**4
        for _ in range(d*p*p+d+5*p):
            b.append(w[0])
            w=[((w[j-1] if j else 0)+(j+r+a)*w[j]+(a*(j+1)*w[j+1] if j+1<rank else 0))%m for j in range(rank)]
        require(b[:41]==column(a,r,40,m),'prime check recurrence')
        D=[]
        for n in range(d+4*p):
            u=b[n+p*d]-b[n]; z=b[n+p*p*d]-b[n]
            require(u%p**2==z%p**3==0 and (u//p**2-z//p**3)%p==0,'stability')
            D.append((u//p**2)%p)
        for n in range(2,3*p):
            require((D[n+p]-D[n+1]-a*D[n]-a*d*b[n-1])%p==0,'first defect')
            require((D[n+d]-D[n]+a*d*d*b[n-2])%p==0,'second defect')
            if p>=5:
                require(((D[n]-(b[n+d]-b[n])//p)*2-a*d*d*b[n-2])%p==0,'transition')
        if p==5:
            counts=Counter(1 if b[(i-2)%d]%p else (2 if (b[i+d]-b[i])%(p*p) else 3)
                           for i in range(d))
            require(counts=={1:625,2:125,3:31},'projective counts')
            power=[1]+[0]*(p-1)
            for i in range(1,d+1):
                power=[power[-1]]+[(power[j-1]+(power[-1] if j==1 else 0))%p for j in range(1,p)]
                require((power==[1,0,0,0,0])==(i==d),'base order')
    for p in (5,7):
        for a in range(1,p):
            for b in range(p):
                hweight=b-(p+1)//2
                require(any(((h+1)*(hweight*(a**h-(a+1)**h)+b**h)-1)%p
                            for h in range(2,p-1)),'quadrature relation')
    print('Small quadrature checks and 781 progressions at p=5 verified.')
    print('Sample odd-prime identities checked.')

def vprime_factorial(n,p):
    out=0
    while n:
        n//=p
        out+=n
    return out

if __name__=='__main__':
    for a,r in [(-1,0),(3,-2),(0,3),(21,10)]:
        require(moments(a,r,80,1<<22)==column(a,r,80,1<<22),'EGF check')
    check_grid()
    balls(1,0,B); balls(-1,0,C); balls(21,10,M)
    check_roots()
    critical()
    inverse_bits()
    modular_crosscheck()
    small_prime_checks()
    print("All exact finite checks passed.")
