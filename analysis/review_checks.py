"""Exact checks for shifted Toeplitz minors and auxiliary coefficient identities."""
from fractions import Fraction as Q
from math import comb, factorial, prod


def det(rows):
    rows = [list(row) for row in rows]
    ans = Q(1)
    for j in range(len(rows)):
        i = next((i for i in range(j,len(rows)) if rows[i][j]), None)
        if i is None:
            return Q(0)
        if i!=j:
            rows[i], rows[j] = rows[j], rows[i]
            ans = -ans
        pivot = rows[j][j]
        ans *= pivot
        for i in range(j+1,len(rows)):
            ratio = rows[i][j]/pivot
            rows[i] = [x-ratio*y for x,y in zip(rows[i], rows[j])]
    return ans


def shifted(q,a,r):
    c = [Q(1)]
    for j in range(r):
        c.append(c[-1]*(1-a*q**j)/(1-q**(j+1)))
    m = [[c[i-j+1] if i-j+1>=0 else Q(0) for j in range(r)] for i in range(r)]
    d = det(m)
    assert d==prod((q**j-a)/(1-q**(j+1)) for j in range(r))
    return d


def toeplitz():
    count = 0
    for q in [Q(1,2),Q(2,3),Q(3,5)]:
        for m in range(9):
            a = (q**m+q**(m+1))/2
            for r in range(1,m+3):
                count += 2
                assert (shifted(q,a,r)<0)==(r==m+2)
                assert (shifted(q,q**m,r)==0)==(r>m)
        assert shifted(q,Q(2),1)<0 and shifted(q,Q(-1),7)>0
        count += 2
    print(f"{count} shifted determinants checked, including A=1.")


def resonance():
    for k in range(1,41):
        n=2*k+1
        a=[Q((-1)**j*comb(n,k-j),2**(n-1)) for j in range(k+1)]
        l=[2*j+1 for j in range(k+1)]
        for j in range(k+1):
            num = (-1)**k*factorial(n)
            den = l[j]*prod(l[j]**2-u**2 for u in l if u!=l[j])
            assert a[j]==Q(num,den)
        moment=lambda i: sum(x*y**i for x,y in zip(a,l))
        ratio=(moment(2)-moment(3))/moment(0)
        assert ratio==(9 if n==3 else -Q(n,n-2))
    print("The sine and interpolation formulas agree at m=1 for K=1 through 40.")


if __name__=="__main__":
    toeplitz()
    resonance()
