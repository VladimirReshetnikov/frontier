"""Exact rational determinant, weighted-norm and price invariance checks."""
from fractions import Fraction as Q
from random import Random
rng=Random(934)
def tr(A): return list(map(list,zip(*A)))
def mm(A,B): return [[sum(a*b for a,b in zip(row,col)) for col in tr(B)] for row in A]
def diag(v): return [[x if i==j else Q(0) for j in range(len(v))] for i,x in enumerate(v)]
def invdet(A):
    n=len(A)
    X=[row.copy()+u for row,u in zip(A,diag([Q(1)]*n))]
    d=Q(1)
    for i in range(n):
        j=next(j for j in range(i,n) if X[j][i])
        if j!=i:
            X[i],X[j]=X[j],X[i]
            d=-d
        t=X[i][i]
        d*=t
        X[i]=[x/t for x in X[i]]
        for j in range(n):
            if j!=i:
                X[j]=[x-X[j][i]*y for x,y in zip(X[j],X[i])]
    return [row[n:] for row in X],d
def val(x,p):
    def v(a):
        assert a
        n=0
        while a%p==0: n+=1;a//=p
        return n
    return v(x.numerator)-v(x.denominator)
def lower(n):
    return [[Q(i==j) if i<=j else Q(rng.randint(-5,5),rng.randint(1,9))
             for j in range(n)] for i in range(n)]
def run():
    for _ in range(50):
        n=rng.randint(1,6)
        L=lower(n)
        Y=mm(lower(n),tr(lower(n)))
        D=mm(lower(n),tr(lower(n)))
        t=[Q(rng.randint(1,30),rng.randint(1,30)) for i in range(n)]
        H=mm(mm(L,diag(t)),tr(L))
        W=diag([Q(x.numerator*x.denominator) for x in t])
        C=mm(diag([Q(1,x.denominator) for x in t]),tr(L))
        inv,det=invdet(C)
        Z=mm(C,Y)
        T=mm(D,inv)
        assert mm(mm(tr(C),W),C)==H
        assert mm(tr(Y),mm(H,Y))==mm(tr(Z),mm(W,Z))
        assert mm(T,Z)==mm(D,Y)
        for p in (2,3,5,7,11):
            e=sum(val(Q(x.denominator),p) for x in t)
            assert val(det,p)==-e
            assert val(invdet(T)[1],p)==val(invdet(D)[1],p)+e
            assert val(invdet(W)[1],p)==val(invdet(H)[1],p)+2*e
    print("50 rational Gram congruences and 250 local fee identities verified.")
if __name__=="__main__": run()
