"""Exact checks for CM periods and the field of gamma values.
Uses Python 3.10+ and SymPy. No numerical approximation to a period is used.
"""
import math
from functools import cache
from sympy import Matrix, ZZ, factorint, kronecker_symbol, primerange
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

def units(m):
    return [a for a in range(1,m) if math.gcd(a,m)==1]

def reps(m):
    return [a for a in units(m) if 2*a < m]

def lift(h,m,n):
    """Inflate compact coordinates (w,h_1,...,h_d) on units to level n."""
    assert n%m==0
    z=dict(zip(reps(m),list(h)[1:]))
    return Matrix([h[0]]+[z[b] if b in z else h[0]-z[m-b] for b in (i%m for i in reps(n))])

@cache
def data(m):
    """Column basis inside A_m, in integral coordinates (w,h_1,...,h_d)."""
    assert m>2 and m%4!=2
    u=reps(m)
    one=Matrix([2]+[1]*len(u))
    # m times each gamma vector. The fractional residue of f_a-a*f_1 is zero.
    def v(a):
        return Matrix([m]+[m-i*a%m for i in u])
    b=v(1)
    B=Matrix.hstack(one,b,*[(v(a)-a*b)/m for a in range(2,m)])
    assert all(z.is_Integer for z in B)
    H=hermite_normal_form(Matrix(B.tolist()))
    assert H.rows==H.cols==1+len(u)
    # Smith reduction is needed only for the displayed invariant factors.
    if m not in (3,4,12,15,20,23,24,29,31,35,37,39,41,43,47,55,60,84,95,105):
        return H, None
    S=smith_normal_form(H,domain=ZZ)
    inv=tuple(abs(int(x)) for x in S.diagonal() if abs(x)>1)
    assert math.prod(inv)==abs(H.det())
    return H,inv

def class_size(m):
    # For D=-m fundamental < -4, the class number formula.
    h=-sum(kronecker_symbol(-m,i)*i for i in range(1,m))/m
    assert h.is_Integer and h>0
    return int(h)

def quadratic(m):
    return Matrix([1]+[(1+kronecker_symbol(-m,i))//2 for i in reps(m)])

def degree(m,col):
    return math.lcm(*(int(c.q) for c in data(m)[0].inv()*col))

def prime_test(p):
    assert p%4==3 and p>3
    r=reps(p)
    h=class_size(p)
    c=[int(kronecker_symbol(-p,a)) for a in r]
    assert (h-sum(c))%2==0
    b=(h-sum(c))//2
    for u in units(p):
        assert 2*(p*b+sum(t*(p-a*u%p) for a,t in zip(r,c))) == p*h*(1+kronecker_symbol(-p,u))
    assert degree(p,quadratic(p))==h
    return b,c

def check_inclusion(m,n):
    # The image is primitive iff the Smith invariants of the inclusion are all 1.
    M=data(m)[0]
    N=data(n)[0]
    J=N.inv()*Matrix.hstack(*(lift(v,m,n) for v in M.columnspace()))
    assert all(x.is_Integer for x in J)
    assert hermite_normal_form(Matrix(J.T.tolist())) == Matrix.eye(J.cols)

def centered_content(m):
    """Compute 2m V_m separately from S_m, using one coordinate per sign pair."""
    u=reps(m)
    A=Matrix([[m-2*(a*i%m) for a in range(1,m)] for i in u])
    H=hermite_normal_form(A)
    h=class_size(m)
    t=len(factorint(m))
    y=Matrix([2*m*h*kronecker_symbol(-m,i)/2**t for i in u])
    v=H.inv()*y
    assert all(x.is_Integer for x in v)
    c=math.gcd(*(int(x) for x in v))
    assert c in (1,2)
    assert h//math.gcd(h,2**(t-1)*c)==degree(m,quadratic(m))
    return c

def boundary_test():
    """Check the two inequalities and the partial-suspension counts on small types."""
    cases=0
    for w in range(8):
        for a in range(w+1):
            for b in range(w+1):
                h=(a,b,w-b,w-a)
                for d in range(9):
                    l=min(h)
                    s=min(l,d)
                    N=(d+s)+(l-s)+(w-2*l)
                    r=d-s
                    e=[x+d for x in h]
                    assert N==max(e) and r==max(0,max(e)-w)
                    cases+=1
    print(f"matched degree and boundary bounds on {cases} examples")

def common_multiples_test():
    """Check all choices at n=5,25 and a growing subfamily at n=125."""
    for m in [5,25,125]:
        r=reps(m)
        x=[int(i%5 in [1,2]) for i in r]
        y=[int(i%5 in [1,3]) for i in r]
        same=[j for j in range(len(r)) if x[j]==y[j]]
        assert len(same)==m//5
        masks=range(2**len(same)) if m<125 else [0]+[2**k for k in range(len(same))]
        seen=set()
        for mask in masks:
            H=[1 for _ in r]
            for k,j in enumerate(same):
                if (mask>>k)&1:
                    H[j]=2*x[j]
            assert all(t-a in (0,1) and t-b in (0,1) for t,a,b in zip(H,x,y))
            seen.add(tuple(H))
        assert len(seen)==len(masks)
        print(f"level {m}: checked {len(seen)} distinct quadratic common multiples")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(" m  invariant factors of A_m/S_m       index  index / Sinnott factor")
    for m in [3,4,12,15,20,23,24,29,31,35,37,39,41,43,47,55,60,84,95,105]:
        H,inv=data(m)
        t=len(factorint(m))
        a=0 if t==1 else 2**(t-2)-1
        I=math.prod(inv)
        assert I%(2**a)==0
        print(f"{m:3d}  {str(inv):32s} {I:7d}  {I//2**a}")
    print("\n D     h(D)  degree   centered content")
    for m in [7,8,11,15,20,23,24,31,39,47,55,59,71,79,87,95]:
        print(f"{-m:4}    {class_size(m):3}   {degree(m,quadratic(m)):3}        {centered_content(m):3}")
    assert all((u%15+(2*u)%15<15)==bool(kronecker_symbol(-15,u)==1) for u in units(15))
    for p in primerange(7,104):
        if p%4==3:
            b,c=prime_test(p)
            if p==23:
                print(f"\np=23: pi exponent {b}, gamma exponents {c}")
                assert b==0 and c==[1,1,1,1,-1,1,-1,1,1,-1,-1]
    for m,n in [(3,9),(4,8),(12,24),(12,36),(15,45),(15,75),(20,40),(23,92),(39,117),(35,105),(4,60),(21,84)]:
        check_inclusion(m,n)
        print(f"primitive inclusion {m} -> {n}")
    common_multiples_test()
    boundary_test()
    print("All exact checks passed.")
