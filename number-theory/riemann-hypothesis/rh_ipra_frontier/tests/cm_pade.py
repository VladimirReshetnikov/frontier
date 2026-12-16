"""Recover three normalized CM x-maps and verify their pullback identities.
Exact arithmetic in Q(sqrt(7),i), no floating-point or sampled points.
Run with Python 3 and SymPy 1.14.
"""
import sympy as s
from sympy.polys.rings import ring
K = s.QQ.algebraic_field(s.sqrt(7), s.I)
R,x = ring("x", K)
def field(a):
    return K.from_sympy(s.sympify(a))
one = K.one
zero = K.zero
A = field(3*s.sqrt(7)/4)
tau = field(s.I*s.sqrt(7))
W = x**3+x**2*A+x
def show(a):
    return str(s.expand(K.to_sympy(a)))
def solve(rows):
    for i in range(len(rows)):
        j = next(j for j in range(i,len(rows)) if rows[j][i])
        rows[i],rows[j] = rows[j],rows[i]
        rows[i] = [a/rows[i][i] for a in rows[i]]
        for j in range(len(rows)):
            if i != j:
                rows[j] = [a-rows[j][i]*b for a,b in zip(rows[j],rows[i])]
    return [r[-1] for r in rows]
def recover(alpha,n):
    k = (n-1)//2
    t = alpha**2
    r = [zero,t]
    for j in range(2,2*k+2):
        rhs = t*(2*A*r[-1]+3*sum((r[i]*r[j-1-i] for i in range(j)),zero))
        r.append((rhs-2*A*(j-1)**2*r[-1]-(j-2)*(2*j-3)*r[-2])/field(j*(2*j-1)))
    h = [one]
    for j in range(1,2*k+1):
        h.append((r[j+1]/t-sum((h[i]*h[j-i] for i in range(1,j)),zero))/field(2))
    p = [one]+solve([[h[j-i] for i in range(1,k+1)]+[-h[j]] for j in range(k+1,2*k+1)])
    u = [sum((h[j-i]*p[i] for i in range(j+1)),zero) for j in range(k+1)]
    P = sum((x**i*c for i,c in enumerate(p)), R.zero)
    N = sum((x**i*c for i,c in enumerate(u)), R.zero)
    V = x*N**2*t
    J = V.diff(x)*P-2*V*P.diff(x)
    assert W*J**2 == (V**3+V**2*P**2*A+V*P**4)*t
    L = 4*W*(P.diff(x).diff(x)*P-P.diff(x)**2)+2*W.diff(x)*P.diff(x)*P
    assert L == (n*x+R.ground_new(2*p[1]))*P**2-V*t
    assert V.degree() == n and V.gcd(P).degree()==0
    print("alpha =",show(alpha), "n =", n)
    print("P",list(map(show,p)))
    print("N",list(map(show,u)))
    return 2*p[1],P,V,J/alpha
if __name__=="__main__":
    c,P,V,J = recover(tau,7)
    beta = c/(7-tau**2)
    print("beta =",show(beta))
    for alpha,n in [(field(3),9),(2+tau,11)]:
        c,P1,V1,J1 = recover(alpha,n)
        assert c==(n-alpha**2)*beta
    print("Both cleared identities and common beta verified.")

    # Divisibility in Z_(p)[sqrt(7),i] in the basis 1,sqrt(7),i,i sqrt(7).
    # At 7 divide by tau, not 7. A stronger check than mere vanishing
    # at a chosen prime in the split algebra at 3.
    def integral(a,p):
        expr=s.expand(K.to_sympy(a))
        for term in s.Add.make_args(expr):
            assert term.as_coeff_Mul()[0].q % p != 0, (expr,p)
    for pi,n,p,b in [(tau,7,7,field(s.I)),(field(3),9,3,-one)]:
        _,P,V,J=recover(pi,n)
        for poly in (P-R.one,V-x**n*(b*b),J-W**((n-1)//2)*b):
            for a in poly.values():
                integral(a/pi,p)
        integral(p*beta,p)
        print("Frobenius residue checked at",p,"with b =",show(b))
