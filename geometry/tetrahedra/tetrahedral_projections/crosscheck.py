"""Second exact calculation. Uses SymPy and NumPy (Python integer dtype).
Starts from oriented triangles and interpolates on a different grid.
"""
from math import comb
import numpy as np
import sympy as s


def symbolic():
    u = s.symbols('u0:4')
    v = s.symbols('v0:4')
    H = s.symbols('H0:4')
    C = [s.Matrix([x,y,0]) for x,y in [(0,0),(1,0),(1,1),(0,1)]]
    Q = [C[i]+u[i]*(C[(i+1)%4]-C[i])+v[i]*(C[i-1]-C[i])+s.Matrix([0,0,H[i]])
         for i in range(4)]
    def det(a,b,c):
        return a.dot(b.cross(c))
    f = 0
    for i in range(4):
        j = (i+1)%4
        m = (C[i]+C[j])/2
        f += 2*(det(C[i],m,Q[i])+det(m,C[j],Q[j])+det(m,Q[j],Q[i]))
        f += det(Q[i-1],Q[i],Q[j])
    f = s.expand(f)
    A = [f.coeff(h) for h in H]
    r = [(1-u[i])*(1-v[i]) for i in range(4)]
    if s.expand(f-sum(h*a for h,a in zip(H,A))) != 0:
        raise ArithmeticError('height expansion')
    a,b = s.symbols('a0:4'),s.symbols('b0:4')
    sub = {u[i]:1-(a if i%2==0 else b)[i] for i in range(4)}
    sub.update({v[i]:1-(b if i%2==0 else a)[i] for i in range(4)})
    for i in range(4):
        h,d,l = i^1,i^2,i^3
        R = (a[h]*b[l]+a[h]*b[d]+a[d]*b[l]
             -(a[l]-a[d])*(b[h]-b[d])+(1-a[d])*(1-b[d]))
        if s.expand(A[i].subs(sub)-R) != 0:
            raise ArithmeticError('physical coordinates')
    print('Oriented determinants and scaling identity verified')
    return s.lambdify(u+v, (A,r), 'numpy')


def transform(n, nodes, intervals):
    # Invert evaluations on the stated grid and substitute each interval.
    def mat(x):
        return s.Matrix([[comb(n,i)*z**i*(1-z)**(n-i) for i in range(n+1)]
                         for z in x])
    inv = mat(nodes).inv()
    out = []
    for l,h in intervals:
        out.extend((inv*mat([l+(h-l)*z for z in nodes])*inv).tolist())
    den = s.ilcm(*(w.q for row in out for w in row))
    T = np.array([[int(x*den) for x in row] for row in out], dtype=object)
    return T,int(den)


def main():
    fun = symbolic()
    r = s.Rational
    T,dt = transform(6,[r(k,7) for k in range(1,8)],[(0,1)])
    S,ds = transform(2,[0,r(1,2),1],[(0,r(1,2)),(r(1,2),1)])
    p = np.indices((7,3,3,3,3,3),dtype=np.int64).astype(object)
    t = p[0]+1
    # At these nodes all deficits have denominator 28.
    expected_scale = 128849018880
    den = 28**8 * dt * ds**5
    total = 0
    for j in (4,1,6,3):
        row = []
        for k in range(6):
            arr = [t*w for w in p[1:]]
            arr.insert(k,2*t)
            arr.insert(j-1,0)
            arr.insert(0,0)
            # Use exact rationals in the determinant expressions at all nodes.
            a,d = fun(*(z*r(1,28) for z in arr))
            D = d[0]*d[1]*d[2]*d[3]
            N = sum((a[i]-3*d[i])*d[i-1]*d[i-2]*d[i-3] for i in range(4))
            V = (16*N*49/t**2-D)*28**8
            if not all(v.is_Integer for v in V.flat):
                raise ArithmeticError('nonintegral interpolation data')
            V = np.frompyfunc(int,1,1)(V)
            for M in [T,S,S,S,S,S]:
                V = np.tensordot(V,M,axes=(0,1))
            low,rem = divmod(V.min()*expected_scale,den)
            if rem or low<=0:
                raise ArithmeticError('coefficient test')
            row.append(low)
            total += V.size
        print(j,*row,flush=True)
    print(total,'coefficients checked')
    print('PASS')


if __name__=='__main__':
    main()
