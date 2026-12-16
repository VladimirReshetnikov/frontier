"""Independent checks and numerical examples for Boundary limits of basic hypergeometric series.

Python 3.10+, SymPy and mpmath. Run without -O. Exact tests use rational
arithmetic. Direct numerical sums are illustrations, not error certificates.
"""
import sympy as S
import mpmath as mp
from math import factorial as fac

n, x, y, z = S.symbols('n x y z')
Q = S.Rational


def exp_series(coeff):
    """Exponentiate a truncated series whose constant coefficient is zero."""
    out = [S.Integer(1)]
    for j in range(1, len(coeff)):
        out.append(S.expand(sum(i*coeff[i]*out[j-i] for i in range(1, j+1))/j))
    return out


def moment(poly, var, value):
    return S.expand(sum(c*value(k) for (k,), c in S.Poly(poly, var).terms()))


def bern(a, b, j):
    return sum(S.bernoulli(j+1, u)-S.bernoulli(j+1, v)
               for u, v in zip(a, b))/fac(j+1)


def singular(a, b, N, arg=x):
    d = sum(b)-sum(a)
    H = [0]
    L = y
    for j in range(1, N+1):
        H.append(bern(a, b, j)*(L-S.bernoulli(j, 0)/j))
        L = S.expand(-y*(1+y)*S.diff(L, y))
    return [moment(U, y, lambda k: (-1)**k*S.rf(arg, k)/S.rf(d, k))
            for U in exp_series(H)]


def local(a, b, arg, N):
    h = [0]
    for j in range(1, N+1):
        h.append(S.bernoulli(j, 0)/(j*fac(j)*(j+1))
                 * sum(S.bernoulli(j+1, n+u)-S.bernoulli(j+1, u)
                       -S.bernoulli(j+1, n+v)+S.bernoulli(j+1, v)
                       for u, v in zip(a, b)) - (arg*n if j == 1 else 0))
    return exp_series(h)


def regular_two(a, b, arg, N):
    """Regular coefficients divided by the leading moment, rank two."""
    assert len(a) == len(b) == 2
    A = S.prod(n+u for u in a)
    B = S.prod(n+v-1 for v in b)
    mu = [S.Integer(1)]
    for j in range(N):
        op = S.Poly(A*(n+1)**j-B*n**j, n)
        mu.append(S.cancel(-sum(op.nth(k)*mu[k] for k in range(j+1))/op.nth(j+1)))
    return [moment(f, n, lambda k: mu[k]) for f in local(a, b, arg, N)]


def pole_polys(a, b, N):
    """Independent reconstruction from Taylor series of finitely many pole ratios."""
    d = sum(b)-sum(a)
    R = [d]+[(-1)**(j+1)*bern(a, b, j) for j in range(1, N+1)]
    # k * U_k = sum_{l=1}^k R(l*t) * U_{k-l}
    U = [[S.Integer(1)]+[0]*N]
    for k in range(1, N+1):
        U.append([sum(R[i]*l**i*U[k-l][j-i] for l in range(1, k+1)
                      for i in range(j+1))/k for j in range(N+1)])
    return [[S.cancel(U[k][j]*fac(k)/S.rf(d, k)) for k in range(N+1)]
            for j in range(N+1)]


def recover_h(P, d, arg, order):
    """Recover h_j in ascending order, given the values of P_j at just arg."""
    def evaluate(poly):
        return moment(poly, y, lambda k: (-1)**k*S.rf(arg, k)/S.rf(d, k))
    L = y
    out = [-d]
    polys = [S.Integer(1)]
    for j in range(1, order+1):
        V = L-S.bernoulli(j, 0)/j
        mult = evaluate(V)
        if mult == 0:
            raise ValueError("exceptional direction")
        # Exponentiate the known part, temporarily setting h_j to zero.
        known = exp_series([0]+polys[1:]+[S.Integer(0)])[j]
        out.append(S.cancel((P[j]-evaluate(known))/mult))
        polys.append(S.expand(V*out[-1]))
        L = S.expand(-y*(1+y)*S.diff(L, y))
    return out


def exact():
    samples = [((Q(1,3), Q(2,3)), (Q(3,2), S.Integer(1))),
               ((Q(1,4), Q(1,3)), (Q(3,4), Q(4,3))),
               ((Q(-2,5), Q(1,2), Q(1,3)), (Q(7,6), Q(4,5), Q(3,2)))]
    N = 8
    for a, b in samples:
        d = sum(b)-sum(a)
        P = singular(a, b, N)
        R = local(a, b, x, N)
        W = pole_polys(a, b, N)
        for j in range(0, N+1):
            assert S.expand(P[j].subs(x, d-x)-(-1)**j*P[j]) == 0
            assert S.expand(R[j].subs(x, d-x)-(-1)**j*R[j]) == 0
            for m in range(N+1):
                assert S.expand(P[j].subs(x, -m)-sum(P[j-i].subs(x, 0)*W[i][m]
                                                      for i in range(j+1))) == 0
        # Recover the two polynomials from the first 2r signed power sums.
        r = len(a)
        arg = Q(11, 13)
        hs = recover_h([f.subs(x, arg) for f in P], d, arg, 2*r-1)
        assert hs == [bern(a, b, j) for j in range(2*r)]
        power = [0]
        for m in range(1, 2*r+1):
            value = hs[m-1]*fac(m)
            power.append(value-sum(S.binomial(m, k)*S.bernoulli(m-k, 0)*power[k]
                                   for k in range(1, m)))
        rat = exp_series([0]+[-power[i]/i for i in range(1, 2*r+1)])
        # Solve for the denominator by linear equations in degrees r+1,...,2r.
        M = S.Matrix([[rat[i-k] for k in range(1, r+1)] for i in range(r+1, 2*r+1)])
        den = [1]+list(M.inv()*S.Matrix([-rat[i] for i in range(r+1, 2*r+1)]))
        num = [sum(den[j]*rat[i-j] for j in range(i+1)) for i in range(r+1)]
        for coeff, params in [(num, a), (den, b)]:
            assert S.expand(sum(c*z**j for j,c in enumerate(coeff))
                            -S.prod(1-u*z for u in params)) == 0
    print('Exact reflection and pole interpolation passed through order 8 for 3 samples.')
    print('One-direction recovery passed through order 2r-1 in all 3 cases.')
    # Check the first delayed logarithm at d=0.
    a = (S.Integer(1), S.Integer(4), S.Integer(4))
    b = (S.Integer(2), S.Integer(2), S.Integer(5))
    assert bern(a,b,0) == bern(a,b,1) == 0 and bern(a,b,2) == -2
    print('Delayed logarithm example passed.')


def real(v):
    v = S.cancel(v)
    return mp.mpf(int(v.p))/int(v.q)


def unilateral(a, b, arg, t):
    # Direct consecutive-term recursion. The tail is cut off numerically.
    q = mp.exp(-t)
    f = mp.exp(-t*real(arg))
    top = [mp.exp(-t*real(w)) for w in a]
    bot = [mp.exp(-t*real(w)) for w in b]
    total = term = w = mp.mpf(1)
    for _ in range(int(mp.ceil(105/(t*real(arg))))):
        term *= f
        for h, k in zip(top, bot):
            term *= (1-h*w)/(1-k*w)
        total += term
        w *= q
    return total


def numerical():
    mp.mp.dps = 57
    a = (Q(1,3), Q(2,3))
    b = (Q(3,2), S.Integer(1))
    gamma = lambda u: mp.gamma(real(u))
    F = gamma(b[0])*gamma(Q(1,2))/gamma(b[0]-a[0])/gamma(b[0]-a[1])
    C = gamma(b[0])/gamma(a[0])/gamma(a[1])
    aa = (Q(1,4), Q(1,3))
    bb = (Q(3,4), Q(4,3))
    dd = sum(bb)-sum(aa)
    zz = (Q(1,2), Q(1,2))
    one = (S.Integer(1), S.Integer(1))
    D = (mp.fprod(gamma(v) for v in bb)*mp.fprod(gamma(1-u) for u in aa)
         *gamma(dd-1)/mp.fprod(gamma(v-u) for u in aa for v in bb))
    B = C*gamma(Q(-1,2))/gamma(Q(1,2))
    R = [real(v) for v in regular_two(a, b, S.Integer(1), 4)]
    P = [real(v) for v in singular(a, b, 4, S.Integer(1))]
    exact_V = regular_two(aa, bb, dd/2, 8)
    assert exact_V[::2] == [1, Q(1,432), -Q(5,746496), -Q(1663,22574039040),
                            -Q(27443,15603175784448)]
    V = [real(v) for v in exact_V]
    assert all(V[j] == 0 for j in [1,3,5,7])
    print('Columns: t, two-term ratio, fourth-order residual, bilateral eighth-order residual, balanced constant')
    for k in [3,4,5,6,7]:
        t = mp.mpf(2)**(-k)
        h = unilateral(a,b,S.Integer(1),t)
        h4 = sum(t**j*(F*R[j]+mp.sqrt(t)*B*P[j]) for j in range(4))
        v = (unilateral(aa,bb,dd/2,t)+unilateral(tuple(1-u for u in bb),
                tuple(1-u for u in aa),dd/2,t)-1)/D
        zval = mp.pi*unilateral(zz,one,Q(1,2),t)+mp.log(t)
        print(' '.join(mp.nstr(u,14) for u in (t,(h-F)/mp.sqrt(t),(h-h4)/t**4,
                  (v-sum(t**j*V[j] for j in range(8)))/t**8,zval)))
    print('Limits:', ' '.join(mp.nstr(u,14) for u in
          (B,F*R[4],V[8],6*mp.log(2)+mp.euler)))
    print('Exact bilateral normalized even coefficients:', exact_V[::2])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    exact()
    numerical()
