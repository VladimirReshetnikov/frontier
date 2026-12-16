"""Plot data and checks for the zeros. Standard library, Python 3.10+.
The points are produced by bisection, not formal interval certification.
"""
from math import exp, expm1, log, pi, atan2, fsum, ceil, gamma


def weights(t, d):
    # a=1, b=1+d. A common normalization cancels.
    w = 1.0
    data = [w]
    q = exp(-t)
    for n in range(1, ceil(38/t)+1):
        w *= q*expm1(-(d+n-1)*t)/expm1(-n*t)
        data.append(w)
    return data


def zero(t, m, weights):
    def value(h):
        return fsum(w/(-expm1((m-i+h)*t)) for i, w in enumerate(weights))
    a, b = 0., 1.
    for _ in range(46):
        h = (a+b)/2
        if value(h) > 0:
            b = h
        else:
            a = h
    assert 0 < a < b < 1 and value(a) < 0 and value(b) > 0
    return (a+b)/2


def phase(u):
    return atan2(pi, -log(expm1(u)))/pi if u > 0 else 0.


def points():
    curve = [0, 1.e-8, 1.e-6, 1.e-5, 1.e-4, .0005, .001, .002, .005]
    curve += [i/100 for i in range(1, 401)]
    print('Limit', ' '.join(f'({x:.7f},{phase(x):.7f})' for x in curve))
    for label, N in [('First', 4), ('Second', 32)]:
        w = weights(1/N, 1)
        rows = [(i/N, zero(1/N, i, w)) for i in range(0, 4*N+1, max(1, N//12))]
        print(label, ' '.join(f'({x:.7f},{y:.7f})' for x, y in rows))


def main():
    print('Bulk, a=1, b=2. Entries are offsets for m*t = 0.25, 1, 2, 3.')
    for N in (4, 16, 64, 256, 1024):
        w = weights(1/N, 1)
        print(N, *(f'{zero(1/N, int(N*x), w):.10f}' for x in (.25, 1, 2, 3)))
    print('Limit', *(f'{phase(x):.10f}' for x in (.25, 1, 2, 3)))
    print('Edge at m=0. Columns show theta for d=1/2, L*theta for d=1, theta/sqrt(t) for d=3/2.')
    # M=sum_n (1)_n/(1+d)_n=d/(d-1) and C=Gamma(1+d).
    for N in (16, 64, 256, 1024):
        vals = [zero(1/N, 0, weights(1/N,d)) for d in (0.5, 1, 1.5)]
        print(N, vals[0], vals[1]*log(N), vals[2]*N**.5)
    print('Limit', 0.5, 1, gamma(2.5)/3)
    print('Far end, N=m+1, s=t*N. Each b_i=a_i+1.')
    print('s, theta (a=.5), s*eta (a=1 twice), exp(s/2)*eta (a=1.5),')
    print('s*eta (a=1 and 1+1/s). Here eta=1-theta.')
    for s in (6, 10, 14, 18, 22, 26):
        t = 1/(s*2)
        N = 2*s*s
        # Geometric weights and their convolutions, up to common factors.
        vals = []
        for case in range(4):
            def mass(j):
                if case == 0:
                    return exp(-j*t/2)
                if case == 1:
                    return (j+1)*exp(-j*t)
                if case == 2:
                    return exp(-1.5*j*t)
                return exp(-j*t)*(-expm1(-(j+1)/N))
            w = [mass(j) for j in range(N+ceil(80/t))]
            vals.append(zero(t, N-1, w))
        row = vals[0], s*(1-vals[1]), exp(s/2)*(1-vals[2]), s*(1-vals[3])
        print(s, *(f'{v:.9f}' for v in row))
    print('Limit', 0.5, 2, 0.5, exp(1)-1)


if __name__ == '__main__':
    import sys
    if '--points' in sys.argv:
        points()
    else:
        main()
