"""Enumerate binary CNF codes, bracket their radius, and compute width costs.
Pure Python 3.10+. No floating-point results are needed by the proofs.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import log2


def counts(limit):
    """a[s] counts codes with s symbols, including the ordinal zero."""
    a = [0] * (limit + 1)
    a[2] = 1
    h = [0] * (limit + 1)
    for s in range(2, limit + 1):
        if s > 2:
            total = sum(h[j] * a[s-j] for j in range(1, s-1))
            a[s], rem = divmod(total, s-2)
            assert rem == 0
        if not a[s]:
            continue
        # g is the logarithmic derivative (times z) of 1-2z+z^(s+1).
        g = [0] * (limit + 1)
        for j in range(1, limit + 1):
            g[j] = 2*g[j-1] - 2*(j == 1)
            if j >= s+1:
                g[j] += (s+1)*(j == s+1) - g[j-s-1]
                h[j] += a[s] * (g[j] + (1 << j))
    return a


def width(n, a):
    """Maximum number of top-level terms with budget n."""
    left, k = n-2, 0
    for s, number in enumerate(a):
        take = min(number, left//(s+1))
        k += take
        left -= take*(s+1)
        if take < number or left < s+2:
            return k
    raise ValueError('increase enumeration limit')


def envelope(N, a):
    """Maximize C(k)+k(N-C(k)-5) using its decreasing differences."""
    k, c = 0, 2
    for s, count in enumerate(a):
        d = s+1
        # Advance if N-5-c-k*d is strictly positive. Prefer the first tie.
        take = min(count, max(0, (N-5-c-k*d + 2*d-1)//(2*d)))
        c, k = c+d*take, k+take
        if take < count:
            return c+k*(N-c-5), k, c
    raise ValueError('increase enumeration limit')


def interval(x, a):
    """Rational enclosure of 1+ln G(x). Compute logs with bounded errors."""
    b = x/(1-2*x)
    t = b*x*x
    assert 0 < x <= F(42,100) and 0 < t < 1
    # ln(t) = -2 atanh((1-t)/(1+t)).
    w = (1-t)/(1+t)
    K = 36
    hi = 1 - 2*sum(w**j/j for j in range(1, 2*K, 2))
    lo = hi - 2*w**(2*K+1)/((2*K+1)*(1-w*w))
    # Truncate the logarithm at even order, then use the next odd order.
    # Round each contribution outwards on a rational grid.
    unit = 10**28
    for s, number in enumerate(a):
        if not number:
            continue
        u = b*x**s
        assert 0 < u < 1
        power, value, j = u*u, F(0), 2
        while True:
            value -= power/j
            power *= u
            if unit*number*power <= 1:
                break
            value += power/(j+1)
            power *= u
            j += 2
        floor = (unit*number*value)//1
        lo += F(floor, unit)
        hi += F(floor+2, unit)
    lo -= b*b*F(41,2000)*(5*x*x)**len(a)
    return lo, hi


def numerical(a):
    """Decimal approximations, independent of the rational sign test."""
    with localcontext() as ctx:
        ctx.prec = 65
        def evaluate(x):
            b = x/(1-2*x)
            t = b*x*x
            h = t.ln()+1
            dh = 3/x + 2/(1-2*x)
            for s, number in enumerate(a):
                if not number:
                    continue
                u = b*x**s
                if s <= 54:
                    correction = (1+u).ln() - u
                else:
                    correction = u*u*(-D(1)/2+u/3)
                h += number*correction
                dh -= number*u*u/(1+u)*((s+1)/x+2/(1-2*x))
            return h, dh
        x = D('0.414')
        for _ in range(8):
            f, df = evaluate(x)
            x -= f/df
        print('approximate rho = %.14f, kappa = %.14f' % (x, -log2(float(x))))
        return x


def certify(a):
    x = numerical(a)
    scale = 10**12
    v = int(x*scale)
    for index, n in enumerate((v, v+1)):
        left, right = interval(F(n, scale), a)
        assert (right < 0 if index == 0 else left > 0)
        print('rho test at %d / 10^12, sign %s, approx %.5g'
              % (n, '-' if index == 0 else '+', float(left)))


if __name__ == '__main__':
    a = counts(300)
    print('s = 2..21:', a[2:22])
    certify(a)
    print('N, width(N), product envelope, optimal k, right cost')
    for N in (79, 128, 256, 512, 1024, 4096, 10**4, 10**6, 10**9, 10**12):
        print(N, width(N, a), *envelope(N, a))
