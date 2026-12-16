"""Exact rational certificate for the last negative point of the conductor-53 kernel.

Run with Python 3.  No external packages or floating-point operations are used.
"""
from fractions import Fraction as Q


def chi(n):
    value = pow(n, 26, 53)
    return -1 if value == 52 else value


def theta_bracket(y, last=24):
    value = sum(chi(n) * y ** (n*n - 1) for n in range(1, last + 1))
    tail = y ** ((last + 1)**2 - 1) / (1 - y ** (2*last + 3))
    return value - tail, value + tail


def theta_upper_on_interval(lo, hi, last=18):
    # Positive summands reach their maximum at hi, negative ones at lo.
    upper = sum(chi(n) * (hi if chi(n) > 0 else lo)**(n*n - 1)
                for n in range(1, last + 1))
    return upper + hi**((last + 1)**2 - 1) / (1 - hi**(2*last + 3))


def atan_bracket(x, count=48):
    assert 0 < x < 1 and count % 2 == 0
    lower = sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(count))
    return lower, lower + x**(2*count + 1) / (2*count + 1)


def neglog_bracket(y, count=24):
    z = (1 - y) / (1 + y)
    assert 0 < z < 1
    lower = 2 * sum(z**(2*k + 1) / (2*k + 1) for k in range(count))
    return lower, lower + 2*z**(2*count + 1) / ((2*count + 1) * (1 - z*z))


def exp_bracket(x, count=48):
    assert 0 < x <= 2 and count >= 2
    term = Q(1)
    value = term
    for k in range(1, count + 1):
        term *= x / k
        value += term
    following = term*x/(count + 1)
    return value, value + following / (1 - x/(count + 2))


def main():
    # For y <= b, the n=4 term of F'(y)/y^2 is absorbed by n=3.
    # Terms with n>=6 have ratio at most (48/35)b^13 in their absolute majorant.
    b = Q(9, 10)
    ratio = Q(48, 35) * b**13
    assert 15*b**7 < 8
    assert ratio < 1 and 35*b**32 / (1 - ratio) < 3
    print("F is strictly decreasing on (0, 9/10].")

    y_lower = Q('0.8991901370247797444178')
    y_upper = Q('0.8991901370247797444179')
    assert 0 < y_lower < y_upper < b
    assert theta_bracket(y_lower)[0] > 0 and theta_bracket(y_upper)[1] < 0
    print("0.8991901370247797444178 < y* < 0.8991901370247797444179")

    a_lo, a_hi = atan_bracket(Q(1, 5))
    b_lo, b_hi = atan_bracket(Q(1, 239))
    pi_lower, pi_upper = 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo

    # Cover the rest of the physical interval 0 < y <= exp(-pi/53).
    # exp(pi/53) > 1 + pi/53 > 1000/945 as pi > 3.14.
    assert 1 + pi_lower/53 > Q(1000, 945)
    top = max(theta_upper_on_interval(Q(i, 10000), Q(i + 1, 10000))
              for i in range(9000, 9450))
    assert top < -Q(1, 500)
    print("F < -1/500 on [0.9000, 0.9450] by 450 rational intervals.")
    print("The negative set on t >= 0 is exactly [0, T*).")

    t_lower = Q('0.291851451055200611434')
    t_upper = Q('0.291851451055200611436')
    # B(t)=pi*exp(2t)/53 is increasing; B(t*)=-log(y*).
    assert pi_upper * exp_bracket(2*t_lower)[1] / 53 < neglog_bracket(y_upper)[0]
    assert neglog_bracket(y_lower)[1] < pi_lower * exp_bracket(2*t_upper)[0] / 53
    print("0.291851451055200611434 < T* < 0.291851451055200611436")

    # A_0 is positive by comparing a positive subinterval with the whole
    # negative interval. Thus every A_j is positive by the one-crossing property.
    def theta_lower_on_interval(lo, hi, last=18):
        lower = sum(chi(n) * (lo if chi(n) > 0 else hi)**(n*n - 1)
                    for n in range(1, last + 1))
        return lower - hi**((last + 1)**2 - 1) / (1 - hi**(2*last + 3))

    bottom = min(theta_lower_on_interval(Q(i, 10000), Q(i + 1, 10000))
                 for i in range(8990, 9450))
    assert Q('0.8990') < y_lower and bottom > -Q(1, 8)
    assert t_upper < Q(3, 10) and exp_bracket(Q(3, 20))[1] < Q(6, 5)
    # On [0.7,1], 0.6 < y < 0.8 and F(y) > 1/4.
    assert pi_lower * exp_bracket(Q(7, 5))[0] / 53 > neglog_bracket(Q(4, 5))[1]
    assert pi_upper * exp_bracket(Q(2))[1] / 53 < neglog_bracket(Q(3, 5))[0]
    cap = Q(4, 5)
    assert 1 - cap**3 - cap**8 - cap**15/(1 - cap**9) > Q(1, 4)
    assert Q(3, 10)*Q(3, 5)*Q(1, 4) >= Q(3, 10)*Q(6, 5)*Q(1, 8)
    print("A_0 > 0 by comparing [0.7, 1] with [0, T*]; every A_j is positive.")

    slope_lower = Q('0.85660016113031128068')
    slope_upper = Q('0.85660016113031128070')
    assert slope_lower < 1 / (4*t_upper) <= 1 / (4*t_lower) < slope_upper
    print("0.85660016113031128068 < 1/(4 T*) < 0.85660016113031128070")


if __name__ == '__main__':
    main()
