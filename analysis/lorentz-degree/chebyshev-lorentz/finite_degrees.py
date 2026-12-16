"""Cross-check exact degrees for small even n by independent coefficient expansion."""
from math import comb, isqrt


def polynomial_data(n):
    # V_j(x) = (n^2)^j T_j((1+n^-2)x). Coefficients are in ascending order.
    m, h = n*n, n*n+1
    prev, cur = [1], [0, h]
    for j in range(1, n):
        nxt = [0] + [2*h*c for c in cur]
        for i, coeff in enumerate(prev):
            nxt[i] -= m*m*coeff
        prev, cur = cur, nxt
    cur[0] += 2*m**n
    A = sum(cur)
    B = sum(i*c for i, c in enumerate(cur))
    C = sum(i*(i-1)*c for i, c in enumerate(cur))
    # Q=(1+z)^n P((1-z)/(1+z)), with a common positive integer multiplier.
    Q = [0]*(n+1)
    for i, c in enumerate(cur):
        if c:
            for a in range(i+1):
                prefactor = c * comb(i, a) * (-1)**a
                for b in range(n-i+1):
                    Q[a+b] += prefactor * comb(n-i, b)
    return A, B, C, Q


def check(n):
    A, B, C, Q = polynomial_data(n)
    linear = A + 4*B
    discriminant = linear**2 - 16*A*(B+C)
    if discriminant < 0:
        return None
    D = (linear+isqrt(discriminant)+2*A-1)//(2*A)
    if (2*A*D-linear)**2 < discriminant:
        D += 1
    # Exact positivity at D by multiplying (1+z)^(D-n) by Q.
    row = [1]
    for i in range(1, D-n+1):
        row.append(row[-1]*(D-n-i+1)//i)
    for k in range(D+1):
        assert sum(Q[j]*row[k-j] for j in
                   range(max(0,k-D+n), min(n,k)+1)) >= 0
    # Strict failure at D-1, or D-1 lies below the ordinary degree.
    assert D-1 < n or A*(D-1)**2-linear*(D-1)+4*(B+C) < 0
    return D


if __name__ == "__main__":
    print("n   exact Lorentz degree")
    for n in (4, 6, 8, 10, 12, 16, 24, 32, 48, 64):
        print(f"{n:2d}  {check(n):5d}")
