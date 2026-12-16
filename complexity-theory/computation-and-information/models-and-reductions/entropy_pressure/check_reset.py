#!/usr/bin/env python3
"""Small-instance checks of the positive four-letter reset construction.

Use Python 3.11 or later with the standard library. Matrix identities and
cylinder probabilities are checked exactly. The renewal root, finite power
sums and simulated entropy-rate oracle use Decimal arithmetic in nats.
"""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product


CLAUSES = ((1, -2, 3), (1, -2, -4), (1, -2, 5), (1, 3, -4))
N, M = 5, len(CLAUSES)
L = N + 1
HALF = (N + 1) * M + 1  # One rejecting sink, plus a chain per clause.
DIM = 2 * HALF
GAMMA = F(1, 2 * DIM)
T = F(1, 2)
U = T * GAMMA**L / M
RATE_BITS = 448
ALPHABET = "01+-"


def dec(x):
    return D(x.numerator) / D(x.denominator)


def violations(bits):
    if len(bits) != N:
        return 0
    return sum(not any(int(bits[abs(lit) - 1]) == (lit > 0) for lit in clause)
               for clause in CLAUSES)


def transition(state, bit):
    """Follow the clause chain while the clause is still false."""
    offset = (state // HALF) * HALF
    j, i = divmod(state - offset, N + 1)
    if j == M or i == N or (i + 1 if bit == "1" else -i - 1) in CLAUSES[j]:
        return offset + HALF - 1
    return state + 1


def build_model():
    states = range(DIM)
    starts = {j * (N + 1) for j in range(M)}
    h = [int(i % (N + 1) == N) for i in range(HALF)]
    c = h + [-v for v in h]
    base = (1 - GAMMA) / DIM
    r = [base + GAMMA * F(i in starts, M) for i in states]
    assert sum(r) == 1
    matrices = {}
    for letter in "01":
        matrices[letter] = [
            [(base + GAMMA * (transition(i, letter) == j)) / 4 for j in states]
            for i in states]
    for letter, sign in [("+", 1), ("-", -1)]:
        matrices[letter] = [
            [(1 + sign * T * c[i]) * r[j] / 4 for j in states] for i in states]
    for i in states:
        row = [a for matrix in matrices.values() for a in matrix[i]]
        assert sum(row) == 1
        assert min(row) >= F(1, 16 * DIM) and max(row) <= F(1, DIM)

    # Clear a common denominator once to speed up exact matrix multiplication.
    den = 16 * DIM**2 * M

    def scale(x):
        assert den % x.denominator == 0
        return int(x * den)

    integer = {a: [[scale(v) for v in row] for row in matrix]
               for a, matrix in matrices.items()}
    return [scale(x) for x in r], integer, c, den


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def expected(word):
    """Multiply completed gap probabilities and the unfinished tail."""
    prob = F(1, 4**len(word))
    start = 0
    for pos, letter in enumerate(word):
        if letter in "+-":
            sign = 1 if letter == "+" else -1
            prob *= 1 + sign * U * violations(word[start:pos])
            start = pos + 1
    return prob


def check_cylinders():
    r, matrices, c, den = build_model()
    columns = {a: list(zip(*matrix)) for a, matrix in matrices.items()}

    # Interpret the row as r A_word. Multiplying by 4^length gives r B_word.
    for length in range(N + 3):
        for bits in product("01", repeat=length):
            row = r
            for bit in bits:
                row = [dot(row, col) for col in columns[bit]]
            observed = F(4**length * dot(row, c), den**(length + 1))
            assert observed == GAMMA**(length + 1) * violations(bits) / M

    powers = [D(0)] * (L + 1)
    mass = [F(0)] * (L + 1)

    def visit(word, row, denominator):
        size = len(word)
        p = F(sum(row), denominator)
        assert p == expected(word), word
        mass[size] += p
        q = dec(p)
        powers[size] += q * q.sqrt()
        if size < L:
            for a in ALPHABET:
                visit(word + a, [dot(row, col) for col in columns[a]],
                      denominator * den)

    visit("", r, den)
    assert all(s == 1 for s in mass)
    # Check two consecutive nontrivial gaps and a trailing partial gap too.
    for word in ("01010+01010-10", "01010-01010-", "+01010+0-", "1-01010+"):
        row = r
        for a in word:
            row = [dot(row, col) for col in columns[a]]
        assert F(sum(row), den**(len(word) + 1)) == expected(word)
    print(f"Verified {DIM} states, {2**(N + 3) - 1} binary transfers, "
          f"{sum(4**j for j in range(1, L + 1))} nonempty cylinders and "
          "four longer words.")
    return powers


def renewal(powers):
    """Check the finite recurrence and solve the positive growth equation."""
    # At p=3/2, 4^p=8 and beta=2/8. The first term of Q_j is a bare bit tail.
    beta = D(1) / 4
    delta = D(0)
    for bits in product("01", repeat=N):
        x = dec(U * violations(bits))
        delta += (1 + x) * (1 + x).sqrt() + (1 - x) * (1 - x).sqrt() - 2
    bump = delta / 8**L
    for j in range(1, L + 1):
        predicted = beta**j + sum(beta**i * powers[j - i] for i in range(1, j + 1))
        if j == L:
            predicted += bump
        assert abs(predicted - powers[j]) < D("1e-215")

    def residual(lam):
        return beta / (lam - beta) + bump / lam**L - 1

    lo, hi = 2 * beta, D(1)
    assert residual(lo) > 0 > residual(hi)
    for _ in range(700):
        mid = (lo + hi) / 2
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    assert abs(residual(lo)) < D("1e-205")
    assert abs(residual(hi)) < D("1e-205")
    # Rate is -2 log(lambda). The numerical bracket gives one grid cell.
    q = int(-2 * lo.ln() * 2**RATE_BITS)
    assert q == int(-2 * hi.ln() * 2**RATE_BITS)
    print(f"Checked the renewal recurrence through length {L}. "
          f"Growth factor minus 1/2 = {lo - 2 * beta:.8E}")
    return q


def recover(rate_numerator):
    """Decode using the quantized rate and public parameters, without the CNF."""
    lam = (-D(rate_numerator) / 2**(RATE_BITS + 1)).exp()
    delta = (8 * lam)**L * (lam - D("0.5")) / (lam - D("0.25"))
    moments = [2**N]
    worst = D(0)
    coeff = F(2)
    for i in range(1, 2 * M + 1):
        coeff *= (F(3, 2) - i + 1) / i
        if i % 2 == 0:
            delta /= dec(U**2)
            estimate = delta / dec(coeff)
            v = round(estimate)
            worst = max(worst, abs(estimate - v))
            moments.append(v)
            delta -= dec(coeff) * v

    # Lagrange basis on the squared violation counts 0,1,4,...,M^2.
    support = [k * k for k in range(M + 1)]
    histogram = []
    for s in support:
        poly = [F(1)]
        for other in support:
            if s != other:
                poly = [(a - other * b) / (s - other)
                        for a, b in zip([F(0)] + poly, poly + [F(0)])]
        count = dot(poly, moments)
        assert count.denominator == 1 and count >= 0
        histogram.append(int(count))
    return histogram, worst


def main():
    truth = Counter(violations(w) for w in product("01", repeat=N))
    with localcontext() as ctx:
        ctx.prec = 240
        q = renewal(check_cylinders())
        worst = D(0)
        for endpoint in (q, q + 1):
            histogram, err = recover(endpoint)
            assert histogram == [truth[k] for k in range(M + 1)]
            worst = max(worst, err)
        print(f"Renyi order 3/2 recovered {histogram} at both {RATE_BITS}-bit "
              f"grid endpoints. Maximum rounding distance = {worst:.3E}")


if __name__ == "__main__":
    main()
