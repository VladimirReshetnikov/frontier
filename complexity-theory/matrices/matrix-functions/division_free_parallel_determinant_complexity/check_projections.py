"""Finite checks of the cyclotomic, Toeplitz and alternating identities."""
from random import Random


def product(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def reduce_cyclic(a, p, length):
    # x**(p*length) = 1 and 1 + x**length + ... + x**((p-1)*length) = 0.
    c = [0] * (p * length)
    for i, x in enumerate(a):
        c[i % len(c)] += x
    return [c[i] - c[(p-1)*length+i % length] for i in range((p-1)*length)]


def transform(blocks, p, side, stride, direction):
    size = len(blocks)
    result = []
    for i in range(size):
        row = [0] * (p*side)
        for j, block in enumerate(blocks):
            for k, x in enumerate(block):
                row[(k + direction*i*j*stride) % (p*side)] += x
        result.append(reduce_cyclic(row, p, side))
    return result


def stage(a, b, p, s):
    """Evaluate only primitive columns and an unnormalized inverse."""
    h = s // 2
    k, m = p**h, p**(s-h)
    side = 2*m if p == 2 else m
    length = p*k

    def prepare(c):
        chunks = [c[i:i+m] for i in range(0, len(c), m)] + [[] for _ in range(k)]
        return transform(chunks, p, side, side // k, 1)

    x, y = prepare(a), prepare(b)
    z = [reduce_cyclic(product(u, v), p, side) if i % p else [0]*(2*m)
         for i, (u, v) in enumerate(zip(x, y))]
    inv = transform(z, p, side, side // k, -1)
    result = [0] * ((p-1)*k*m + m)
    for j in range((p-1)*k):
        last = inv[(p-1)*k+j % k]
        for i in range(2*m):
            result[j*m+i] += inv[j][i] - last[i]
    return reduce_cyclic(result, p, k*m)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    rng = Random(315)
    for p in (2, 3):
        for s in (2, 3, 4):
            n = (p-1)*p**s
            for _ in range(6):
                a, b = [[rng.randrange(-5, 6) for _ in range(n)] for _ in range(2)]
                expected = reduce_cyclic(product(a, b), p, p**s)
                assert stage(a, b, p, s) == [x*p**(1+s//2) for x in expected]
    for n in range(1, 28):
        t = [rng.randrange(-7, 8) for _ in range(2*n-1)]
        v = [rng.randrange(-7, 8) for _ in range(n)]
        assert product(t, v)[n-1:2*n-1] == [
            sum(t[n-1+i-j]*v[j] for j in range(n)) for i in range(n)]
        permutation = [2*i-1 for i in range(1, n+1)]
        permutation += [2*(1+(n-1-i) % n) for i in range(1, n+1)]
        assert sorted(permutation) == list(range(1, 2*n+1))
        for i in range(n):
            for j in range(n):
                assert (permutation[i]+1 == permutation[n+j]) == ((i+j+2) % n == 0)
        parity = sum(x > y for i, x in enumerate(permutation) for y in permutation[i+1:])
        assert parity % 2 == (n-1) % 2
    print("36 cyclotomic products, 27 Toeplitz windows and 27 alternating permutations passed.")


if __name__ == "__main__":
    check()
