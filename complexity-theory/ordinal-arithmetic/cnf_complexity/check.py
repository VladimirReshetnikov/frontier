"""Deterministic regression tests, complementing the proofs in the paper."""
from random import Random

from cnf import (ZERO, ONE, OMEGA, mono, nat, add, mul, power, power_size,
                 split, size, encode, decode, omega_quotient, power_terms)
from cnf import power_symbol_at, power_term_at
from counts import counts, width, envelope, certify

rng = Random(67309)


def sample(depth, width=4):
    if not depth:
        return nat(rng.randrange(6))
    exp = {sample(depth-1, 3) for _ in range(rng.randrange(width+1))}
    return tuple((e, rng.randrange(1, 6)) for e in sorted(exp, reverse=True))


def add_slow(x, y):
    # Insert each term at unit multiplicity and absorb smaller powers.
    a = list(x)
    for e, c in y:
        for _ in range(c):
            while a and a[-1][0] < e:
                a.pop()
            if a and a[-1][0] == e:
                a[-1] = e, a[-1][1]+1
            else:
                a.append((e, 1))
    return tuple(a)


def mul_slow(x, y):
    if not x:
        return ZERO
    z = ZERO
    for e, c in y:
        factor = mono(add_slow(x[0][0], e)) if e else x
        for _ in range(c):
            z = add_slow(z, factor)
    return z


def power_slow(x, y):
    # Multiply the contributions of the individual pure-power summands.
    if not x:
        return ZERO if y else ONE
    if x == ONE:
        return ONE
    z = ONE
    for e, c in y:
        if not e:
            piece = x
        elif x >= OMEGA:
            piece = mono(mul_slow(x[0][0], mono(e)))
        else:
            sub = e if e >= OMEGA else nat(e[0][1]-1)
            piece = mono(mono(sub))
        for _ in range(c):
            z = mul_slow(z, piece)
    return z


def checked(z):
    code = encode(z)
    assert len(code) == size(z)
    assert decode(code) == z
    return z


def small_codes(bound):
    # Independent literal enumeration by appending a strictly smaller term.
    by_length = [[] for _ in range(bound+1)]
    by_length[2] = [ZERO]
    for k in range(5, bound+1):
        for p in range(2, k-2):
            for z in by_length[p]:
                for s in range(2, k-p):
                    t = k-p-s
                    for e in by_length[s]:
                        if not z or z[-1][0] > e:
                            for c in range(1 << (t-1), 1 << t):
                                by_length[k].append(z + ((e, c),))
    return by_length


def run():
    a = counts(300)
    literal = small_codes(15)
    assert [len(row) for row in literal] == a[:16]
    for s, row in enumerate(literal):
        for z in row:
            assert size(checked(z)) == s
    for s in range(2,16):
        assert max(len(z) for row in literal[:s+1] for z in row) == width(s,a)
    # Construct an attaining product using only the cheapest exponents.
    pool = [z for row in literal for z in row]
    for N in range(79, 4097):
        answer, k, cost = envelope(N, a)
        prices = [2]
        for e in pool[:N//3+1]:
            prices.append(prices[-1]+1+size(e))
        assert answer == max(p+i*(N-p-5) for i,p in enumerate(prices))
        if N in (79, 128, 256, 512, 1024, 4096):
            y = tuple((e,1) for e in sorted(pool[:k], reverse=True))
            assert size(y) == cost
            g = ONE
            for _ in range(size(pool[k-1])):
                g = mono(g)
            x = mono(mono(g, 1 << (N-cost-6-size(g))))
            assert size(x)+cost == N
            assert size(mul(x,y)) == answer
    print('Literal codes through size 15, envelope through 4096, six products OK')
    for i in range(5000):
        x, y, z = (sample(rng.randrange(4)) for _ in range(3))
        if i % 3 == 0:
            x = add(mono(add(OMEGA, nat(3)), 2),
                    ((OMEGA, 3), (nat(2), 4), (ZERO, 2)))
        if i % 2:
            y = add(split(y)[0], nat(rng.randrange(9)))
        assert checked(add(x,y)) == add_slow(x,y)
        assert checked(mul(x,y)) == mul_slow(x,y)
        p = checked(power(x,y))
        assert p == power_slow(x,y)
        assert size(p) == power_size(x,y)
        if x >= OMEGA:
            index = i % len(p)
            assert power_term_at(x,y,index) == p[index]
            pos = i % size(p)
            assert power_symbol_at(x,y,pos) == encode(p)[pos]
        assert mul(OMEGA,omega_quotient(split(y)[0])) == split(y)[0]
        assert add(add(x,y),z) == add(x,add(y,z))
        assert mul(mul(x,y),z) == mul(x,mul(y,z))
        assert mul(x,add(y,z)) == add(mul(x,y),mul(x,z))
        assert power(x,add(y,z)) == mul(p,power(x,z))
    print('5000 seeded triples, canonical results, identities and lengths OK')
    for _ in range(300):
        h = rng.getrandbits(rng.randrange(3,120))+3
        g = sample(2)
        d = mono(g, h)
        x = ((d, 5), (mono(g,h-1), 7), (mono(g,h//2), 1), (ONE, 3), (ZERO, 5))
        y = add(split(sample(3))[0], nat(rng.randrange(2,400)))
        assert power_size(x,y) == size(checked(power(x,y)))
    for t in range(1,14):
        y = nat((1 << t)-1)
        z = checked(power(add(OMEGA,ONE),y))
        assert size(z) == (t+4)*(1 << t)+1
    for t in (1000,10000):
        y = nat((1 << t)-1)
        x = add(OMEGA,ONE)
        assert power_size(x,y) == (t+4)*(1 << t)+1
        assert next(power_terms(x,y)) == (y,1)
    sample_base = ((nat(3),2), (ONE,5), (ZERO,4))
    sample_exp = add(OMEGA,nat(3))
    s = encode(power(sample_base, sample_exp))
    assert len(s) == 108
    assert ''.join(power_symbol_at(sample_base,sample_exp,i) for i in range(len(s))) == s
    y = nat((1 << 500)-1)
    assert power_symbol_at(add(OMEGA,ONE),y,1 << 500) in '01[]'
    assert power_term_at(add(OMEGA,ONE),y,(1 << 500)-2) == (ONE,1)
    print('Term and symbol access, including all 108 positions of the example, OK')
    print('300 large-coefficient tests and powers through 10000-bit exponents OK')
    certify(a)


if __name__ == '__main__':
    run()
