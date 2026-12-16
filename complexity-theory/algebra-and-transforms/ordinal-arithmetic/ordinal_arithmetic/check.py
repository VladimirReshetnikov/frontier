"""Deterministic regression tests, complementing the proofs in the paper."""
from random import Random

from cnf import (ZERO, ONE, OMEGA, mono, nat, add, mul, power, power_size,
                 split, size, encode, decode, omega_quotient, power_terms)
from cnf import power_symbol_at, power_term_at
from counts import counts, width, envelope, certify

from cnf import reciprocal_length, multiply_via_length, invert_debit
from batches import coefficient_widths
from cnf import PowerQuery, Crossings, finite_bits
from batches import (product_lengths, power_lengths, dominance_embedding,
                     occurrence_embedding, ordered_product)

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


def test_scalar():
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
    assert len(s) == 108 and s[47] == '0'
    assert power_term_at(sample_base, sample_exp, 2) == (add(OMEGA, nat(6)),8)
    assert ''.join(power_symbol_at(sample_base,sample_exp,i) for i in range(len(s))) == s
    y = nat((1 << 500)-1)
    assert power_symbol_at(add(OMEGA,ONE),y,1 << 500) in '01[]'
    assert power_term_at(add(OMEGA,ONE),y,(1 << 500)-2) == (ONE,1)
    print('Term and symbol access, including all 108 positions of the example, OK')
    print('300 large-coefficient tests and powers through 10000-bit exponents OK')
    certify(a)
    for N in range(32, 256):
        x = power_size(nat(3),nat((1 << (N-10))-1))
        y = power_size(add(OMEGA,ONE),nat((1 << (N-15))-1))
        assert (x>y if N<62 else x<y)
    print('Comparison of the two extremal power families for N=32..255 OK')


r = Random(3795107)


def draw(depth, cap=5):
    if not depth:
        return nat(r.randrange(7))
    es = {draw(depth-1,3) for _ in range(r.randrange(cap+1))}
    return tuple((e,r.randrange(1,10)) for e in sorted(es, reverse=True))


def infinite():
    return add(mono(add(draw(2), ONE),r.randrange(1,20)),draw(2))


def test_digits():
    for h in range(1,257):
        V = list(range(h+1))
        c = Crossings(h,V,10)
        for t in range(c.H,c.last+1):
            q,R = divmod((1<<t)-1,h)
            assert c.hits[t] == h-R
            assert c.quotient(t) == q
        total = 0
        for j in range(1,81):
            old = total
            total += 7+sum((h*j+v).bit_length() for v in V)
            assert c.total(j,7) == total
            assert c.locate(old+1,80,7)==c.locate(total,80,7)==j
    for _ in range(500):
        h = r.getrandbits(r.randrange(1,180))+1
        V = [0,h,h-1,1] + [r.randrange(h+1) for _ in range(12)]
        c = Crossings(h,V,260)
        for t in range(c.H,c.last+1):
            R = ((1<<t)-1)%h+1
            assert c.hits[t] == sum(v>=R for v in V)
        j = r.getrandbits(r.randrange(1,250))+1
        assert c.locate(c.total(j,0),j+1,0)==j
        assert c.locate(c.total(j,0)+1,j+1,0)==j+1
    print('Crossings, cumulative lengths, band inversion and endpoints OK')



def count_blocks(x, y, j):
    """Test oracle for blocks 0..j, all with the lower-block scaling.
    Each coefficient independently counts powers of two in its progression.
    Thus this check uses no window sorting, quotient stream or band inversion.
    """
    if j < 0:
        return 0
    terms, a = split(x)
    d, _ = terms[0]
    g,h = d[0]
    p = size(mul(d,split(y)[0]))-2
    width = 0
    for i,(e,c) in enumerate(terms):
        v = e[0][1] if e[0][0] == g else 0
        cc = c*a if i == 0 and a else c
        width += (j+1)*(p+cc.bit_length()) + size(e)
        width += j*(size(add(d,e))-(h+v).bit_length())
        # Count positive indices k <= j for which h*k+v >= 2**t.
        for t in range((h*j+v).bit_length()):
            width += max(0,j-max(0,((1<<t)-v-1)//h))
    return width


def check_large(x,y,plan):
    terms, a = split(x)
    lam, b = split(y)
    assert b > 0
    if not a:
        answer = encode(power(x,y))  # only one block
        assert plan.length == len(answer)
        for _ in range(2):
            pos = r.randrange(plan.length)
            assert plan.at(pos)==answer[pos]
        return
    c=terms[0][1]
    tail=size(mul(terms[0][0],lam))+a.bit_length()
    length=2+count_blocks(x,y,b-1)-(c*a).bit_length()+c.bit_length()+tail
    assert plan.length==length
    for _ in range(2):
        # Sample from a known block, then turn the offset into an absolute index.
        pos=r.randrange(plan.length)
        j=pos%b
        first=(b-1-j)*len(terms)
        row=''
        for i in range(len(terms)):
            exp,coeff=power_term_at(x,y,first+i)
            row+=encode(exp)+format(coeff,'b')
        start=length-1-tail-count_blocks(x,y,j-1)-len(row)
        offset=pos%len(row)
        assert plan.at(start+offset)==row[offset]


def test_queries():
    count = 0
    for _ in range(800):
        x,y=infinite(),add(split(draw(3))[0],nat(r.randrange(14)))
        plan = PowerQuery(x,y)
        s = encode(power(x,y))
        assert plan.length == len(s)
        for i,c in enumerate(s):
            assert plan.at(i)==c,(x,y,i,plan.at(i),c)
            count += 1
        for bad in (-1,len(s)):
            try:
                plan.at(bad)
            except IndexError:
                continue
            raise AssertionError(bad)
    print('All',count,'symbols of 800 fully expanded powers OK')
    for _ in range(150):
        g = draw(2)
        h = r.getrandbits(r.randrange(20,150))+10
        x = tuple((mono(g,v),r.getrandbits(30)+1) for v in (h,h-1,h//2,1))
        x += nat(r.randrange(8))
        y = split(draw(3))[0]+nat(1+r.getrandbits(r.randrange(3,100)))
        plan = PowerQuery(x,y)
        check_large(x,y,plan)
    x,y = add(OMEGA,ONE),nat((1<<10000)-1)
    z = PowerQuery(x,y)
    assert z.length == 1+(10000+4)*(1<<10000)
    for pos in (z.length//2, 1<<10000, z.length-6):
        offset = pos-1
        for digits in range(10000,0,-1):
            part = (digits+5) << (digits-1)
            if offset < part:
                step,k = divmod(offset,digits+5)
                j = (1 << digits)-1-step
                assert z.at(pos) == ('[[]'+format(j,'b')+']1')[k]
                break
            offset -= part
        else:
            raise AssertionError('expected an interior monomial')
    print('Large powers, including the 10000-bit tail, OK')
    for x in range(2,130):
        for b in (0,1,2,7,19,211):
            assert finite_bits(x,b)==(x**b).bit_length()
    for k in (7,100,500):
        for x in ((1<<k)+1,(1<<k)-1):
            assert finite_bits(x,101)==(x**101).bit_length()
    assert finite_bits(3,(1<<10000)-1).bit_length()==10001
    for v in (0,1,2,3,17,256,257):
        for lam in (ZERO,OMEGA,mono(OMEGA)):
            for b in range(11):
                y=add(lam,nat(b))
                assert power_size(nat(v),y)==size(power(nat(v),y))
    print('Certified finite-power lengths, finite bases and limit shifts OK')


def test_tables():
    for _ in range(120):
        A = [infinite() for _ in range(4)]
        B = [add(split(draw(3))[0],nat(r.randrange(30))) for _ in range(5)]
        B += [ZERO,ONE,OMEGA, nat(1<<80)]
        b = r.randrange(1,12)
        assert power_lengths(A,B,b)==[[power_size(x,y) for y in B] for x in A]
        A += [ZERO,ONE,OMEGA,nat(123),draw(4)]
        assert product_lengths(A,B,b)==[[size(mul(x,y)) for y in B] for x in A]
        U = [[r.randrange(64) for _ in range(6)] for _ in range(4)]
        V = [[r.randrange(64) for _ in range(5)] for _ in range(6)]
        A,B,C=dominance_embedding(U,V)
        target=[[C+sum(x>=y for x,y in zip(a,bv)) for bv in zip(*V)] for a in U]
        assert product_lengths(A,B,b)==target
        assert target==[[size(mul(x,y)) for y in B] for x in A]
        assert power_lengths([mono(x) for x in A],B,b)==[[s+3 for s in row] for row in target]
        A,B,c=occurrence_embedding(U,V)
        target=[[size(B[j])+c*sum(x>=y for x in u for y in v)
                 for j,v in enumerate(V)] for u in U]
        assert target==[[size(mul(x,y)) for y in B] for x in A]
    print('120 seeded batches of length tables and both encodings OK')


def test_ordered():
    def vec_to_cnf(v):
        return tuple((nat(i), v[i]) for i in reversed(range(len(v))) if v[i])
    for _ in range(180):
        D = r.randrange(5)
        def row():
            return [r.choice([0,0,0,1,3,12]) for _ in range(D+1)]
        A = [[row() for k in range(7)] for i in range(3)]
        B = [[row() for j in range(4)] for k in range(7)]
        C = ordered_product(A,B,D,r.randrange(1,9))
        for i in range(3):
            for j in range(4):
                z = ZERO
                for k in range(7):
                    z=add(z,mul(vec_to_cnf(A[i][k]),vec_to_cnf(B[k][j])))
                assert z==vec_to_cnf(C[i][j])
    print('180 ordered ordinal matrix products OK')



def test_reciprocal():
    gen = Random(20261212)
    def direct(h,m):
        a = mono(nat(h))+ONE
        return PowerQuery(a,nat(1<<m)).length
    for h in range(1,65):
        for m in range(1,10):
            length = reciprocal_length(h,m)
            assert length==direct(h,m)
            if m<5:
                assert size(power(mono(nat(h))+ONE,nat(1<<m)))==length
    assert reciprocal_length(125,15)==851192
    for a in range(64):
        for b in range(64):
            assert multiply_via_length(a,b)==a*b
    for k in range(1,160):
        a,b=gen.getrandbits(k),gen.getrandbits(k)
        assert multiply_via_length(a,b,direct if k<=18 else reciprocal_length)==a*b
    for m in range(1,15):
        for q in range(1<<m):
            assert invert_debit(2*q-q.bit_count(),m)==q
    xs=list(range(256))+[gen.getrandbits(1500) for _ in range(30)]
    assert coefficient_widths(xs,xs)==[[(x*y).bit_length() for y in xs] for x in xs]
    A,B,C=dominance_embedding([[3,1]],[[2],[2]])
    assert C==39 and size(mul(A[0],B[0]))==40 and size(power(mono(A[0]),B[0]))==43
    print('Length-to-product reduction, dyadic ranks and worked examples OK')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run this suite with assertions enabled")
    test_scalar()
    test_reciprocal()
    test_digits()
    test_queries()
    test_tables()
    test_ordered()
