"""Reproducible formula and reduction checks. Run with assertions enabled."""
from random import Random
from queries import reciprocal_length, multiply_via_length, invert_debit
from batches import coefficient_widths
from cnf import (ZERO, ONE, OMEGA, add, mul, power, power_size, power_symbol_at,
                 mono, nat, split, encode, size)
from queries import PowerQuery, Base, Crossings, finite_bits
from batches import (product_lengths, power_lengths, dominance_embedding,
                     occurrence_embedding, ordered_product)

r = Random(3795107)


def sample(depth, cap=5):
    if not depth:
        return nat(r.randrange(7))
    es = {sample(depth-1,3) for _ in range(r.randrange(cap+1))}
    return tuple((e,r.randrange(1,10)) for e in sorted(es, reverse=True))


def infinite():
    return add(mono(add(sample(2), ONE),r.randrange(1,20)),sample(2))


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


def test_queries():
    count = 0
    for _ in range(800):
        x,y=infinite(),add(split(sample(3))[0],nat(r.randrange(14)))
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
        g = sample(2)
        h = r.getrandbits(r.randrange(20,150))+10
        x = tuple((mono(g,v),r.getrandbits(30)+1) for v in (h,h-1,h//2,1))
        x += nat(r.randrange(8))
        y = split(sample(3))[0]+nat(1+r.getrandbits(r.randrange(3,100)))
        plan = PowerQuery(x,y)
        assert plan.length == power_size(x,y)
        for _ in range(2):
            i = r.randrange(plan.length)
            assert plan.at(i)==power_symbol_at(x,y,i)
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
    print('Certified finite-power length calculations OK')


def test_tables():
    for _ in range(120):
        A = [infinite() for _ in range(4)]
        B = [add(split(sample(3))[0],nat(r.randrange(30))) for _ in range(5)]
        B += [ZERO,ONE,OMEGA, nat(1<<80)]
        b = r.randrange(1,12)
        assert power_lengths(A,B,b)==[[power_size(x,y) for y in B] for x in A]
        A += [ZERO,ONE,OMEGA,nat(123),sample(4)]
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
    test_reciprocal()
    test_digits()
    test_queries()
    test_tables()
    test_ordered()
