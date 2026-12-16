"""Executable formulas for ordinary ordinal arithmetic below epsilon_0.

An ordinal is a descending tuple of (exponent, positive int) pairs.
The empty tuple is zero. Python tuple order agrees with ordinal order.
These formulas assume valid inputs. Use decode to check the serialization.
Python recursion and memory limits apply. For an enormous answer use
power_size or a direct query, since a full result may be exponentially large.
"""
from bisect import bisect_right
from itertools import accumulate
from decimal import Decimal, localcontext, ROUND_HALF_EVEN

ZERO = ()


def nat(n):
    if n < 0:
        raise ValueError('only nonnegative integers are ordinals')
    return ((ZERO, n),) if n else ZERO


def mono(x, c=1):
    if c <= 0:
        raise ValueError('positive coefficient required')
    return ((x, c),)


ONE = nat(1)
OMEGA = mono(ONE)


def split(x):
    return (x[:-1], x[-1][1]) if x and not x[-1][0] else (x, 0)


def size(x):
    return 2 + sum(size(e) + c.bit_length() for e, c in x)


def encode(x):
    return '[' + ''.join(encode(e) + format(c, 'b') for e, c in x) + ']'


def decode(text):
    """Parse, including a check of positivity, order and canonical digits."""
    it = iter(text)
    def term(token):
        if token != '[':
            raise ValueError('opening bracket expected')
        pairs = []
        ch = next(it)
        while ch == '[':
            e = term(ch)
            if pairs and pairs[-1][0] <= e:
                raise ValueError('exponents must decrease')
            ch = next(it)
            if ch != '1':
                raise ValueError('noncanonical coefficient')
            c = 0
            while ch in '01':
                c = c*2 + int(ch)
                ch = next(it)
            pairs.append((e, c))
        if ch != ']':
            raise ValueError('closing bracket expected')
        return tuple(pairs)
    try:
        result = term(next(it))
    except StopIteration:
        raise ValueError('truncated code') from None
    if next(it, None) is not None:
        raise ValueError('trailing data')
    return result


def add(x, y):
    if not y:
        return x
    f, b = y[0]
    for i, (e, c) in enumerate(x):
        if e < f:
            return x[:i] + y
        if e == f:
            return x[:i] + ((f, b+c),) + y[1:]
    return x + y


def scale(x, k):
    if not k or not x:
        return ZERO
    (d, c) = x[0]
    return ((d, c*k),) + x[1:]


def mul(x, y):
    if not x or not y:
        return ZERO
    d = x[0][0]
    lam, b = split(y)
    return tuple((add(d, f), v) for f, v in lam) + scale(x, b)


def omega_quotient(lam):
    """Unique q with omega*q == lam, where lam has zero finite part."""
    return tuple((e if e[0][0] else nat(e[0][1]-1), c) for e, c in lam)


def power_terms(x, y):
    """Yield the CNF terms from largest to smallest. No expansion of x^j."""
    if not y or x == ONE:
        yield from ONE
        return
    if not x:
        return
    lam, b = split(y)
    terms, a = split(x)
    if not terms:
        yield omega_quotient(lam), a**b
        return
    d, c = terms[0]
    prefix = mul(d, lam)
    if not b:
        yield prefix, 1
        return
    g, h = d[0]
    h_j = h*(b-1)
    ca = c*a if a and b > 1 else None
    for j in range(b-1, -1 if a else b-2, -1):
        dj = ((g, h_j),) + d[1:] if j else ZERO
        for i, (e, v) in enumerate(terms):
            yield prefix + add(dj, e), (ca if i == 0 and j < b-1 else v)
        h_j -= h
    if a:
        yield prefix, a


def power(x, y):
    return tuple(power_terms(x, y))


def power_term_at(x, y, index):
    """Zero-based term query for an infinite base. Does not scan earlier terms."""
    terms, a = split(x)
    if not terms:
        raise ValueError('query requires an infinite base')
    lam, b = split(y)
    if index < 0:
        raise IndexError(index)
    if b == 0:
        if index:
            raise IndexError(index)
        return mul(terms[0][0], lam), 1
    count = len(terms)*(b if a else 1)
    if index >= count:
        if index == count and a:
            return mul(terms[0][0], lam), a
        raise IndexError(index)
    row, column = divmod(index, len(terms))
    e, v = terms[column]
    d = terms[0][0]
    return (mul(d, lam) + add(scale(d, b-1-row), e),
            v*a if row and column == 0 else v)


# Width counting and direct access for an infinite base.
# This small implementation uses prefix doubling for suffix sorting.
def suffix_ranks(s):
    ranks = list(map(ord, s))
    span = 1
    while span < len(s):
        keys = [(x, ranks[i+span] if i+span < len(s) else -1)
                for i, x in enumerate(ranks)]
        names = {v: i for i, v in enumerate(sorted(set(keys)))}
        ranks = [names[v] for v in keys]
        if len(names) == len(s):
            break
        span *= 2
    return ranks


def cut_sizes(left, right_list):
    """Sizes |left+y| for nonzero y in descending order."""
    j, prefix, out = 0, 0, []
    for y in right_list:
        g, v = y[0]
        while j < len(left) and left[j][0] > g:
            e, c = left[j]
            prefix += size(e) + c.bit_length()
            j += 1
        inc = 0
        if j < len(left) and left[j][0] == g:
            x = left[j][1]
            inc = (x+v).bit_length()-v.bit_length()
        out.append(size(y)+prefix+inc)
    return out


def ceildiv(x, y):
    return -((-x)//y)


class Crossings:
    """For each t, count offsets v hitting R_t = 1+((2^t-1) mod h)."""
    def __init__(self, h, offsets, tail_bits):
        assert h > 0 and all(0 <= v <= h for v in offsets)
        self.h, self.r = h, len(offsets)
        H = self.H = h.bit_length()
        P, last = H+2, H+tail_bits
        self.last = last
        # A contiguous substring of text, starting at t, is the P-bit
        # word ceil(2^P R_t/h)-1. Leading zeros in the text matter.
        q = ((1 << (last+P))-1)//h
        text = format(q, '0%db' % (last+P))
        parts, positions = [text, '#'], []
        n = len(text)+1
        recip = (1 << (P+H+1))//h
        for v in offsets:
            if v == 0 or v == h:
                continue
            s = v.bit_length()
            short = recip >> (H-s)
            theta = ((2*v+1)*short) >> (s+2)
            assert 0 < theta < (1 << P)
            word = format(theta, 'b')
            positions.append((len(word)-P, n))
            parts.extend([word, '#'])
            n += len(word)+1
        ranks = suffix_ranks(''.join(parts))
        keys = sorted((z, ranks[pos]) for z, pos in positions)
        fixed = sum(v == h for v in offsets)
        self.hits = hits = [0]*(last+1)
        first_one = len(text)
        for t in range(len(text)-1, H-1, -1):
            if text[t] == '1':
                first_one = t
            if t > last:
                continue
            assert first_one < t+P
            key = (t-first_one, ranks[first_one])
            hits[t] = fixed+len(keys)-bisect_right(keys, key)
        self.sums = list(accumulate(hits))
        # Prefixes ending at t encode floor((2^t-1)/h).
        self.stream = text[:last]
        self.pop = [0]+list(accumulate(map(int, self.stream)))

    def quotient(self, t):
        # The first H-1 digits are zero. Discard them before conversion.
        assert 0 <= t <= self.last
        return int(self.stream[self.H-1:t] or '0', 2)

    def band(self, J):
        """Floor log2(h*(J+1)), without forming the product."""
        t = self.H + (J+1).bit_length()-1
        assert t <= self.last
        return t if self.quotient(t) <= J else t-1

    def affine(self, t, C=0):
        q = self.quotient(t)
        return C+self.r*(t+1), self.r*(2*q-self.pop[t])-self.sums[t]

    def total(self, J, C=0):
        if J == 0:
            return 0
        slope, debit = self.affine(self.band(J), C)
        return J*slope-debit

    def locate(self, y, max_j, C):
        """Return the first J with total(J,C) >= y. Positions start at 1."""
        if y < 1 or y > self.total(max_j, C):
            raise IndexError(y)
        A = C+self.r*self.H
        Z = ceildiv(y, A)
        v = ceildiv(y, A+self.r*(Z+1).bit_length())
        start = self.band(v)
        for t in range(start, min(start+5, self.band(max_j))+1):
            lo, hi = max(1,self.quotient(t)), min(max_j,self.quotient(t+1)-1)
            slope, debit = self.affine(t,C)
            cand = max(lo,ceildiv(y+debit,slope))
            if cand <= hi:
                return cand
        raise AssertionError('missed a band')


class Base:
    """Prepare the parts shared by a row of infinite-base queries."""
    def __init__(self, alpha, tail_bits):
        terms, a = split(alpha)
        if not terms:
            raise ValueError('infinite base required')
        self.terms, self.a, self.r = terms, a, len(terms)
        self.d, c = terms[0]
        self.g, self.h = self.d[0]
        es = [e for e, _ in terms]
        self.offsets = [e[0][1] if e[0][0] == self.g else 0 for e in es]
        self.K = [s-(self.h+v).bit_length()
                  for s,v in zip(cut_sizes(self.d,es),self.offsets)]
        self.cross = Crossings(self.h, self.offsets, tail_bits)
        self.delta = (c*(a or 1)).bit_length()-c.bit_length()
        self.C0 = sum(self.K)+sum(v.bit_length() for _,v in terms)+self.delta
        self.Z0 = sum(size(e)+v.bit_length() for e,v in terms)+self.delta

    def result_length(self, p, b):
        if not b:
            return p+5
        C = self.C0+self.r*p
        Z = self.Z0+self.r*p
        B = b-1
        if self.a:
            return (2+Z+self.cross.total(B,C)-self.delta
                    +p+2+self.a.bit_length())
        if not B:
            return 2+Z
        # A single limit-base block, using only one band test.
        t = self.cross.band(B)
        u = self.cross.hits[t] if self.cross.quotient(t) == B else self.r
        return 2+C+self.r*t+u


class PowerQuery:
    def __init__(self, alpha, beta):
        lam, self.b = split(beta)
        self.base = x = Base(alpha, self.b.bit_length())
        self.lam = lam
        widths = cut_sizes(x.g,[f for f,v in lam])
        self.pieces = [w+v.bit_length() for w,(f,v) in zip(widths,lam)]
        self.p = sum(self.pieces)
        self.length = x.result_length(self.p,self.b)

    def prefix_at(self, pos):
        for (f,c),length in zip(self.lam,self.pieces):
            if pos < length:
                return (encode(add(self.base.g, f))+format(c,'b'))[pos]
            pos -= length
        raise IndexError(pos)

    def monomial_at(self, tail, v, pos):
        if pos == 0:
            return '['
        if pos <= self.p:
            return self.prefix_at(pos-1)
        return (encode(tail)[1:]+format(v,'b'))[pos-1-self.p]

    def row_at(self, j, pos):
        x = self.base
        h_j = x.h*j
        for i,(e,v) in enumerate(x.terms):
            if not i and j < self.b-1:
                v *= x.a
            width = size(e) if j == 0 else x.K[i]+(h_j+x.offsets[i]).bit_length()
            length = self.p+width+v.bit_length()
            if pos < length:
                dj = ((x.g,h_j),)+x.d[1:] if j else ZERO
                return self.monomial_at(add(dj,e),v,pos)
            pos -= length
        raise IndexError(pos)

    def at(self, index):
        if not 0 <= index < self.length:
            raise IndexError(index)
        if index == 0 or index == self.length-1:
            return '[' if index == 0 else ']'
        x, b = self.base, self.b
        if not b:
            return self.monomial_at(ZERO,1,index-1)
        if not x.a:
            return self.row_at(b-1,index-1)
        y = self.length-1-index
        last = self.p+2+x.a.bit_length()
        if y <= last:
            return self.monomial_at(ZERO,x.a,last-y)
        y -= last
        Z = x.Z0+x.r*self.p-(x.delta if b == 1 else 0)
        if y <= Z:
            return self.row_at(0,Z-y)
        y -= Z
        C = x.C0+x.r*self.p
        if y > x.cross.total(b-2,C):
            return self.row_at(b-1,index-1)
        j = x.cross.locate(y,b-2,C)
        return self.row_at(j,x.cross.total(j,C)-y)


def finite_bits(x, b):
    """Exact bit length of x**b by adaptive certified decimal intervals.
    Uses Python Decimal.ln's documented correct rounding at each precision.
    """
    if x < 2 or b < 0:
        raise ValueError('base >= 2 and exponent >= 0 required')
    if not b:
        return 1
    if not (x & (x-1)):
        return (x.bit_length()-1)*b+1
    digits = 32
    while True:
        with localcontext() as c:
            c.prec, c.rounding = digits, ROUND_HALF_EVEN
            # Convert decimal endpoints to integer ratios, then take
            # the floors using only exact integer arithmetic.
            v, w = Decimal(x).ln(), Decimal(2).ln()
            def key(r, s):
                u1,u2 = r.as_integer_ratio()
                v1,v2 = s.as_integer_ratio()
                return b*u1*v2//(u2*v1)
            low = key(v.next_minus(),w.next_plus())
            high = key(v.next_plus(),w.next_minus())
            if low == high:
                return low+1
        digits *= 2


def reciprocal_length(h, m):
    """Length for (omega**h + 1)**(2**m), no expansion of the result."""
    if h <= 0 or m <= 0:
        raise ValueError('positive h and m required')
    t = h.bit_length()-1+m
    q = ((1 << t)-1)//h
    return ((t+6) << m)+5-2*q+q.bit_count()


def invert_debit(D, m):
    """Solve 2*q-pop(q) = D, with 0 <= q < 2**m."""
    lo = (D+1)//2
    hi = (D+m)//2
    width = (m+1).bit_length()
    for a in range(lo >> width, (hi >> width)+1):
        goal = D-(a << (width+1))+a.bit_count()
        l, u = 0, (1 << width)-1
        while l <= u:
            z = (l+u)//2
            f = 2*z-z.bit_count()
            if f == goal:
                q = (a << width)+z
                if lo <= q <= hi and q.bit_length() <= m:
                    return q
                break
            if f < goal:
                l = z+1
            else:
                u = z-1
    raise ValueError('invalid debit or bit bound')


def multiply_via_length(a, b, oracle=reciprocal_length):
    """One call to the exact length oracle on the restricted family."""
    if a < 0 or b < 0:
        raise ValueError('nonnegative operands required')
    s = max(a.bit_length(),b.bit_length())
    if not s:
        return 0
    d = 2*s+1
    x = a+(b << d)
    k = 3*(s+d)+1
    h, m = (1 << k)-x, 2*k+1
    length = oracle(h,m)
    D = ((3*k+6) << m)+5-length
    q = invert_debit(D,m)
    return ((q >> d) & ((1 << d)-1)) >> 1


def power_size(x, y):
    """Exact length of the code of x**y without expanding the power."""
    if not y or x == ONE:
        return size(ONE)
    if not x:
        return size(ZERO)
    if not x[0][0]:
        lam, b = split(y)
        return 2 + size(omega_quotient(lam)) + finite_bits(x[0][1], b)
    return PowerQuery(x, y).length


def power_symbol_at(x, y, index):
    """One symbol for an infinite base. Reuse PowerQuery for repeated calls."""
    return PowerQuery(x, y).at(index)
