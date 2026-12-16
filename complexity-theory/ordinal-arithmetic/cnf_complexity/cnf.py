"""Executable formulas for ordinary ordinal arithmetic below epsilon_0.

An ordinal is a descending tuple of (exponent, positive int) pairs.
The empty tuple is zero. Python tuple order agrees with ordinal order.
This is a reference implementation on trusted inputs, not the multitape
implementation. In particular ordinary Python recursion and memory limits
apply, and a full result can be exponentially large.
"""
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


def power_size(x, y):
    """Exact code length for infinite base without iterating up to b.
    For a finite base >=2, the fallback computes the actual integer power.
    """
    if not y or x == ONE:
        return size(ONE)
    if not x:
        return size(ZERO)
    terms, a = split(x)
    if not terms:
        return size(power(x, y))
    lam, b = split(y)
    d, c = terms[0]
    p = size(mul(d, lam)) - 2
    if not b:
        return p + 5
    if not a:
        dj = scale(d, b-1)
        return 2 + sum(p+size(add(dj, e))+v.bit_length() for e, v in terms)

    # b copies of the coefficient list, with a correction at the first
    # position in all but the highest block. Then one terminal term.
    B = b-1
    out = (2 + (p+2+a.bit_length()) + b*len(terms)*p
           + b*sum(v.bit_length() for e, v in terms)
           + B*((c*a).bit_length()-c.bit_length()))
    # j=0
    out += sum(size(e) for e, v in terms)
    if not B:
        return out
    g, h = d[0]
    offsets = []
    for e, v in terms:
        u = e[0][1] if e[0][0] == g else 0
        offsets.append(u)
        out += B*(size(add(d, e)) - (h+u).bit_length())
    q, rem = 0, 1
    while q <= B:
        out += len(terms)*(B-q)
        if q:
            out += sum(v >= rem for v in offsets)
        q, rem = 2*q, 2*rem
        if rem > h:
            q, rem = q+1, rem-h
    return out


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


def power_symbol_at(x, y, index):
    """Zero-based character query for an infinite base. At most one full
    block is enumerated after a binary search on suffix lengths.
    """
    terms, a = split(x)
    if not terms:
        raise ValueError('query requires an infinite base')
    lam, b = split(y)
    if not b or not a:
        if index < 0:
            raise IndexError(index)
        return encode(power(x, y))[index]
    length = power_size(x, y)
    if not 0 <= index < length:
        raise IndexError(index)
    if index in (0, length-1):
        return '[' if index == 0 else ']'
    d, c = terms[0]
    prefix = mul(d, lam)
    last = encode(prefix) + format(a, 'b')
    from_end = length-1-index  # 1 is the last symbol of the body
    if from_end <= len(last):
        return last[-from_end]
    correction = (a*c).bit_length() - c.bit_length()
    def suffix(k):
        if not k:
            return len(last)
        return power_size(x, lam+nat(k))-2+(correction if k < b else 0)
    lo, hi = 0, b
    while hi-lo > 1:
        mid = (lo+hi)//2
        if suffix(mid) >= from_end:
            hi = mid
        else:
            lo = mid
    position = suffix(hi)-from_end
    dj = scale(d, hi-1)
    for i, (e, v) in enumerate(terms):
        value = v*a if hi < b and not i else v
        code = encode(prefix + add(dj, e)) + format(value,'b')
        if position < len(code):
            return code[position]
        position -= len(code)
    raise AssertionError('incorrect suffix lengths')
