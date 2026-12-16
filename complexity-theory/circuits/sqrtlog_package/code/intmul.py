"""
Gate-level integer multipliers following the two proofs of Theorem 3.3.

  n-bit operands -> N = ceil(n/b) digits of b = ceil(log2 n) bits
                 -> product of two length-N polynomials over F_p   (p > 4 n^3 prime)
                 -> every F_p operation is a small Boolean circuit
                    (ripple-carry addition; multiplication = integer product + Barrett reduction)
                 -> the coefficients c_k < 4n^3 are assembled with four additions.

Route "fourier" (Hypothesis F, upper bound):
    p = least prime congruent to 1 modulo 2^a, 2^a >= 4n^3 (Linnik prime);
    polynomial product = inverse transform of the pointwise product of two
    forward transforms on the cyclic group Z_{N'}, N' = power of two >= 2N.
    The three linear circuits (gates a*u + b*v with constants a, b) are the
    place where the hypothesis is used; here a radix-2 FFT network is the
    stand-in.
Route "conv" (Hypothesis C):
    p = least prime > 4n^3 (Bertrand prime); the division-free arithmetic
    circuit for the polynomial product is the place where the hypothesis is
    used; here the schoolbook circuit is the stand-in.

By default the small integer multiplier inside one F_p-multiplication is the
schoolbook multiplier.  With depth = 1 it is the multiplier of the theorem
itself (convolution route, schoolbook at the bottom): this is the two-level
bootstrap of the proof, built explicitly.
Gates created inside the stand-in parts are tagged 'standin'; the rest of the
reduction (digits, assembly) is tagged 'overhead'.
"""
from circuits import Circuit, add, sub, const_bits, cond_sub_const, mul_schoolbook


def is_prime(q):
    """Deterministic Miller-Rabin (the fixed base set below is exact for all q < 3.3 * 10^24)."""
    if q < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for r in small:
        if q % r == 0:
            return q == r
    d, s = q - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in small:
        x = pow(a, d, q)
        if x in (1, q - 1):
            continue
        for _ in range(s - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


def bertrand_prime(n):
    q = 4 * n ** 3 + 1
    while not is_prime(q):
        q += 1
    assert q <= 8 * n ** 3
    return q


def linnik_prime(n):
    """Least prime congruent to 1 modulo q = 2^a, where 2^a >= 4 n^3.  Returns (p, q)."""
    a = (4 * n ** 3 - 1).bit_length()
    q = 1 << a
    p = q + 1
    while not is_prime(p):
        p += q
    return p, q


def int_mul(c, x, y, depth):
    """Product of two bit lists.  depth = 0: schoolbook.  depth > 0: the multiplier of
    Theorem 3.3 (convolution route) with depth-1 inside, as in the bootstrap of the proof."""
    if depth == 0:
        return mul_schoolbook(c, x, y)
    m = max(len(x), len(y), 2)
    xs = x + [0] * (m - len(x)); ys = y + [0] * (m - len(y))
    out, _ = multiply_into(c, xs, ys, "conv", depth - 1)
    return out[:len(x) + len(y)]


class FpBoolean:
    """Boolean implementation of F_p on ell-bit canonical residues (Lemma 3.1)."""

    def __init__(self, c, p, depth=0):
        self.c, self.p, self.depth = c, p, depth
        self.ell = p.bit_length()
        self.mu = (1 << (2 * self.ell)) // p             # Barrett constant
        self.count = {"add": 0, "sub": 0, "mul": 0, "cmul": 0, "lin": 0}

    def const(self, v):
        return const_bits(v % self.p, self.ell)

    def add(self, x, y):
        self.count["add"] += 1
        s = add(self.c, x, y)                             # value < 2p
        return cond_sub_const(self.c, s, self.p)[:self.ell]

    def sub(self, x, y):
        self.count["sub"] += 1
        d, ok = sub(self.c, x, y)
        dp = add(self.c, d, const_bits(self.p, self.ell))[:self.ell]
        return [self.c.MUX(ok, d[i], dp[i]) for i in range(self.ell)]

    def _reduce(self, u):
        c, ell, p = self.c, self.ell, self.p
        t = int_mul(c, u, const_bits(self.mu, ell + 2), self.depth)
        qhat = t[2 * ell: 3 * ell + 2]                    # floor(u*mu / 4^ell) in {q-1, q}
        qp = int_mul(c, qhat, const_bits(p, ell), self.depth)
        r, _ = sub(c, u[:ell + 2], qp[:ell + 2])          # u - qhat*p in [0, 2p)
        return cond_sub_const(c, r, p)[:ell]

    def mul(self, x, y):
        self.count["mul"] += 1
        return self._reduce(int_mul(self.c, x, y, self.depth))

    def cmul(self, a, x):
        """multiplication by the prescribed scalar a"""
        a %= self.p
        if a == 1:
            return x
        self.count["cmul"] += 1
        return self._reduce(int_mul(self.c, x, const_bits(a, self.ell), self.depth))

    def lin(self, a, u, b, v):
        """one linear gate a*u + b*v"""
        self.count["lin"] += 1
        return self.add(self.cmul(a, u), self.cmul(b, v))


# ---------------- stand-ins for the imported circuits ----------------------

def fft_standin(F, vec, w):
    """Radix-2 FFT network over F_p: returns (sum_j vec[j] w^{jk})_k.  Gates are of the form u + c*v."""
    n = len(vec)
    if n == 1:
        return vec
    even = fft_standin(F, vec[0::2], w * w % F.p)
    odd = fft_standin(F, vec[1::2], w * w % F.p)
    out = [None] * n
    for k in range(n // 2):
        wk = pow(w, k, F.p)
        out[k] = F.lin(1, even[k], wk, odd[k])
        out[k + n // 2] = F.lin(1, even[k], (-wk) % F.p, odd[k])
    return out


def poly_product_fourier(F, X, Y, Np):
    p = F.p
    g = next(g for g in range(2, p) if pow(g, (p - 1) // 2, p) != 1)     # quadratic non-residue
    w = pow(g, (p - 1) // Np, p)                                          # primitive Np-th root (Np power of 2)
    assert pow(w, Np, p) == 1 and pow(w, Np // 2, p) == p - 1
    zero = F.const(0)
    Xp = X + [zero] * (Np - len(X)); Yp = Y + [zero] * (Np - len(Y))
    Xh = fft_standin(F, Xp, w)
    Yh = fft_standin(F, Yp, w)
    Zh = [F.mul(u, v) for u, v in zip(Xh, Yh)]
    Z = fft_standin(F, Zh, pow(w, -1, p))
    ninv = pow(Np, -1, p)
    return [F.cmul(ninv, z) for z in Z]                                   # scaled readout


def poly_product_schoolbook(F, X, Y):
    N = len(X)
    out = [None] * (2 * N - 1)
    for i in range(N):
        for j in range(N):
            t = F.mul(X[i], Y[j])
            out[i + j] = t if out[i + j] is None else F.add(out[i + j], t)
    return out


# ---------------- the multiplier -------------------------------------------

def multiply_into(c, x, y, route, depth=0):
    """Append to circuit c a multiplier for the bit lists x, y (equal length n >= 2); returns 2n product bits.
    depth = number of further levels of the same construction used inside the F_p multiplications."""
    n = len(x)
    assert len(y) == n and n >= 2
    b = (n - 1).bit_length()                              # ceil(log2 n)
    N = -(-n // b)
    if route == "fourier":
        p, q = linnik_prime(n)
        Np = 1 << (2 * N - 1).bit_length() if 2 * N > 1 else 2
        while Np < 2 * N:
            Np *= 2
        assert q % Np == 0
    else:
        p, Np = bertrand_prime(n), None
    F = FpBoolean(c, p, depth)
    pad = lambda bits: bits + [0] * (F.ell - len(bits))
    X = [pad(x[i * b:(i + 1) * b]) for i in range(N)]
    Y = [pad(y[i * b:(i + 1) * b]) for i in range(N)]
    with c.category("standin"):
        if route == "fourier":
            coeffs = poly_product_fourier(F, X, Y, Np)[:2 * N - 1]
        else:
            coeffs = poly_product_schoolbook(F, X, Y)
    # assembly: c_k < 4n^3 <= 2^(3b+2) <= 2^(5b); the classes k mod 5 do not overlap
    width = 2 * n + 6 * b + 8
    total = None
    for r in range(5):
        U = [0] * width
        for k in range(r, 2 * N - 1, 5):
            for i, bit in enumerate(coeffs[k][:3 * b + 2]):
                U[b * k + i] = bit
        total = U if total is None else add(c, total, U)[:width]
    info = dict(b=b, N=N, Np=Np, p=p, ell=F.ell, fp_ops=dict(F.count))
    return total[:2 * n], info


def build_multiplier(n, route="fourier", depth=0):
    c = Circuit()
    x = c.new_inputs(n)
    y = c.new_inputs(n)
    out, info = multiply_into(c, x, y, route, depth)
    return c, x, y, out, info
