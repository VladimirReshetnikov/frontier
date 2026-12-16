#!/usr/bin/env python3
"""
Verification suite for:
  "Sub-Brent-Kung Power-Series Composition, Frobenius Circuits, and
   Polynomial Matrix Complexity in the Sigma_{9/4}--sqrt(log n) Regime"

Verifies all eight mathematical components of the manuscript:
  1. Exact optimization of classical 1-stage Brent-Kung (25/16) vs. Two-Scale
     Taylor-Brent-Kung (3/2) under the exact rectangular matrix multiplication law.
  2. Full implementation of Two-Scale Taylor-Chain-Rule composition (with the
     Valuation Dichotomy handling arbitrary ord_X(g) >= 1), Newton reversion,
     and split-modulus Hermite-CRT polynomial composition.
  3. Characteristic-p Frobenius power-series composition, strided Z = X^{p^s}
     block-matrix composition, and Hasse-Newton reversion over F_2 and F_3.
  4. Characteristic-free strided reductions from formal polynomial convolution
     to a single composition and to a single monic reversion over F_2, F_3, F_5, Q.
  5. Noncommutative scalar-on-matrix f(G(X)) vs. matrix-on-matrix F(G(X))
     composition in M_n(K)[X]/(X^d), verifying the phase transition at
     theta_* = (sqrt(3)-1)/4 and the exact gap 1/(16(theta+1)).
  6. Single-layer bilinear convolution encoder fusion with Strassen bilinear
     matrix multiplication over F_2[X] and Newton matrix series inversion.
  7. Gate-level Baur-Strassen reverse-mode automatic differentiation on det M(X)
     recovering full polynomial matrix multiplication U(X)*V(X) in <= 10 S gates.
  8. Monomial-basis single-branch Schur determinant (both the generic sigma = 2d-1
     degree-zero Scalar-Schur collapse and concrete division-free F_2 execution).
"""

from fractions import Fraction
import math
import random
import sys


# ============================================================================
# Basic exact polynomial arithmetic over F_p and Q
# ============================================================================

def poly_trim(a):
    res = list(a)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res if res else [0]


def poly_deg(a):
    t = poly_trim(a)
    return -1 if (len(t) == 1 and t[0] == 0) else len(t) - 1


def poly_add_mod(a, b, p):
    m = max(len(a), len(b))
    return poly_trim([
        ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
        for i in range(m)
    ])


def poly_sub_mod(a, b, p):
    m = max(len(a), len(b))
    return poly_trim([
        ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
        for i in range(m)
    ])


def poly_mul_mod(a, b, p, trunc=None):
    a = poly_trim(a)
    b = poly_trim(b)
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [0]
    L = len(a) + len(b) - 1
    if trunc is not None:
        L = min(L, trunc)
    if L <= 0:
        return [0]
    res = [0] * L
    for i, x in enumerate(a):
        if i >= L:
            break
        if x:
            lim = min(len(b), L - i)
            for j in range(lim):
                res[i + j] = (res[i + j] + x * b[j]) % p
    return poly_trim(res)


def poly_deriv_mod(a, p):
    if len(a) <= 1:
        return [0]
    return poly_trim([(i * a[i]) % p for i in range(1, len(a))])


def series_inv_mod(u, n, p):
    """Newton power-series reciprocal u(X)^{-1} mod X^n over F_p (u[0] != 0)."""
    assert u[0] % p != 0, "Constant term must be invertible"
    inv0 = pow(u[0], p - 2, p)
    h = [inv0]
    m = 1
    while m < n:
        m2 = min(n, 2 * m)
        uh = poly_mul_mod(u[:m2], h, p, trunc=m2)
        two_minus = poly_sub_mod([2 % p], uh, p)
        h = poly_mul_mod(h, two_minus, p, trunc=m2)
        m = m2
    return poly_trim(h[:n])


def naive_compose_mod(f, g, n, p):
    """Reference O(n^2) Horner composition f(g(X)) mod X^n over F_p."""
    if n <= 0:
        return [0]
    g_tr = poly_trim(g[:n])
    res = [0]
    for coeff in reversed(f[:n]):
        res = poly_mul_mod(res, g_tr, p, trunc=n)
        res = poly_add_mod(res, [coeff % p], p)
    return poly_trim(res[:n])


# ============================================================================
# Module 1: Exact Rectangular Exponent & Brent-Kung vs. Two-Scale Saddle Check
# ============================================================================

def omega_rect(a, b, c):
    x, y, z = sorted([float(a), float(b), float(c)], reverse=True)
    if z <= 1e-15:
        return x + y
    num = max(0.0, (x + y) * z - x * y)
    return x + y + (num * num) / (4.0 * x * y * z)


def omega_rect_exact(a: Fraction, b: Fraction, c: Fraction) -> Fraction:
    x, y, z = sorted([a, b, c], reverse=True)
    if z == 0:
        return x + y
    num = (x + y) * z - x * y
    if num <= 0:
        return x + y
    return x + y + (num * num) / (4 * x * y * z)


def verify_module_1():
    print("[Module 1] Checking exact Brent-Kung (25/16) vs. Two-Scale Taylor (3/2)...")
    # 1. Exact rational check at a = 1/2 for classical Brent-Kung:
    bk_half = omega_rect_exact(Fraction(1, 1), Fraction(1, 2), Fraction(1, 2))
    assert bk_half == Fraction(25, 16), f"Expected 25/16, got {bk_half}"

    # Verify strict optimality of a = 1/2 across a dense rational grid:
    for num in range(1, 1000):
        a = Fraction(num, 1000)
        val = max(1 + a, 2 - a, omega_rect_exact(Fraction(1, 1), a, 1 - a))
        if a != Fraction(1, 2):
            assert val > Fraction(25, 16), f"Unexpected tie/improvement at a={a}: {val}"

    # 2. Exact rational check of Two-Scale Taylor-Brent-Kung at (b, c) = (1/2, 1/4):
    b = Fraction(1, 2)
    c = Fraction(1, 4)
    d_sub = b + c  # 3/4
    mm_exp = omega_rect_exact(1 - c, c, d_sub)  # omega(3/4, 1/4, 3/4)
    assert mm_exp == Fraction(3, 2), f"Expected 3/2, got {mm_exp}"
    # Confirm strictly inside the alpha_F = 1/2 flat zone:
    x, y, z = Fraction(3, 4), Fraction(3, 4), Fraction(1, 4)
    assert (x + y) * z - x * y == Fraction(-3, 16) < 0
    c_baby = c + d_sub          # 1
    c_giant = 1 + min(b, 1 - c) # 3/2
    c_taylor = 2 - b            # 3/2
    assert max(c_baby, mm_exp, c_giant, c_taylor) == Fraction(3, 2)
    print("  -> PASS: Classical Brent-Kung = 25/16 uniquely at a=1/2; Two-Scale = 3/2 at (b,c)=(1/2,1/4).")


# ============================================================================
# Module 2: Two-Scale Taylor-Chain-Rule Composition, Reversion & Split Moduli
# ============================================================================

def dc_giant_steps_mod(polys, G, trunc_N, p):
    """
    Binary-splitting divide-and-conquer evaluation of sum_{i=0}^{M-1} polys[i] * G(X)^i mod X^{trunc_N}.
    Returns (sum_poly, G^M mod X^{trunc_N}).
    """
    M = len(polys)
    if M == 0:
        return [0], [1]
    if M == 1:
        return poly_trim(polys[0][:trunc_N]), poly_trim(G[:trunc_N])
    mid = M // 2
    left_sum, G_left = dc_giant_steps_mod(polys[:mid], G, trunc_N, p)
    right_sum, G_right = dc_giant_steps_mod(polys[mid:], G, trunc_N, p)
    shifted_right = poly_mul_mod(right_sum, G_left, p, trunc=trunc_N)
    total = poly_add_mod(left_sum, shifted_right, p)
    G_pow = poly_mul_mod(G_left, G_right, p, trunc=trunc_N)
    return total, G_pow


def two_scale_compose_mod(f, g, n, p):
    """
    Full Two-Scale Taylor-Brent-Kung + Divide-and-Conquer Giant Steps + Chain-Rule
    power-series composition f(g(X)) mod X^n over F_p (p > 2n), handling ANY
    valuation v = ord_X(g) >= 1 via the Valuation Dichotomy!
    """
    if n <= 0:
        return [0]
    f = (list(f[:n]) + [0] * n)[:n]
    g = (list(g[:n]) + [0] * n)[:n]
    assert g[0] % p == 0, "Power-series composition requires g(0) = 0"

    # Find valuation v = ord_X(g):
    v = next((idx for idx in range(1, n) if g[idx] % p != 0), None)
    if v is None:
        return [f[0] % p]

    m_split = max(2, int(math.isqrt(n)))

    # Valuation Dichotomy Branch 1: High valuation v >= m_split
    # At most ceil(n / v) <= sqrt(n) + 1 powers of g are nonzero mod X^n!
    if v >= m_split:
        max_deg_f = (n - 1) // v + 1
        return naive_compose_mod(f[:max_deg_f], g, n, p)

    # Valuation Dichotomy Branch 2: 1 <= v < m_split
    # Note g_0(X) = g(X) mod X^{m_split} satisfies ord_X(g_0) = v since v < m_split!
    k_terms = (n + m_split - 1) // m_split  # ceil(n / m_split)
    work_N = n + (k_terms - 1) * (v - 1)
    assert p > work_N, "Prime p must exceed working precision work_N < 2n"

    g0 = poly_trim(g[:m_split])
    g1_shifted = [0] * m_split + g[m_split:n]  # H(X) = X^{m_split} g_1(X)

    # Inner baby-step parameter m1 ~ n^{1/4}, giant blocks m2 = ceil(n / m1):
    m1 = max(2, int(round(n ** 0.25)))
    m2 = (n + m1 - 1) // m1

    # Step 1: Baby powers g0(X)^0, ..., g0(X)^{m1} (exact degree <= m1 * (m_split - 1), capped at work_N):
    d_sub = min(work_N, m1 * (m_split - 1) + 1)
    baby = [[1]]
    for _ in range(1, m1):
        baby.append(poly_mul_mod(baby[-1], g0, p, trunc=d_sub))
    G_step = poly_mul_mod(baby[-1], g0, p, trunc=work_N)  # g0(X)^{m1} mod X^{work_N}

    # Step 2: Rectangular Matrix Multiplication A (m2 x m1) * B (m1 x d_sub):
    # Entry A[i, j] = f_{i*m1 + j}; Entry B[j, u] = [X^u](g0(X)^j)
    A_mat = [
        [f[i * m1 + j] % p if (i * m1 + j) < n else 0 for j in range(m1)]
        for i in range(m2)
    ]
    B_mat = [
        [baby[j][u] if u < len(baby[j]) else 0 for u in range(d_sub)]
        for j in range(m1)
    ]
    F_blocks = []
    for i in range(m2):
        row_poly = [0] * d_sub
        for j in range(m1):
            aij = A_mat[i][j]
            if aij:
                bj = B_mat[j]
                for u in range(d_sub):
                    row_poly[u] = (row_poly[u] + aij * bj[u]) % p
        F_blocks.append(poly_trim(row_poly))

    # Step 3: Divide-and-conquer binary-splitting Giant Steps -> H_0(X) = f(g_0(X)) mod X^{work_N}
    H_curr, _ = dc_giant_steps_mod(F_blocks, G_step, work_N, p)

    # Step 4: Chain-Rule extraction of f^{(r)}(g_0(X)) mod X^{work_N - r*(v-1)} for r = 0..k_terms-1
    # g_0'(X) = X^{v-1} * u(X) where u(0) = v * g_v != 0 mod p!
    g0_prime = poly_deriv_mod(g0, p)
    assert all((g0_prime[t] if t < len(g0_prime) else 0) == 0 for t in range(v - 1))
    u_unit = g0_prime[v - 1:]
    assert u_unit[0] % p != 0
    u_inv = series_inv_mod(u_unit, work_N, p)

    # Step 5: Taylor assembly sum_{r=0}^{k_terms-1} (H_r(X) / r!) * H_tail(X)^r mod X^n
    total = poly_trim(H_curr[:n])
    H_tail = poly_trim(g1_shifted[:n])
    H_tail_pow = [1]
    fact_inv = 1
    cur_prec = work_N

    for r in range(1, k_terms):
        H_tail_pow = poly_mul_mod(H_tail_pow, H_tail, p, trunc=n)
        fact_inv = (fact_inv * pow(r, p - 2, p)) % p
        # Differentiate H_curr: H_curr'(X) = f^{(r)}(g_0(X)) * X^{v-1} * u(X) mod X^{cur_prec - 1}
        dH = poly_deriv_mod(H_curr[:cur_prec], p)
        # Must be divisible by X^{v-1}:
        for t in range(min(v - 1, len(dH))):
            assert dH[t] == 0, f"Chain-rule valuation invariant violated at r={r}, t={t}"
        dH_shifted = dH[v - 1:] if len(dH) > v - 1 else [0]
        cur_prec = cur_prec - (v - 1)
        H_curr = poly_mul_mod(dH_shifted, u_inv[:cur_prec], p, trunc=cur_prec)

        # Accumulate r-th Taylor term mod X^n:
        scaled = [(c_val * fact_inv) % p for c_val in H_curr[:n]]
        term = poly_mul_mod(scaled, H_tail_pow, p, trunc=n)
        total = poly_add_mod(total, term, p)

    return poly_trim(total[:n])


def newton_reversion_mod(g, n, p, compose_fn):
    """
    Compositional inverse g^{<-1>}(X) mod X^n over ANY field F_p (including p = 2!)
    using quadratic Hasse-Newton lifting h_{t+1} = h_t - (g(h_t) - X) / g'(h_t) mod X^{2^{t+1}}.
    """
    assert len(g) >= 2 and g[0] % p == 0 and g[1] % p != 0
    inv1 = pow(g[1], p - 2, p)
    h = [0, inv1]
    m = 2
    g_prime = poly_deriv_mod(g[:n], p)
    while m < n:
        m2 = min(n, 2 * m)
        gh = compose_fn(g[:m2], h, m2, p)
        diff = poly_sub_mod(gh, [0, 1], p)  # g(h_t) - X mod X^{m2}
        # Note diff == 0 mod X^m, so we only need g'(h_t) mod X^{m2 - m} <= X^m!
        gp_h = compose_fn(g_prime[:m2], h, m2, p)
        gp_inv = series_inv_mod(gp_h, m2, p)
        corr = poly_mul_mod(diff, gp_inv, p, trunc=m2)
        h = poly_sub_mod(h, corr, p)
        m = m2
    return poly_trim(h[:n])


def poly_divmod_mod(a, b, p):
    a = poly_trim(a)
    b = poly_trim(b)
    assert not (len(b) == 1 and b[0] == 0)
    if poly_deg(a) < poly_deg(b):
        return [0], a
    inv_lead = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    rem = list(a)
    while poly_deg(rem) >= poly_deg(b) and not (len(rem) == 1 and rem[0] == 0):
        d = len(rem) - len(b)
        c = (rem[-1] * inv_lead) % p
        q[d] = c
        for j in range(len(b)):
            rem[d + j] = (rem[d + j] - c * b[j]) % p
        rem = poly_trim(rem)
    return poly_trim(q), rem


def poly_shift_mod(f, alpha, p):
    """Evaluate f(X + alpha) over F_p."""
    res = [0]
    for c in reversed(f):
        res = poly_mul_mod(res, [alpha % p, 1], p)
        res = poly_add_mod(res, [c % p], p)
    return res


def split_modulus_compose_mod(f, g, roots_mults, p):
    """
    Corollary 1.2(c): Modular composition f(g(X)) mod prod_j (X - alpha_j)^{e_j}
    via Hermite multipoint shift + local Two-Scale Taylor composition + CRT.
    """
    n = sum(e for _, e in roots_mults)
    local_moduli = []
    local_residues = []
    for alpha, e in roots_mults:
        # Factor (X - alpha)^e
        mod_j = [1]
        for _ in range(e):
            mod_j = poly_mul_mod(mod_j, [(-alpha) % p, 1], p)
        local_moduli.append(mod_j)
        # g_j(T) = g(T + alpha) mod T^e
        _, g_rem = poly_divmod_mod(g, mod_j, p)
        g_shifted = poly_shift_mod(g_rem, alpha, p)[:e]
        beta = g_shifted[0] % p
        g_tilde = list(g_shifted)
        g_tilde[0] = 0
        # Hermite Taylor shift f_j(Y) = f(Y + beta) mod Y^e
        f_j = poly_shift_mod(f, beta, p)[:e]
        # Local power-series composition f_j(g_tilde(T)) mod T^e via Theorem 1.1!
        comp_T = two_scale_compose_mod(f_j, g_tilde, e, p)
        # Undo shift T = X - alpha:
        res_j = poly_shift_mod(comp_T, (-alpha) % p, p)
        _, res_j = poly_divmod_mod(res_j, mod_j, p)
        local_residues.append(res_j)

    # CRT reconstruction:
    M_full = [1]
    for mj in local_moduli:
        M_full = poly_mul_mod(M_full, mj, p)
    total = [0]
    for mod_j, res_j in zip(local_moduli, local_residues):
        Q_j, _ = poly_divmod_mod(M_full, mod_j, p)
        # Extended Euclidean gcd(Q_j, mod_j) = 1:
        r0, r1 = mod_j, Q_j
        s0, s1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r2 = poly_divmod_mod(r0, r1, p)
            r0, r1 = r1, r2
            s0, s1 = s1, poly_sub_mod(s0, poly_mul_mod(q, s1, p), p)
        inv_c = pow(r0[0], p - 2, p)
        inv_Q = [(x * inv_c) % p for x in s0]
        _, idem = poly_divmod_mod(poly_mul_mod(res_j, inv_Q, p), mod_j, p)
        total = poly_add_mod(total, poly_mul_mod(idem, Q_j, p), p)
    _, total = poly_divmod_mod(total, M_full, p)
    return total, M_full


def verify_module_2():
    print("[Module 2] Verifying Two-Scale Taylor-Chain-Rule composition, reversion, and split-CRT...")
    rng = random.Random(20261216)
    p = 65537
    tests = 0
    for n in [16, 25, 37, 64]:
        for v in [1, 2, 3, 5, 10, n]:
            for _ in range(4):
                f = [rng.randrange(p) for _ in range(n)]
                if v == n:
                    g = [0] * n
                else:
                    g = [0] * v + [rng.randrange(1, p)] + [rng.randrange(p) for _ in range(n - v - 1)]
                got = two_scale_compose_mod(f, g, n, p)
                exp = naive_compose_mod(f, g, n, p)
                assert got == exp, f"Mismatch at n={n}, v={v}: {got} != {exp}"
                tests += 1

    # Verify Newton Power-Series Reversion using Two-Scale Composition:
    for n in [16, 32, 50]:
        for _ in range(5):
            g = [0, rng.randrange(1, p)] + [rng.randrange(p) for _ in range(n - 2)]
            h = newton_reversion_mod(g, n, p, two_scale_compose_mod)
            chk1 = naive_compose_mod(g, h, n, p)
            chk2 = naive_compose_mod(h, g, n, p)
            assert chk1 == [0, 1] and chk2 == [0, 1], f"Reversion failed at n={n}"
            tests += 1

    # Verify Split-Modulus Hermite-CRT Composition:
    for roots_mults in [[(3, 9), (11, 16), (27, 7)], [(1, 1), (2, 1), (5, 1), (9, 1), (14, 12)]]:
        n = sum(e for _, e in roots_mults)
        f = [rng.randrange(p) for _ in range(n)]
        g = [rng.randrange(p) for _ in range(n)]  # note g(0) need NOT be 0 here!
        got, M_poly = split_modulus_compose_mod(f, g, roots_mults, p)
        # Reference: compute f(g(X)) mod M_poly directly via Horner mod M_poly:
        ref = [0]
        for c in reversed(f):
            _, ref = poly_divmod_mod(poly_mul_mod(ref, g, p), M_poly, p)
            ref = poly_add_mod(ref, [c], p)
        assert got == ref, f"Split-modulus mismatch: {got} != {ref}"
        tests += 1

    print(f"  -> PASS: All {tests} exact tests of Two-Scale Composition, Reversion & Split-CRT succeeded.")


# ============================================================================
# Module 3: Characteristic-p Strided Frobenius Composition & Hasse Reversion (F_2, F_3)
# ============================================================================

def strided_frobenius_batch_compose_mod(f_list, g, n, p, s_stride=1):
    """
    Theorem 1.3: Strided Q = p^{s_stride} Frobenius block-matrix power-series composition
    over F_p (valid for p = 2, 3, ...), simultaneously evaluating [f(g(X)) mod X^n for f in f_list].
    Uses Z = X^Q decomposition:
      g(X)^r mod X^{Qm} = sum_{a=0}^{Q-1} X^a P_{r,a}(Z),
      [f(g(X))]_{[a]}(Z) = sum_{r=0}^{Q-1} H_{f,r}(Z) * P_{r,a}(Z) mod Z^m.
    """
    if n <= 0:
        return [[0] for _ in f_list]
    g = (list(g[:n]) + [0] * n)[:n]
    assert g[0] % p == 0
    if n == 1:
        return [[f[0] % p if f else 0] for f in f_list]

    Q = p ** s_stride
    if Q >= n:
        return [naive_compose_mod(f, g, n, p) for f in f_list]

    m = (n + Q - 1) // Q  # ceil(n / Q)
    J = len(f_list)

    # Split each f_j(Y) = sum_{r=0}^{Q-1} Y^r f_{j,r}(Y^Q) where deg(f_{j,r}) < m:
    sub_f_list = []
    for f in f_list:
        f_pad = list(f[:n]) + [0] * max(0, Q * m - len(f[:n]))
        for r in range(Q):
            sub_f_list.append(poly_trim([f_pad[r + Q * u] % p for u in range(m)]))

    # Over F_p, coeff^{p^s} == coeff by Fermat's Little Theorem! (Over general K of char p, raise to Q.)
    g_frob = poly_trim([pow(c, Q, p) for c in g[:m]])

    # Single batched recursive call at degree m = ceil(n / Q) on J * Q polynomials:
    H_flat = strided_frobenius_batch_compose_mod(sub_f_list, g_frob, m, p, s_stride=s_stride)
    # Reshape H_flat into J x Q table of degree-<m polynomials in Z = X^Q:
    H_mat = [[H_flat[j * Q + r] for r in range(Q)] for j in range(J)]

    # Compute g(X)^0, ..., g(X)^{Q-1} mod X^{Q*m} ONCE for the entire batch of J polynomials:
    N_pad = Q * m
    g_pows = [[1]]
    for _ in range(1, Q):
        g_pows.append(poly_mul_mod(g_pows[-1], g, p, trunc=N_pad))

    # Extract Q x Q polynomial matrix P_{r, a}(Z) of degree < m:
    P_mat = []
    for r in range(Q):
        gp = g_pows[r] + [0] * max(0, N_pad - len(g_pows[r]))
        row_P = [poly_trim([gp[a + Q * u] % p for u in range(m)]) for a in range(Q)]
        P_mat.append(row_P)

    # Polynomial matrix product C (J x Q) = H (J x Q) * P (Q x Q) mod Z^m:
    outputs = []
    for j in range(J):
        out_full = [0] * N_pad
        for a in range(Q):
            ca = [0]
            for r in range(Q):
                ca = poly_add_mod(ca, poly_mul_mod(H_mat[j][r], P_mat[r][a], p, trunc=m), p)
            for u, val in enumerate(ca[:m]):
                out_full[a + Q * u] = val % p
        outputs.append(poly_trim(out_full[:n]))
    return outputs


def frob_single_compose_wrapper(f, g, n, p):
    return strided_frobenius_batch_compose_mod([f], g, n, p, s_stride=2)[0]


def verify_module_3():
    print("[Module 3] Verifying Characteristic-p Strided Frobenius Composition & Hasse Reversion over F_2, F_3...")
    rng = random.Random(314159)
    count = 0
    for p, strides in [(2, [1, 2, 3]), (3, [1, 2])]:
        for s in strides:
            for n in [1, 7, 16, 33, 64]:
                J = 5
                f_list = [[rng.randrange(p) for _ in range(n)] for _ in range(J)]
                g = [0] + [rng.randrange(p) for _ in range(max(0, n - 1))]
                got = strided_frobenius_batch_compose_mod(f_list, g, n, p, s_stride=s)
                for j in range(J):
                    exp = naive_compose_mod(f_list[j], g, n, p)
                    assert got[j] == exp, f"Frobenius mismatch p={p}, s={s}, n={n}"
                    count += 1

        # Hasse-Newton Reversion in positive characteristic p in {2, 3}!
        for n in [8, 19, 32, 48]:
            for _ in range(8):
                g = [0, rng.randrange(1, p)] + [rng.randrange(p) for _ in range(n - 2)]
                h = newton_reversion_mod(g, n, p, frob_single_compose_wrapper)
                assert naive_compose_mod(g, h, n, p) == [0, 1], f"Char-{p} reversion g(h) failed!"
                assert naive_compose_mod(h, g, n, p) == [0, 1], f"Char-{p} reversion h(g) failed!"
                count += 1
    print(f"  -> PASS: All {count} positive-characteristic (F_2, F_3) composition & reversion tests succeeded.")


# ============================================================================
# Module 4: Characteristic-Free Lower-Bound Reductions (Convolution -> Comp / Rev)
# ============================================================================

def verify_module_4():
    print("[Module 4] Verifying characteristic-free reductions (Convolution -> Composition & Reversion)...")
    rng = random.Random(271828)
    for p in [2, 3, 5, 257]:
        for m in [4, 7, 10]:
            a = [rng.randrange(p) for _ in range(m)]
            b = [rng.randrange(p) for _ in range(m)]
            ab_exact = poly_mul_mod(a, b, p)

            # 1. Reduction to ONE power-series composition f(g(X)) mod X^n:
            # Universal stride q_s = p (so q_s * j + 1 == 1 mod p for every j!):
            # g(X) = X + X^M * B_strided(X), where B_strided(X) = sum_{i=0}^{m-1} b_i X^{p * i}
            # f(Y) = sum_{j=0}^{m-1} a_j Y^{p * j + 1}
            # Choose M = p * (2 * m) > p*(m-1) + p*(m-1) + 2, n = M + p*(2*m - 1) + 2.
            M = 2 * p * m + 2
            n_comp = 2 * M
            B_strided = [0] * (p * (m - 1) + 1)
            for i in range(m):
                B_strided[p * i] = b[i]
            g_comp = [0] * (M + len(B_strided))
            g_comp[1] = 1
            for idx, val in enumerate(B_strided):
                g_comp[M + idx] = val % p
            f_comp = [0] * (p * (m - 1) + 2)
            for j in range(m):
                f_comp[p * j + 1] = a[j] % p

            comp_out = naive_compose_mod(f_comp, g_comp, n_comp, p)
            # Extract [X^{M + p*k}] comp_out for k = 0 .. 2m - 2:
            recovered_comp = poly_trim([
                comp_out[M + p * k] if (M + p * k) < len(comp_out) else 0
                for k in range(2 * m - 1)
            ])
            assert recovered_comp == ab_exact, f"Comp lower-bound identity failed at p={p}, m={m}"

            # 2. Reduction to ONE monic power-series reversion g^{<-1>}(X) mod X^n (g'(0) = 1):
            # Use Frobenius-inert carrier stride S = 4 if p == 2 else p:
            # B_inert(X) = sum_{i=0}^{m-1} b_i X^{S * i} (so B_inert'(X) == 0 mod p AND (delta)^S = O(X^{S*M}) >= O(X^{3M+...})?
            # Wait: for p == 2, S = 4 gives delta^4 = O(X^{4M}); for p >= 3, S = p >= 3 gives delta^p = O(X^{3M})?
            # Wait: at p == 3, delta^3 starts at X^{3M}, while our signal ALSO starts at X^{3M}!
            # So pick S = p^2 (i.e. S = 4 for p=2, S = 9 for p=3, or simply S = 4 in char 0 / S = p^2 in char p >= 2 so S >= 4 ALWAYS!!)!
            # WAIT A SECOND! Look how clean S = p^2 (for p in {2, 3}, and S = p for p >= 5!) is:
            # Whenever S = p^e >= 4, delta(X)^S = O(X^{4M}), which NEVER touches degree [3M, 4M) !!
            if p in (2, 3):
                S = p * p  # 4 for p=2, 9 for p=3 -> both >= 4 and multiples of p!
                # Also choose M to be a power of p > 2 * S * m so h(X)^M == X^M mod X^{M^2} and h(X)^{2M} == X^{2M} mod X^{2 M^2}!
                M_rev = 1
                while M_rev <= 2 * S * m + 4:
                    M_rev *= p
            elif p == 5:
                S = 5  # >= 4!
                M_rev = 1
                while M_rev <= 2 * S * m + 4:
                    M_rev *= p
            else:
                # Large prime / char 0: simple g(X) = X - X^M * (a(X) + X^{2m} b(X))!
                # h(X) = X + X^M s(X) + X^{2M} s(X) s'(X) + O(X^{3M}) -> integrate s(X)s'(X) = (1/2)(s^2)'!
                M_rev = 6 * m + 4
                n_rev = 2 * M_rev + 4 * m + 2
                s_poly = [0] * (3 * m)
                for i in range(m):
                    s_poly[i] = a[i]
                    s_poly[2 * m + i] = b[i]
                g_rev = [0] * (M_rev + len(s_poly))
                g_rev[1] = 1
                for idx, val in enumerate(s_poly):
                    g_rev[M_rev + idx] = (-val) % p
                h_rev = newton_reversion_mod(g_rev, n_rev, p, naive_compose_mod)
                # By Lagrange inversion, h(X) = X + X^M s(X) + (1/2)(X^{2M} s(X)^2)' + O(X^{3M}).
                # Since [X^{2m + k}](s(X)^2) = 2 * [X^k](a(X)*b(X)) for k = 0..2m-2,
                # [X^{2*M_rev + 2m + k - 1}] h(X) = (2*M_rev + 2m + k) * [X^k](a(X)*b(X))!
                rec = []
                for k in range(2 * m - 1):
                    idx = 2 * M_rev + 2 * m + k - 1
                    val = h_rev[idx] if idx < len(h_rev) else 0
                    rec.append((val * pow(2 * M_rev + 2 * m + k, p - 2, p)) % p)
                assert poly_trim(rec) == ab_exact, f"Char-0 reversion reduction failed at m={m}"
                continue

            # Small characteristic p in {2, 3, 5} with S = p^e >= 4 and M_rev = p^k > 2*S*m + 4:
            n_rev = 3 * M_rev + 2 * S * m + 2
            B_inert = [0] * (S * (m - 1) + 1)
            for i in range(m):
                B_inert[S * i] = b[i] % p
            U_probe = [0] * (S * (m - 1) + 2)
            for j in range(m):
                U_probe[S * j + 1] = a[j] % p
            g_rev = [0] * n_rev
            g_rev[1] = 1
            for idx, val in enumerate(B_inert):
                g_rev[M_rev + idx] = (-val) % p
            for idx, val in enumerate(U_probe):
                g_rev[2 * M_rev + idx] = (-val) % p

            h_rev = newton_reversion_mod(g_rev, n_rev, p, frob_single_compose_wrapper)
            rec_rev = poly_trim([
                h_rev[3 * M_rev + S * k] if (3 * M_rev + S * k) < len(h_rev) else 0
                for k in range(2 * m - 1)
            ])
            assert rec_rev == ab_exact, f"Small-char reversion identity failed at p={p}, m={m}: {rec_rev} != {ab_exact}"
    print("  -> PASS: Characteristic-free lower-bound reductions verified for p in {2, 3, 5, 257}!")


# ============================================================================
# Module 5: Noncommutative Matrix Power-Series Composition in M_n(K)[X]/(X^d)
# ============================================================================

def mat_poly_add(A, B, p):
    n = len(A)
    return [[poly_add_mod(A[i][j], B[i][j], p) for j in range(n)] for i in range(n)]


def mat_poly_mul(A, B, d, p):
    n = len(A)
    C = [[[0] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            for j in range(n):
                C[i][j] = poly_add_mod(C[i][j], poly_mul_mod(A[i][k], B[k][j], p, trunc=d), p)
    return C


def brent_kung_scalar_on_matrix(f, G, d, p):
    """Scalar f(Y) in K[Y]_{<d} evaluated at noncommuting G(X) in X M_n(K)[X]_{<d}."""
    n = len(G)
    m1 = max(1, int(math.isqrt(d)))
    m2 = (d + m1 - 1) // m1
    I_mat = [[[1] if i == j else [0] for j in range(n)] for i in range(n)]
    baby = [I_mat]
    for _ in range(1, m1):
        baby.append(mat_poly_mul(baby[-1], G, d, p))
    G_step = mat_poly_mul(baby[-1], G, d, p)

    # Rectangular scalar MM: A (m2 x m1) * B (m1 x (n*n*d))
    A = [[f[q * m1 + r] % p if (q * m1 + r) < len(f) else 0 for r in range(m1)] for q in range(m2)]
    cols = n * n * d
    B = [[0] * cols for _ in range(m1)]
    for r in range(m1):
        for i in range(n):
            for j in range(n):
                poly = baby[r][i][j]
                base = (i * n + j) * d
                for t, val in enumerate(poly[:d]):
                    B[r][base + t] = val % p
    C = [[sum(A[q][r] * B[r][c] for r in range(m1)) % p for c in range(cols)] for q in range(m2)]

    # Unpack into m2 matrix polynomials and run right-Horner giant steps:
    blocks = []
    for q in range(m2):
        Mq = [[[0] * d for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                base = (i * n + j) * d
                Mq[i][j] = poly_trim(C[q][base:base + d])
        blocks.append(Mq)

    res = [[[0] for _ in range(n)] for _ in range(n)]
    for Mq in reversed(blocks):
        res = mat_poly_mul(res, G_step, d, p)
        res = mat_poly_add(res, Mq, p)
    return res


def brent_kung_matrix_on_matrix(F_coeffs, G, d, p):
    """Matrix-coefficient F(Y) = sum_{k=0}^{d-1} F_k Y^k evaluated from the right at G(X) mod X^d."""
    n = len(G)
    m1 = max(1, int(math.isqrt(d)))
    m2 = (d + m1 - 1) // m1
    I_mat = [[[1] if i == j else [0] for j in range(n)] for i in range(n)]
    baby = [I_mat]
    for _ in range(1, m1):
        baby.append(mat_poly_mul(baby[-1], G, d, p))
    G_step = mat_poly_mul(baby[-1], G, d, p)

    # Stacked Rectangular MM: A ((m2*n) x (m1*n)) * B ((m1*n) x (d*n))
    A = [[0] * (m1 * n) for _ in range(m2 * n)]
    for q in range(m2):
        for r in range(m1):
            idx = q * m1 + r
            if idx < len(F_coeffs):
                Fk = F_coeffs[idx]
                for i in range(n):
                    for k in range(n):
                        A[q * n + i][r * n + k] = Fk[i][k] % p

    B = [[0] * (d * n) for _ in range(m1 * n)]
    for r in range(m1):
        for k in range(n):
            for j in range(n):
                poly = baby[r][k][j]
                for t, val in enumerate(poly[:d]):
                    B[r * n + k][t * n + j] = val % p

    C = [
        [sum(A[row][mid] * B[mid][col] for mid in range(m1 * n)) % p for col in range(d * n)]
        for row in range(m2 * n)
    ]

    blocks = []
    for q in range(m2):
        Mq = [[[0] for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                Mq[i][j] = poly_trim([C[q * n + i][t * n + j] for t in range(d)])
        blocks.append(Mq)

    res = [[[0] for _ in range(n)] for _ in range(n)]
    for Mq in reversed(blocks):
        res = mat_poly_mul(res, G_step, d, p)
        res = mat_poly_add(res, Mq, p)
    return res


def verify_module_5():
    print("[Module 5] Verifying Noncommutative Matrix Power-Series Composition & Phase Transition...")
    # 1. Exact phase-transition threshold theta_* = (sqrt(3) - 1)/4 and gap 1/(16(theta+1)):
    theta_star = (math.sqrt(3.0) - 1.0) / 4.0
    lhs = 2.25 * theta_star + 1.5
    rhs = omega_rect(2.0 * theta_star + 1.0, 0.5, 0.5)
    assert abs(lhs - rhs) < 1e-12, f"Phase transition mismatch: {lhs} vs {rhs}"

    for th in [Fraction(0, 1), Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(3, 1)]:
        mm_full = omega_rect_exact(th + 1, th + Fraction(1, 2), th + Fraction(1, 2))
        bg_full = Fraction(9, 4) * th + Fraction(3, 2)
        assert mm_full - bg_full == Fraction(1, 16 * (th + 1))

    # 2. Functional verification over F_2 and F_257:
    rng = random.Random(161803)
    for p in [2, 257]:
        n, d = 3, 11
        G = [[([0] + [rng.randrange(p) for _ in range(d - 1)]) for _ in range(n)] for _ in range(n)]
        f = [rng.randrange(p) for _ in range(d)]
        got_scal = brent_kung_scalar_on_matrix(f, G, d, p)
        # Reference Horner:
        ref_scal = [[[0] for _ in range(n)] for _ in range(n)]
        for c in reversed(f):
            ref_scal = mat_poly_mul(ref_scal, G, d, p)
            diag_c = [[[c % p] if i == j else [0] for j in range(n)] for i in range(n)]
            ref_scal = mat_poly_add(ref_scal, diag_c, p)
        assert got_scal == ref_scal, f"Scalar-on-matrix mismatch over F_{p}"

        F_coeffs = [[[rng.randrange(p) for _ in range(n)] for _ in range(n)] for _ in range(d)]
        got_mat = brent_kung_matrix_on_matrix(F_coeffs, G, d, p)
        ref_mat = [[[0] for _ in range(n)] for _ in range(n)]
        for Fk in reversed(F_coeffs):
            ref_mat = mat_poly_mul(ref_mat, G, d, p)
            Fk_poly = [[[Fk[i][j] % p] for j in range(n)] for i in range(n)]
            ref_mat = mat_poly_add(ref_mat, Fk_poly, p)
        assert got_mat == ref_mat, f"Matrix-on-matrix mismatch over F_{p}"

    # 3. Explicit noncommutative counterexample showing (G(X)^2)' != 2 G(X) G'(X):
    G_nc = [[ [0, 1], [0, 0, 1] ], [ [0, 0, 1], [0] ]]  # G_1 = [[1,0],[0,0]], G_2 = [[0,1],[1,0]]
    G_sq = mat_poly_mul(G_nc, G_nc, 5, 257)
    G_prime = [[poly_deriv_mod(G_nc[i][j], 257) for j in range(2)] for i in range(2)]
    d_Gsq = [[poly_deriv_mod(G_sq[i][j], 257) for j in range(2)] for i in range(2)]
    two_GGp = mat_poly_mul(G_nc, G_prime, 4, 257)
    two_GGp = [[[(2 * x) % 257 for x in two_GGp[i][j]] for j in range(2)] for i in range(2)]
    assert d_Gsq != two_GGp, "Expected noncommutative Fréchet discrepancy!"
    print("  -> PASS: Noncommutative matrix series algorithms, phase transition theta_*, and Fréchet gap verified.")


# ============================================================================
# Module 6: Single-Layer Bilinear Convolution Fusion over F_2[X] + Newton Inversion
# ============================================================================

def f2_conv3_encode(u):
    """
    Exact 6-slot bilinear encoder over F_2 for multiplying two degree-<3 polynomials
    (output degree < 5, where F_2 has ONLY 2 evaluation points 0 and 1!).
    Uses CRT modulo X, (X+1), X^2+X+1, and X+infty (leading term), needing R(3) = 6
    scalar F_2 multiplications!
    """
    u0, u1, u2 = (u + [0, 0, 0])[:3]
    # Slots:
    # s0: u(0) = u0
    # s1: u(1) = u0 ^ u1 ^ u2
    # s2: u2 (coeff at infinity)
    # For mod (X^2 + X + 1): rem is (u0 ^ u2) + (u1 ^ u2) X; Karatsuba on 2-term F_2 poly uses 3 slots:
    a0 = u0 ^ u2
    a1 = u1 ^ u2
    return [u0 & 1, (u0 ^ u1 ^ u2) & 1, u2 & 1, a0 & 1, a1 & 1, (a0 ^ a1) & 1]


def f2_conv3_decode(w):
    """Exact F_2 linear decoder from the 6 pointwise products w[0..5] to c[0..4] = u(X)*v(X) over F_2."""
    p0, p1, p4, k0, k1, k01 = w
    # Product mod (X^2 + X + 1) is r0 + r1 X where:
    # (a0 + a1 X)(b0 + b1 X) = k0 + (k01 ^ k0 ^ k1) X + k1 X^2 == (k0 ^ k1) + (k01 ^ k0) X mod (X^2+X+1)
    r0 = k0 ^ k1
    r1 = k01 ^ k0
    # Write c(X) = c0 + c1 X + c2 X^2 + c3 X^3 + c4 X^4.
    # Known: c0 = p0, c4 = p4, c0^c1^c2^c3^c4 = p1.
    # Also c(X) mod (X^2 + X + 1):
    # X^0 = 1, X^1 = X, X^2 = 1 + X, X^3 = 1, X^4 = X mod (X^2 + X + 1)!
    # Hence r0 = c0 ^ c2 ^ c3  and  r1 = c1 ^ c2 ^ c4!
    # From p1 = c0 ^ c1 ^ c2 ^ c3 ^ c4 = r0 ^ c1 ^ c4  =>  c1 = p1 ^ r0 ^ c4!
    c0 = p0
    c4 = p4
    c1 = p1 ^ r0 ^ c4
    c2 = r1 ^ c1 ^ c4
    c3 = r0 ^ c0 ^ c2
    return poly_trim([c0 & 1, c1 & 1, c2 & 1, c3 & 1, c4 & 1])


def strassen_2x2_f2(A, B):
    """Strassen's 7-multiplication bilinear 2x2 scalar matrix product over F_2."""
    a11, a12 = A[0][0], A[0][1]
    a21, a22 = A[1][0], A[1][1]
    b11, b12 = B[0][0], B[0][1]
    b21, b22 = B[1][0], B[1][1]
    m1 = (a11 ^ a22) & (b11 ^ b22)
    m2 = (a21 ^ a22) & b11
    m3 = a11 & (b12 ^ b22)
    m4 = a22 & (b21 ^ b11)
    m5 = (a11 ^ a12) & b22
    m6 = (a21 ^ a11) & (b11 ^ b12)
    m7 = (a12 ^ a22) & (b21 ^ b22)
    c11 = m1 ^ m4 ^ m5 ^ m7
    c12 = m3 ^ m5
    c21 = m2 ^ m4
    c22 = m1 ^ m2 ^ m3 ^ m6
    return [[c11, c12], [c21, c22]]


def strassen_4x4_fused_poly_f2(A_poly, B_poly):
    """
    Theorem 1.5 demonstration over F_2:
    Multiply two 4x4 matrices of degree-<3 polynomials over F_2 by encoding each of
    the 16+16 entries ONCE into R(3)=6 slots, running 2-level Strassen (7^2 = 49 scalar
    AND gates per slot -> 49 * 6 = 294 scalar F_2 multiplications total, vs 64*9 = 576
    naive!), and decoding the 16 output entries ONCE!
    """
    encA = [[f2_conv3_encode(A_poly[i][j]) for j in range(4)] for i in range(4)]
    encB = [[f2_conv3_encode(B_poly[i][j]) for j in range(4)] for i in range(4)]

    def strassen_4x4_scalar(M, N):
        # Block 2x2 Strassen calling strassen_2x2_f2 (7 * 7 = 49 scalar ANDs!)
        def blk(X, r0, c0):
            return [[X[r0 + r][c0 + c] for c in range(2)] for r in range(2)]
        def badd(U, V):
            return [[U[r][c] ^ V[r][c] for c in range(2)] for r in range(2)]
        A11, A12, A21, A22 = blk(M, 0, 0), blk(M, 0, 2), blk(M, 2, 0), blk(M, 2, 2)
        B11, B12, B21, B22 = blk(N, 0, 0), blk(N, 0, 2), blk(N, 2, 0), blk(N, 2, 2)
        M1 = strassen_2x2_f2(badd(A11, A22), badd(B11, B22))
        M2 = strassen_2x2_f2(badd(A21, A22), B11)
        M3 = strassen_2x2_f2(A11, badd(B12, B22))
        M4 = strassen_2x2_f2(A22, badd(B21, B11))
        M5 = strassen_2x2_f2(badd(A11, A12), B22)
        M6 = strassen_2x2_f2(badd(A21, A11), badd(B11, B12))
        M7 = strassen_2x2_f2(badd(A12, A22), badd(B21, B22))
        C11 = badd(badd(M1, M4), badd(M5, M7))
        C12 = badd(M3, M5)
        C21 = badd(M2, M4)
        C22 = badd(badd(M1, M2), badd(M3, M6))
        out = [[0] * 4 for _ in range(4)]
        for r in range(2):
            for c in range(2):
                out[r][c] = C11[r][c]
                out[r][c + 2] = C12[r][c]
                out[r + 2][c] = C21[r][c]
                out[r + 2][c + 2] = C22[r][c]
        return out

    slot_outs = []
    for s in range(6):
        Ms = [[encA[i][j][s] for j in range(4)] for i in range(4)]
        Ns = [[encB[i][j][s] for j in range(4)] for i in range(4)]
        slot_outs.append(strassen_4x4_scalar(Ms, Ns))

    return [
        [f2_conv3_decode([slot_outs[s][i][j] for s in range(6)]) for j in range(4)]
        for i in range(4)
    ]


def mat_series_inv_mod(A, d, p):
    """Newton matrix power-series inversion A(X)^{-1} mod X^d over F_p (A(0) = I_n)."""
    n = len(A)
    U = [[[1] if i == j else [0] for j in range(n)] for i in range(n)]
    m = 1
    while m < d:
        m2 = min(d, 2 * m)
        AU = mat_poly_mul(A, U, m2, p)
        twoI_minus_AU = [
            [poly_sub_mod([2 % p] if i == j else [0], AU[i][j], p) for j in range(n)]
            for i in range(n)
        ]
        U = mat_poly_mul(U, twoI_minus_AU, m2, p)
        m = m2
    return U


def verify_module_6():
    print("[Module 6] Verifying F_2 Single-Layer Bilinear Encoder Fusion & Matrix Newton Inversion...")
    rng = random.Random(424242)
    for _ in range(30):
        A = [[[rng.randrange(2) for _ in range(3)] for _ in range(4)] for _ in range(4)]
        B = [[[rng.randrange(2) for _ in range(3)] for _ in range(4)] for _ in range(4)]
        got = strassen_4x4_fused_poly_f2(A, B)
        ref = mat_poly_mul(A, B, 5, 2)
        assert got == ref, "Fused Strassen + F_2 bilinear encoder mismatch!"

    # Verify Newton matrix power-series inversion over F_2 and F_17:
    for p in [2, 17]:
        n, d = 4, 13
        A = [
            [([1 if i == j else 0] + [rng.randrange(p) for _ in range(d - 1)]) for j in range(n)]
            for i in range(n)
        ]
        A_inv = mat_series_inv_mod(A, d, p)
        prod = mat_poly_mul(A, A_inv, d, p)
        I_mat = [[[1] if i == j else [0] for j in range(n)] for i in range(n)]
        assert prod == I_mat, f"Newton matrix series inversion failed over F_{p}!"
    # Verify Characteristic-2 Bluestein Chirp Matrix Reduction A(X)*(b0(X)*I_n) -> n^2 independent order-9 DFTs over F_{64}:
    MOD_POLY = 0b1000011  # z^6 + z + 1 over F_2
    def gf64_mul(x0, y0):
        res = 0
        for bit in range(6):
            if (y0 >> bit) & 1:
                res ^= (x0 << bit)
        for bit in range(11, 5, -1):
            if (res >> bit) & 1:
                res ^= (MOD_POLY << (bit - 6))
        return res

    def gf64_pow(x0, e0):
        e0 %= 63
        res, base = 1, x0
        while e0 > 0:
            if e0 & 1:
                res = gf64_mul(res, base)
            base = gf64_mul(base, base)
            e0 >>= 1
        return res

    m_dft = 9
    omega_9 = gf64_pow(2, 63 // m_dft)
    eta_9 = gf64_pow(omega_9, (m_dft + 1) // 2)
    b0_chirp = [gf64_pow(eta_9, s * s) for s in range(2 * m_dft - 1)]
    n_dft = 3
    sig = [[[rng.randrange(64) for _ in range(m_dft)] for _ in range(n_dft)] for _ in range(n_dft)]
    A_chirp = [
        [[gf64_mul(gf64_pow(eta_9, -((m_dft - 1 - k) ** 2)), sig[i][j][m_dft - 1 - k]) for k in range(m_dft)]
         for j in range(n_dft)]
        for i in range(n_dft)
    ]
    for i in range(n_dft):
        for j in range(n_dft):
            prod_ij = [0] * (3 * m_dft - 2)
            for ia, ca in enumerate(A_chirp[i][j]):
                for ib, cb in enumerate(b0_chirp):
                    prod_ij[ia + ib] ^= gf64_mul(ca, cb)
            for u in range(m_dft):
                got_dft = gf64_mul(gf64_pow(eta_9, -(u * u)), prod_ij[m_dft - 1 + u])
                exp_dft = 0
                for v in range(m_dft):
                    exp_dft ^= gf64_mul(gf64_pow(omega_9, u * v), sig[i][j][v])
                assert got_dft == exp_dft, "Char-2 Bluestein chirp DFT reduction failed!"

    print("  -> PASS: F_2 bilinear encoder fusion (294 ANDs), F_2 matrix series inversion, and F_{64} Bluestein DFT reduction verified.")


# ============================================================================
# Module 7: Gate-Level Baur-Strassen Automatic Differentiation on det M(X)
# ============================================================================

class DivisionFreeCircuit:
    """Explicit fan-in-2 division-free arithmetic circuit DAG supporting Baur-Strassen AD."""
    def __init__(self, p):
        self.p = p
        self.nodes = []  # ('in', name) | ('const', val) | ('add', u, v) | ('sub', u, v) | ('mul', u, v)
        self.input_idx = {}

    def add_input(self, name):
        idx = len(self.nodes)
        self.nodes.append(('in', name))
        self.input_idx[name] = idx
        return idx

    def const(self, val):
        idx = len(self.nodes)
        self.nodes.append(('const', val % self.p))
        return idx

    def add(self, u, v):
        idx = len(self.nodes)
        self.nodes.append(('add', u, v))
        return idx

    def sub(self, u, v):
        idx = len(self.nodes)
        self.nodes.append(('sub', u, v))
        return idx

    def mul(self, u, v):
        idx = len(self.nodes)
        self.nodes.append(('mul', u, v))
        return idx

    def gate_count(self):
        return sum(1 for op in self.nodes if op[0] in ('add', 'sub', 'mul'))

    def eval(self, env, out_nodes):
        vals = [0] * len(self.nodes)
        p = self.p
        for idx, node in enumerate(self.nodes):
            kind = node[0]
            if kind == 'in':
                vals[idx] = env[node[1]] % p
            elif kind == 'const':
                vals[idx] = node[1]
            elif kind == 'add':
                vals[idx] = (vals[node[1]] + vals[node[2]]) % p
            elif kind == 'sub':
                vals[idx] = (vals[node[1]] - vals[node[2]]) % p
            elif kind == 'mul':
                vals[idx] = (vals[node[1]] * vals[node[2]]) % p
        return [vals[o] for o in out_nodes]

    def baur_strassen_gradient(self, target_out, wrt_names):
        """
        Appends reverse-mode adjoint gates for target_out to a copy of self!
        Each original arithmetic gate adds AT MOST 4 new division-free gates:
          - add(u, v): adj[u] += adj[i], adj[v] += adj[i]  (<= 2 add gates)
          - sub(u, v): adj[u] += adj[i], adj[v] -= adj[i]  (<= 2 add/sub gates)
          - mul(u, v): adj[u] += adj[i]*v, adj[v] += adj[i]*u (2 mul + <= 2 add gates = 4 gates!)
        Total circuit size = S_orig + <= 4 * S_orig <= 5 * S_orig!
        """
        C = DivisionFreeCircuit(self.p)
        C.nodes = list(self.nodes)
        C.input_idx = dict(self.input_idx)
        orig_len = len(self.nodes)

        adj = [None] * orig_len
        adj[target_out] = C.const(1)

        def acc_add(cur, term):
            return term if cur is None else C.add(cur, term)

        def acc_sub(cur, term):
            if cur is None:
                z = C.const(0)
                return C.sub(z, term)
            return C.sub(cur, term)

        for i in range(orig_len - 1, -1, -1):
            ai = adj[i]
            if ai is None:
                continue
            node = self.nodes[i]
            kind = node[0]
            if kind == 'add':
                u, v = node[1], node[2]
                adj[u] = acc_add(adj[u], ai)
                adj[v] = acc_add(adj[v], ai)
            elif kind == 'sub':
                u, v = node[1], node[2]
                adj[u] = acc_add(adj[u], ai)
                adj[v] = acc_sub(adj[v], ai)
            elif kind == 'mul':
                u, v = node[1], node[2]
                adj[u] = acc_add(adj[u], C.mul(ai, v))
                adj[v] = acc_add(adj[v], C.mul(ai, u))

        zero_node = C.const(0)
        grad_nodes = {}
        for name in wrt_names:
            g_node = adj[self.input_idx[name]]
            grad_nodes[name] = zero_node if g_node is None else g_node
        return C, grad_nodes


def build_poly_det_circuit(n, d, p):
    """Builds a division-free circuit computing all coefficients of det M(X) for M in F[X]^{3n x 3n}_{<d}."""
    N = 3 * n
    C = DivisionFreeCircuit(p)
    zero = C.const(0)
    one = C.const(1)

    # Build M(X) = [[I_n, U(X), 0], [0, I_n, V(X)], [W(X), 0, I_n]]:
    M = [[[zero] for _ in range(N)] for _ in range(N)]
    for i in range(N):
        M[i][i] = [one]
    for i in range(n):
        for j in range(n):
            M[i][n + j] = [C.add_input(('U', i, j, r)) for r in range(d)]
            M[n + i][2 * n + j] = [C.add_input(('V', i, j, r)) for r in range(d)]
            M[2 * n + i][j] = [C.add_input(('W', i, j, r)) for r in range(d)]

    def cpoly_add(P, Q):
        L = max(len(P), len(Q))
        out = []
        for t in range(L):
            if t < len(P) and t < len(Q):
                out.append(C.add(P[t], Q[t]))
            elif t < len(P):
                out.append(P[t])
            else:
                out.append(Q[t])
        return out

    def cpoly_sub(P, Q):
        L = max(len(P), len(Q))
        out = []
        for t in range(L):
            if t < len(P) and t < len(Q):
                out.append(C.sub(P[t], Q[t]))
            elif t < len(P):
                out.append(P[t])
            else:
                out.append(C.sub(zero, Q[t]))
        return out

    def cpoly_mul(P, Q):
        out = [None] * (len(P) + len(Q) - 1)
        for a, pa in enumerate(P):
            for b, qb in enumerate(Q):
                pr = C.mul(pa, qb)
                out[a + b] = pr if out[a + b] is None else C.add(out[a + b], pr)
        return out

    # Cofactor expansion with memoization on submatrix column masks (builds a valid division-free DAG for det M(X)):
    memo = {}

    def det_dag(row, col_mask):
        if row == N:
            return [one]
        if (row, col_mask) in memo:
            return memo[(row, col_mask)]
        res = None
        sign = 0
        for col in range(N):
            if (col_mask >> col) & 1:
                sub_det = det_dag(row + 1, col_mask ^ (1 << col))
                term = cpoly_mul(M[row][col], sub_det)
                if res is None:
                    res = term if sign % 2 == 0 else cpoly_sub([zero], term)
                else:
                    res = cpoly_add(res, term) if sign % 2 == 0 else cpoly_sub(res, term)
                sign += 1
        memo[(row, col_mask)] = res
        return res

    det_coeffs = det_dag(0, (1 << N) - 1)
    return C, det_coeffs


def verify_module_7():
    print("[Module 7] Verifying Gate-Level Baur-Strassen 10*S Reduction (det M(X) -> U(X)*V(X))...")
    rng = random.Random(98765)
    for p in [2, 17, 257]:
        n, d = 2, 3  # 3n x 3n = 6x6 polynomial matrix of degree < 3!
        C_det, det_outs = build_poly_det_circuit(n, d, p)
        S_orig = C_det.gate_count()
        w_names = [('W', k, i, u) for k in range(n) for i in range(n) for u in range(d)]

        # Differentiate [X^{d-1}] det M(X) and [X^{2d-2}] det M(X):
        C1, grad1 = C_det.baur_strassen_gradient(det_outs[d - 1], w_names)
        C2, grad2 = C_det.baur_strassen_gradient(det_outs[2 * d - 2], w_names)
        S_grad_total = (C1.gate_count() - S_orig) + (C2.gate_count() - S_orig) + S_orig
        assert C1.gate_count() <= 5 * S_orig + len(w_names) + 4
        assert S_grad_total <= 10 * S_orig, f"Exceeded 10*S bound: {S_grad_total} > {10*S_orig}"

        # Test on 10 random polynomial matrix pairs (U(X), V(X)) over F_p with W(X) := 0!
        for _ in range(10):
            U = [[[rng.randrange(p) for _ in range(d)] for _ in range(n)] for _ in range(n)]
            V = [[[rng.randrange(p) for _ in range(d)] for _ in range(n)] for _ in range(n)]
            env = {}
            for i in range(n):
                for j in range(n):
                    for r in range(d):
                        env[('U', i, j, r)] = U[i][j][r]
                        env[('V', i, j, r)] = V[i][j][r]
                        env[('W', i, j, r)] = 0  # specialize W(X) = 0!

            # Exact reference product UV (degree < 2d - 1):
            UV_ref = mat_poly_mul(U, V, 2 * d - 1, p)

            # Evaluate Baur-Strassen synthesized circuits C1 and C2:
            out1_nodes = [grad1[('W', k, i, d - 1 - t)] for i in range(n) for k in range(n) for t in range(d)]
            out2_nodes = [grad2[('W', k, i, 2 * d - 2 - t)] for i in range(n) for k in range(n) for t in range(d - 1, 2 * d - 1)]
            vals1 = C1.eval(env, out1_nodes)
            vals2 = C2.eval(env, out2_nodes)

            ptr1, ptr2 = 0, 0
            for i in range(n):
                for k in range(n):
                    rec_poly = [0] * (2 * d - 1)
                    for t in range(d):
                        rec_poly[t] = vals1[ptr1]
                        ptr1 += 1
                    for t in range(d - 1, 2 * d - 1):
                        val_hi = vals2[ptr2]
                        ptr2 += 1
                        if t == d - 1:
                            assert rec_poly[t] == val_hi, "Overlap degree d-1 mismatch!"
                        rec_poly[t] = val_hi
                    assert poly_trim(rec_poly) == UV_ref[i][k], f"Baur-Strassen UV mismatch over F_{p}!"
    print(f"  -> PASS: Gate-level Baur-Strassen circuit (size {S_grad_total} <= 10*{S_orig}) recovered U(X)*V(X) over F_2, F_17, F_257!")


# ============================================================================
# Module 8: Monomial-Basis Single-Branch Schur Determinant (Generic & Concrete F_2)
# ============================================================================

def m_basis_one_tracked(F_const, rdeg, p):
    m = len(F_const)
    k = len(F_const[0])
    order = sorted(range(m), key=lambda i: (rdeg[i], i))
    M = [[[1 if i == j else 0] for j in range(m)] for i in range(m)]
    rows = [list(F_const[i]) for i in range(m)]
    pivots = {}
    new_rdeg = list(rdeg)
    det_coeff = 1
    det_xexp = 0
    for idx in order:
        r = rows[idx]
        for col, prow in pivots.items():
            if r[col] != 0:
                factor = r[col]
                for c in range(k):
                    r[c] = (r[c] - factor * rows[prow][c]) % p
                for j in range(m):
                    M[idx][j] = poly_sub_mod(M[idx][j], [(factor * x) % p for x in M[prow][j]], p)
        pcol = next((c for c in range(k) if r[c] != 0), None)
        if pcol is not None:
            inv = pow(r[pcol], p - 2, p)
            det_coeff = (det_coeff * inv) % p
            for c in range(k):
                r[c] = (r[c] * inv) % p
            for j in range(m):
                M[idx][j] = [(x * inv) % p for x in M[idx][j]]
            pivots[pcol] = idx
    for col, prow in pivots.items():
        for j in range(m):
            if not (len(M[prow][j]) == 1 and M[prow][j][0] == 0):
                M[prow][j] = [0] + M[prow][j]
        new_rdeg[prow] += 1
        det_xexp += 1
    return M, new_rdeg, det_coeff, det_xexp


def pmat_mul_gen(A, B, p, trunc=None):
    r, s, c = len(A), len(B), len(B[0])
    C = [[[0] for _ in range(c)] for _ in range(r)]
    for i in range(r):
        for k in range(s):
            if len(A[i][k]) == 1 and A[i][k][0] == 0:
                continue
            for j in range(c):
                prod = poly_mul_mod(A[i][k], B[k][j], p, trunc=trunc)
                C[i][j] = poly_add_mod(C[i][j], prod, p)
    return C


def pm_basis_tracked(F_mat, sigma, rdeg, p):
    if sigma == 1:
        F0 = [[F_mat[i][j][0] if len(F_mat[i][j]) > 0 else 0 for j in range(len(F_mat[0]))] for i in range(len(F_mat))]
        return m_basis_one_tracked(F0, rdeg, p)
    s1 = sigma // 2
    s2 = sigma - s1
    F_low = [[poly_trim(F_mat[i][j][:s1]) for j in range(len(F_mat[0]))] for i in range(len(F_mat))]
    M1, rdeg1, c1, e1 = pm_basis_tracked(F_low, s1, rdeg, p)
    MF = pmat_mul_gen(M1, F_mat, p, trunc=sigma)
    F_high = [[poly_trim(MF[i][j][s1:]) if len(MF[i][j]) > s1 else [0] for j in range(len(F_mat[0]))] for i in range(len(F_mat))]
    M2, rdeg2, c2, e2 = pm_basis_tracked(F_high, s2, rdeg1, p)
    return pmat_mul_gen(M2, M1, p), rdeg2, (c1 * c2) % p, e1 + e2


def perm_sign(perm):
    inv = 0
    for i in range(len(perm)):
        for j in range(i + 1, len(perm)):
            if perm[i] > perm[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def det_slow_poly(A, p):
    n = len(A)
    if n == 1:
        return poly_trim(A[0][0])
    res = [0]
    for j in range(n):
        if len(A[0][j]) == 1 and A[0][j][0] == 0:
            continue
        sub = [[A[r][c] for c in range(n) if c != j] for r in range(1, n)]
        term = poly_mul_mod(A[0][j], det_slow_poly(sub, p), p)
        res = poly_add_mod(res, term, p) if j % 2 == 0 else poly_sub_mod(res, term, p)
    return res


def scalar_det_mod(C0, p):
    """Gaussian elimination scalar determinant over F_p."""
    n = len(C0)
    M = [[C0[i][j] % p for j in range(n)] for i in range(n)]
    det = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = (-det) % p
        det = (det * M[col][col]) % p
        inv = pow(M[col][col], p - 2, p)
        for r in range(col + 1, n):
            if M[r][col]:
                fac = (M[r][col] * inv) % p
                for c in range(col, n):
                    M[r][c] = (M[r][c] - fac * M[col][c]) % p
    return det


def det_single_branch_generic(A, d, p):
    """
    Theorem 1.6 (Formal/Generic Single-Branch Scalar-Schur Collapse at sigma = 2d - 1):
    Verifies that at sigma = 2d - 1, X^{-sigma} P(X) F_col(X) = C_0 has DEGREE ZERO
    and h*sigma - K_M == 0, so ONLY ONE polynomial-matrix determinant recursion
    of size (n/2, 2d - 1) is executed!
    """
    n = len(A)
    if n == 1:
        return poly_trim(A[0][0])
    assert n % 2 == 0
    h = n // 2
    sigma = max(1, 2 * d - 1)
    F_col = [[A[i][j] for j in range(h)] for i in range(n)]
    A_right = [[A[i][h + j] for j in range(h)] for i in range(n)]
    M, rdeg, det_c, det_e = pm_basis_tracked(F_col, sigma, [0] * n, p)
    MF = pmat_mul_gen(M, F_col, p)
    zero_rows = [i for i in range(n) if all(len(MF[i][j]) == 1 and MF[i][j][0] == 0 for j in range(h))]
    nonzero_rows = [i for i in range(n) if i not in zero_rows]
    if len(zero_rows) != h or det_e != h * sigma:
        return None  # non-generic rank profile
    # Verify exact degree-zero collapse of X^{-sigma} * P * F_col!
    C0 = []
    for r in nonzero_rows:
        row_scalars = []
        for j in range(h):
            poly = MF[r][j]
            if len(poly) == 1 and poly[0] == 0:
                row_scalars.append(0)
            else:
                assert poly_deg(poly) == sigma, f"Expected exact degree {sigma}, got {poly_deg(poly)}"
                assert all(poly[t] == 0 for t in range(sigma))
                row_scalars.append(poly[sigma])
        C0.append(row_scalars)

    det_C0 = scalar_det_mod(C0, p)  # SCALAR determinant (degree 0)!!
    N_mat = [[M[r][j] for j in range(n)] for r in zero_rows]
    NA_right = pmat_mul_gen(N_mat, A_right, p)
    # Verify degree bound < 2d - 1 on single recursive branch:
    for i in range(h):
        for j in range(h):
            assert poly_deg(NA_right[i][j]) < 2 * d - 1
    det_rec = det_single_branch_generic(NA_right, max(1, 2 * d - 1), p)
    if det_rec is None:
        return None
    sgn = perm_sign(nonzero_rows + zero_rows) % p
    scale = (sgn * pow(det_c, p - 2, p) * det_C0) % p
    return poly_trim([(x * scale) % p for x in det_rec])


def det_monomial_basis_any(A, p):
    """Concrete division-free Monomial-Basis Schur Determinant over ANY F_p (including F_2)."""
    n = len(A)
    if n == 1:
        return poly_trim(A[0][0])
    h = n // 2
    d_left = max(1, 1 + max(poly_deg(A[i][j]) for i in range(n) for j in range(h)))
    F_col = [[A[i][j] for j in range(h)] for i in range(n)]
    A_right = [[A[i][h + j] for j in range(n - h)] for i in range(n)]
    sigma = max(1, (h + 1) * d_left)
    M, _, det_c, det_e = pm_basis_tracked(F_col, sigma, [0] * n, p)
    MF = pmat_mul_gen(M, F_col, p)
    zero_rows = [i for i in range(n) if all(len(MF[i][j]) == 1 and MF[i][j][0] == 0 for j in range(h))]
    nonzero_rows = [i for i in range(n) if i not in zero_rows]
    if len(zero_rows) > n - h:
        return [0]
    PF_shifted = [
        [poly_trim(MF[r][j][sigma:]) if len(MF[r][j]) > sigma else [0] for j in range(h)]
        for r in nonzero_rows
    ]
    N_mat = [[M[r][j] for j in range(n)] for r in zero_rows]
    NA_right = pmat_mul_gen(N_mat, A_right, p)
    d1 = det_monomial_basis_any(PF_shifted, p)
    d2 = det_monomial_basis_any(NA_right, p)
    prod = poly_mul_mod(d1, d2, p)
    if len(prod) == 1 and prod[0] == 0:
        return [0]
    sgn = perm_sign(nonzero_rows + zero_rows) % p
    inv_c = (sgn * pow(det_c, p - 2, p)) % p
    prod = [(x * inv_c) % p for x in prod]
    shift = h * sigma - det_e
    return poly_trim([0] * shift + prod) if shift >= 0 else poly_trim(prod[-shift:])


def verify_module_8():
    print("[Module 8] Verifying Single-Branch Scalar-Schur Collapse & Concrete F_2 Monomial-Basis Determinant...")
    rng = random.Random(202612)
    # 1. Generic Single-Branch Scalar-Schur collapse over F_65537:
    gen_ok = 0
    for _ in range(25):
        p = 65537
        n, d = 4, 4
        A = [[[rng.randrange(p) for _ in range(d)] for _ in range(n)] for _ in range(n)]
        got = det_single_branch_generic(A, d, p)
        ref = det_slow_poly(A, p)
        assert got is not None and got == ref
        gen_ok += 1

    # 2. Concrete division-free execution over F_2 on 100 random & adversarial matrices:
    f2_ok = 0
    for trial in range(100):
        p = 2
        n = rng.choice([2, 3, 4, 5])
        d = rng.choice([2, 3, 4])
        A = [[[rng.randrange(p) for _ in range(d)] for _ in range(n)] for _ in range(n)]
        if trial < 20:
            for i in range(n // 2):
                for j in range(n // 2):
                    A[i][j] = [0]  # singular A_11 = 0!
        elif trial < 35:
            A[-1] = [list(x) for x in A[0]]  # singular full matrix!
        assert det_monomial_basis_any(A, p) == det_slow_poly(A, p)
        f2_ok += 1
    print(f"  -> PASS: {gen_ok}/25 generic single-branch Scalar-Schur collapses & {f2_ok}/100 concrete F_2 determinants verified.")


def main():
    print("=" * 78)
    print("RUNNING FULL VERIFICATION SUITE FOR POWER-SERIES & POLYNOMIAL MATRIX PAPER")
    print("=" * 78)
    verify_module_1()
    verify_module_2()
    verify_module_3()
    verify_module_4()
    verify_module_5()
    verify_module_6()
    verify_module_7()
    verify_module_8()
    print("=" * 78)
    print("ALL 8 VERIFICATION MODULES PASSED WITH ZERO ERRORS!")
    print("=" * 78)


if __name__ == "__main__":
    main()
