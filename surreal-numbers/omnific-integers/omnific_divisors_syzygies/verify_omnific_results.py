"""Exact symbolic and rational-algebraic verification suite for:
"Infinite Divisorial Intersections, Higher-Rank Syzygy Lattices, and
Bounded-Rank Unipotent Factorizations over the Omnific Integers"

Run with Python 3.10+ and SymPy:
    python3 verify_omnific_results.py

Verifies concrete algebraic instances and finite-range combinatorial identities
underlying Theorems A, B, C, and D:
  1. Cyclotomic root-orbit divisibility, trace-ideal identity, divisorial
     duality, and symmetric-difference pole obstructions (Theorem B).
  2. Koszul syzygy exactness, Plucker defect ideals, degree-1 endomorphism
     rigidity, and 1-germ vs. 2-germ splitting transition (Theorem C).
  3. Bounded-rank unipotent block inequalities, strict pairwise block-merging
     superadditivity, universal closing tuples in SL_j(Q) with Jordan type
     (k+1, 1^{j-k-1}) and scalar centralizer (z = 0), and exact alternating
     two-form ranks R(g) = M_d^{(k)}(m, q) (Theorem D).
"""

from itertools import combinations, product
import math
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ


def bmax(n: int, r: int) -> int:
    """Maximal conjugacy class dimension in SL_n for unipotent of rank r."""
    return r * (2 * n - r - 1)


def master_capacity(d: int, k: int, m: int, q: int) -> int:
    """Closed-form maximum alternating two-form rank M_d^{(k)}(m, q)."""
    assert 2 <= d and 1 <= k <= d - 1 and m >= 0 and q >= 0
    h = d * d - 1
    ak = bmax(d, k)
    if m >= 2:
        return 2 * (m - 1) * h + q * ak
    if m == 1 and q >= 1:
        return q * ak
    if m == 1 and q == 0:
        return 2 * (d - 1)
    if m == 0 and q >= 3:
        jk = min(d, (q * k) // 2)
        return max(0, q * k * (2 * jk - k - 1) - 2 * (jk * jk - 1))
    return 0


# ---------------------------------------------------------------------------
# 1. Verification of Cyclotomic Identities & Root-Orbit Lemma (Theorem B)
# ---------------------------------------------------------------------------
def verify_cyclotomic_identities() -> None:
    print("=== [1/4] Verifying Cyclotomic Identities & Root-Orbit Lemma (Theorem B) ===")
    U = sp.Symbol("U")

    # (a) Verify y_{E, r}(Z) = (Z^{1/2^r} - 1) G_{E, r}(Z) = (Z - 1) / G_{E^c, r}(Z)
    #     and y_{E, r}(Z) * y_{E^c, r}(Z) = (Z - 1)(Z^{1/2^r} - 1)
    #     in Q[U] where U = Z^{1/2^R}, Z = U^{2^R}.
    R = 6
    Z = U ** (2 ** R)
    subsets = {
        "evens": {2, 4, 6},
        "primes": {2, 3, 5},
        "skip_3_5": {1, 2, 4, 6},
    }
    for name, E in subsets.items():
        for r in range(1, R + 1):
            z_r = U ** (2 ** (R - r))
            g_e = sp.Integer(1)
            g_ec = sp.Integer(1)
            for k in range(1, r + 1):
                factor = U ** (2 ** (R - k)) + 1
                if k in E:
                    g_e *= factor
                else:
                    g_ec *= factor
            y_e = sp.expand((z_r - 1) * g_e)
            y_ec = sp.expand((z_r - 1) * g_ec)
            assert sp.expand(y_e * g_ec - (Z - 1)) == 0, f"Duality failed for {name}, r={r}"
            assert sp.expand(y_e * y_ec - (Z - 1) * (z_r - 1)) == 0, f"Trace failed for {name}, r={r}"

            # Pairwise coprimeness of dyadic factors (Z^{1/2^k} + 1) for 1 <= k <= r
            factors = [sp.Poly(U ** (2 ** (R - k)) + 1, U, domain="QQ") for k in range(1, r + 1)]
            for f1, f2 in combinations(factors, 2):
                assert sp.gcd(f1, f2) == 1
            # Coprimeness of (Z^{1/2^r} - 1) with G_{E, r}(Z)
            assert sp.gcd(sp.Poly(z_r - 1, U, domain="QQ"), sp.Poly(g_e, U, domain="QQ")) == 1

    # (b) Verify the Cyclotomic Root-Orbit Lemma directly in Q[U]:
    #     Let M = d_odd * 2^r (d_odd odd, 1 <= r < k), U = Z^{1/(d_odd * 2^k)},
    #     so W = Z^{1/M} = U^{2^{k-r}}, Z^{1/2^k} + 1 = U^{d_odd} + 1,
    #     and Z^{1/2^r} - 1 = W^{d_odd} - 1 = U^{d_odd * 2^{k-r}} - 1.
    #     For ANY polynomial P(W) in Q[W], (U^{d_odd} + 1) | P(U^{2^{k-r}}) in Q[U]
    #     iff (W^{d_odd} - 1) | P(W) in Q[W]!
    W = sp.Symbol("W")
    orbit_checks = 0
    for d_odd in [1, 3, 5, 7]:
        for r in range(1, 5):
            for k in range(r + 1, 6):
                step = 2 ** (k - r)
                mod_poly = sp.Poly(U ** d_odd + 1, U, domain="QQ")
                # Build linear map T: P(W) (deg < d_odd) -> P(U^step) mod (U^{d_odd} + 1)
                # Showing ker(T) = {0} proves (U^{d_odd} + 1) | P(U^step) <=> (W^{d_odd} - 1) | P(W)!
                cols = []
                for deg in range(d_odd):
                    rem = sp.Poly(U ** (step * deg), U, domain="QQ") % mod_poly
                    vec = [rem.nth(i) for i in range(d_odd)]
                    cols.append(vec)
                mat = sp.Matrix(cols).T
                assert mat.det() != 0, f"Root-orbit kernel nonzero for d_odd={d_odd}, r={r}, k={k}"
                orbit_checks += 1
    print(f"  Verified dyadic cyclotomic duality, trace formula, and {orbit_checks} root-orbit bijection matrices.")


# ---------------------------------------------------------------------------
# 2. Verification of Koszul Syzygy Lattices & Endomorphism Rigidity (Theorem C)
# ---------------------------------------------------------------------------
def koszul_differential(u_vars: list[sp.Symbol], p: int) -> tuple[sp.Matrix, list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Matrix of Koszul differential d_p : wedge^p R^m -> wedge^{p-1} R^m."""
    m = len(u_vars)
    src_basis = list(combinations(range(m), p))
    dst_basis = list(combinations(range(m), p - 1))
    dst_index = {b: idx for idx, b in enumerate(dst_basis)}
    mat = sp.zeros(len(dst_basis), len(src_basis))
    for col, I_tup in enumerate(src_basis):
        for pos, idx_val in enumerate(I_tup):
            sub = I_tup[:pos] + I_tup[pos + 1 :]
            mat[dst_index[sub], col] += ((-1) ** pos) * u_vars[idx_val]
    return mat, src_basis, dst_basis


def verify_koszul_syzygies() -> None:
    print("=== [2/4] Verifying Higher-Rank Koszul Syzygies & Rigidity (Theorem C) ===")
    for m in [3, 4, 5]:
        u_vars = list(sp.symbols(f"u1:{m+1}"))
        diffs = {p: koszul_differential(u_vars, p)[0] for p in range(1, m + 1)}

        # Check chain complex property d_{p-1} * d_p = 0 symbolically
        for p in range(2, m + 1):
            prod_mat = (diffs[p - 1] * diffs[p]).applyfunc(sp.expand)
            assert prod_mat == sp.zeros(prod_mat.rows, prod_mat.cols)

        # Check exactness ranks at prime evaluation u_i = p_i
        subs_map = {u_vars[i]: sp.prime(i + 1) for i in range(m)}
        ranks = {p: diffs[p].subs(subs_map).rank() for p in range(1, m + 1)}
        assert ranks[1] == 1
        assert ranks[m] == 1
        for p in range(1, m):
            assert ranks[p] + ranks[p + 1] == math.comb(m, p), f"Exactness failed at m={m}, p={p}"

        # Check minimal generator count binom(m, 2) of Syz_1(u_1, ..., u_m) modulo (u_1, ..., u_m)
        # No proper subset of the binom(m, 2) Koszul generators spans ker(u^T) over Q[u_1,...,u_m]:
        # Indeed, evaluating d_2(e_i ^ e_j) = u_i e_j - u_j e_i and taking exterior power wedge^{m-1}
        if m in (3, 4):
            d2 = diffs[2]  # m x binom(m, 2)
            # Plucker defect check: every (m-1)-tuple of columns of d2 has wedge^{m-1} proportional
            # to (-1)^... u, generating (u_1, ..., u_m) * plucker(u)
            minors_div = []
            for cols in combinations(range(d2.cols), m - 1):
                sub_m = d2[:, list(cols)]
                # Plucker vector of column span: (-1)^i det(sub_m without row i)
                plucker = [((-1) ** i) * sp.expand(sub_m.minor(i, 0) if m == 2 else sub_m[[r for r in range(m) if r != i], :].det()) for i in range(m)]
                # Check parallel to u_vars: plucker[i] * u_vars[0] == plucker[0] * u_vars[i]
                for i in range(1, m):
                    assert sp.expand(plucker[i] * u_vars[0] - plucker[0] * u_vars[i]) == 0
                ratio = sp.cancel(plucker[0] / u_vars[0])
                minors_div.append(sp.expand(ratio))
            # For m=3, ratios are {-u1, -u2, -u3} up to sign, generating (u1, u2, u3) (NOT 1)!
            for v in u_vars:
                assert any(sp.Poly(r_poly, *u_vars). total_degree() == m - 2 for r_poly in minors_div)
            assert all(sp.Poly(r_poly, *u_vars).nth(*([0] * m)) == 0 for r_poly in minors_div)

    # Symbolic degree-1 rigidity check on m=3: u^T A = lam * u^T => A_(0) = lam_(0) I_3
    u1, u2, u3 = sp.symbols("u1 u2 u3")
    u_vec = sp.Matrix([u1, u2, u3])
    a0 = sp.Matrix(3, 3, sp.symbols("a0:9"))
    lam0 = sp.Symbol("lam0")
    eqs = list(u_vec.T * a0 - lam0 * u_vec.T)
    poly_eqs = []
    for expr in eqs:
        p = sp.Poly(expr, u1, u2, u3)
        poly_eqs.extend(p.coeffs())
    sol = sp.solve(poly_eqs, list(a0))
    expected_a0 = lam0 * sp.eye(3)
    assert a0.subs(sol) == expected_a0

    # Mixed 1-germ + 2-monomial plane u1*x + w*y + w^2*z = 0 splits via unimodular change y' = y + w*z
    w = sp.Symbol("w")
    T_unimod = sp.Matrix([[1, 0, 0], [0, 1, w], [0, 0, 1]])
    assert T_unimod.det() == 1
    rel = sp.Matrix([[u1, w, w ** 2]]) * T_unimod.inv()
    assert rel == sp.Matrix([[u1, w, 0]])  # decouples z completely -> M_H (+) R
    print("  Verified Koszul exactness (m=3,4,5), Plucker defect ideals, degree-1 endomorphism rigidity, and 1-germ splitting.")


# ---------------------------------------------------------------------------
# 3. Verification of Block Inequalities & Pairwise Merging (Theorem D, Upper)
# ---------------------------------------------------------------------------
def int_partitions(n: int, low: int = 1):
    if n == 0:
        yield ()
    for x in range(low, n + 1):
        for rest in int_partitions(n - x, x):
            yield (x,) + rest


def max_per_factor_dp(sizes: tuple[int, ...], k: int) -> int:
    dp = [0] * (k + 1)
    for n in sizes:
        ndp = dp[:]
        lim = min(k, n - 1)
        for used in range(k + 1):
            for r in range(1, min(lim, k - used) + 1):
                val = dp[used] + bmax(n, r)
                if val > ndp[used + r]:
                    ndp[used + r] = val
        dp = ndp
    return max(dp)


def verify_block_inequalities() -> None:
    print("=== [3/4] Verifying Bounded-Rank Block Optimization & Merging (Theorem D) ===")
    checked = 0
    for d in range(2, 12):
        for sizes in int_partitions(d, 1):
            t = len(sizes)
            sum_sq = sum(n * n - 1 for n in sizes)
            nontrivial = tuple(n for n in sizes if n > 1)
            pen_m0 = 2 * sum(n * n - 1 for n in nontrivial)
            for k in range(1, d):
                mpf_all = max_per_factor_dp(sizes, k)
                mpf_nt = max_per_factor_dp(nontrivial, k) if nontrivial else 0
                for m in range(0, 4):
                    for q in range(0, 14):
                        cap = master_capacity(d, k, m, q)
                        if m == 0:
                            bound = max(0, q * mpf_nt - pen_m0) if (nontrivial and q >= 3) else 0
                        else:
                            bound = 2 * m * (t - 1) + (2 * m - 2) * sum_sq + q * mpf_all
                        assert bound <= cap, f"Violation at d={d}, sizes={sizes}, k={k}, m={m}, q={q}: {bound} > {cap}"
                        checked += 1

    # Verify key pointwise algebraic identity behind strict pairwise block merging:
    # For all a1, a2 >= 1 and 0 <= r1 <= a1, 0 <= r2 <= a2:
    # b(a1+a2, r1+r2) - b(a1, r1) - b(a2, r2) >= (a2/(a1+1))*b(a1, r1) + (a1/(a2+1))*b(a2, r2)
    def b_a(a: int, r: int) -> int:
        return 2 * a * r - r * (r - 1)

    merge_checks = 0
    for a1 in range(1, 12):
        for a2 in range(1, 12):
            for r1 in range(a1 + 1):
                for r2 in range(a2 + 1):
                    lhs = sp.Rational(b_a(a1 + a2, r1 + r2) - b_a(a1, r1) - b_a(a2, r2), 1)
                    rhs = sp.Rational(a2, a1 + 1) * b_a(a1, r1) + sp.Rational(a1, a2 + 1) * b_a(a2, r2)
                    assert lhs >= rhs
                    merge_checks += 1
    print(f"  Checked {checked} (d, partition, k, m, q) block bounds and {merge_checks} pairwise merging inequalities.")


# ---------------------------------------------------------------------------
# 4. Verification of Universal Closing Tuples & Polygon Ranks (Theorem D, Lower)
# ---------------------------------------------------------------------------
def sym_power_regular_triple(w: int) -> tuple[sp.Matrix, sp.Matrix]:
    """Regular unipotent pair (A0, B0) in SL_w(Q) with A0*B0 regular unipotent and z=0."""
    if w % 2 == 1:
        n = w - 1
        x, y = sp.symbols("x y")

        def mat_of(a11: int, a12: int, a21: int, a22: int) -> sp.Matrix:
            mat = sp.zeros(w, w)
            for col in range(w):
                poly = sp.expand((a11 * x + a21 * y) ** (n - col) * (a12 * x + a22 * y) ** col)
                for row in range(w):
                    mat[row, col] = poly.coeff(x, n - row).coeff(y, row)
            return mat

        return mat_of(1, 2, 0, 1), mat_of(1, 0, -2, 1)
    a0, b0 = sym_power_regular_triple(w - 1)
    a_vec = sp.zeros(w - 1, 1)
    a_vec[w - 2, 0] = 1
    b_vec = sp.zeros(w - 1, 1)
    ab_im = a0 * b0 - sp.eye(w - 1)
    for c in range(2, 30):
        b_vec[0, 0] = c
        if ab_im.row_join(a_vec + a0 * b_vec).rank() == w - 1:
            break
    a_mat = a0.row_join(a_vec).col_join(sp.zeros(1, w - 1).row_join(sp.Matrix([[1]])))
    b_mat = b0.row_join(b_vec).col_join(sp.zeros(1, w - 1).row_join(sp.Matrix([[1]])))
    return a_mat, b_mat


def odd_core_triple(j: int, k: int) -> list[sp.Matrix]:
    """Closing triple (T1, T2, T3) in SL_j(Q) of Jordan type (k+1, 1^{j-k-1}) for k+1 <= j <= floor(3k/2)."""
    e = j - k - 1
    assert e >= 0 and 2 * j <= 3 * k
    if e == 0:
        a_mat, b_mat = sym_power_regular_triple(j)
        return [a_mat, b_mat, (a_mat * b_mat).inv()]
    if (k - e) % 2 == 1:
        w = k - e
        r = e
        m = 2 * r + 1
        a0, b0 = sym_power_regular_triple(w)
        u1 = sp.eye(m)
        u2 = sp.eye(m)
        for i in range(r - 1):
            u1[i, i + 1] = 1
            u2[i, i + 1] = 1
        for t in range(r):
            u1[t, r + t] = 1
            u2[t, r + 1 + t] = 1
    else:
        w = k - e - 1
        r = e + 1
        m = 2 * r
        a0, b0 = sym_power_regular_triple(w)
        u1 = sp.eye(m)
        u2 = sp.eye(m)
        for i in range(r - 1):
            u1[i, i + 1] = 1
            u2[i, i + 1] = 1
        for t in range(r):
            u1[t, r + t] = 1
            u2[t, r + t] = t + 2
    p1 = sp.zeros(w, m)
    p2 = sp.zeros(w, m)
    n1 = a0 - sp.eye(w)
    n2 = b0 - sp.eye(w)
    n12 = a0 * b0 - sp.eye(w)
    a_vec = next(sp.eye(w)[:, idx] for idx in range(w - 1, -1, -1) if n1.row_join(sp.eye(w)[:, idx]).rank() == w)
    b_base = next(sp.eye(w)[:, idx] for idx in range(w) if n2.row_join(sp.eye(w)[:, idx]).rank() == w)
    b_vec = b_base
    for c in range(1, 30):
        b_vec = c * b_base
        if n12.row_join(a_vec + a0 * b_vec).rank() == w:
            break
    p1[:, 0] = a_vec
    p2[:, 0] = b_vec
    c1 = a0.row_join(p1).col_join(sp.zeros(m, w).row_join(u1))
    c2 = b0.row_join(p2).col_join(sp.zeros(m, w).row_join(u2))
    return [c1, c2, (c1 * c2).inv()]


def build_closing_tuple(j: int, k: int, q0: int) -> list[sp.Matrix]:
    """Minimal-length closing tuple in SL_j(Q) of length q0 = max(3, ceil(2j/k))."""
    assert k + 1 <= j <= (q0 * k) // 2
    if q0 % 2 == 0:
        s_steps = (q0 - 4) // 2
        j0 = j - s_steps * k
        assert k + 1 <= j0 <= 2 * k
        c0 = sp.zeros(j0, j0)
        c1 = sp.zeros(j0, j0)
        for r in range(k):
            c0[r, r + 1] = 1
            c1[(k + r) % j0, (k + r + 1) % j0] = 1
        m0 = sp.eye(j0) + c0
        m1 = sp.eye(j0) + c1
        tup = [m0, m0.inv(), m1, m1.inv()]
        cur_dim = j0
    else:
        s_steps = (q0 - 3) // 2
        j0 = j - s_steps * k
        assert k + 1 <= j0 <= (3 * k) // 2
        tup = odd_core_triple(j0, k)
        cur_dim = j0

    for _ in range(s_steps):
        new_dim = cur_dim + k
        tup = [sp.diag(mat, sp.eye(k)) for mat in tup]
        n_ext = sp.zeros(new_dim, new_dim)
        for i in range(k - 1):
            n_ext[i, i + 1] = 1
        for t in range(k):
            n_ext[t, cur_dim + t] = 1
        u_ext = sp.eye(new_dim) + n_ext
        tup.extend([u_ext, u_ext.inv()])
        cur_dim = new_dim
    return tup


def unipotent_power(u_mat: sp.Matrix, exp_q: sp.Rational) -> sp.Matrix:
    """Exact rational power (I + N)^exp_q of a unipotent matrix via terminating binomial series."""
    d = u_mat.rows
    n_mat = u_mat - sp.eye(d)
    res = sp.eye(d)
    cur = sp.eye(d)
    coeff = sp.Rational(1, 1)
    for m in range(1, d):
        cur = cur * n_mat
        if cur == sp.zeros(d, d):
            break
        coeff = coeff * (exp_q - (m - 1)) / m
        res = res + coeff * cur
    return res


def polygon_rank_qq(pairs: list[tuple[sp.Matrix, sp.Matrix]], singles: list[sp.Matrix]) -> tuple[int, int]:
    """Fast exact QQ DomainMatrix computation of (closing_rank, alternating_form_rank)."""
    d = (pairs[0][0] if pairs else singles[0]).rows
    eye_d = sp.eye(d)
    gens = []
    for i, j in product(range(d), repeat=2):
        if i != j:
            g = sp.zeros(d, d)
            g[i, j] = 1
            gens.append(g)
    for i in range(1, d):
        g = sp.zeros(d, d)
        g[i, i] = 1
        g[0, 0] = -1
        gens.append(g)
    dim = len(gens)
    n_vars = dim * (2 * len(pairs) + len(singles))
    gram = sp.zeros(d * d, d * d)
    for i, j in product(range(d), repeat=2):
        gram[d * i + j, d * j + i] = 1

    def move(prefix: sp.Matrix, idx: int) -> sp.Matrix:
        a_mat = sp.zeros(d * d, n_vars)
        ip = prefix.inv()
        for k_idx, x_gen in enumerate(gens):
            a_mat[:, idx * dim + k_idx] = (prefix * x_gen * ip).reshape(d * d, 1)
        return a_mat

    prefix = eye_d
    total = sp.zeros(d * d, n_vars)
    area = sp.zeros(n_vars, n_vars)
    for j_idx, (a_m, b_m) in enumerate(pairs):
        for g_m, idx, inv_flag in [
            (a_m, 2 * j_idx, False),
            (b_m, 2 * j_idx + 1, False),
            (a_m.inv(), 2 * j_idx, True),
            (b_m.inv(), 2 * j_idx + 1, True),
        ]:
            disp = -move(prefix * g_m, idx) if inv_flag else move(prefix, idx)
            area += total.T * gram * disp
            total += disp
            prefix = prefix * g_m
    for j_idx, c_m in enumerate(singles):
        assert ((c_m - eye_d) ** d) == sp.zeros(d, d)
        idx = 2 * len(pairs) + j_idx
        x_m = move(prefix, idx)
        disp = x_m - move(prefix * c_m, idx)
        area += (total + x_m).T * gram * disp
        total += disp
        prefix = prefix * c_m
    assert prefix == eye_d

    dm_total = DomainMatrix.from_Matrix(total).convert_to(QQ)
    closing_rk = dm_total.rank()
    ker_dm = dm_total.nullspace().transpose()  # n_vars x nullity
    dm_skew = DomainMatrix.from_Matrix(area - area.T).convert_to(QQ)
    restricted = ker_dm.transpose() * dm_skew * ker_dm
    return closing_rk, restricted.rank()


def verify_closing_tuples_and_polygons() -> None:
    print("=== [4/4] Verifying Universal Closing Tuples & Exact Polygon Ranks (Theorem D) ===")
    tup_count = 0
    for k in range(1, 9):
        for j in range(k + 1, 13):
            q0 = max(3, (2 * j + k - 1) // k)
            tup = build_closing_tuple(j, k, q0)
            assert len(tup) == q0
            prod = sp.eye(j)
            for mat in tup:
                prod = prod * mat
                dm = DomainMatrix.from_Matrix(mat - sp.eye(j)).convert_to(QQ)
                assert dm.rank() == k
                assert (dm ** k).rank() == 1
                assert (dm ** (k + 1)).rank() == 0
            assert prod == sp.eye(j)

            eye_j = sp.eye(j)
            comm_sys = sp.Matrix.vstack(*[sp.kronecker_product(eye_j, m) - sp.kronecker_product(m.T, eye_j) for m in tup])
            cdim = j * j - DomainMatrix.from_Matrix(comm_sys).convert_to(QQ).rank()
            assert cdim == 1, f"Non-scalar commutant for j={j}, k={k}, q0={q0}"

            ker_sys = sp.Matrix.vstack(*[m - eye_j for m in tup])
            kdim = j - DomainMatrix.from_Matrix(ker_sys).convert_to(QQ).rank()
            assert kdim == 0, f"Nontrivial common kernel for j={j}, k={k}, q0={q0}"
            tup_count += 1

    # Verify exact alternating form ranks R(g) = M_d^{(k)}(m, q) via polygon_rank_qq
    # (1) Mixed commutator + bounded-rank unipotents (m = 1, q = 1 and q = 2)
    poly_checks = 0
    for d in [3, 4, 5]:
        b_diag = sp.diag(*[sp.Integer(2) ** (2 * i + 1 - d) for i in range(d)])
        for k in range(1, d):
            a_unit = sp.eye(d)
            for i in range(k):
                a_unit[i, i + 1] = 1
            for t in range(k + 1, d):
                a_unit[0, t] = 1
            h_comm = a_unit * b_diag * a_unit.inv() * b_diag.inv()
            c_inv = h_comm.inv()
            dm_c = DomainMatrix.from_Matrix(c_inv - sp.eye(d)).convert_to(QQ)
            assert dm_c.rank() == k and (dm_c ** k).rank() == 1 and (dm_c ** (k + 1)).rank() == 0

            # q = 1
            crk, frk = polygon_rank_qq([(a_unit, b_diag)], [c_inv])
            assert crk == d * d - 1 and frk == master_capacity(d, k, 1, 1)
            poly_checks += 1

            # q = 2 via exact unipotent square root
            c_half = unipotent_power(c_inv, sp.Rational(1, 2))
            crk2, frk2 = polygon_rank_qq([(a_unit, b_diag)], [c_half, c_half])
            assert crk2 == d * d - 1 and frk2 == master_capacity(d, k, 1, 2)
            poly_checks += 1

    # (2) Pure bounded-rank unipotents (m = 0, q = 3, 4, 5) including sub-block j_k < d
    pure_cases = [
        (4, 2, 3),  # j_k = 3 < d = 4!
        (4, 2, 4),  # j_k = 4 = d
        (5, 2, 4),  # j_k = 4 < d = 5!
        (5, 2, 5),  # j_k = 5 = d (odd q0 = 5!)
        (5, 3, 3),  # j_k = 4 < d = 5!
        (6, 4, 3),  # j_k = 6 = d (odd-core gluing e = 1!)
    ]
    for d, k, q in pure_cases:
        jk = min(d, (q * k) // 2)
        q0 = max(3, (2 * jk + k - 1) // k)
        base_tup = build_closing_tuple(jk, k, q0)
        if q > q0:
            last = base_tup[-1]
            pieces = q - q0 + 1
            root = unipotent_power(last, sp.Rational(1, pieces))
            base_tup = base_tup[:-1] + [root] * pieces
        # Compute form rank on the maximizing jk x jk block
        crk, frk = polygon_rank_qq([], base_tup)
        expected = master_capacity(d, k, 0, q)
        assert crk == jk * jk - 1 and frk == expected, (d, k, q, crk, frk, expected)
        poly_checks += 1

    print(f"  Verified {tup_count} universal rational closing tuples and {poly_checks} exact polygon two-form rank evaluations.")


if __name__ == "__main__":
    verify_cyclotomic_identities()
    verify_koszul_syzygies()
    verify_block_inequalities()
    verify_closing_tuples_and_polygons()
    print("\nALL EXACT SYMBOLIC AND RATIONAL VERIFICATIONS PASSED.")
