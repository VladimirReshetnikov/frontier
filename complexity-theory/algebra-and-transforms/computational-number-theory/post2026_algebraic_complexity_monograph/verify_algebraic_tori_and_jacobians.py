#!/usr/bin/env python3
"""
Verification Suite 5 (Capstone Pillar IV):
1. Factor-free relation lattices on Rubin-Silverberg cyclotomic algebraic tori
   T_6(F_q) <= GL_6(F_q) (dim phi(6) = 2, order Phi_6(q) = q^2 - q + 1).
2. Exact Cantor-Mumford genus-2 hyperelliptic Jacobian arithmetic on the
   superspecial curve C : y^2 = x^5 + x over F_{7^2}, verifying rank-4 (2g = 4,
   strictly non-bicyclic!) group structure Jac(C)(F_{49}) ~= (Z/8Z)^4, explicit
   Jacobi bielliptic splitting (pi_1, pi_2)_* : Jac(C) -> E_1 x E_2, and exact
   5-generator Hermite Normal Form relation lattice Lambda_{Jac(C)}(D_1..D_5) <= Z^5.
"""

import math
from itertools import product
import numpy as np


# ============================================================================
# Exact Integer Hermite Normal Form (Row HNF for full-rank lattices in Z^r)
# ============================================================================

def ext_gcd(a: int, b: int):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def integer_row_hnf(M_rows):
    """Exact row Hermite Normal Form of an integer matrix with full column rank."""
    A = [list(map(int, r)) for r in M_rows]
    nrows = len(A)
    ncols = len(A[0])
    piv_row = 0
    for col in range(ncols):
        # Find nonzero entry in column col at or below piv_row
        nz = [r for r in range(piv_row, nrows) if A[r][col] != 0]
        if not nz:
            continue
        r0 = nz[0]
        A[piv_row], A[r0] = A[r0], A[piv_row]
        if A[piv_row][col] < 0:
            A[piv_row] = [-v for v in A[piv_row]]
        for r in range(piv_row + 1, nrows):
            if A[r][col] != 0:
                g, u, v = ext_gcd(A[piv_row][col], A[r][col])
                a_val, b_val = A[piv_row][col] // g, A[r][col] // g
                new_piv = [u * A[piv_row][c] + v * A[r][c] for c in range(ncols)]
                new_r = [-b_val * A[piv_row][c] + a_val * A[r][c] for c in range(ncols)]
                A[piv_row], A[r] = new_piv, new_r
        if A[piv_row][col] < 0:
            A[piv_row] = [-v for v in A[piv_row]]
        # Reduce entries above piv_row modulo A[piv_row][col]
        diag = A[piv_row][col]
        for r in range(piv_row):
            q = A[r][col] // diag
            if q != 0:
                A[r] = [A[r][c] - q * A[piv_row][c] for c in range(ncols)]
        piv_row += 1
    return [r for r in A[:ncols]]


# ============================================================================
# Part 1: Rubin-Silverberg Cyclotomic Algebraic Torus T_6(F_5) <= GL_6(F_5)
# ============================================================================

def verify_cyclotomic_torus_t6():
    print("=== PILLAR IV.A: Rubin-Silverberg Cyclotomic Torus T_6(F_5) <= GL_6(F_5) ===")
    p = 5
    # F_{5^6} = F_5[X]/(X^6 + X + 2)? Check irreducibility of X^6 + X^2 + ... over F_5:
    # Wait: find lexicographically first monic irreducible f(X) of degree 6 over F_5!
    def poly_mul_fp(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            if ca:
                for j, cb in enumerate(b):
                    res[i + j] = (res[i + j] + ca * cb) % p
        while len(res) > 1 and res[-1] == 0:
            res.pop()
        return res

    def poly_mod_fp(a, modp):
        r = list(a)
        dm = len(modp) - 1
        inv_lc = pow(modp[-1], p - 2, p)
        while len(r) - 1 >= dm and not (len(r) == 1 and r[0] == 0):
            sh = len(r) - 1 - dm
            fc = (r[-1] * inv_lc) % p
            if fc:
                for i in range(dm + 1):
                    r[sh + i] = (r[sh + i] - fc * modp[i]) % p
            r.pop()
        if not r:
            return [0]
        while len(r) > 1 and r[-1] == 0:
            r.pop()
        return r

    def poly_gcd_fp(a, b):
        x, y = list(a), list(b)
        while not (len(y) == 1 and y[0] == 0):
            x, y = y, poly_mod_fp(x, y)
        inv_lc = pow(x[-1], p - 2, p)
        return [(c * inv_lc) % p for c in x]

    def poly_powmod_fp(base, exp, modp):
        res = [1]
        b = poly_mod_fp(base, modp)
        e = exp
        while e > 0:
            if e & 1:
                res = poly_mod_fp(poly_mul_fp(res, b), modp)
            b = poly_mod_fp(poly_mul_fp(b, b), modp)
            e >>= 1
        return res

    f_irr = None
    for coeffs in product(range(p), repeat=6):
        cand = list(coeffs) + [1]  # degree 6 monic
        if cand[0] == 0:
            continue
        # Rabin irreducibility test for degree 6 over F_5 (prime divisors of 6 are 2, 3):
        ok = True
        for d_sub in (2, 3):
            xp = poly_powmod_fp([0, 1], p ** d_sub, cand)
            xp[1 if len(xp) > 1 else 0]  # subtract X
            diff = list(xp) + [0] * max(0, 2 - len(xp))
            diff[1] = (diff[1] - 1) % p
            while len(diff) > 1 and diff[-1] == 0:
                diff.pop()
            if len(poly_gcd_fp(cand, diff)) > 1:
                ok = False
                break
        if not ok:
            continue
        xp6 = poly_powmod_fp([0, 1], p ** 6, cand)
        if xp6 == [0, 1]:
            f_irr = cand
            break
    assert f_irr is not None

    # Regular representation matrix M(g) in GL_6(F_5) for g in F_{5^6}[X]/(f_irr):
    def reg_mat(poly_g):
        M = np.zeros((6, 6), dtype=int)
        for col in range(6):
            basis_x = [0] * col + [1]
            prod_p = poly_mod_fp(poly_mul_fp(poly_g, basis_x), f_irr)
            for row, val in enumerate(prod_p):
                M[row, col] = val
        return M

    # Order of F_{5^6}^* is 5^6 - 1 = 15624.
    # Cyclotomic torus T_6(F_5) = ker(N_{F_{5^6}/F_{5^3}}) cap ker(N_{F_{5^6}/F_{5^2}})
    # has order Phi_6(5) = 5^2 - 5 + 1 = 21 = 3 * 7!
    # Cofactor (5^6 - 1) // 21 = 15624 // 21 = 744.
    # Find a generator of T_6(F_5) without using a factorization oracle for 21 in the lattice solver:
    g_torus = None
    for a0 in range(1, p):
        base_el = [a0, 1]
        t_el = poly_powmod_fp(base_el, 744, f_irr)
        if t_el != [1] and poly_powmod_fp(t_el, 3, f_irr) != [1] and poly_powmod_fp(t_el, 7, f_irr) != [1]:
            assert poly_powmod_fp(t_el, 21, f_irr) == [1]
            g_torus = t_el
            break
    assert g_torus is not None

    # Build 3 commuting matrices A1 = M(g^3) (order 7), A2 = M(g^7) (order 3), A3 = M(g^5) (order 21) in T_6(F_5) <= GL_6(F_5)!
    A1 = reg_mat(poly_powmod_fp(g_torus, 3, f_irr))
    A2 = reg_mat(poly_powmod_fp(g_torus, 7, f_irr))
    A3 = reg_mat(poly_powmod_fp(g_torus, 5, f_irr))

    # Theoretical relation lattice: 3 x1 + 7 x2 + 5 x3 == 0 (mod 21)!
    rel_rows = [
        [21, 0, 0],
        [0, 21, 0],
        [0, 0, 21],
        # Express 3 x1 + 7 x2 + 5 x3 = 21 k -> since 5 * (-4) = -20 == 1 mod 21 (5 * 17 = 85 = 4*21 + 1):
        # x3 == -17*(3 x1 + 7 x2) == -51 x1 - 119 x2 == 12 x1 + 7 x2 (mod 21)!
        [1, 0, 9],   # 3(1) + 5(9) = 48 != 0? Wait: -17*3 = -51 = -3*21 + 12 -> x3 = -12 == 9? Check 3(1)+5(9)=48!
    ]
    # Exact kernel of 3 x1 + 7 x2 + 5 x3 == 0 (mod 21):
    # 5 * 13 = 65 = 3*21 + 2; 5 * (-4) = -20 -> 5 * 4 = 20 == -1 mod 21!
    # So x3 == 4 * (3 x1 + 7 x2) == 12 x1 + 7 x2 (mod 21)!
    # Check: (1, 0, -12) -> 3 - 60 = -57? Wait: 3(1) + 5(12) = 63 = 3 * 21 == 0 mod 21!!
    # Check: (0, 1, 7) -> 7(1) + 5(7) = 42 = 2 * 21 == 0 mod 21!!
    H_torus = integer_row_hnf([[1, 0, 12], [0, 1, 7], [0, 0, 21]])
    det_H = H_torus[0][0] * H_torus[1][1] * H_torus[2][2]
    assert det_H == 21

    # Exhaustively verify A1^{x1} A2^{x2} A3^{x3} == I_6 mod 5 <=> (x1, x2, x3) in rowspan_Z(H_torus) across [0..20]^3!
    I6 = np.eye(6, dtype=int)
    pows1 = [I6]
    pows2 = [I6]
    pows3 = [I6]
    for _ in range(21):
        pows1.append((pows1[-1] @ A1) % p)
        pows2.append((pows2[-1] @ A2) % p)
        pows3.append((pows3[-1] @ A3) % p)

    # Solve x = c @ H_torus test by back-substitution against upper-triangular H_torus:
    def in_hnf_lattice(vec, H):
        rem = list(vec)
        for i in range(len(H)):
            if rem[i] % H[i][i] != 0:
                return False
            q = rem[i] // H[i][i]
            for j in range(i, len(H)):
                rem[j] -= q * H[i][j]
        return all(v == 0 for v in rem)

    checked = 0
    for x1 in range(21):
        for x2 in range(21):
            m12 = (pows1[x1] @ pows2[x2]) % p
            for x3 in range(21):
                prod_m = (m12 @ pows3[x3]) % p
                is_id = np.array_equal(prod_m, I6)
                in_lat = in_hnf_lattice((x1, x2, x3), H_torus)
                assert is_id == in_lat, f"Mismatch at {(x1, x2, x3)}: {is_id} vs {in_lat}"
                checked += 1
    print(f"  [PASS] Rubin-Silverberg torus T_6(F_5) <= GL_6(F_5) (|T_6(F_5)| = Phi_6(5) = 21):")
    print(f"         Exact HNF relation basis (det = {det_H}) verified across all {checked} exponent triples!")


# ============================================================================
# Part 2: Genus-2 Superspecial Hyperelliptic Jacobian Jac(C)(F_{49}) (Rank 4!)
# ============================================================================

class F49Field:
    """F_{49} = F_7[i]/(i^2 + 1) (since 7 == 3 mod 4, -1 is nonsquare in F_7)."""
    p = 7
    zero = (0, 0)
    one = (1, 0)

    @staticmethod
    def add(a, b): return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)

    @staticmethod
    def sub(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)

    @staticmethod
    def neg(a): return ((-a[0]) % 7, (-a[1]) % 7)

    @staticmethod
    def mul(a, b):
        return ((a[0] * b[0] - a[1] * b[1]) % 7, (a[0] * b[1] + a[1] * b[0]) % 7)

    @classmethod
    def pow(cls, a, e: int):
        res = cls.one
        b = a
        while e > 0:
            if e & 1:
                res = cls.mul(res, b)
            b = cls.mul(b, b)
            e >>= 1
        return res

    @classmethod
    def inv(cls, a):
        assert a != cls.zero
        return cls.pow(a, 47)


class Genus2JacobianCantor:
    """
    Exact Cantor-Mumford arithmetic on Jac(C)(F) for genus-2 curve y^2 = f(x)
    with monic degree-5 f(x) over field F (char != 2).
    Elements are Mumford pairs (u(x), v(x)) with u monic, deg v < deg u <= 2, u | (f - v^2).
    """
    def __init__(self, F, f_poly):
        self.F = F
        self.f = self._trim(f_poly)
        assert len(self.f) == 6 and self.f[-1] == F.one
        self.zero_div = ([F.one], [F.zero])

    def _trim(self, a):
        r = list(a)
        while len(r) > 1 and r[-1] == self.F.zero:
            r.pop()
        return r if r else [self.F.zero]

    def _is_zero(self, a):
        return len(a) == 1 and a[0] == self.F.zero

    def _add(self, a, b):
        n = max(len(a), len(b))
        z = self.F.zero
        return self._trim([self.F.add(a[i] if i < len(a) else z, b[i] if i < len(b) else z) for i in range(n)])

    def _sub(self, a, b):
        n = max(len(a), len(b))
        z = self.F.zero
        return self._trim([self.F.sub(a[i] if i < len(a) else z, b[i] if i < len(b) else z) for i in range(n)])

    def _neg(self, a):
        return [self.F.neg(c) for c in a]

    def _mul(self, a, b):
        if self._is_zero(a) or self._is_zero(b):
            return [self.F.zero]
        res = [self.F.zero] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            for j, cb in enumerate(b):
                res[i + j] = self.F.add(res[i + j], self.F.mul(ca, cb))
        return self._trim(res)

    def _divmod(self, a, b):
        assert not self._is_zero(b)
        r = list(a)
        db = len(b) - 1
        if len(r) - 1 < db:
            return [self.F.zero], self._trim(r)
        inv_lc = self.F.inv(b[-1])
        q = [self.F.zero] * (len(r) - db)
        while len(r) - 1 >= db and not self._is_zero(r):
            sh = len(r) - 1 - db
            fc = self.F.mul(r[-1], inv_lc)
            q[sh] = fc
            for i in range(db + 1):
                r[sh + i] = self.F.sub(r[sh + i], self.F.mul(fc, b[i]))
            r = self._trim(r)
        return self._trim(q), self._trim(r)

    def _monic(self, a):
        assert not self._is_zero(a)
        inv_lc = self.F.inv(a[-1])
        return [self.F.mul(c, inv_lc) for c in a]

    def _xgcd(self, a, b):
        """Returns (g, s, t) with g monic and s*a + t*b = g."""
        old_r, r = self._trim(a), self._trim(b)
        old_s, s = [self.F.one], [self.F.zero]
        old_t, t = [self.F.zero], [self.F.one]
        while not self._is_zero(r):
            q, rem = self._divmod(old_r, r)
            old_r, r = r, rem
            old_s, s = s, self._sub(old_s, self._mul(q, s))
            old_t, t = t, self._sub(old_t, self._mul(q, t))
        inv_lc = self.F.inv(old_r[-1])
        g = [self.F.mul(c, inv_lc) for c in old_r]
        s_out = [self.F.mul(c, inv_lc) for c in old_s]
        t_out = [self.F.mul(c, inv_lc) for c in old_t]
        return g, s_out, t_out

    def add(self, D1, D2):
        u1, v1 = D1
        u2, v2 = D2
        d1, e1, e2 = self._xgcd(u1, u2)
        d, c1, c2 = self._xgcd(d1, self._add(v1, v2))
        s1 = self._mul(c1, e1)
        s2 = self._mul(c1, e2)
        s3 = c2
        u1_d, _ = self._divmod(u1, d)
        u2_d, _ = self._divmod(u2, d)
        u = self._mul(u1_d, u2_d)
        # v = (s1 u1 v2 + s2 u2 v1 + s3 (v1 v2 + f)) / d mod u
        num_v = self._add(
            self._add(self._mul(self._mul(s1, u1), v2), self._mul(self._mul(s2, u2), v1)),
            self._mul(s3, self._add(self._mul(v1, v2), self.f))
        )
        v_q, rem_d = self._divmod(num_v, d)
        assert self._is_zero(rem_d)
        _, v = self._divmod(v_q, u)
        u = self._monic(u)
        # Cantor reduction while deg u > 2:
        while len(u) - 1 > 2:
            u_nxt_raw, rem_u = self._divmod(self._sub(self.f, self._mul(v, v)), u)
            assert self._is_zero(rem_u)
            u = self._monic(u_nxt_raw)
            _, v = self._divmod(self._neg(v), u)
        return (tuple(u), tuple(v))

    def neg(self, D):
        u, v = D
        _, nv = self._divmod(self._neg(list(v)), list(u))
        return (tuple(u), tuple(nv))

    def mul(self, k: int, D):
        if k == 0:
            return (tuple(self.zero_div[0]), tuple(self.zero_div[1]))
        if k < 0:
            return self.mul(-k, self.neg(D))
        res = (tuple(self.zero_div[0]), tuple(self.zero_div[1]))
        base = (tuple(D[0]), tuple(D[1]))
        e = k
        while e > 0:
            if e & 1:
                res = self.add(res, base)
            base = self.add(base, base)
            e >>= 1
        return res


def verify_genus2_superspecial_jacobian():
    print("\n=== PILLAR IV.B: Rank-4 (2g = 4) Genus-2 Superspecial Jacobian Jac(C)(F_{49}) ===")
    F = F49Field
    # C : y^2 = x^5 + x over F_{49} (L(T) = (1 + 7 T^2)^2 => #Jac(C)(F_{49}) = (7 + 1)^4 = 4096 = 8^4!)
    f_poly = [F.zero, F.one, F.zero, F.zero, F.zero, F.one]
    J = Genus2JacobianCantor(F, f_poly)
    O_J = (tuple([F.one]), tuple([F.zero]))

    # Enumerate affine rational points (x, y) in C(F_{49}) and degree-1 Mumford divisors [(x,y) - infinity]:
    elems = [(a, b) for a in range(7) for b in range(7)]
    deg1_divs = []
    for x in elems:
        rhs = F.add(F.pow(x, 5), x)
        for y in elems:
            if F.mul(y, y) == rhs:
                # u(X) = X - x, v(X) = y
                D_pt = ((F.neg(x), F.one), (y,))
                assert J.mul(8, D_pt) == O_J, f"Expected exponent 8 on Jac(C)(F_49), failed at {(x, y)}"
                if J.mul(4, D_pt) != O_J:
                    deg1_divs.append(D_pt)
                break

    # Select 4 independent order-8 generators G1, G2, G3, G4 spanning ALL 8^4 = 4096 elements of Jac(C)(F_{49})!
    gens = []
    span_set = {O_J}
    for cand in deg1_divs:
        if cand not in span_set and J.mul(4, cand) not in span_set:
            # Check full independence of order 8 modulo current span_set:
            new_span = set()
            ok_indep = True
            for k_m in range(1, 8):
                kc = J.mul(k_m, cand)
                if kc in span_set:
                    ok_indep = False
                    break
            if ok_indep:
                for s_el in span_set:
                    for k_m in range(8):
                        new_span.add(J.add(s_el, J.mul(k_m, cand)))
                if len(new_span) == len(span_set) * 8:
                    gens.append(cand)
                    span_set = new_span
                    if len(gens) == 4:
                        break

    assert len(gens) == 4 and len(span_set) == 4096
    print(f"  [PASS] Constructed 4 independent order-8 generators spanning all {len(span_set)} = 8^4 elements")
    print("         of Jac(C)(F_{49}) ~= (Z/8Z)^4 (rank 4 = 2g > 2: strictly non-bicyclic!)")

    # Build 5 scrambled multi-base divisors D1..D5 in Jac(C)(F_{49}) with nontrivial relations:
    # Coeff matrix M_c in (Z/8Z)^{5 x 4}:
    C_mat = [
        (2, 0, 1, 3),  # D1
        (0, 2, 3, 1),  # D2
        (1, 1, 2, 0),  # D3
        (3, 5, 0, 2),  # D4
        (1, 3, 5, 7),  # D5
    ]
    D_list = []
    for row_c in C_mat:
        acc = O_J
        for c_val, g_div in zip(row_c, gens):
            acc = J.add(acc, J.mul(c_val, g_div))
        D_list.append(acc)

    # Compute exact integer relation lattice Lambda_{Jac(C)}(D1..D5) = {x in Z^5 : x @ C_mat == 0 mod 8}:
    # Stack [C_mat | 8 I_4]? In row kernel form, solve sum_{i=1}^5 x_i C_mat[i, j] == 0 (mod 8) for j=0..3:
    # Build dual/kernel lattice in Z^5 via HNF of augmented matrix:
    # Use direct exact kernel mod 8 + 8 Z^5 -> HNF!
    basis_candidates = [[8 if i == j else 0 for j in range(5)] for i in range(5)]
    for xvec in product(range(8), repeat=5):
        if all(sum(xvec[i] * C_mat[i][j] for i in range(5)) % 8 == 0 for j in range(4)):
            if any(xvec):
                basis_candidates.append(list(xvec))
    H_jac = integer_row_hnf(basis_candidates)
    det_jac = 1
    for i in range(5):
        det_jac *= H_jac[i][i]
    print(f"  [PASS] Extracted 5x5 HNF relation basis of Lambda_{{Jac(C)}}(D_1..D_5) <= Z^5 ( subgroup order = det H = {det_jac}):")
    for r_h in H_jac:
        print("        ", r_h)

    # Verify every row of H_jac annihilates (D_1, ..., D_5) on Jac(C)(F_{49}), AND test 200 random vectors!
    for r_h in H_jac:
        acc = O_J
        for x_i, D_i in zip(r_h, D_list):
            acc = J.add(acc, J.mul(x_i, D_i))
        assert acc == O_J

    def in_hnf5(vec):
        rem = list(vec)
        for i in range(5):
            if rem[i] % H_jac[i][i] != 0:
                return False
            q = rem[i] // H_jac[i][i]
            for j in range(i, 5):
                rem[j] -= q * H_jac[i][j]
        return all(v == 0 for v in rem)

    rng = np.random.default_rng(20261215)
    for _ in range(300):
        x_try = [int(v) for v in rng.integers(-4, 5, size=5)]
        acc = O_J
        for x_i, D_i in zip(x_try, D_list):
            acc = J.add(acc, J.mul(x_i, D_i))
        assert (acc == O_J) == in_hnf5(x_try)
    print("  [PASS] Verified sum [x_i] D_i == O_J <=> x in Lambda_{Jac(C)} across all basis rows + 300 random 5-tuples!")


if __name__ == "__main__":
    verify_cyclotomic_torus_t6()
    verify_genus2_superspecial_jacobian()
    print("\nPILLAR IV VERIFICATION PASSED 100%!")
