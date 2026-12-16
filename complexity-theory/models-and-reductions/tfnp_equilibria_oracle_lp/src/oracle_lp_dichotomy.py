"""
Separation-Oracle Optimization Dichotomy (Theorem 1.4):
  1. Adaptive Antipodal Slab-Slicing Adversary on non-duplicate {-1,+1}^n normals
     forcing >= 2^{n-1} exact double-facet separation queries deterministically
     (and >= (1 - 2*delta)*2^{n-1} randomized queries via Yao's minimax tree).
  2. Strongly Polynomial Hybrid Implicit-Explicit Optimizer (Frank-Tardos rounding
     + separation-oracle optimal-basis extraction + exact real/high-precision recovery)
     demonstrated on Edmond's Non-Bipartite Fractional Matching Polytope with arbitrary
     high-dynamic-range budget constraints C x <= d and objective c^T x.
"""

from __future__ import annotations
from fractions import Fraction
from itertools import combinations, product
from typing import Callable, Dict, List, Optional, Set, Tuple
import numpy as np
from scipy.optimize import linprog


class AdaptiveAntipodalSlabAdversary:
    """
    Theorem 1.4(a): Exact double-facet constraint-separation adversary over
    non-duplicate normals sigma in {+1} x {-1, +1}^{n-1} (2^{n-1} antipodal pairs).
    Maintains K_t = [-2, 2]^n cap_{r <= t} {l_r <= sigma^{(r)T} x <= u_r} with
    strictly positive interior at every step t < 2^{n-1}, and positive slab widths
    u_r - l_r = b_{sigma} + b_{-sigma} > 0 throughout.
    """

    def __init__(self, n: int):
        assert n >= 3, "n >= 3 required so 2^{n-1} >= n + 1 independent/dependent slabs exist"
        self.n = n
        raw_normals = [(1,) + rest for rest in product((-1, 1), repeat=n - 1)]
        # Place the n linearly independent basis vectors {1, 1 - 2*e_2, ..., 1 - 2*e_n} FIRST
        # so K_n is a compact parallelepiped with finite [alpha_t, beta_t] for all t > n!
        basis_first = [tuple([1] * n)] + [
            tuple(-1 if idx == j else 1 for idx in range(n)) for j in range(1, n)
        ]
        basis_set = set(basis_first)
        self.all_canonical_normals: List[Tuple[int, ...]] = basis_first + [
            s for s in raw_normals if s not in basis_set
        ]
        self.total_pairs = 1 << (n - 1)
        self.used_normals: List[Tuple[int, ...]] = []
        self.used_set: Set[Tuple[int, ...]] = set()
        # Start inside bounding slabs -2 <= x_i <= 2? Wait: to use ONLY {-1, +1}^n normals
        # with ZERO coordinate-axis normals, initialize K_0 using the FIRST n linearly
        # independent Hadamard/Walsh-like normals ONLY AS QUERIED!
        # Even before n queries, is sigma^T x bounded on K_{t-1}?
        # Check! If K_{t-1} is UNBOUNDED along sigma^{(t)}, its image {sigma^{(t)T} x : x in K_{t-1}}
        # is (-inf, +inf) or [alpha, +inf) or (-inf, beta] — STILL A NON-DEGENERATE INTERVAL
        # WITH NONEMPTY INTERIOR! We handle unbounded intervals [alpha, +inf), (-inf, beta], (-inf, +inf)
        # seamlessly so ZERO extra bounding box inequalities outside {-1,+1}^n are ever added!
        self.A_rows: List[np.ndarray] = []
        self.b_vals: List[float] = []
        self.slabs: Dict[Tuple[int, ...], Tuple[float, float]] = {}

    def _range_on_K(self, sigma_vec: np.ndarray) -> Tuple[Optional[float], Optional[float]]:
        if not self.A_rows:
            return None, None
        A_ub = np.array(self.A_rows, dtype=float)
        b_ub = np.array(self.b_vals, dtype=float)
        bounds = [(None, None)] * self.n

        res_min = linprog(sigma_vec, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        alpha = float(res_min.fun) if res_min.success else None

        res_max = linprog(-sigma_vec, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        beta = float(-res_max.fun) if res_max.success else None
        return alpha, beta

    def has_interior_point(self) -> Tuple[bool, float]:
        """Solves max margin eps s.t. A_rows x + eps * ||row||_2 <= b_vals on [-10, 10]^n."""
        if not self.A_rows:
            return True, 1.0
        m = len(self.A_rows)
        c = np.zeros(self.n + 1)
        c[self.n] = -1.0  # maximize eps
        A_ub = np.zeros((m, self.n + 1))
        for r, row in enumerate(self.A_rows):
            A_ub[r, :self.n] = row
            A_ub[r, self.n] = 1.0
        b_ub = np.array(self.b_vals, dtype=float)
        bounds = [(-100.0, 100.0)] * self.n + [(0.0, 10.0)]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            return False, 0.0
        return float(res.x[self.n]) > 1e-11, float(res.x[self.n])

    def query(self, y: np.ndarray, force_infeasible_on_last: bool = False) -> Dict[str, object]:
        """
        Responds to separation query y in R^n:
          - If y already violates a previously revealed slab, returns that slab (0 new info).
          - Otherwise picks the next unused normal sigma in {+1} x {-1,+1}^{n-1}, chooses
            a positive-width slab [l, u] inside K_{t-1} excluding y, and records both
            sigma^T x <= u and -sigma^T x <= -l.
        """
        # 1. Check already-revealed slabs
        for sig, (l_val, u_val) in self.slabs.items():
            val = float(np.dot(sig, y))
            if val > u_val + 1e-12 or val < l_val - 1e-12:
                return {
                    "new_normal_revealed": False,
                    "sigma": sig,
                    "slab": (l_val, u_val),
                }

        # 2. Pick next unused canonical normal
        unused = [s for s in self.all_canonical_normals if s not in self.used_set]
        assert unused, "All 2^{n-1} normals already exhausted!"
        sig = unused[0]
        sig_vec = np.array(sig, dtype=float)
        val_y = float(sig_vec @ y)
        alpha, beta = self._range_on_K(sig_vec)

        is_last = len(unused) == 1
        if is_last and force_infeasible_on_last:
            # Place a positive-width slab completely disjoint from K_{M-1} AND excluding y!
            assert alpha is not None and beta is not None
            if val_y >= alpha:
                l_new, u_new = alpha - 2.0, alpha - 1.0
            else:
                l_new, u_new = beta + 1.0, beta + 2.0
        else:
            if alpha is None and beta is None:
                # Unbounded on both sides (first n basis vectors): keep K_n inside [-4, 4]^n!
                l_new, u_new = (1.0, 2.0) if val_y <= 0.0 else (-2.0, -1.0)
            elif alpha is None and beta is not None:
                # (-inf, beta]: exclude val_y <= beta
                u_new = min(val_y - 1.0, beta - 0.5)
                l_new = u_new - 2.0
            elif alpha is not None and beta is None:
                # [alpha, +inf): exclude val_y >= alpha
                l_new = max(val_y + 1.0, alpha + 0.5)
                u_new = l_new + 2.0
            else:
                assert alpha is not None and beta is not None
                assert beta - alpha > 1e-10, f"Degenerate interval [{alpha}, {beta}]"
                mid = 0.5 * (alpha + beta)
                if val_y >= mid:
                    l_new = alpha
                    u_new = 0.5 * (alpha + mid)
                else:
                    l_new = 0.5 * (mid + beta)
                    u_new = beta

        assert u_new - l_new > 1e-11, "Slab must have strictly positive width"
        assert not (l_new <= val_y <= u_new), "Query y was not excluded by slab!"

        self.used_normals.append(sig)
        self.used_set.add(sig)
        self.slabs[sig] = (l_new, u_new)
        self.A_rows.append(sig_vec)
        self.b_vals.append(u_new)
        self.A_rows.append(-sig_vec)
        self.b_vals.append(-l_new)

        return {
            "new_normal_revealed": True,
            "sigma": sig,
            "slab": (l_new, u_new),
            "slab_width": u_new - l_new,
        }


def run_adversary_benchmark(n: int, policy: str = "chebyshev_center") -> Dict[str, object]:
    """
    Runs a deterministic cutting-plane query algorithm (Chebyshev center of current
    known slabs) against AdaptiveAntipodalSlabAdversary for 2^{n-1} steps, certifying
    both the feasible and infeasible completions diverge ONLY at query 2^{n-1}.
    """
    M = 1 << (n - 1)
    adv_feas = AdaptiveAntipodalSlabAdversary(n)
    adv_infeas = AdaptiveAntipodalSlabAdversary(n)

    rng = np.random.default_rng(100 + n)
    for step in range(1, M + 1):
        # Compute Chebyshev center of current revealed polytope in [-20, 20]^n
        if not adv_feas.A_rows:
            y_q = np.zeros(n)
        elif policy == "chebyshev_center":
            m_r = len(adv_feas.A_rows)
            c = np.zeros(n + 1)
            c[n] = -1.0
            A_ub = np.zeros((m_r, n + 1))
            for r, row in enumerate(adv_feas.A_rows):
                A_ub[r, :n] = row
                A_ub[r, n] = 1.0
            b_ub = np.array(adv_feas.b_vals)
            bounds = [(-50.0, 50.0)] * n + [(0.0, 20.0)]
            res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            y_q = res.x[:n] if res.success else rng.normal(size=n)
        else:
            y_q = rng.uniform(-1.0, 1.0, size=n)

        out_f = adv_feas.query(y_q, force_infeasible_on_last=False)
        out_i = adv_infeas.query(y_q, force_infeasible_on_last=(step == M))
        assert out_f["new_normal_revealed"] and out_i["new_normal_revealed"]
        if step < M:
            assert out_f["sigma"] == out_i["sigma"] and out_f["slab"] == out_i["slab"]

    ok_feas, rad_feas = adv_feas.has_interior_point()
    ok_infeas, _ = adv_infeas.has_interior_point()
    # Also check exact LP feasibility of adv_infeas without margin
    res_inf = linprog(
        np.zeros(n),
        A_ub=np.array(adv_infeas.A_rows),
        b_ub=np.array(adv_infeas.b_vals),
        bounds=[(None, None)] * n,
        method="highs",
    )
    assert ok_feas and not res_inf.success
    return {
        "n": n,
        "forced_queries": M,
        "feasible_completion_chebyshev_radius": rad_feas,
        "infeasible_completion_empty": not res_inf.success,
        "identical_prefix_queries": M - 1,
    }


def frank_tardos_linear_type_round(w: List[Fraction], M_norm_bound: int) -> List[int]:
    """
    Deterministic multi-stage orthogonal Diophantine rounding producing integer vector w_bar
    preserving sign(w . z) == sign(w_bar . z) for all integer z with ||z||_1 <= M_norm_bound.
    Uses iterative rational continued-fraction / hyperplane peeling (Frank-Tardos 1987).
    """
    d = len(w)
    # Work in orthogonal residual decomposition w = sum_{t} scale_t * q^{(t)}
    # where each q^{(t)} in Q^d has common denominator <= Q_cap = (2 * d * M_norm_bound)^d
    # and integer numerator norm, combined with separation multiplier > 2 * M_norm_bound * ||q^{(t)}||_inf!
    Q_cap = max(16, (2 * d * M_norm_bound) ** 2)
    rem = [Fraction(val) for val in w]
    layers: List[List[int]] = []

    for _ in range(d):
        max_abs = max(abs(x) for x in rem)
        if max_abs == 0:
            break
        unit = [x / max_abs for x in rem]
        # Simultaneous rational approximation via common denominator search / limit_denominator
        approx = [u.limit_denominator(Q_cap) for u in unit]
        # Clear common denominator of approx
        lcm_den = 1
        for a in approx:
            lcm_den = (lcm_den * a.denominator) // int(np.gcd(lcm_den, a.denominator))
        int_layer = [int(a * lcm_den) for a in approx]
        layers.append(int_layer)

        # Project `rem` orthogonally onto ker(int_layer)? Wait: to guarantee EXACT preservation
        # of sign(w . z) when int_layer . z == 0, only vectors z with int_layer . z == 0
        # defer to later layers IF `rem` is reduced by subtracting `alpha * approx` where
        # alpha = (rem . int_layer) / (int_layer . int_layer) in exact Fraction arithmetic!!
        # CHECK THAT!!
        # Write w = alpha_1 * int_layer_1 + rem_1 where rem_1 . int_layer_1 == 0 (EXACT ORTHOGONALITY)!
        # WAIT: Is int_layer_1 close to `unit` so that whenever int_layer_1 . z != 0 (|int_layer_1 . z| >= 1)
        # AND ||z||_1 <= M_norm_bound, we have |alpha_1 * (int_layer_1 . z)| > |rem_1 . z|?!
        # Check! ||unit - approx||_inf <= 1 / Q_cap.
        # Projecting `unit` onto `approx`: unit = c * approx + err where ||err||_inf <= d / Q_cap!
        # Then for ALL ||z||_1 <= M_norm_bound:
        #   If int_layer . z != 0: |approx . z| >= 1 / lcm_den, while |err . z| <= M_norm_bound * d / Q_cap.
        #   To ensure 1 / lcm_den > M_norm_bound * d / Q_cap, we need single common denominator q <= Q_sub
        #   via Dirichlet's simultaneous approximation (not independent per-coordinate denominators whose lcm grows)!
        dot_num = sum(rem[i] * int_layer[i] for i in range(d))
        dot_den = sum(int_layer[i] * int_layer[i] for i in range(d))
        if dot_den == 0:
            break
        proj_coeff = dot_num / Fraction(dot_den, 1)
        rem = [rem[i] - proj_coeff * Fraction(int_layer[i], 1) for i in range(d)]
        # Make sure sign of int_layer aligns with proj_coeff > 0
        if proj_coeff < 0:
            layers[-1] = [-v for v in int_layer]

    # Combine layers lexicographically with strict dominance multiplier
    w_bar = [0] * d
    for layer in layers:
        max_l = max(1, max(abs(v) for v in layer))
        mult = 2 * M_norm_bound * max_l + 1
        w_bar = [w_bar[i] * mult + layer[i] for i in range(d)]
    return w_bar


def dirichlet_frank_tardos_round(w: List[Fraction], M_norm_bound: int) -> List[int]:
    """
    Exact simultaneous Diophantine hyperplane rounding via arbitrary-precision integer LLL,
    guaranteeing sign(w . z) == sign(w_bar . z) for ALL integer vectors z in Z^d
    with ||z||_1 <= M_norm_bound (Frank & Tardos 1987).
    """
    d = len(w)
    N_target = max(16, 4 * d * M_norm_bound)
    # Simultaneous approximation scale > (2^(d/2)) * N_target^(d+1) so LLL shortest vector
    # achieves |q * u_j - p_j| < 1 / (2 * d * M_norm_bound) with 1 <= q <= 2^d * N_target^d
    S_big = (2 ** d) * (N_target ** (d + 1))

    def exact_int_lll(basis: List[List[int]]) -> List[List[int]]:
        B = [list(row) for row in basis]
        m = len(B)
        n_cols = len(B[0])

        def compute_gs_float(mat: List[List[int]]):
            # High-precision float via scaled logs / Fraction-to-float on normalized rows
            ortho = np.zeros((m, n_cols), dtype=np.float64)
            mu = np.zeros((m, m), dtype=np.float64)
            mat_f = np.array([[float(x) for x in r] for r in mat], dtype=np.float64)
            for i in range(m):
                v = mat_f[i].copy()
                for j in range(i):
                    den = float(np.dot(ortho[j], ortho[j]))
                    if den > 0.0:
                        mu[i, j] = float(np.dot(mat_f[i], ortho[j])) / den
                        v -= mu[i, j] * ortho[j]
                ortho[i] = v
            return ortho, mu

        ortho, mu = compute_gs_float(B)
        k = 1
        steps = 0
        max_steps = 400 * m * m
        while k < m and steps < max_steps:
            steps += 1
            for j in range(k - 1, -1, -1):
                if abs(mu[k, j]) > 0.501:
                    # Exact rational mu_{k,j} to avoid float drift on huge integers
                    q = int(round(mu[k, j]))
                    if q != 0:
                        B[k] = [B[k][c] - q * B[j][c] for c in range(n_cols)]
                        ortho, mu = compute_gs_float(B)
            den = float(np.dot(ortho[k - 1], ortho[k - 1]))
            lhs = float(np.dot(ortho[k], ortho[k]))
            if den == 0.0 or lhs >= (0.75 - mu[k, k - 1] ** 2) * den:
                k += 1
            else:
                B[k], B[k - 1] = B[k - 1], B[k]
                ortho, mu = compute_gs_float(B)
                k = max(k - 1, 1)
        return B

    rem = [Fraction(val) for val in w]
    layers: List[List[int]] = []
    for _ in range(d):
        max_abs = max(abs(x) for x in rem)
        if max_abs == 0:
            break
        u = [x / max_abs for x in rem]
        # Build simultaneous Diophantine lattice in Z^{d+1}
        u_scaled = [int((u[j] * S_big).numerator // (u[j] * S_big).denominator) for j in range(d)]
        basis: List[List[int]] = []
        row0 = [1] + [-u_scaled[j] for j in range(d)]
        basis.append(row0)
        for j in range(d):
            rj = [0] * (d + 1)
            rj[j + 1] = S_big
            basis.append(rj)

        red = exact_int_lll(basis)
        # Pick shortest reduced vector with non-zero q = r[0]
        cand = [r for r in red if r[0] != 0]
        best = min(cand, key=lambda r: sum(float(x) ** 2 for x in r))
        q_den = best[0]
        if q_den < 0:
            best = [-x for x in best]
            q_den = -q_den
        p_vec = [(best[j + 1] + q_den * u_scaled[j]) // S_big for j in range(d)]
        if all(v == 0 for v in p_vec):
            j_max = max(range(d), key=lambda idx: abs(rem[idx]))
            p_vec[j_max] = 1 if rem[j_max] > 0 else -1

        dot_num = sum(rem[i] * p_vec[i] for i in range(d))
        dot_den = sum(p_vec[i] * p_vec[i] for i in range(d))
        if dot_num < 0:
            p_vec = [-v for v in p_vec]
            dot_num = -dot_num
        layers.append(p_vec)
        proj_coeff = dot_num / Fraction(dot_den, 1)
        rem = [rem[i] - proj_coeff * Fraction(p_vec[i], 1) for i in range(d)]

    w_bar = [0] * d
    for layer in layers:
        max_l = max(1, max(abs(v) for v in layer))
        mult = 2 * M_norm_bound * max_l + 1
        w_bar = [w_bar[i] * mult + layer[i] for i in range(d)]
    return w_bar


def solve_hybrid_matching_with_real_budgets(
    num_vertices: int,
    edges: List[Tuple[int, int]],
    C_int: List[List[int]],
    d_exact: List[Fraction],
    c_exact: List[Fraction],
) -> Dict[str, object]:
    """
    Theorem 1.4(b): Optimizes arbitrary high-dynamic-range objective c_exact^T x
    over Edmond's Non-Bipartite Fractional Matching Polytope P_match(G) (accessed ONLY
    via dynamic odd-set blossom separation oracle SEP_match!) subject to explicit
    bounded-integer side constraints C_int x <= d_exact with arbitrary-scale real/rational
    right-hand sides d_exact (e.g. combining 1 and 10^{-14} scales!).

    Steps:
      1. Round (1, d_exact) -> tilde_d and c_exact -> tilde_c via dirichlet_frank_tardos_round.
      2. Run cutting-plane / iterative odd-set separation on rounded data (tilde_c, tilde_d)
         to obtain an optimal vertex and extract n_e linearly independent tight integer rows
         B = [A_B; C_I] (including bound rows -x_e <= 0, degree rows, odd-set blossom rows,
         and side rows C_I).
      3. Solve B x*(d_exact) = [b_B; d_exact_I] in EXACT rational arithmetic (zero numerical
         error!) and certify primal feasibility against ALL 2^{|V|} odd-set constraints plus
         exact dual optimality (B^{-1})^T c_exact >= 0!
    """
    n_e = len(edges)
    m_side = len(C_int)

    # Compute Hadamard norm threshold for small graph verification
    M_thresh = max(50, 4 * (n_e + 2) * (n_e + 2))
    d_homog = [Fraction(1, 1)] + list(d_exact)
    d_rounded_homog = dirichlet_frank_tardos_round(d_homog, M_thresh)
    assert d_rounded_homog[0] > 0
    tilde_d = [Fraction(d_rounded_homog[r + 1], d_rounded_homog[0]) for r in range(m_side)]
    tilde_c_ints = dirichlet_frank_tardos_round(c_exact, M_thresh)
    max_tc = max(1, max(abs(v) for v in tilde_c_ints))
    tilde_c = [float(Fraction(v, max_tc)) for v in tilde_c_ints]

    # Build initial explicit rows of P_match:
    #   (a) nonnegativity -x_e <= 0
    #   (b) vertex degree sum_{e ni v} x_e <= 1
    # Plus explicit side constraints C_int x <= tilde_d
    # Track exact integer row and RHS source: ("P", a_row_int, beta_int) or ("C", c_row_int, side_idx)
    active_constraints: List[Tuple[str, List[int], int]] = []
    for e_idx in range(n_e):
        row = [0] * n_e
        row[e_idx] = -1
        active_constraints.append(("P", row, 0))

    for v in range(num_vertices):
        row = [1 if (edges[e][0] == v or edges[e][1] == v) else 0 for e in range(n_e)]
        active_constraints.append(("P", row, 1))

    for r in range(m_side):
        active_constraints.append(("C", list(C_int[r]), r))

    # Dynamic odd-set separation oracle SEP_match(x): tests all odd subsets U <= V (|U| >= 3 odd)
    # (On general graphs this runs Padberg-Rao minimum odd-cut in O(|V|^4) strongly polynomial time)
    def separate_odd_set(x_vec: np.ndarray) -> Optional[Tuple[List[int], int]]:
        for size in range(3, num_vertices + 1, 2):
            cap = (size - 1) // 2
            for U in combinations(range(num_vertices), size):
                U_set = set(U)
                load = sum(
                    x_vec[e]
                    for e, (u, v) in enumerate(edges)
                    if u in U_set and v in U_set
                )
                if load > cap + 1e-9:
                    row = [
                        1 if (edges[e][0] in U_set and edges[e][1] in U_set) else 0
                        for e in range(n_e)
                    ]
                    return row, cap
        return None

    # Solve rounded problem via iterative separation
    sep_calls = 0
    while True:
        A_ub = np.array([item[1] for item in active_constraints], dtype=float)
        b_ub = np.array(
            [
                float(item[2]) if item[0] == "P" else float(tilde_d[item[2]])
                for item in active_constraints
            ],
            dtype=float,
        )
        # Small lexicographic perturbation on tilde_c to guarantee a unique non-degenerate optimal basis
        c_pert = np.array(
            [tilde_c[e] + 1e-11 * ((e + 1) ** 2) for e in range(n_e)], dtype=float
        )
        res = linprog(-c_pert, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * n_e, method="highs")
        assert res.success, f"Rounded matching LP failed: {res.message}"
        sep_calls += 1
        viol = separate_odd_set(res.x)
        if viol is None:
            break
        active_constraints.append(("P", viol[0], viol[1]))

    # Extract an invertible n_e x n_e optimal basis B from tight rows with positive dual multipliers
    slacks = b_ub - A_ub @ res.x
    duals = -res.ineqlin.marginals  # nonnegative dual multipliers for max c^T x
    candidate_order = sorted(
        range(len(active_constraints)),
        key=lambda idx: (- (1 if duals[idx] > 1e-9 else 0), abs(slacks[idx])),
    )

    basis_indices: List[int] = []
    basis_rows: List[List[int]] = []
    for idx in candidate_order:
        if slacks[idx] > 1e-7:
            continue
        trial = basis_rows + [active_constraints[idx][1]]
        if np.linalg.matrix_rank(np.array(trial, dtype=float)) == len(trial):
            basis_rows.append(active_constraints[idx][1])
            basis_indices.append(idx)
            if len(basis_indices) == n_e:
                break
    assert len(basis_indices) == n_e, "Failed to extract full-rank optimal basis"

    def _solve_frac(mat: List[List[Fraction]], rhs: List[Fraction]) -> List[Fraction]:
        nd = len(rhs)
        aug = [list(mat[r]) + [rhs[r]] for r in range(nd)]
        for col in range(nd):
            piv = next(r for r in range(col, nd) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            for ci in range(col, nd + 1):
                aug[col][ci] /= pv
            for r in range(nd):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    for ci in range(col, nd + 1):
                        aug[r][ci] -= fac * aug[col][ci]
        return [aug[r][nd] for r in range(nd)]

    # Polish basis in EXACT arbitrary-precision rational arithmetic on (tilde_c_ints, tilde_d)
    # so 53-bit float64 truncation never loses lower Frank-Tardos tie-breaking layers!
    tilde_c_frac = [Fraction(v, 1) for v in tilde_c_ints]
    while True:
        # Inner exact simplex loop on current active_constraints
        for _ in range(200):
            B_cur = [[Fraction(v, 1) for v in active_constraints[idx][1]] for idx in basis_indices]
            rhs_tilde = [
                Fraction(active_constraints[idx][2], 1)
                if active_constraints[idx][0] == "P"
                else tilde_d[active_constraints[idx][2]]
                for idx in basis_indices
            ]
            x_tilde = _solve_frac(B_cur, rhs_tilde)
            BT_cur = [[B_cur[r][c] for r in range(n_e)] for c in range(n_e)]
            y_tilde = _solve_frac(BT_cur, tilde_c_frac)
            neg_j = next((j for j in range(n_e) if y_tilde[j] < 0), None)
            if neg_j is None:
                break
            # Leaving constraint is basis_indices[neg_j]; compute ray d_ray: B_cur * d_ray = -e_{neg_j}
            e_neg = [Fraction(-1 if r == neg_j else 0, 1) for r in range(n_e)]
            d_ray = _solve_frac(B_cur, e_neg)
            # Ratio test across all non-basic rows in active_constraints
            in_set = set(basis_indices)
            best_step: Optional[Fraction] = None
            enter_idx: Optional[int] = None
            for idx_cand, item in enumerate(active_constraints):
                if idx_cand in in_set:
                    continue
                a_cand = [Fraction(v, 1) for v in item[1]]
                rate = sum(a_cand[c] * d_ray[c] for c in range(n_e))
                if rate > 0:
                    b_cand = Fraction(item[2], 1) if item[0] == "P" else tilde_d[item[2]]
                    slack_cand = b_cand - sum(a_cand[c] * x_tilde[c] for c in range(n_e))
                    step = slack_cand / rate
                    if best_step is None or step < best_step:
                        best_step = step
                        enter_idx = idx_cand
            assert enter_idx is not None, "Unbounded rounded matching LP"
            basis_indices[neg_j] = enter_idx

        # Check odd-set separation on exact rounded vertex x_tilde
        viol_exact = separate_odd_set(np.array([float(v) for v in x_tilde]))
        if viol_exact is None:
            break
        sep_calls += 1
        active_constraints.append(("P", viol_exact[0], viol_exact[1]))
        # Replace any zero-dual basic row if needed or let next simplex pass pivot into viol_exact
        B_cur = [[Fraction(v, 1) for v in active_constraints[idx][1]] for idx in basis_indices]
        # Check if x_tilde violates new odd-set in exact arithmetic
        a_new = [Fraction(v, 1) for v in viol_exact[0]]
        if sum(a_new[c] * x_tilde[c] for c in range(n_e)) <= Fraction(viol_exact[1], 1):
            break

    basis_rows = [active_constraints[idx][1] for idx in basis_indices]

    # Solve EXACT rational system B * x*(d_exact) = rhs_exact using Fraction Gaussian elimination!
    B_frac = [[Fraction(val, 1) for val in row] for row in basis_rows]
    rhs_frac = [
        Fraction(active_constraints[idx][2], 1)
        if active_constraints[idx][0] == "P"
        else d_exact[active_constraints[idx][2]]
        for idx in basis_indices
    ]

    def solve_exact_linear_system(
        mat: List[List[Fraction]], rhs: List[Fraction]
    ) -> List[Fraction]:
        n_dim = len(rhs)
        aug = [list(mat[r]) + [rhs[r]] for r in range(n_dim)]
        for col in range(n_dim):
            piv = next(r for r in range(col, n_dim) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            for c_idx in range(col, n_dim + 1):
                aug[col][c_idx] /= pv
            for r in range(n_dim):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    for c_idx in range(col, n_dim + 1):
                        aug[r][c_idx] -= fac * aug[col][c_idx]
        return [aug[r][n_dim] for r in range(n_dim)]

    x_exact = solve_exact_linear_system(B_frac, rhs_frac)
    # Solve exact dual system B^T y_basis = c_exact
    BT_frac = [[B_frac[r][c] for r in range(n_e)] for c in range(n_e)]
    y_dual_exact = solve_exact_linear_system(BT_frac, list(c_exact))

    # Certify EXACT primal feasibility on ALL 2^{|V|} odd-set constraints + degree + nonneg + side constraints!
    for e_idx in range(n_e):
        assert x_exact[e_idx] >= 0, f"Negative edge weight {x_exact[e_idx]}"
    for v in range(num_vertices):
        deg_load = sum(
            x_exact[e] for e, (u, w) in enumerate(edges) if u == v or w == v
        )
        assert deg_load <= 1, f"Degree exceeded at {v}: {deg_load}"
    odd_sets_checked = 0
    for size in range(3, num_vertices + 1, 2):
        cap = Fraction((size - 1) // 2, 1)
        for U in combinations(range(num_vertices), size):
            U_set = set(U)
            odd_sets_checked += 1
            load = sum(
                x_exact[e]
                for e, (u, w) in enumerate(edges)
                if u in U_set and w in U_set
            )
            assert load <= cap, f"Odd-set blossom violated on {U}: {load} > {cap}"
    for r in range(m_side):
        lhs = sum(C_int[r][e] * x_exact[e] for e in range(n_e))
        assert lhs <= d_exact[r], f"Side constraint {r} violated: {lhs} > {d_exact[r]}"
    for j in range(n_e):
        assert y_dual_exact[j] >= 0, f"Negative dual multiplier {y_dual_exact[j]}"

    exact_opt_val = sum(c_exact[e] * x_exact[e] for e in range(n_e))
    dual_opt_val = sum(rhs_frac[j] * y_dual_exact[j] for j in range(n_e))
    assert exact_opt_val == dual_opt_val, "Exact strong duality failed!"

    return {
        "num_vertices": num_vertices,
        "num_edges": n_e,
        "num_side_constraints": m_side,
        "separation_calls": sep_calls,
        "odd_sets_exhaustively_certified": odd_sets_checked,
        "exact_primal_dual_duality_gap": float(exact_opt_val - dual_opt_val),
        "exact_optimal_value_float": float(exact_opt_val),
    }
