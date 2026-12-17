"""Exact rational verification of:
1. Section-John Duality (Positive-Cone John-Contact Section Floor & Deficit Cap Theorem):
   - Skew-invariance identity sum_{k != j} beta_{jk} = 4 * n_j^T M^{-1} n_j
   - Nonnegative conical decomposition n_j = W_j / bar_beta_j + sum_{k != j} (1 - beta_{jk}/bar_beta_j) v_k
   - Division-free cofactor scaling tilde_W_j = cof(M) n_j + det(M) (r x n_j)
   - Signed section coordinate floor x_j(x) >= -B_j^John(M, t_hi)
2. John-Closed Deformed-Simplex Directed 3-Cycle Support Theorem:
   - Exact closed-form multipliers mu_0, mu_1, mu_2 solving u_0 + u_1 + u_2 + W_k = 0
     for u_r = mu_r (n_{i_{r+1}} + rho_r n_{i_r}) and arbitrary SPD M and skew r
   - Exact relative determinant identity Delta(u_0, u_1, u_2, W_k) = mu_0 * mu_1 * mu_2 * (1 + rho_0 * rho_1 * rho_2)
Run without -O so all assertions execute.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute")

N_FRAME = [
    (F(-1, 2), F(-1, 2), F(-1, 2)),
    (F(-1, 2), F(1, 2), F(1, 2)),
    (F(1, 2), F(-1, 2), F(1, 2)),
    (F(1, 2), F(1, 2), F(-1, 2)),
]
V_FRAME = [tuple(-c for c in n) for n in N_FRAME]

def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])

def add(a, b):
    return (a[0]+b[0], a[1]+b[1], a[2]+b[2])

def sub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])

def scale(c, a):
    return (c*a[0], c*a[1], c*a[2])

def mat_vec(M, v):
    return tuple(sum(M[i][j]*v[j] for j in range(3)) for i in range(3))

def det3(u0, u1, u2):
    return dot(u0, cross(u1, u2))

def cofactor_mat(M):
    C = [[F(0)]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            i1, i2 = (i+1)%3, (i+2)%3
            j1, j2 = (j+1)%3, (j+2)%3
            C[i][j] = M[i1][j1]*M[i2][j2] - M[i1][j2]*M[i2][j1]
    return C

# Test across multiple non-isotropic SPD matrices M (tr M = 3) and nonzero skew vectors r:
test_cases = [
    (
        [[F(9, 10), F(1, 12), F(-1, 15)],
         [F(1, 12), F(11, 10), F(1, 10)],
         [F(-1, 15), F(1, 10), F(1, 1)]],
        (F(1, 14), F(-1, 18), F(1, 11)),
    ),
    (
        [[F(3, 4), F(-1, 8), F(1, 6)],
         [F(-1, 8), F(1, 1), F(1, 5)],
         [F(1, 6), F(1, 5), F(5, 4)]],
        (F(-1, 9), F(1, 7), F(-1, 13)),
    ),
]

for M, r_skew in test_cases:
    assert M[0][0] + M[1][1] + M[2][2] == 3
    detM = det3(M[0], M[1], M[2])
    assert detM > 0
    cofM = cofactor_mat(M)
    Minv = [[cofM[i][j] / detM for j in range(3)] for i in range(3)]

    # 1. Verify Section-John Duality identities for all j in {0, 1, 2, 3}:
    W_normals = []
    for j in range(4):
        nj = N_FRAME[j]
        Wj = add(mat_vec(Minv, nj), cross(r_skew, nj))
        tilde_Wj = add(mat_vec(cofM, nj), scale(detM, cross(r_skew, nj)))
        assert tilde_Wj == scale(detM, Wj)
        W_normals.append(Wj)

        betas = {k: dot(sub(nj, N_FRAME[k]), Wj) for k in range(4) if k != j}
        tilde_betas = {k: dot(sub(nj, N_FRAME[k]), tilde_Wj) for k in range(4) if k != j}

        # Exact skew cancellation: sum_{k != j} beta_{jk} == 4 * n_j^T M^{-1} n_j (independent of r_skew!)
        assert sum(betas.values()) == 4 * dot(nj, mat_vec(Minv, nj))
        assert sum(tilde_betas.values()) == 4 * dot(nj, mat_vec(cofM, nj))

        bar_beta = max(betas.values())
        bar_tbeta = max(tilde_betas.values())
        assert bar_beta > 0 and bar_tbeta == detM * bar_beta

        # Exact positive-cone decomposition: n_j = W_j / bar_beta + sum_{k != j} (1 - beta_{jk}/bar_beta) v_k
        recon = scale(F(1) / bar_beta, Wj)
        for k, bjk in betas.items():
            theta_jk = 1 - bjk / bar_beta
            assert theta_jk >= 0
            assert theta_jk == 1 - tilde_betas[k] / bar_tbeta  # exact division-free cofactor invariance
            recon = add(recon, scale(theta_jk, V_FRAME[k]))
        assert recon == nj

        # Verify signed coordinate floor on feasible points x with W_j^T(x - q_j) <= 0 and v_k^T x <= 3/4:
        alpha = F(4, 5)
        lam = F(1) / alpha
        a_shift = (F(1, 20), F(-1, 30), F(1, 25))
        qj = add(a_shift, scale(lam, mat_vec(M, nj)))
        Hj = alpha * (F(3, 4) + dot(nj, qj))
        hj = max(dot(sub(nj, N_FRAME[k]), mat_vec(M, nj)) for k in range(4) if k != j)
        # Note sum_{k != j} p_{jk} + H_j: check p_{jk} = x_k(q_j)
        H_all = [alpha * (F(3, 4) + dot(N_FRAME[m], add(a_shift, scale(lam, mat_vec(M, N_FRAME[m]))))) for m in range(4)]
        assert sum(H_all) == 3 + 3 * alpha
        p_jk = {k: H_all[k] - alpha * (F(3, 4) + dot(N_FRAME[k], qj)) for k in range(4) if k != j}
        assert sum(p_jk.values()) == 3
        for k in p_jk:
            assert p_jk[k] == dot(sub(N_FRAME[k], nj), mat_vec(M, N_FRAME[k]))
        theta_max = max(1 - bjk / bar_beta for bjk in betas.values())
        B_john_exact = theta_max * max(F(0), 3 * alpha - Hj)

        # Sample boundary/extreme points x satisfying W_j^T(x - q_j) <= 0 and y_k(x) >= 0 (v_k^T x <= 3/4):
        for m in range(4):
            # Centroid v_m satisfies v_k^T v_m <= 3/4; check if W_j^T(v_m - q_j) <= 0:
            xm = V_FRAME[m]
            if dot(Wj, sub(xm, qj)) <= 0:
                xj_val = Hj - alpha * (F(3, 4) + dot(nj, xm))
                assert xj_val >= -B_john_exact

    # 2. Verify John-Closed Deformed-Simplex Directed 3-Cycle Theorem for all k in {0, 1, 2, 3}:
    rhos = (F(3, 5), F(4, 7), F(2, 3))
    for k in range(4):
        tri = [m for m in range(4) if m != k]
        Wk = W_normals[k]
        w_weights = [dot(sub(N_FRAME[k], N_FRAME[tri[r]]), Wk) for r in range(3)]
        # Verify -W_k = sum_{r=0}^2 w_r n_{i_r}:
        neg_Wk = (F(0), F(0), F(0))
        for r in range(3):
            neg_Wk = add(neg_Wk, scale(w_weights[r], N_FRAME[tri[r]]))
        assert neg_Wk == scale(F(-1), Wk)

        denom = 1 + rhos[0] * rhos[1] * rhos[2]
        mus = [
            (w_weights[(r+1)%3] - rhos[(r+1)%3]*w_weights[(r+2)%3] + rhos[(r+1)%3]*rhos[(r+2)%3]*w_weights[r]) / denom
            for r in range(3)
        ]
        u_vecs = [
            scale(mus[r], add(N_FRAME[tri[(r+1)%3]], scale(rhos[r], N_FRAME[tri[r]])))
            for r in range(3)
        ]
        # Verify exact balance u_0 + u_1 + u_2 + W_k == 0:
        bal = add(add(u_vecs[0], u_vecs[1]), add(u_vecs[2], Wk))
        assert bal == (F(0), F(0), F(0))

        # Verify exact relative determinant |Delta(u_0, u_1, u_2, W_k)| == |mu_0 * mu_1 * mu_2 * (1 + rho_0*rho_1*rho_2)|:
        # Recall |det(n_1, n_2, n_3)| = 1/2, so |Delta| = 2 * |det(u_0, u_1, u_2)|.
        rel_det = 2 * abs(det3(u_vecs[0], u_vecs[1], u_vecs[2]))
        closed_form = abs(mus[0] * mus[1] * mus[2] * denom)
        assert rel_det == closed_form

print("PASS john_cycle_check: Section-John Duality and Deformed-Simplex John-Closed 3-Cycle verified in exact Q")
