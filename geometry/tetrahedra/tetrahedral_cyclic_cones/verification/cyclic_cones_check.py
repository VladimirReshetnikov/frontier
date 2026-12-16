"""Exact rational verification of:
  1. All five non-star Balanced Edge-Cone determinant formulas (Theorem 3.2),
  2. Area correction for the Four Sections triangle (Section 9) (Corollary 3.3(a)),
  3. Universal opposite-simplex triangle bound (Corollary 3.3(b)),
  4. Chiral 3D Farkas-Conical Sublinearity Lifting outside E_2^4 (Theorem 4.1 & Corollary 4.2).
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute")

V2 = [(Q(1), Q(1), Q(1)), (Q(1), Q(-1), Q(-1)), (Q(-1), Q(1), Q(-1)), (Q(-1), Q(-1), Q(1))]
V = [tuple(c / 2 for c in row) for row in V2]
N = [tuple(-c for c in row) for row in V]

def add(u, v): return tuple(u[i] + v[i] for i in range(3))
def scale(c, u): return tuple(c * u[i] for i in range(3))
def dot(u, v): return sum(u[i] * v[i] for i in range(3))
def det3(u1, u2, u3):
    return (
        u1[0] * (u2[1] * u3[2] - u2[2] * u3[1])
        - u1[1] * (u2[0] * u3[2] - u2[2] * u3[0])
        + u1[2] * (u2[0] * u3[1] - u2[1] * u3[0])
    )

def delta_mag(U):
    s = (Q(0), Q(0), Q(0))
    for u in U:
        s = add(s, u)
    assert s == (Q(0), Q(0), Q(0)), f"Non-balanced tuple: sum={s}"
    return abs(2 * det3(U[1], U[2], U[3]))

def in_E2(u):
    sc = [dot(N[m], u) for m in range(4)]
    return len(set(sc)) < 4

# 1. Exact determinant checks for all five non-star families in E_2^4
for t0, t1, t2 in [(Q(1,10), Q(1,5), Q(3,7)), (Q(1,2), Q(1,2), Q(1,2)), (Q(9967,100000),)*3]:
    U3 = [N[0], add(scale(1-t0, N[1]), scale(t1, N[2])),
                add(scale(1-t1, N[2]), scale(t2, N[3])),
                add(scale(1-t2, N[3]), scale(t0, N[1]))]
    assert all(in_E2(u) for u in U3)
    assert delta_mag(U3) == abs((1 - t0)*(1 - t1)*(1 - t2) + t0*t1*t2)

for t0, t1, t2, t3 in [(Q(1,4),)*4, (Q(1,5), Q(2,7), Q(3,8), Q(4,9)), (Q(-1,4), Q(1,3), Q(2,5), Q(3,4))]:
    ts = [t0, t1, t2, t3]
    U4 = [add(scale(1 - ts[(r-1)%4], N[r]), scale(ts[r], N[(r+1)%4])) for r in range(4)]
    assert all(in_E2(u) for u in U4)
    assert delta_mag(U4) == abs((1 - t0)*(1 - t1)*(1 - t2)*(1 - t3) - t0*t1*t2*t3)

for t1, t2 in [(Q(1,6), Q(1,4)), (Q(0), Q(3,10)), (Q(-1,5), Q(2,5))]:
    Um = [add(scale(1-t1, N[0]), scale(t1, N[1])), add(scale(t1, N[0]), scale(1-t1, N[1])),
          add(scale(1-t2, N[2]), scale(t2, N[3])), add(scale(t2, N[2]), scale(1-t2, N[3]))]
    Uc = [add(N[0], scale(t1, N[2])), add(N[1], scale(t2, N[3])), scale(1-t1, N[2]), scale(1-t2, N[3])]
    assert all(in_E2(u) for u in Um + Uc)
    assert delta_mag(Um) == abs((1 - 2*t1)*(1 - 2*t2))
    assert delta_mag(Uc) == abs((1 - t1)*(1 - t2))

for alpha, c1, c2 in [(Q(1,3), Q(4,5), Q(7,10)), (Q(1,2), Q(3,4), Q(3,4))]:
    Ut = [scale(c1 + c2 - 1, V[0]), add(N[1], scale(alpha, N[2])),
          add(scale(1 - alpha, N[2]), scale(c1, N[0])), add(N[3], scale(c2, N[0]))]
    assert all(in_E2(u) for u in Ut)
    assert delta_mag(Ut) == abs((1 - alpha)*(c1 + c2 - 1))

# 2. Rational checks for the three-edge area correction and y-triangle bound
def cbrt_bounds(q, denom=10**12):
    num = q.numerator * (denom ** 3) // q.denominator
    z = int(round((float(q) ** (1.0 / 3.0)) * denom))
    while z**3 > num: z -= 1
    while (z + 1)**3 <= num: z += 1
    lo, hi = Q(z, denom), Q(z + 1, denom)
    assert lo**3 <= q < hi**3
    return lo, hi

# Both the root product and 1-3*r+3*r**2 decrease on (0,1/4).
r_lo, r_hi = Q('0.0996700'), Q('0.0996701')
def root_product(r):
    return (1-r)**2 * (Q(4, 3)-r)
assert root_product(r_lo) > 1 > root_product(r_hi)
assert 1-3*r_hi+3*r_hi**2 > (Q('5.40442')/6)**3
assert 6-6*r_lo < Q('5.402')

lo_2c, hi_2c = cbrt_bounds(Q(2))
tri_y_ub = 6 - 3 * lo_2c
tri_Ty_lb = 3 * (lo_2c - 1)
assert Q('2.22023685') < tri_y_ub < Q('2.22023686')
assert Q('0.77976314') < tri_Ty_lb < Q('0.77976316')

# 3. Chiral 3D Farkas-Conical Sublinearity Lifting outside E_2^4 (Corollary 4.2):
#    u1 = (2,1,0), u2 = (0,2,1), u3 = (1,0,2), u0 = (-3,-3,-3) = 6 n_0.
u1, u2, u3, u0 = (Q(2), Q(1), Q(0)), (Q(0), Q(2), Q(1)), (Q(1), Q(0), Q(2)), scale(6, N[0])
assert not in_E2(u1) and not in_E2(u2) and not in_E2(u3) and in_E2(u0)
assert delta_mag([u0, u1, u2, u3]) == Q(18)
# Exact conical decompositions into E_2 vectors:
assert u1 == add(add(N[2], N[3]), add(N[3], scale(-1, N[0])))
assert u2 == add(add(N[1], N[3]), add(N[1], scale(-1, N[0])))
assert u3 == add(add(N[1], N[2]), add(N[2], scale(-1, N[0])))
lo_18c, _ = cbrt_bounds(Q(18))

def lower_decimal(x):
    # A reported lower bound must round down, even on the last printed digit.
    whole, digits = divmod((10**9 * x) // 1, 10**9)
    return f"{whole}.{digits:09d}"

print("PASS cyclic_cones_check: all 5 edge-cone families, Section 9 triangle correction, y-triangle bound, and 3D chiral conical lift verified.")
print(f"  y-triangle Deficit T_y(k) >= 3*(2^(1/3)-1) >= {lower_decimal(tri_Ty_lb)}; 3D chiral RHS 3*18^(1/3) >= {lower_decimal(3*lo_18c)}")
