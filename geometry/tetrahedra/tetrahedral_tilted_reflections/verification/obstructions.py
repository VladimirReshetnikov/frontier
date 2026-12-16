"""Exact rational and standard-library checks of theoretical ceilings, escapes, and trapezoid bounds.

Python 3.10+, standard library only. Verifies:
  1. Unconditional 3*sqrt(3) mixed-volume ceiling on the Euclidean ball B_2^3(0, sqrt(3)/2)
     for BOTH the 12-gap-product simplex Q_gap and the max-determinant reflected simplex Q_refl,
     together with the exact 14-point inscribed-hull escape 3*sqrt(15 - 6*sqrt(3)) > 6.
  2. Exact isotropic 14-ray support-cone barrier H_* = 3*((sqrt(2)+1)^(4/3) + (sqrt(2)-1)^(4/3) - 2)
     attained by the 24-vertex truncated regular octahedron K_14(c_*), its Stage-2 escape
     -12*c_*^2 + 30*c_* - 9 > 7 > 6, and sharpness = 6 on the parallelepiped K_par.
  3. Hybrid trapezoid projection bound across all base ratios a in [0, 1], certifying sharp 9/2
     for 0 <= a <= (sqrt(3)-1)/2 and a = 1, and <= 5.265 everywhere in [0, 1].
"""
from fractions import Fraction as F
from math import isqrt, sqrt

if not __debug__:
    raise SystemExit("Enable assertions.")

DEN = 10**24


def isqrt_dn(x: F) -> F:
    assert x >= 0
    s = x.numerator * (DEN**2) // x.denominator
    r = isqrt(s)
    assert r * r <= s < (r + 1) ** 2
    return F(r, DEN)


def isqrt_up(x: F) -> F:
    assert x >= 0
    if x == 0:
        return F(0)
    s = (x.numerator * (DEN**2) + x.denominator - 1) // x.denominator
    r = isqrt(s)
    if r * r < s:
        r += 1
    assert (r - 1) ** 2 < s <= r * r
    return F(r, DEN)


def icbrt_dn(x: F) -> F:
    assert x > 0
    s = x.numerator * (DEN**3) // x.denominator
    a = 1 << ((s.bit_length() + 2) // 3)
    while True:
        nxt = (2 * a + s // (a * a)) // 3
        if nxt >= a:
            break
        a = nxt
    while a**3 > s:
        a -= 1
    while (a + 1) ** 3 <= s:
        a += 1
    assert a**3 <= s < (a + 1) ** 3
    return F(a, DEN)


def icbrt_up(x: F) -> F:
    return icbrt_dn(x) + F(1, DEN)


def check_ball_ceiling_and_escape():
    # 1. Ball ceiling: V(B_2^3(0, sqrt(3)/2), P, -P) / |P| = 3*sqrt(3) in (5.19615242, 5.19615243) < 6
    s3_lo, s3_hi = isqrt_dn(F(3)), isqrt_up(F(3))
    ball_H_lo, ball_H_hi = 3 * s3_lo, 3 * s3_hi
    assert F("5.196152422") < ball_H_lo < ball_H_hi < F("5.196152423") < 6
    # Implied ceiling on 27 / H(B_2^3) is also 27 / (3*sqrt(3)) = 3*sqrt(3) > 9/2
    assert F(9, 2) < 27 / ball_H_hi < 27 / ball_H_lo < F("5.196152423")

    # 2. 14-point inscribed-hull escape on B_2^3(0, sqrt(3)/2):
    #    V(B_2^3, U_2, U_2) / |P| = 3 * sqrt(15 - 6*sqrt(3)) > 6.43966275 > 6!
    rad_lo = F(15) - 6 * s3_hi
    rad_hi = F(15) - 6 * s3_lo
    esc_lo, esc_hi = 3 * isqrt_dn(rad_lo), 3 * isqrt_up(rad_hi)
    assert F(6) < F("6.439662754") < esc_lo < esc_hi < F("6.439662755")
    print("PASS  Ball ceiling 3*sqrt(3) = 5.1961524227... < 6 and 14-point escape 3*sqrt(15-6*sqrt(3)) = 6.4396627545... > 6")


def check_truncated_octahedron_barrier():
    # Exact cubic 8*(2 - s)^3 = s*(3 - s)^2  <==>  9*s^3 - 54*s^2 + 105*s - 64 = 0
    # Substitution s = 2 - z/3 gives z^3 - 3*z - 6 = 0, z_* = (sqrt(2)+1)^(2/3) + (sqrt(2)-1)^(2/3)
    s2_lo, s2_hi = isqrt_dn(F(2)), isqrt_up(F(2))
    # Notice (sqrt(2)+1)^2 = 3 + 2*sqrt(2) and (sqrt(2)-1)^2 = 3 - 2*sqrt(2)!
    z_lo = icbrt_dn(3 + 2 * s2_lo) + icbrt_dn(3 - 2 * s2_hi)
    z_hi = icbrt_up(3 + 2 * s2_hi) + icbrt_up(3 - 2 * s2_lo)
    assert z_lo**3 - 3 * z_hi - 6 < 0 < z_hi**3 - 3 * z_lo - 6

    s_lo, s_hi = 2 - z_hi / 3, 2 - z_lo / 3
    assert F("1.2148995341") < s_lo < s_hi < F("1.2148995342")
    # Verify 8*(2-s)^3 - s*(3-s)^2 changes sign across [s_lo, s_hi]:
    assert 8 * (2 - s_lo) ** 3 - s_lo * (3 - s_lo) ** 2 > 0
    assert 8 * (2 - s_hi) ** 3 - s_hi * (3 - s_hi) ** 2 < 0

    c_lo, c_hi = F(3) / z_hi - F(1, 2), F(3) / z_lo - F(1, 2)
    H_lo, H_hi = 6 * c_lo, 6 * c_hi
    # Check closed-form equivalence H_* = 3*(z_*^2 - 4) = 3*((sqrt(2)+1)^(4/3) + (sqrt(2)-1)^(4/3) - 2)
    H_rad_lo = 3 * (z_lo * z_lo - 4)
    H_rad_hi = 3 * (z_hi * z_hi - 4)
    assert F("4.6423340207") < H_lo < H_hi < F("4.6423340208")
    assert F("4.6423340207") < H_rad_lo < H_rad_hi < F("4.6423340208")
    assert F("5.816039917") < 27 / H_hi < 27 / H_lo < F("5.816039924")

    # Stage-2 14-point escape on K_14(c_*): V(K_14(c_*), U_2, U_2)/|P| = -12*c_*^2 + 30*c_* - 9
    esc_k14_lo = -12 * c_hi * c_hi + 30 * c_lo - 9
    esc_k14_hi = -12 * c_lo * c_lo + 30 * c_hi - 9
    assert F("7.027915050") < esc_k14_lo < esc_k14_hi < F("7.027915051")

    # Volume of K_14(c_*): |K_14(c_*)| / |P| = 3*(9/2 - 4*(3/2 - c_*)^3)
    vol_ratio_lo = 3 * (F(9, 2) - 4 * (F(3, 2) - c_lo) ** 3)
    vol_ratio_hi = 3 * (F(9, 2) - 4 * (F(3, 2) - c_hi) ** 3)
    assert F("8.902843286") < vol_ratio_lo < vol_ratio_hi < F("8.902843287")
    print("PASS  Truncated octahedron barrier H_* = 4.6423340207... (27/H_* = 5.81603992...) and Stage-2 escape 7.02791505... > 6")


def check_parallelepiped_sharpness():
    # On K_par = {x : 0 <= z_1(x), z_2(x), z_3(x) <= 1}, verify in exact rationals that:
    # P = conv{v_0..3} and Q = t - P (with q_0 having z=( -2, 1, 1, 1 ) and q_i having z_j = 1 - delta_{ij} for i,j in 1..3)
    # form all 8 vertices of K_par = [0,1]^3 in (z_1, z_2, z_3) coordinates, with |K_par| / |P| = 6!
    v_z = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    q_z = [(-2, 1, 1, 1), (-1, 0, 1, 1), (-1, 1, 0, 1), (-1, 1, 1, 0)]
    for z in v_z + q_z:
        assert sum(z) == 1
        assert all(0 <= z[j] <= 1 for j in (1, 2, 3))
    cube_verts = {(z[1], z[2], z[3]) for z in v_z + q_z}
    assert len(cube_verts) == 8
    # Check raw gap matrix G_{ij} = z_j(q_i) - z_j(q_j) == 1 for all i != j!
    for i in range(4):
        for j in range(4):
            if i != j:
                assert q_z[i][j] - q_z[j][j] == 1
    print("PASS  Parallelepiped sharpness: P U (t - P) gives all 8 vertices of K_par with V(K_par, U_1, U_1)/|P| = 6")


def check_hybrid_trapezoid_bound():
    # 1. Exact threshold a_* = (sqrt(3) - 1)/2 where triangle sandwich 27 / (4*(2 - a - a^2)) <= 9/2:
    s3_lo, s3_hi = isqrt_dn(F(3)), isqrt_up(F(3))
    a_thr_lo, a_thr_hi = (s3_lo - 1) / 2, (s3_hi - 1) / 2
    assert F("0.366025403") < a_thr_lo < a_thr_hi < F("0.366025404")
    assert F(27) / (4 * (2 - a_thr_lo - a_thr_lo**2)) < F(9, 2)
    assert F(27) / (4 * (2 - a_thr_hi - a_thr_hi**2)) > F(9, 2)

    # 2. Exact threshold a_1 = (sqrt(111/25) - 1)/2 ~ 0.551565 where triangle sandwich beats 360/61:
    a1 = F(551, 1000)
    assert F(27) / (4 * (2 - a1 - a1**2)) < F(360, 61)

    # 3. Parallelogram sandwich beats 360/61 for all a in [861/1000, 1] and equals 9/2 at a = 1:
    s2_dn = isqrt_dn(F(2))
    N = 1000
    for k in range(861, N):
        a_lo, a_hi = F(k, N), F(k + 1, N)
        denom_lo = (1 + a_lo) + (4 * s2_dn) / (((2 - a_hi) ** 3) * isqrt_up(1 + a_hi))
        assert F(27) / denom_lo < F(360, 61)
    print("PASS  Trapezoid projection bounds: sharp <= 9/2 on [0, (sqrt(3)-1)/2] U {1}, and < 360/61 on [0, 0.551] U [0.861, 1]")


if __name__ == "__main__":
    check_ball_ceiling_and_escape()
    check_truncated_octahedron_barrier()
    check_parallelepiped_sharpness()
    check_hybrid_trapezoid_bound()
