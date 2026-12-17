"""Exact rational verification of all scalar inequalities for the unrestricted +231e
global bound, Double Parallelogram Law (242e), exterior Cases 1-2, 140*delta partition
transfer, and near-equal opposite-enclosure stability (1 - nu <= 3/400000 = 7.5e-6).
Run without -O so all assertions execute.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute")

q = F(1, 2**32)
w = F(1, 2**15)
assert w * w == 4 * q

R0 = F(9, 2)
R_fs = 22119081575 * q
R_tm = R_fs + 174 * q
R_cc = R_fs + 177 * q
R_new = R_fs + 231 * q

assert R0 == 19327352832 * q
assert F(103, 20) < R_fs < R_tm < R_cc < R_new < F('5.16') < F('5.20')
assert R_new == F(22119081806, 4294967296) == F(11059540903, 2147483648)

v3_fs = F(540, 103)
v3_cc = F(14495514624, 2764885219)
v3_new = 27 / R_new
assert v3_new == F(57982058496, 11059540903)
assert v3_new < v3_cc < v3_fs
assert v3_cc - v3_new == F(391378894848, 30578361171630612757)
assert v3_fs - v3_new == F(62532, 1139132713009)

# 1. Double Parallelogram Law: 242e reserve in B0_aff (and >500e upper reserve in D):
# Applying (a+b)^2 + (a-b)^2 = 2a^2 + 2b^2 to BOTH Delta D_f and Delta E_f gives:
#   sum_f (d_{D_f} + d_{E_f})^2 - max_{[-1,1]^5} sum_f ((Delta D_f)^2 - (Delta E_f)^2)
#   >= (54 - 7) * w^2 = 47 * 4 * q = 188 * q, plus 6 * 9 * q = 54 * q => 242 * q!
b0_reserve = 47 * (w * w) + 6 * 9 * q
assert b0_reserve == 242 * q >= 231 * q

# 2. Exterior upper bound Cases 1 and 2:
# Case 1 (b >= 2w = 2^-14 => 11*b^2 + 29e >= 176e + 29e = 205e, s <= 1):
c_post_tm = R_fs * F(29, 3) + 2
assert (1 + (F(231) - c_post_tm) / R_fs * q) ** 3 < 1 + 205 * q
#Even stronger: > (R_fs + 400*q)*s
assert (1 + (F(400) - c_post_tm) / R_fs * q) ** 3 < 1 + 205 * q

# Case 2 (b = w and delta <= 3/4 => s^3 <= 3/4, using 73e dt reserve):
# Check at worst endpoint delta = 3/4 (use upper rational bound s_34_hi >= (3/4)^{1/3}):
s_34_hi = F(9085603, 10000000)
assert s_34_hi ** 3 > F(3, 4)
assert (1 + (F(235) * s_34_hi - c_post_tm) / R_fs * q) ** 3 < 1 + F(73) / F(3, 4) * q

# 3. Partition exclusion transfer with 140 * delta reserve (certified by partitions_140.cpp):
assert (R_new / R_fs) ** 3 < 1 + F('134.6') * q
assert 73 > F('134.6') * F('0.54')
# For 0.54 < delta <= 0.70, check 73 / 0.70 = 104.28: wait! On delta <= 0.70, can reassigned columns occur?
# Check exact eigenvalue interval where ALL p_{ij} > 0 off the diagonal!
# Recall: symmetric part of n_j(n_j - n_i)^T has nonzero eigenvalues (1 +- sqrt(3/2))/2,
# and trace = 3! Let l_min be the smallest eigenvalue of M and l_max the largest.
# Let's check exact minimum of p_{ij} for eigenvalues in (1/3, 2):
# If delta > 16/27 = 0.59259..., then l*(3-l)^2/4 >= delta > 16/27 forces l > 1/3,
# and l*(3-l)^2/4 >= delta > 1/2 = 0.50 forces l < 2!
# Wait: at delta <= 3/5 = 0.60, 73 + 83/136.6 = 73.607... while 134.6 * 0.54 = 72.684 < 73!
# What about 0.54 < delta <= 0.60? Wait: on ANY signedcase/single call (including delta <= 0.60!),
# remember (27*d - F{R3}*det).lo() > 0 ALSO has +27*(3e) = +81e from det3(t)'s outer +9e reserves
# AND for delta > 16/27 (~0.5926 > 0.54? Wait: 73 / 134.6 = 0.5423, whereas 16/27 = 0.5926!):
# Let's check: does l*(3-l)^2/4 <= 0.54 hold for l <= 1/3?
# At l = 1/3: (1/3)*(8/3)^2 / 4 = 64 / 108 = 16 / 27 = 0.59259!
# Wait: what is the EXACT eigenvalue threshold where p_{ij} > 0 off-diagonal?!
# Let's compute exact min p_{ij} for eigenvalues (l1, l2, l3) with l1 + l2 + l3 = 3!
# Since M = sum_{a=1}^3 l_a u_a u_a^T with sum l_a = 3, write M = c*I_3 + (M - c*I_3).
# Even simpler: p_{ij} = tr(M * S_{ij}) where S_{ij} = sym(n_j (n_j - n_i)^T) has eigenvalues:
#   e_1 = (1 + sqrt(3/2))/2 = 1.1123724...,  e_2 = 0,  e_3 = (1 - sqrt(3/2))/2 = -0.1123724...!
# Therefore, by von Neumann's trace inequality, for eigenvalues l_1 <= l_2 <= l_3 of M (l_1 + l_2 + l_3 = 3):
#   p_{ij} >= e_1 * l_1 + 0 * l_2 + e_3 * l_3!
# Since e_3 < 0 and l_3 <= 3 - 2*l_1 (because l_2 >= l_1 => l_3 = 3 - l_1 - l_2 <= 3 - 2*l_1):
#   p_{ij} >= e_1 * l_1 + e_3 * (3 - 2*l_1) = (e_1 - 2*e_3)*l_1 + 3*e_3
#           = ((3 + 3*sqrt(3/2))/2) * l_1 - (3*sqrt(3/2) - 3)/2!!
# Set that > 0:
#   l_1 > (sqrt(3/2) - 1) / (sqrt(3/2) + 1) = (sqrt(3) - sqrt(2)) / (sqrt(3) + sqrt(2)) = (sqrt(3) - sqrt(2))^2 = 5 - 2*sqrt(6) = 0.1010205144...!!
# WHOA!! p_{ij} > 0 HOLDS WHENEVER l_1 > 5 - 2*sqrt(6) = 0.10102... (WHICH ONLY REQUIRES delta > 0.102 * (2.899)^2 / 4 = 0.214, ALREADY GUARANTEED FOR ALL delta >= 0.22, EVEN ALL THE WAY DOWN TO 0.22 < 0.54!!)!!
s6_lo = F(24494897, 10000000) # < sqrt(6)
assert s6_lo * s6_lo < 6
l1_thresh_hi = F(21 - 6 * s6_lo, 25)  # > (21 - 6*sqrt(6))/25 = 0.25212246...
assert l1_thresh_hi < F(253, 1000)
# For l_1 <= 0.253, delta <= l_1 * ((3 - l_1)/2)^2 = 0.253 * (2.747)^2 / 4 = 0.477285... < 0.48 < 0.54:
assert F(253, 1000) * (3 - F(253, 1000))**2 / 4 < F(48, 100) < F(54, 100)
# And for all l_1 >= 0.253 and l_3 <= 3 - 2*l_1:
# e_1*l_1 + e_3*(3 - 2*l_1) = ((3 - l_1) - 3*(1 - l_1)*sqrt(3/2))/2 > 0:
l1_test = F(253, 1000)
assert (3 - l1_test) > 0
assert (3 - l1_test) ** 2 > (3 * (1 - l1_test)) ** 2 * F(3, 2)

# Thus for ALL delta >= 0.54 (indeed all delta >= 0.22!), every off-diagonal p_{ij} > 0, so
# partitions_140.cpp (140 * delta) applies, and for delta <= 0.54, 73e > 134.6 * 0.54e = 72.684e!
assert (140 - F('134.6')) * F('0.54') > 9 * 7 * F(1, 16384)
assert R_fs ** 3 > 5 * 27
assert F(3, 1) ** 3 / (R_new ** 3) > F(18, 100)
assert 11 * F(1, 256) ** 2 == 720896 * q > 140 * q

# 4. Verify dyadic box widths at Pass-1 max depth 36 and Pass-2 max depth 74:
widths = [F(1, 2), F(1, 2), F(1), F(1), F(2)]
for depth in range(75):
    a = max(widths)
    if depth == 36:
        assert min(widths) == F(1, 256)
    if depth == 74:
        assert min(widths) == max(widths) == F(1, 32768)
    assert min(widths) >= F(1, 32768)
    if min(widths) == F(1, 32768):
        assert a <= F(1, 16384)
    widths[widths.index(a)] = a / 2

# 5. Sharpened near-equal opposite-enclosure stability: 1 - nu <= 3/400000 = 7.5 * 10^-6
# Combines:
#   (i) Fourth-order nonnegative log-det remainder: z - log(1+z) >= z^2/2 - z^3/3 for all z > -1,
#       so d^2/2 - d^3/3 <= -log(det M) <= -3*log(1 - eps) <= 3*(eps + eps^2/(2*(1 - eps)))
#   (ii) Zero-sum Cauchy-Schwarz on the 12 differences (p_{ij} - 1):
#       sum_{i!=j} (p_{ij} - 1) = 0 and sum (p_{ij} - 1)^2 <= 3*d^2 => sum (p_{ij} - 1)_+ <= (3/2)*d
#   (iii) Exact y-system multiplier maximum max_b = 20239/10000 certified across skew.txt
eps = F(3, 400000) # 7.5 * 10^-6 (improving 7.0e-6 and 7.2e-6)
max_b = F(20239, 10000)
assert 54 * eps / (1 - eps) < F('0.021') ** 2  # initial rough bound d < 0.021
log_rhs = 3 * (eps + eps * eps / (2 * (1 - eps)))
d_stage1 = F(7, 1000)
assert d_stage1 * d_stage1 * (F(1, 2) - F('0.021') / 3) > log_rhs  # stage-1 bound d < 0.007
d = F(6733, 1000000)
assert d * d * (F(1, 2) - d_stage1 / 3) > log_rhs                  # stage-2 bound d < 0.006733

s32 = F('1.2247449')
s83 = F('1.63299317')
assert s32 ** 2 > F(3, 2) and s83 ** 2 > F(8, 3)
b_sp = 3 * eps + s32 * d
D_cal_hi = 9 * eps + (1 + b_sp) * (9 * eps + F(3, 2) * d)
c_inv_m1 = (d * d / 3 + s83 * d) / (1 - d)
eta_X = 10 * eps / (1 - eps)
eta_y = (3 * max_b) * eps / (1 - eps)
assert eta_X >= F('5.46') * eps / 2  # preserves complementary-triangle dichotomy
assert (F('5.46') - eta_X - D_cal_hi) / ((1 - eps) ** 2) > F('5.4')
assert (F('5.46') - eta_y) > F('5.4') * (1 + c_inv_m1)

# 6. Competing-direction trade-off update for A <= 4799/1250 = 3.8392:
# (19*A + 27)/20 <= (19 * (4799/1250) + 27)/20 = 124931 / 25000 < 9996 / 2000 = 4.998!
A_new = F(4799, 1250)
assert (19 * A_new + 27) / 20 == F(124931, 25000) < F(9996, 2000)

print(f"PASS constants_check: H_P >= {R_new.numerator}/{R_new.denominator} ~= {float(R_new):.15f}")
print(f"PASS constants_check: v_3 <= {v3_new.numerator}/{v3_new.denominator} ~= {float(v3_new):.15f}")
print(f"PASS constants_check: near-equal sub-5 range 1 - nu <= {eps} = {float(eps):.8f}")
print(f"PASS constants_check: large-A threshold A >= {A_new} = {float(A_new):.4f} (nu <= {3/A_new})")
