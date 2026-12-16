"""Exact rational verification of scalar inequalities for Theorems 5.3 and 7.1."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute")

q = F(1, 2**32)
R0 = F(9, 2)
R = 22119081575 * q
R_tm = R + 174 * q
r = R + 177 * q

assert R0 == 19327352832 * q
assert F(103, 20) < R < R_tm < r < F('5.16')
assert r == F(22119081752, 4294967296) == F(2764885219, 536870912)
assert 27 / r == F(14495514624, 2764885219)
assert F(540, 103) - 27 / r == F(11988, 284783177557)

# 1. Parallelogram-Law 230e reserve in B0_aff:
w = F(1, 2**15)
assert w * w == 4 * q
b0_reserve = (6 * 5 + 14) * (w * w) + 6 * 9 * q
assert b0_reserve == 230 * q >= 177 * q

# 2. Exterior upper bound U >= (R + 177 q) s via Lemma 2 (73 q reserve in dt):
assert (1 + (F(175, 1) / R - F(29, 3)) * q) ** 3 < 1 + 73 * q

# 3. Partition exclusion with 104 * delta bound (certified by partitions_104.cpp):
assert (r / R) ** 3 < 1 + F('103.2') * q
assert 73 > F('103.2') * F('0.70')
assert F(1, 3) * F(8, 3)**2 / 4 < F('0.70')
assert F(2, 1) * F(1, 4) < F('0.70')
assert (104 - F('103.2')) * F('0.70') > 9 * 7 * F(1, 16384)
assert R ** 3 > 5 * 27
assert F(3, 1) ** 3 / (r ** 3) > F(18, 100)
assert 11 * F(1, 256)**2 == 720896 * q > 104 * q

# Verify dyadic box widths at depths 36 and 74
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

# 4. Sharpened near-equal opposite-enclosure stability: 1 - nu <= 7.2 * 10^-6 = 9 / 1250000
eps = F(9, 1250000)  # 7.2 * 10^-6 (improving 7 * 10^-6)
eig_ex = F('0.021')
assert 54 * eps / (1 - eps) < eig_ex ** 2
c_d = 6 * (1 + eig_ex) ** 2 / (1 - eps)
d = F(673, 100000)   # 0.00673
assert c_d * eps < d * d
s32 = F('1.22475')
s83 = F('1.632994')
assert s32 ** 2 > F(3, 2) and s83 ** 2 > F(8, 3)
b_sp = 3 * eps + s32 * d
D_cal_hi = 9 * eps + (1 + b_sp) * (9 * eps + 3 * d)
c_inv_m1 = (d * d / 3 + s83 * d) / (1 - d)
eta = 10 * eps / (1 - eps)
assert (F('5.46') - eta - D_cal_hi) / ((1 - eps) ** 2) > F('5.4')
assert (F('5.46') - eta) > F('5.4') * (1 + c_inv_m1)

print(f"PASS constants_check: H_P >= {r.numerator}/{r.denominator} ~= {float(r):.12f}")
print(f"PASS constants_check: v_3 <= {(27/r).numerator}/{(27/r).denominator} ~= {float(27/r):.12f}")
print(f"PASS constants_check: near-equal sub-5 range 1 - nu <= {eps} = {float(eps):.8f}")
