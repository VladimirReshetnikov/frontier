// Exact 64/128-bit outward-rounded integer branch-and-bound verifier for the
// Exterior Upper Bound U >= (R_FS + 231 * e) * s on Pass-2 boxes with b = w = 2^-15
// intersecting M \ N(3/64) with det(M_*) >= 3/4.
// Compile with assertions enabled and -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>

using namespace std;
using I = int64_t;
using W = __int128_t;
using V = array<I, 5>; // (d0 = 1 - u0, v0, x0, y0, z0 = |z_0|) in units of 1/M

constexpr I M = 4096;          // 2^12; note 2*w = 2^-14 = (1/4) * (1/M) < 1/M
constexpr I L3 = M * M * M;    // M^3 = 2^36
constexpr I S = 1000000;       // 10^6 fixed-point scale for grid-unit e calculations
constexpr I R_LO = 5150000;    // <= R_FS * S  (R_FS = 22119081575 / 2^32)
constexpr I R_HI = 5150001;    // >= R_FS * S
constexpr I GAMMA = 231;

I icbrt_dn(W x) {
  if (x <= 0) return 0;
  I r = (I)cbrtl((long double)x);
  while (W(r) * r * r > x) --r;
  while (W(r + 1) * (r + 1) * (r + 1) <= x) ++r;
  assert(r >= 0 && W(r) * r * r <= x && x < W(r + 1) * (r + 1) * (r + 1));
  return r;
}
I icbrt_up(W x) {
  I r = icbrt_dn(x);
  return (W(r) * r * r < x) ? (r + 1) : r;
}
I ceil_div(W a, W b) {
  assert(b > 0);
  return (a >= 0) ? I((a + b - 1) / b) : -I((-a) / b);
}
I floor_div(W a, W b) {
  assert(b > 0);
  return (a >= 0) ? I(a / b) : -I((-a + b - 1) / b);
}

long long nodes = 0, leaves = 0;
int max_dep = 0;

void cover(V a, V b, int sign_z, int dep) {
  ++nodes;
  max_dep = max(max_dep, dep);

  // Every Pass-2 box with b = w = 2^-15 has half-widths <= 2w = 2^-14 = 1/(4*M) < 1/M.
  // Padding every domain boundary by 1 grid unit (1/M) covers |M_* - M_0| <= 2w strictly.
  if (a[0] + a[1] > M + 1 || a[1] > 3 * b[0] + 1) return;

  // Mask N(3/64): M_* not in N(3/64) => max(|1-u_*|, (|1-u_*|+v_*)/2, x_*, y_*, |z_*|) >= 3/64 = 192/M.
  constexpr I RAD_PAD = (3 * M) / 64 - 1; // 191
  if (b[0] < RAD_PAD && (b[0] + b[1]) < 2 * RAD_PAD && b[2] < RAD_PAD && b[3] < RAD_PAD && b[4] < RAD_PAD)
    return;

  I a0_lo = M - b[0] - b[1], a0_hi = M - a[0] - a[1];
  I h0_lo = M - b[0] + a[1], h0_hi = M - a[0] + b[1];
  I c0_lo = M + 2 * a[0],    c0_hi = M + 2 * b[0];
  if (a0_hi + 1 <= 0 || h0_hi + 1 <= 0) return;

  if (max(I(0), a[2] - 1) * max(I(0), a[2] - 1) >= (h0_hi + 1) * (c0_hi + 1)) return;
  if (max(I(0), a[3] - 1) * max(I(0), a[3] - 1) >= (a0_hi + 1) * (c0_hi + 1)) return;
  if (max(I(0), a[4] - 1) * max(I(0), a[4] - 1) >= (a0_hi + 1) * (h0_hi + 1)) return;

  auto det_bound = [&](bool upper) -> I {
    const V &x = upper ? a : b;
    const V &y = (upper == (sign_z > 0)) ? b : a;
    I d = L3 - 3 * M * x[0] * x[0] + 2 * x[0] * x[0] * x[0] - (M + 2 * x[0]) * x[1] * x[1];
    d += sign_z * 2 * y[2] * y[3] * y[4];
    d -= x[2] * x[2] * (upper ? max(I(0), a0_lo) : max(I(0), a0_hi));
    d -= x[3] * x[3] * (upper ? max(I(0), h0_lo) : max(I(0), h0_hi));
    d -= x[4] * x[4] * (upper ? c0_lo : c0_hi);
    return d;
  };
  I det0_hi = min(L3, det_bound(true));
  I det0_lo = det_bound(false);

  // Padded box [ap, bp] strictly contains M_* (since 2w = 1/(4*M) < 1/M):
  V ap, bp;
  for (int i = 0; i < 5; ++i) { ap[i] = max(I(0), a[i] - 1); bp[i] = b[i] + 1; }
  I ap0_lo = max(I(0), M - bp[0] - bp[1]);
  I hp0_lo = max(I(0), M - bp[0] + ap[1]);
  I cp0_lo = M + 2 * ap[0];
  I dets_hi = L3 - 3 * M * ap[0] * ap[0] + 2 * ap[0] * ap[0] * ap[0] - (M + 2 * ap[0]) * ap[1] * ap[1];
  if (sign_z > 0) dets_hi += 2 * bp[2] * bp[3] * bp[4]; else dets_hi -= 2 * ap[2] * ap[3] * ap[4];
  dets_hi -= ap[2] * ap[2] * ap0_lo + ap[3] * ap[3] * hp0_lo + ap[4] * ap[4] * cp0_lo;
  dets_hi = min(L3, dets_hi);

  // Case 2 (det(M_*) <= 3/4) is already proved analytically:
  if (dets_hi < (3 * L3) / 4) { ++leaves; return; }

  if (det0_lo >= (3 * L3) / 5 && a0_lo > 0 && h0_lo > 0) {
    // Enclose d1 = mul(root(dt.b), root(dt.b)) / Q, where |dt.b/Q - det(M_0)| <= 3e < 1/L3:
    W c_lo_s3 = (W(det0_lo - 1) * S * S * S) / L3;
    W c_hi_s3 = (W(min(L3, det0_hi + 1)) * S * S * S + L3 - 1) / L3;
    I v_lo_s = icbrt_dn(c_lo_s3) - 1;
    I v_hi_s = min(S, icbrt_up(c_hi_s3));
    I d1_lo_s = max(I(1), I((W(v_lo_s) * v_lo_s) / S) - 1);
    I d1_hi_s = min(S, ceil_div(W(v_hi_s) * v_hi_s, S));

    W cs_hi_s3 = (W(dets_hi) * S * S * S + L3 - 1) / L3;
    I s_star_hi_s = min(S, icbrt_up(cs_hi_s3));

    I k_lo = floor_div(W(R_LO) * S, 3 * d1_hi_s);
    I k_hi = ceil_div(W(R_HI) * S, 3 * d1_lo_s);

    // Directional sign-cancellation slope bounds L_i in scale S:
    I L0 = max(k_hi + R_HI + S, 3 * k_hi + R_HI);
    I L1 = max(k_hi + R_HI + S, 2 * k_hi + R_HI);
    I L_pos = max(2 * k_hi + R_HI + S, k_hi + R_HI);
    I L_neg = max(2 * k_hi + S, k_hi + R_HI);

    I const_dt_num = 48 * M + 9 * (2 * a[0] + a[2] + a[3] + 3 * a[4]);
    I const_dt_s = floor_div(W(k_lo) * const_dt_num, M);
    I const_post_s = floor_div(W(R_LO) * 3 * S, d1_hi_s) + floor_div(W(R_LO) * 35, 3) + 7 * S;

    I u0_lo = M - b[0];
    I base01_lo = 4 * c0_lo + 4 * u0_lo + 4 * a[1];
    I c_minus_4u_hi = c0_hi - 4 * u0_lo;

    I min_01_s = I(1) << 60;
    constexpr I G = 32;
    for (I j = 0; j < G; ++j) {
      I quad_xi0_term = (c_minus_4u_hi <= 0)
                            ? (-c_minus_4u_hi) * j * j
                            : (-c_minus_4u_hi) * (j + 1) * (j + 1);
      I C_lo_s = floor_div(W(4) * k_lo * (base01_lo * G * G + quad_xi0_term), W(M) * G * G)
               - ceil_div(W(L0) * (j + 1), G);
      I A1_lo = floor_div(W(4) * k_lo * c0_lo, M);
      I B1_hi = ceil_div(W(16) * k_hi * b[1] * (j + 1), W(M) * G) + L1;
      assert(A1_lo > 0);
      I xi1_min_s = (B1_hi <= 2 * A1_lo) ? -ceil_div(W(B1_hi) * B1_hi, 4 * A1_lo) : (A1_lo - B1_hi);
      min_01_s = min(min_01_s, C_lo_s + xi1_min_s);
    }

    auto min_1d_s = [&](I diag_lo, I off_lo, I L_val) -> I {
      I A2_lo = floor_div(W(4) * k_lo * diag_lo, M);
      I off_term = floor_div(W(16) * k_lo * off_lo, M);
      I slope_hi = L_val + off_term;
      I quad_min = (slope_hi <= 2 * A2_lo) ? -ceil_div(W(slope_hi) * slope_hi, 4 * A2_lo) : (A2_lo - slope_hi);
      return A2_lo + off_term + quad_min;
    };

    // Positive definiteness (2x2 minors > 0) implies at most one of (S2, S3, S4) > 0,
    // and on every box with max_w <= 1/16, |z_0| >= w = 2^-15 = (1/8)/M:
    bool can_pos[3] = {
      (sign_z > 0) && (b[3] * b[4] - a0_lo * a[2] > 0),
      (sign_z > 0) && (b[2] * b[4] - h0_lo * a[3] > 0),
      (sign_z > 0) ? (8 * b[2] * b[3] - c0_lo * max(8 * a[4], I(1)) > 0) : true
    };
    I diags[3] = {a0_lo, h0_lo, c0_lo};
    I offs[3]  = {a[2], a[3], a[4]};
    I min_234_s = 0;
    for (int j = 0; j < 3; ++j) min_234_s += min_1d_s(diags[j], offs[j], L_neg);
    for (int pos_idx = 0; pos_idx < 3; ++pos_idx) {
      if (!can_pos[pos_idx]) continue;
      I sum3 = 0;
      for (int j = 0; j < 3; ++j)
        sum3 += min_1d_s(diags[j], offs[j], (j == pos_idx) ? L_pos : L_neg);
      min_234_s = min(min_234_s, sum3);
    }

    I total_A_excess_s = const_dt_s + const_post_s + min_01_s + min_234_s;
    if (W(total_A_excess_s) > W(GAMMA) * s_star_hi_s) {
      ++leaves;
      return;
    }
  }

  int idx = 0;
  for (int i = 1; i < 5; ++i)
    if (b[i] - a[i] > b[idx] - a[idx]) idx = i;
  assert(b[idx] - a[idx] > 1);
  V c = a, d = b;
  c[idx] = d[idx] = (a[idx] + b[idx]) / 2;
  cover(a, d, sign_z, dep + 1);
  cover(c, b, sign_z, dep + 1);
}

int main() {
  for (int sign_z : {1, -1}) {
    nodes = leaves = 0; max_dep = 0;
    cover({0, 0, 0, 0, 0}, {M, M, 2 * M, 2 * M, 2 * M}, sign_z, 0);
    cout << "Sign " << sign_z << ", nodes " << nodes << ", leaves " << leaves << ", max_depth " << max_dep << "\n";
  }
  cout << "PASS exterior_231: certified U >= (R_FS + 231*e)*s on M \\ N(3/64)\n";
  return 0;
}
