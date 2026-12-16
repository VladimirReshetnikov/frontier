// Exhaustive 5D fixed-point verification of R = 183/40 = 4.575 (v_* <= 360/61)
// using reflected-simplex contact planes and tilted reflected-star inequalities.
// All certificate arithmetic uses signed 64-bit integers in units of 2^-32
// with 128-bit intermediates and runtime range assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions are required.
#endif

using Z = int64_t;
using W = __int128_t;
constexpr int K = 32;
constexpr Z Q = Z(1) << K;
#ifndef RN_NUM
#define RN_NUM 183
#endif
#ifndef RN_DEN
#define RN_DEN 40
#endif
constexpr Z R = (Z(RN_NUM) * Q + (RN_DEN - 1)) / RN_DEN;
constexpr Z cap = 20000 * Q;
static_assert((W(-3) >> 1) == -2);

inline Z narrow(W x) {
  assert(x > -W(1LL << 61) && x < W(1LL << 61));
  return Z(x);
}
inline Z mul_dn(Z a, Z b) { return narrow((W(a) * b) >> K); }
inline Z mul_up(Z a, Z b) {
  W p = W(a) * b;
  W q = p >> K;
  if ((p & (Q - 1)) != 0) q += 1;
  return narrow(q);
}
inline Z div_dn(Z a, Z b) {
  assert(b > 0);
  W num = W(a) * Q;
  if (num >= 0) return narrow(num / b);
  return narrow(-((-num + b - 1) / b));
}
inline Z div_up(Z a, Z b) {
  assert(b > 0);
  W num = W(a) * Q;
  if (num >= 0) return narrow((num + b - 1) / b);
  return narrow(-((-num) / b));
}
inline Z mul(Z a, Z b) { return mul_dn(a, b); }
inline Z divq(Z a, Z b) {
  assert(b > 0);
  return narrow((W(a) * Q) / b);
}
inline Z ceildiv(Z a, Z b) {
  assert(a >= 0 && b > 0);
  return narrow((W(a) * Q + b - 1) / b);
}
inline Z root(Z a) {
  assert(a > 0 && a < cap);
  W T = W(a) * Q * Q;
  double seed = cbrt(double(a) / Q);
  assert(seed >= 0 && seed < 32);
  Z b = Z(seed * Q);
  assert(b >= 0 && b < 32 * Q);
  while (W(b) * b * b > T) b--;
  while (W(b + 1) * (b + 1) * (b + 1) <= T) b++;
  assert(W(b) * b * b <= T && W(b + 1) * (b + 1) * (b + 1) > T);
  return b;
}
inline Z ceil_sqrt(Z a) {
  assert(a >= 0 && a < cap);
  if (a == 0) return 0;
  W T = W(a) * Q;
  double seed = sqrt(double(a) / Q);
  Z b = max(Z(1), Z(seed * Q));
  while (b > 1 && W(b - 1) * (b - 1) >= T) b--;
  while (W(b) * b < T) b++;
  assert(W(b) * b >= T && W(b - 1) * (b - 1) < T);
  return b;
}

// Closed scalar interval [lo, hi] in units of 2^-32
struct Iv {
  Z lo = 0, hi = 0;
  Iv() = default;
  Iv(Z v) : lo(v), hi(v) {}
  Iv(Z l, Z h) : lo(l), hi(h) { assert(l <= h); }
  Z abs_max() const { return max(abs(lo), abs(hi)); }
};
inline Iv operator+(Iv a, Iv b) { return {narrow(W(a.lo) + b.lo), narrow(W(a.hi) + b.hi)}; }
inline Iv operator-(Iv a, Iv b) { return {narrow(W(a.lo) - b.hi), narrow(W(a.hi) - b.lo)}; }
inline Iv operator-(Iv a) { return {-a.hi, -a.lo}; }
inline Iv operator*(Iv a, Iv b) {
  Z l1 = mul_dn(a.lo, b.lo), l2 = mul_dn(a.lo, b.hi), l3 = mul_dn(a.hi, b.lo), l4 = mul_dn(a.hi, b.hi);
  Z h1 = mul_up(a.lo, b.lo), h2 = mul_up(a.lo, b.hi), h3 = mul_up(a.hi, b.lo), h4 = mul_up(a.hi, b.hi);
  return {min({l1, l2, l3, l4}), max({h1, h2, h3, h4})};
}
inline Iv operator/(Iv a, Iv b) {
  assert(b.lo > 0);
  Z l = (a.lo >= 0) ? div_dn(a.lo, b.hi) : div_dn(a.lo, b.lo);
  Z h = (a.hi >= 0) ? div_up(a.hi, b.lo) : div_up(a.hi, b.hi);
  return {l, h};
}

// 5D affine form on [-1,1]^5 with pointwise remainder r
struct F {
  Z b = 0, g[5] = {}, r = 0;
  Z rad() const { return abs(g[0]) + abs(g[1]) + abs(g[2]) + abs(g[3]) + abs(g[4]) + r; }
  Z lo() const { return b - rad(); }
  Z hi() const { return b + rad(); }
  Iv iv() const { return {lo(), hi()}; }
  F low() const { F s = *this; s.b -= r; s.r = 0; return s; }
  F high() const { F s = *this; s.b += r; s.r = 0; return s; }
  Z vertex(int j) const {
    assert(r == 0);
    Z a = b;
    for (int i = 0; i < 5; i++) a += (j >> i & 1) ? g[i] : -g[i];
    return a;
  }
};
F operator+(F a, const F &b) {
  a.b += b.b; a.r += b.r;
  for (int i = 0; i < 5; i++) a.g[i] += b.g[i];
  return a;
}
F operator-(F a, const F &b) {
  a.b -= b.b; a.r += b.r;
  for (int i = 0; i < 5; i++) a.g[i] -= b.g[i];
  return a;
}
F times(F a, Z n) {
  a.b = narrow(W(a.b) * n);
  a.r = narrow(W(a.r) * abs(n));
  for (auto &g : a.g) g = narrow(W(g) * n);
  return a;
}
F half(F a) {
  assert(a.b % 2 == 0 && !a.r);
  a.b /= 2;
  for (auto &g : a.g) { assert(g % 2 == 0); g /= 2; }
  return a;
}
F scale_rat(const F &a, Z num, Z den) {
  assert(den > 0);
  F s{};
  s.b = narrow((W(a.b) * num) / den);
  for (int i = 0; i < 5; i++) s.g[i] = narrow((W(a.g[i]) * num) / den);
  s.r = narrow((W(a.r) * abs(num) + den - 1) / den) + 6;
  return s;
}
F operator*(const F &a, const F &b) {
  F s{};
  s.b = mul(a.b, b.b);
  for (int i = 0; i < 5; i++)
    s.g[i] = narrow((W(a.b) * b.g[i] + W(b.b) * a.g[i]) >> K);
  s.r = mul(a.rad(), b.rad()) + mul(abs(a.b), b.r) + mul(abs(b.b), a.r) + 9;
  return s;
}
F ratio(const F &x, const F &d) {
  assert(d.lo() > 0);
  F q{divq(x.b, d.b)};
  F t = x - d * q;
  F z{divq(t.b, d.b)};
  for (int i = 0; i < 5; i++) z.g[i] = divq(t.g[i], d.b);
  z.r = ceildiv(t.r, d.b) + 6;
  z.r += ceildiv(mul(abs(t.b) + t.rad(), d.rad()) + 1, mul(d.lo(), d.b));
  return q + z;
}
F secant(F x, bool sub = false) {
  Z a = x.lo(), b = x.hi();
  assert(a > 0 && b > a);
  Z l = 3 * root(a), u = 3 * root(b);
  F y = F{l} + (x - F{a}) * F{divq(u - l, b - a)};
  if (sub) y = y - x;
  return y.low();
}

const int other[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}};
const int ei[6] = {0, 0, 0, 1, 1, 2}, ej[6] = {1, 2, 3, 2, 3, 3};
const int edge[4][4] = {{-1, 0, 1, 2}, {0, -1, 3, 4}, {1, 3, -1, 5}, {2, 4, 5, -1}};
const int sgn_v[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};

using Matrix = array<array<F, 4>, 4>;
using Part = array<int, 6>;
vector<Part> parts;

void init() {
  for (int t = 0; t < 4096; t++) {
    Part p{};
    int h = 0;
    for (int e = 0; e < 6; e++) {
      int j = (t >> (2 * e)) & 3;
      if (j > h) { h = -1; break; }
      p[e] = j;
      if (j == h) h++;
    }
    if (h == 4) parts.push_back(p);
  }
  assert(parts.size() == 65);
}

F det3(F w[3][3]) {
  F s{};
  for (int i = 0; i < 3; i++) {
    int j = (i + 1) % 3, k = (i + 2) % 3;
    s = s + w[0][i] * (w[1][j] * w[2][k] - w[1][k] * w[2][j]);
  }
  return s;
}

F group(const Matrix &p, const Part &h) {
  F w[3][4]{}, t[3][3];
  for (int e = 0; e < 6; e++) {
    int i = ei[e], j = ej[e], l = h[e];
    if (l == 3) continue;
    w[l][i] = w[l][i] + p[i][j];
    w[l][j] = w[l][j] + p[j][i];
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) t[i][j] = w[i][j + 1] - w[i][0];
  return det3(t);
}

int best_idx(const Matrix &p) {
  double v[6][3];
  for (int e = 0; e < 6; e++) {
    double w[4] = {};
    int i = ei[e], j = ej[e];
    w[i] = double(p[i][j].b); w[j] = double(p[j][i].b);
    for (int j2 = 0; j2 < 3; j2++) v[e][j2] = w[j2 + 1] - w[0];
  }
  double top = -1;
  int best_i = 0;
  for (int idx = 0; idx < 65; idx++) {
    const auto &h = parts[idx];
    double a[4][3] = {};
    for (int e = 0; e < 6; e++)
      for (int j = 0; j < 3; j++) a[h[e]][j] += v[e][j];
    double z = 0;
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, k = (i + 2) % 3;
      z += a[0][i] * (a[1][j] * a[2][k] - a[1][k] * a[2][j]);
    }
    if (abs(z) > top) { top = abs(z); best_i = idx; }
  }
  return best_i;
}

static const int LPM = 12, LPN = 140;
static thread_local double LT[LPM + 1][LPN + LPM + 1];
static bool solve_lp(int m, int n, double col[][LPM], double *dual, double &obj) {
  int Wd = n + m + 1;
  for (int r = 0; r <= m; r++)
    for (int c = 0; c < Wd; c++) LT[r][c] = 0;
  for (int r = 0; r < m; r++) {
    for (int c = 0; c < n; c++) LT[r][c] = col[c][r];
    LT[r][n + r] = 1;
    LT[r][n + m] = 1;
  }
  for (int c = 0; c < n; c++) LT[m][c] = -1;
  for (int it = 0; it < 500; it++) {
    int pc = -1;
    double bst = -1e-10;
    for (int c = 0; c < n + m; c++)
      if (LT[m][c] < bst) { bst = LT[m][c]; pc = c; }
    if (pc < 0) break;
    int pr = -1;
    double br = 1e300;
    for (int r = 0; r < m; r++)
      if (LT[r][pc] > 1e-11) {
        double rt = LT[r][n + m] / LT[r][pc];
        if (rt < br - 1e-14) { br = rt; pr = r; }
      }
    if (pr < 0) return false;
    double pv = 1 / LT[pr][pc];
    for (int c = 0; c < Wd; c++) LT[pr][c] *= pv;
    for (int r = 0; r <= m; r++)
      if (r != pr) {
        double f = LT[r][pc];
        if (f != 0)
          for (int c = 0; c < Wd; c++) LT[r][c] -= f * LT[pr][c];
      }
  }
  for (int r = 0; r < m; r++) dual[r] = LT[m][n + r];
  obj = LT[m][n + m];
  return true;
}

struct Box { Z c[5], w[5]; };
struct Stats { long long n[10] = {}; int depth = 0; };
constexpr int cut = 33;
static bool save_samples = false;
static vector<string> records;
static thread_local Stats rec;
const Z R3 = mul_up(mul_up(R, R), R);

void record_sample(const Box &b, int mask, int part_id, const Z wb0[9], const Z wb1[9], const Z wf[9]) {
  uint64_t key = 0;
  for (Z v : b.c) {
    key += uint64_t(v) + 0x9e3779b97f4a7c15ULL;
    key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
    key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
    key ^= key >> 31;
  }
  // Sample ~1/15000 of centroid leaves and ~1/2500 of reflected-star leaves
  uint64_t mod = (wf[8] > 0) ? 2503ULL : 25013ULL;
  if (key % mod != 0) return;
  ostringstream line;
  for (auto t : b.c) line << t << ' ';
  for (auto t : b.w) line << t << ' ';
  line << mask << ' ' << part_id;
  for (int i = 0; i < 8; i++) line << ' ' << wb0[i];
  for (int i = 0; i < 9; i++) line << ' ' << wb1[i];
  for (int i = 0; i < 9; i++) line << ' ' << wf[i];
#pragma omp critical
  {
    records.push_back(line.str());
  }
}

inline Z g_rem_up(Z a) {
  Z diff = abs(a - Q);
  Z sq = mul_up(diff, diff);
  Z prod = mul_up(sq, a + 2 * Q);
  return (prod + 2) / 3;
}

// Exact upper bound on lambda_max(A) for any 3x3 matrix A similar to a real symmetric matrix:
// lambda_max(A) <= tr(A)/3 + sqrt((2/3) * tr((A - (tr(A)/3) I)^2)).
inline Z sym_sim_max_eig_hi(const Iv A[3][3]) {
  Iv tr = A[0][0] + A[1][1] + A[2][2];
  Iv mean = tr / Iv(3 * Q);
  Iv dev[3][3];
  for (int r = 0; r < 3; r++)
    for (int c = 0; c < 3; c++)
      dev[r][c] = (r == c) ? (A[r][c] - mean) : A[r][c];
  Z tr_dev2_hi = 0;
  for (int r = 0; r < 3; r++) {
    Iv diag{0};
    for (int k = 0; k < 3; k++) diag = diag + dev[r][k] * dev[k][r];
    tr_dev2_hi = narrow(W(tr_dev2_hi) + max(Z(0), diag.hi));
  }
  Z scaled = narrow((W(tr_dev2_hi) * 2 + 2) / 3);
  assert(scaled >= 0 && scaled < cap);
  return narrow(W(max(Z(0), mean.hi)) + ceil_sqrt(scaled));
}

inline Z quad_M_hi(const Iv M[3][3], const Iv v[3]) {
  Iv s{0};
  for (int i = 0; i < 3; i++) {
    Iv row{0};
    for (int j = 0; j < 3; j++) row = row + M[i][j] * v[j];
    s = s + v[i] * row;
  }
  return max(Z(0), s.hi);
}

F bootstrap_F_aff(F cur_F_aff, int n, const int label[], const array<array<F, 6>, 10> &B_hi,
                  const array<F, 10> &D_lo, Z out_w[9]) {
  for (int i = 0; i < 9; i++) out_w[i] = 0;
  if (n == 0) return cur_F_aff;
  double T[7][18] = {};
  for (int e = 0; e < 6; e++) {
    for (int l = 0; l < n; l++) T[e][l] = max(0.0, double(B_hi[l][e].hi()) / Q);
    T[e][n + e] = 1.0;
    T[e][n + 6] = 1.0;
  }
  for (int l = 0; l < n; l++) T[6][l] = -double(D_lo[l].lo()) / Q;
  for (int it = 0; it < 80; it++) {
    int pc = -1; double bst = -1e-11;
    for (int c = 0; c < n + 6; c++) if (T[6][c] < bst) { bst = T[6][c]; pc = c; }
    if (pc < 0) break;
    int pr = -1; double br = 1e300;
    for (int r = 0; r < 6; r++) if (T[r][pc] > 1e-11) {
      double rt = T[r][n + 6] / T[r][pc];
      if (rt < br - 1e-14) { br = rt; pr = r; }
    }
    if (pr < 0) break;
    double pv = 1.0 / T[pr][pc];
    for (int c = 0; c <= n + 6; c++) T[pr][c] *= pv;
    for (int r = 0; r <= 6; r++) if (r != pr && T[r][pc] != 0.0) {
      double f = T[r][pc];
      for (int c = 0; c <= n + 6; c++) T[r][c] -= f * T[pr][c];
    }
  }
  double w_prop[10] = {};
  for (int r = 0; r < 6; r++) {
    for (int l = 0; l < n; l++) {
      if (abs(T[r][l] - 1.0) < 1e-9) {
        bool unit = true;
        for (int r2 = 0; r2 <= 6; r2++) if (r2 != r && abs(T[r2][l]) > 1e-9) unit = false;
        if (unit) w_prop[l] = max(0.0, T[r][n + 6]);
      }
    }
  }
  F D_comb{};
  F B_comb[6]{};
  Z wt_sum = 0;
  Z cand_w[9] = {};
  for (int l = 0; l < n; l++) {
    if (!(w_prop[l] >= 0.0 && w_prop[l] < 16.0)) continue;
    Z wt = Z(w_prop[l] * 4096.0);
    if (wt <= 0) continue;
    wt_sum += wt;
    cand_w[label[l]] = wt;
    D_comb = D_comb + times(D_lo[l], wt);
    for (int e = 0; e < 6; e++) {
      assert(B_hi[l][e].hi() >= 0);
      B_comb[e] = B_comb[e] + times(B_hi[l][e], wt);
    }
  }
  if (wt_sum > 0 && D_comb.b > 0) {
    Z b_max = 0;
    for (int e = 0; e < 6; e++) b_max = max(b_max, B_comb[e].hi());
    if (b_max > 0) {
      // Valid lower affine form on 3 + D_comb(x) / b_max whenever D_comb.lo() >= 0!
      if (D_comb.lo() > 0) {
        F cand_F = (F{3 * Q} + ratio(D_comb, F{b_max})).low();
        // Compare center or worst-case eta improvement:
        if (cand_F.b > cur_F_aff.b) {
          for (int i = 0; i < 9; i++) out_w[i] = cand_w[i];
          return cand_F;
        }
      }
    }
  }
  return cur_F_aff;
}

bool build_reflected_star(const F M[3][3], const F &dt, const Matrix &p, const F &F_aff,
                          Z P_b, Z Q_b, array<F, 6> &B_out, F &D_out) {
  if (F_aff.lo() < 3 * Q || dt.lo() <= Q / 20) return false;
  F lam_aff = ratio(F{R}, F_aff).high(); // upper affine bound on R / F(x) >= lambda(x)!
  F F3 = F_aff * F_aff * F_aff;
  if (F3.lo() <= Q) return false;
  F eta_aff = ratio(F{R3}, F3) - ratio(F{Q}, dt);
  Z eta_hi = max(Z(0), eta_aff.hi());

  const F &a = M[0][0], &z = M[0][1], &y = M[0][2], &h = M[1][1], &x = M[1][2], &c = M[2][2];
  F adjM[3][3] = {
      {h * c - x * x, x * y - c * z, x * z - h * y},
      {x * y - c * z, a * c - y * y, y * z - a * x},
      {x * z - h * y, y * z - a * x, a * h - z * z},
  };
  Iv M_iv[3][3];
  for (int r = 0; r < 3; r++)
    for (int col = 0; col < 3; col++) M_iv[r][col] = M[r][col].iv();

  F U_vec[6][3], base_U[6];
  for (int e = 0; e < 6; e++) {
    int i = ei[e], j = ej[e];
    for (int d = 0; d < 3; d++) {
      F tmp = times(p[i][j], -sgn_v[i][d]) + times(p[j][i], -sgn_v[j][d]);
      U_vec[e][d] = scale_rat(tmp, 1, 2);
    }
    base_U[e] = scale_rat(p[i][j] + p[j][i], 1, 4);
  }
  Z beta_34 = narrow((W(3) * Q * P_b + 4 * Q_b - 1) / (4 * Q_b));

  for (int e = 0; e < 6; e++) B_out[e] = F{0};
  D_out = times(lam_aff, -3);

  F sum_b_grad_F[6][3]{};
  F sum_net_grad_F[3]{};
  Iv Q_quad[3][3];
  for (int r = 0; r < 3; r++)
    for (int col = 0; col < 3; col++) Q_quad[r][col] = Iv(0);
  Z sum_higher_err = 0;

  for (int m = 0; m < 4; m++) {
    int ii = other[m][0], jj = other[m][1], kk = other[m][2];
    int e_list[3] = {edge[jj][kk], edge[kk][ii], edge[ii][jj]};
    int v_opp[3] = {ii, jj, kk};

    F U_mat[3][3];
    for (int col = 0; col < 3; col++) {
      int e_id = e_list[col], vid = v_opp[col];
      for (int row = 0; row < 3; row++) {
        Z add_b = narrow((W(sgn_v[vid][row]) * P_b * Q) / (2 * Q_b));
        F b_term{add_b, {}, (P_b == 0 ? 0 : 1)};
        U_mat[row][col] = U_vec[e_id][row] + b_term;
      }
    }
    F A_m[3][3];
    for (int row = 0; row < 3; row++) {
      int r1 = (row + 1) % 3, r2 = (row + 2) % 3;
      for (int col = 0; col < 3; col++) {
        int c1 = (col + 1) % 3, c2 = (col + 2) % 3;
        A_m[col][row] = U_mat[r1][c1] * U_mat[r2][c2] - U_mat[r1][c2] * U_mat[r2][c1];
      }
    }
    F det_raw = U_mat[0][0] * A_m[0][0] + U_mat[1][0] * A_m[0][1] + U_mat[2][0] * A_m[0][2];
    int sgnU = (det_raw.b >= 0) ? 1 : -1;
    F detU = (sgnU == 1) ? det_raw : times(det_raw, -1);
    if (detU.lo() <= Q / 100) return false;

    F w_adj[3];
    for (int row = 0; row < 3; row++) {
      F s{};
      for (int col = 0; col < 3; col++) s = s + times(adjM[row][col], -sgn_v[m][col]);
      w_adj[row] = scale_rat(s, 1, 2);
    }

    F den_m = dt * detU;
    if (den_m.lo() <= Q / 200) return false;

    F y0[3], num_y[3];
    for (int r = 0; r < 3; r++) {
      F num = A_m[r][0] * w_adj[0] + A_m[r][1] * w_adj[1] + A_m[r][2] * w_adj[2];
      num_y[r] = times(num, -sgnU);
      if (num_y[r].lo() <= Q / 500) return false;
      y0[r] = ratio(num_y[r], den_m);
      if (y0[r].lo() <= Q / 50) return false;
    }

    F prod_m = times(detU, 2) * y0[0] * y0[1] * y0[2];
    if (prod_m.lo() <= Q / 500 || prod_m.hi() >= cap) return false;
    F rhs0_m = secant(prod_m);
    Z vc = root(prod_m.b);
    if (vc <= Q / 50) return false;
    F rhs0_up = (F{2 * vc} + ratio(prod_m, F{mul(vc, vc)})).high();
    Z gap_hi = max(Z(0), (rhs0_up - rhs0_m).hi());
    F rhs0_aff = rhs0_m;
    rhs0_aff.r = gap_hi;
    Z rhs0_hi = 3 * (root(prod_m.hi()) + 1);
    Iv rhs0_iv{max(Z(0), rhs0_m.lo()), rhs0_hi};

    F c_edge[3];
    for (int r = 0; r < 3; r++) c_edge[r] = base_U[e_list[r]] + F{beta_34};

    for (int r = 0; r < 3; r++) B_out[e_list[r]] = B_out[e_list[r]] + y0[r];
    D_out = D_out + rhs0_m - (y0[0] * c_edge[0] + y0[1] * c_edge[1] + y0[2] * c_edge[2]);

    if (eta_hi > 0) {
      const int s0 = sgn_v[m][0], s1 = sgn_v[m][1], s2 = sgn_v[m][2];
      F Ly_F[3][3], G_xi_F[3][3];
      Iv G_xi[3][3];
      Z xi_bar[3];
      for (int r = 0; r < 3; r++) {
        F ac[3] = {
            scale_rat(times(A_m[r][1], s2) - times(A_m[r][2], s1), 1, 2),
            scale_rat(times(A_m[r][2], s0) - times(A_m[r][0], s2), 1, 2),
            scale_rat(times(A_m[r][0], s1) - times(A_m[r][1], s0), 1, 2),
        };
        for (int col = 0; col < 3; col++) {
          F mac = times(ac[col], -sgnU);
          Ly_F[r][col] = ratio(mac, detU);
          G_xi_F[r][col] = ratio(Ly_F[r][col], y0[r]);
          G_xi[r][col] = G_xi_F[r][col].iv();
        }
        Z qh = quad_M_hi(M_iv, G_xi[r]);
        xi_bar[r] = ceil_sqrt(mul_up(qh, eta_hi));
        if (xi_bar[r] >= Q * 9 / 10) return false;
      }

      F s_vec_F[3];
      Iv s_vec[3];
      for (int col = 0; col < 3; col++) {
        s_vec_F[col] = G_xi_F[0][col] + G_xi_F[1][col] + G_xi_F[2][col];
        s_vec[col] = s_vec_F[col].iv();
      }
      Z S_bar = ceil_sqrt(mul_up(quad_M_hi(M_iv, s_vec), eta_hi));

      Iv MGt[3][3], GMGt[3][3];
      for (int r = 0; r < 3; r++)
        for (int col = 0; col < 3; col++) {
          Iv s{0};
          for (int k = 0; k < 3; k++) s = s + M_iv[r][k] * G_xi[col][k];
          MGt[r][col] = s;
        }
      for (int r = 0; r < 3; r++)
        for (int col = 0; col < 3; col++) {
          Iv s{0};
          for (int k = 0; k < 3; k++) s = s + G_xi[r][k] * MGt[k][col];
          GMGt[r][col] = s;
        }
      Z q_m_max = mul_up(eta_hi, sym_sim_max_eig_hi(GMGt));
      Z q_third = (q_m_max + 2) / 3;
      Z amgm_c3 = mul_up(q_third, ceil_sqrt(q_third));
      Z box_c3 = mul_up(mul_up(xi_bar[0], xi_bar[1]), xi_bar[2]);
      Z c3_bar = min(amgm_c3, box_c3);

      Z w_lo = -S_bar - (q_m_max + 1) / 2 - c3_bar;
      if (Q + w_lo <= Q / 50) return false;
      Z w_hi = S_bar + (mul_up(S_bar, S_bar) + 1) / 2 + c3_bar;
      if (Q + w_hi >= cap) return false;

      Z a_lo = root(Q + w_lo);
      Z a_hi = root(Q + w_hi) + 1;
      Z rem_hi = max(g_rem_up(a_lo), g_rem_up(a_hi));
      Z err_m = mul_up(rhs0_hi, (c3_bar + 2) / 3 + rem_hi);
      sum_higher_err = narrow(W(sum_higher_err) + err_m);

      Iv scale_q = rhs0_iv / Iv(6 * Q);
      for (int r1 = 0; r1 < 3; r1++)
        for (int r2 = 0; r2 < 3; r2++) {
          Iv dot{0};
          for (int k = 0; k < 3; k++) dot = dot + G_xi[k][r1] * G_xi[k][r2];
          Q_quad[r1][r2] = Q_quad[r1][r2] + scale_q * dot;
        }

      F scale_g_F = scale_rat(rhs0_aff, 1, 3);
      for (int col = 0; col < 3; col++) {
        F lc = Ly_F[0][col] * c_edge[0] + Ly_F[1][col] * c_edge[1] + Ly_F[2][col] * c_edge[2];
        sum_net_grad_F[col] = sum_net_grad_F[col] + (scale_g_F * s_vec_F[col] - lc);
      }
      for (int r = 0; r < 3; r++)
        for (int col = 0; col < 3; col++)
          sum_b_grad_F[e_list[r]][col] = sum_b_grad_F[e_list[r]][col] + Ly_F[r][col];
    }
  }

  Z total_loss = 0;
  if (eta_hi > 0) {
    for (int e = 0; e < 6; e++) {
      Iv bg_iv[3] = {sum_b_grad_F[e][0].iv(), sum_b_grad_F[e][1].iv(), sum_b_grad_F[e][2].iv()};
      Z brad = ceil_sqrt(mul_up(quad_M_hi(M_iv, bg_iv), eta_hi));
      B_out[e] = B_out[e] + F{brad};
    }
    Iv ng_iv[3] = {sum_net_grad_F[0].iv(), sum_net_grad_F[1].iv(), sum_net_grad_F[2].iv()};
    Z sum_rad = ceil_sqrt(mul_up(quad_M_hi(M_iv, ng_iv), eta_hi));
    Iv MQ[3][3];
    for (int r = 0; r < 3; r++)
      for (int col = 0; col < 3; col++) {
        Iv s{0};
        for (int k = 0; k < 3; k++) s = s + M_iv[r][k] * Q_quad[k][col];
        MQ[r][col] = s;
      }
    Z eig_hi = sym_sim_max_eig_hi(MQ);
    Z quad_tot = mul_up(eta_hi, eig_hi);
    total_loss = narrow(W(sum_rad) + quad_tot + sum_higher_err);
  }

  for (int e = 0; e < 6; e++) {
    B_out[e] = B_out[e].high();
    if (B_out[e].lo() < 0) return false;
  }
  D_out = (D_out - F{total_loss}).low();
  return true;
}

bool lp(int n, Z score[12][6][32], const int label[], Z out_wf[9]) {
  for (int i = 0; i < 9; i++) out_wf[i] = 0;
  if (n == 0) return false;
  for (int v : {0, 31, 15, 16}) {
    for (int e = 0; e < 6; e++) {
      Z mx = score[0][e][v];
      for (int k = 1; k < n; k++) mx = max(mx, score[k][e][v]);
      if (mx <= 0) return false;
    }
  }
  double x[12] = {};
  for (int k = 0; k < n; k++) x[k] = 1. / n;
  static thread_local double col[LPN][LPM];
  int count = 0;
  for (int it = 0; it < 20; it++) {
    Z weight[12] = {}, sum = 0;
    for (int k = 0; k < n; k++) {
      if (!(x[k] >= 0 && x[k] < 2)) return false;
      weight[k] = Z(x[k] * Q);
      sum += weight[k];
    }
    if (!sum) return false;
    assert(n <= 10 && count + 6 <= LPN);
    bool win = true;
    for (int e = 0; e < 6; e++) {
      W worst = 0;
      int j = -1;
      for (int v = 0; v < 32; v++) {
        W t = 0;
        for (int k = 0; k < n; k++) t += W(weight[k]) * score[k][e][v];
        if (t <= worst) { j = v; worst = t; }
      }
      if (j < 0) continue;
      bool poss = false;
      for (int k = 0; k < n; k++) {
        Z s = score[k][e][j];
        if (s > 0) poss = true;
        col[count][k] = double(s) / Q + 10.;
      }
      if (!poss) return false;
      count++;
      win = false;
    }
    if (win) {
      for (int k = 0; k < n; k++) out_wf[label[k]] = weight[k];
      return true;
    }
    double dual[LPM], obj;
    if (!solve_lp(n, count, col, dual, obj)) return false;
    double t = 0;
    for (int k = 0; k < n; k++) t += dual[k];
    if (!(t > 0 && 1 / t > 10.000000001)) return false;
    for (int k = 0; k < n; k++) x[k] = max(0., dual[k] / t);
  }
  return false;
}

int stars(const F M[3][3], const F &dt, const Matrix &p, const F &A, Z F_part_lo, int part_id, const Box &box) {
  int label[10] = {}, mask = 0;
  F mass = (A - F{3 * Q}).high();
  if (mass.hi() <= 0) return 5;
  Z score[12][6][32];
  array<array<F, 6>, 10> B_hi{};
  array<F, 10> D_lo{};
  int n = 0;

  for (int m = 0; m < 4; m++) {
    F r[3], c[3], Nv[3], cc[3];
    int edge_id[3];
    for (int a = 0; a < 3; a++) {
      int i = other[m][a], j = other[m][(a + 1) % 3], k = other[m][(a + 2) % 3];
      r[a] = p[m][i]; c[a] = p[i][m];
      edge_id[a] = edge[i][j];
      Nv[a] = p[j][k] * p[k][i] + p[i][k] * p[k][j] - p[i][k] * p[j][k];
    }
    F t{-Q};
    bool ok = true;
    for (int a = 0; a < 3; a++) {
      cc[a] = c[(a + 1) % 3] * c[(a + 2) % 3];
      if (c[a].lo() < Q / 10) ok = false;
      else t = t + ratio(r[a], c[a]);
    }
    if (ok && t.lo() > Q / 50) {
      label[n] = 2 * m;
      F val = secant(t, true) - F{Q};
      D_lo[n] = val;
      for (int e = 0; e < 6; e++) {
        F y = val;
        if (ei[e] == m || ej[e] == m) {
          B_hi[n][e] = ratio(F{Q}, p[ei[e] + ej[e] - m][m]).high();
          y = y - ratio(mass, p[ei[e] + ej[e] - m][m]).high();
        } else {
          B_hi[n][e] = F{0};
        }
        for (int v = 0; v < 32; v++) score[n][e][v] = y.vertex(v);
      }
      n++;
    }
    F D{};
    for (int a = 0; a < 3; a++) D = D + cc[a] * (r[a] - half(c[a]));
    D = D + half(c[0]) * cc[0];
    if (D.lo() < Q / 50) continue;
    F sd = secant(D);
    F base = sd - A;
    if (base.lo() > 0) return 5;
    label[n] = 2 * m + 1;
    D_lo[n] = sd - F{3 * Q};
    for (int e = 0; e < 6; e++) {
      B_hi[n][e] = F{Q};
      for (int v = 0; v < 32; v++) score[n][e][v] = base.vertex(v);
    }
    if (min({Nv[0].lo(), Nv[1].lo(), Nv[2].lo()}) > Q / 10) {
      mask |= 1 << m;
      for (int a = 0; a < 3; a++) {
        int e = edge_id[a];
        F num = mass * Nv[a];
        F y[3], s_save[3];
        for (int j = 0; j < 3; j++) {
          y[j] = (j == a ? mass : ratio(num, Nv[j]).low());
          s_save[j] = (j == a ? F{Q} : ratio(Nv[a], Nv[j]).low());
        }
        Z min_s_lo = min({s_save[0].lo(), s_save[1].lo(), s_save[2].lo()});
        B_hi[n][e] = F{max(Z(0), Q - max(Z(0), min_s_lo))};
        for (int v = 0; v < 32; v++)
          score[n][e][v] += min({y[0].vertex(v), y[1].vertex(v), y[2].vertex(v)});
      }
    }
    n++;
  }

  Z wb0[9] = {}, wb1[9] = {}, wf[9] = {};
  if (lp(n, score, label, wf)) {
    if (save_samples) record_sample(box, mask, part_id, wb0, wb1, wf);
    return 6;
  }

  Z mw = *max_element(box.w, box.w + 5);
  if (mw > Q / 128) return 0;

  int n_cen = n;
  F F_aff{max(3 * Q, F_part_lo)};
  F_aff = bootstrap_F_aff(F_aff, n_cen, label, B_hi, D_lo, wb0);
  if ((F_aff - A).lo() > 0) return 5;

  for (int round = 0; round < 2; round++) {
    n = n_cen;
    array<F, 6> B_rs;
    F D_rs;
    if (!build_reflected_star(M, dt, p, F_aff, 3, 14, B_rs, D_rs) || D_rs.hi() <= 0) break;
    label[n] = 8;
    B_hi[n] = B_rs;
    D_lo[n] = D_rs;
    for (int e = 0; e < 6; e++) {
      F y = (D_rs - mass * B_rs[e]).low();
      for (int v = 0; v < 32; v++) score[n][e][v] = y.vertex(v);
    }
    n++;
    if (lp(n, score, label, wf)) {
      if (save_samples) record_sample(box, mask, part_id, wb0, wb1, wf);
      return 7;
    }
    if (round == 0) {
      F next_F = bootstrap_F_aff(F_aff, n, label, B_hi, D_lo, wb1);
      if ((next_F - A).lo() > 0) return 5;
      if (next_F.b <= F_aff.b + Q / 500) break;
      F_aff = next_F;
    }
  }
  return 0;
}

bool single(const Matrix &p, const F &det, Z *F_part_lo = nullptr, int *out_idx = nullptr) {
  int idx = best_idx(p);
  if (out_idx) *out_idx = idx;
  F d = group(p, parts[idx]);
  if (d.b < 0) d = times(d, -1);
  if (F_part_lo && d.lo() > 0 && d.lo() < cap) *F_part_lo = max(*F_part_lo, 3 * root(d.lo()));
  return (times(d, 27) - F{R3} * det).lo() > 0;
}

bool signedcase(const Matrix &p, const F &det, int m, int id[]) {
  if (m == 4) {
    Matrix q;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) q[i][j] = p[id[i]][j] - p[id[j]][j];
    return single(q, det);
  }
  Z hi = 0;
  for (int i = 0; i < 4; i++) hi = min(hi, p[i][m].hi());
  for (int i = 0; i < 4; i++)
    if (p[i][m].lo() <= hi) {
      id[m] = i;
      if (!signedcase(p, det, m + 1, id)) return false;
    }
  return true;
}

int test(const Box &b) {
  F t[5];
  for (int i = 0; i < 5; i++) { t[i].b = b.c[i]; t[i].g[i] = b.w[i]; }
  F a = t[0] - t[1], h = t[0] + t[1], c = F{3 * Q} - times(t[0], 2), x = t[2], y = t[3], z = t[4];
  if (a.hi() <= 0 || a.lo() > h.hi() || h.lo() > c.hi() || c.hi() <= 0) return 1;
  if ((a * h - z * z).hi() <= 0 || (h * c - x * x).hi() <= 0 || (a * c - y * y).hi() <= 0) return 2;
  F dt = a * h * c + times(x * y * z, 2) - a * x * x - h * y * y - c * z * z;
  if (dt.hi() < Q * 27 / 100) return 2;
  if (*max_element(b.w, b.w + 5) > Q / 4) return 0;
  F M[3][3] = {{a, z, y}, {z, h, x}, {y, x, c}};
  Matrix p{};
  bool neg = false;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      if (i != j) {
        F g{};
        for (int l = 0; l < 3; l++)
          if (sgn_v[i][l] != sgn_v[j][l])
            for (int k = 0; k < 3; k++) g = g + times(M[l][k], sgn_v[j][l] * sgn_v[j][k]);
        p[i][j] = half(g);
        if (p[i][j].lo() <= 0) neg = true;
      }
  if (neg) {
    int id[4];
    return signedcase(p, dt, 0, id) ? 3 : 0;
  }
  Z F_part_lo = 3 * Q;
  int part_id = -1;
  if (single(p, dt, &F_part_lo, &part_id)) return 4;
  if (*max_element(b.w, b.w + 5) > Q / 16 || dt.b < Q / 5) return 0;
  Z v = root(dt.b);
  F A = (F{R} * ratio(F{2 * v} + ratio(dt, F{mul(v, v)}), F{3 * Q})).high();
  return stars(M, dt, p, A, F_part_lo, part_id, b);
}

void visit(Box b, int d, vector<Box> *tasks = nullptr) {
  if (tasks && d == cut) { tasks->push_back(b); return; }
  rec.depth = max(rec.depth, d);
  int kind = test(b);
  rec.n[kind]++;
  if (kind) return;
  if (d >= 95) {
    for (int i = 0; i < 5; i++) fprintf(stderr, " %.10f", double(b.c[i]) / Q);
    fputs("\nUNRESOLVED\n", stderr);
    abort();
  }
  int i = max_element(b.w, b.w + 5) - b.w;
  assert(b.w[i] % 2 == 0);
  b.w[i] /= 2;
  b.c[i] -= b.w[i];
  visit(b, d + 1, tasks);
  b.c[i] += 2 * b.w[i];
  visit(b, d + 1, tasks);
}

int main(int argc, char **argv) {
  assert(argc <= 2);
  save_samples = argc == 2;
  init();
  Box b = {{Q / 2, Q / 2, Q, Q, 0}, {Q / 2, Q / 2, Q, Q, 2 * Q}};
  vector<Box> tasks;
  visit(b, 0, &tasks);
  long long done = 0;
  Stats all;
  fprintf(stderr, "Target R = %d/%d = %.6f (v_* <= %.8f), queue %zu\n", RN_NUM, RN_DEN, double(RN_NUM)/RN_DEN, 27.0 * RN_DEN / RN_NUM, tasks.size());
#pragma omp parallel
  {
#pragma omp for schedule(dynamic, 1)
    for (size_t i = 0; i < tasks.size(); i++) {
      visit(tasks[i], cut);
      long long k;
#pragma omp atomic capture
      k = ++done;
      if (k % 25000 == 0) fprintf(stderr, "%lld / %zu\n", k, tasks.size());
    }
#pragma omp critical
    {
      all.depth = max(all.depth, rec.depth);
      for (int i = 0; i < 10; i++) all.n[i] += rec.n[i];
    }
  }
  assert(done == (long long)tasks.size());
  if (save_samples) {
    sort(records.begin(), records.end());
    ofstream output(argv[1]);
    assert(output);
    for (const auto &s : records) output << s << '\n';
    output.close();
    assert(output);
    printf("Replay records          %12zu\n", records.size());
  }
  const char *names[] = {
      "Bisections", "Order or diagonal", "Minor or determinant", "Possible reassignment",
      "One partition", "Single affine bound", "Centroid LP", "Reflected-star LP"};
  printf("Target R = %d/%d\n", RN_NUM, RN_DEN);
  long long n = 0;
  for (int i = 0; i <= 7; i++) {
    printf("%-23s %12lld\n", names[i], all.n[i]);
    n += all.n[i];
  }
  assert(n == 2 * all.n[0] + 1);
  printf("Nodes                   %12lld\nLeaves                  %12lld\nMaximum depth           %12d\nSubtrees                %12lld\nPASS\n",
         n, n - all.n[0], all.depth, done);
}
