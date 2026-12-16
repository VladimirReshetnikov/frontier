// 103/20 (rounded up) normalized volume test. This revision preserves affine
// dependence in the matrix recursion and iterates local edge bounds.
// Based on the verifier distributed with the following paper.
// Cycles of supporting planes and the volume of enclosing tetrahedra.
// This version sharpens the curvature estimate, tests two scale intervals
// and raises the second target to 103/20 (rounded up). Earlier provenance follows.
// Adaptive tilts and the volume of enclosing tetrahedra.
// The base verifier is from Signed projections and the volume of
// enclosing tetrahedra. The local projection test is replaced here.
// Exterior tests and fixed-point arithmetic adapted from the user-supplied
// Endpoint inequalities for the volume of enclosing tetrahedra, itself
// based on Projected areas and the volume of enclosing tetrahedra and
// Tilted contact planes for enclosing tetrahedra.
// The new direct.hpp replaces the entire previous area calculation.
// See the accompanying article for all hypotheses and enclosure rules.
// The two traversals must run in order. The first establishes F >= (9/2)s,
// which is used to control the skew part throughout the second traversal.
// Integer certificate checker with a floating-point search for multipliers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions are required.
#endif
// A Z represents the rational Z / 2^K. Products are widened before
// rescaling. Build with the overflow checks in run.sh and with assertions.
using Z = int64_t;
using W = __int128_t;
#ifdef EXTRA_PRECISION
constexpr int K = 34;
#else
constexpr int K = 32;
#endif
constexpr Z Q = Z(1) << K;
constexpr Z R0 = 9 * Q / 2;
constexpr Z Rtarget = (103 * Q + 19) / 20;
static Z R;
constexpr Z cap = 10000 * Q;
static_assert((W(-3) >> 1) == -2 && (Z(-3) >> 1) == -2);
inline Z narrow(W x) {
  assert(x > -W(1LL << 61) && x < W(1LL << 61));
  return Z(x);
}
inline Z mul(Z a, Z b) { return narrow((W(a) * b) >> K); }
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
  while (W(b) * b * b > T)
    b--;
  while (W(b + 1) * (b + 1) * (b + 1) <= T)
    b++;
  assert(W(b) * b * b <= T && W(b + 1) * (b + 1) * (b + 1) > T);
  return b;
}
// An affine expression on [-1,1]^5 with a pointwise error of at most r.
// Only an affine bound with zero error is evaluated at corners.
struct F {
  Z b = 0, g[5] = {}, r = 0;
  Z rad() const { return abs(g[0]) + abs(g[1]) + abs(g[2]) + abs(g[3]) + abs(g[4]) + r; }
  Z lo() const { return b - rad(); }
  Z hi() const { return b + rad(); }
  F low() const {
    F s = *this;
    s.b -= r;
    s.r = 0;
    return s;
  }
  F high() const {
    F s = *this;
    s.b += r;
    s.r = 0;
    return s;
  }
  Z vertex(int j) const {
    assert(r == 0);
    Z a = b;
    for (int i = 0; i < 5; i++)
      a += (j >> i & 1) ? g[i] : -g[i];
    return a;
  }
};
F operator+(F a, const F &b) {
  a.b += b.b;
  a.r += b.r;
  for (int i = 0; i < 5; i++)
    a.g[i] += b.g[i];
  return a;
}
F operator-(F a, const F &b) {
  a.b -= b.b;
  a.r += b.r;
  for (int i = 0; i < 5; i++)
    a.g[i] -= b.g[i];
  return a;
}
F times(F a, Z n) {
  a.b *= n;
  a.r *= abs(n);
  for (auto &g : a.g)
    g *= n;
  return a;
}
F half(F a) {
  assert(a.b % 2 == 0 && !a.r);
  a.b /= 2;
  for (auto &g : a.g) {
    assert(g % 2 == 0);
    g /= 2;
  }
  return a;
}
// The nine units cover three products, the constant and five slopes.
F operator*(const F &a, const F &b) {
  F s{};
  s.b = mul(a.b, b.b);
  for (int i = 0; i < 5; i++)
    s.g[i] = narrow((W(a.b) * b.g[i] + W(b.b) * a.g[i]) >> K);
  s.r = mul(a.rad(), b.rad()) + mul(abs(a.b), b.r) + mul(abs(b.b), a.r) + 9;
  return s;
}
// y = x/d, using d*(y-y0) = x-d*y0.
F ratio(const F &x, const F &d) {
  assert(d.lo() > 0);
  F q{divq(x.b, d.b)};
  F t = x - d * q;
  F z{divq(t.b, d.b)};
  for (int i = 0; i < 5; i++)
    z.g[i] = divq(t.g[i], d.b);
  z.r = ceildiv(t.r, d.b) + 6;
  z.r += ceildiv(mul(abs(t.b) + t.rad(), d.rad()) + 1, mul(d.lo(), d.b));
  return q + z;
}
// Lower affine form for 3*cbrt(x), using a secant. Optional subtraction of x.
F secant(F x, bool sub = false) {
  Z a = x.lo(), b = x.hi();
  assert(a > 0 && b > a);
  Z l = 3 * root(a), u = 3 * root(b);
  F y = F{l} + (x - F{a}) * F{divq(u - l, b - a)};
  if (sub)
    y = y - x;
  return y.low();
}
const int other[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}};
const int ei[6] = {0, 0, 0, 1, 1, 2}, ej[6] = {1, 2, 3, 2, 3, 3};
const int edge[4][4] = {{-1, 0, 1, 2}, {0, -1, 3, 4}, {1, 3, -1, 5}, {2, 4, 5, -1}};
using Matrix = array<array<F, 4>, 4>;
using Part = array<int, 6>;
vector<Part> parts;
void init() {
  for (int t = 0; t < 4096; t++) {
    Part p{};
    int h = 0;
    for (int e = 0; e < 6; e++) {
      int j = (t >> (2 * e)) & 3;
      if (j > h) {
        h = -1;
        break;
      }
      p[e] = j;
      if (j == h)
        h++;
    }
    if (h == 4)
      parts.push_back(p);
  }
  assert(parts.size() == 65);
}
// Group four sums of edge normals in the basis n1,n2,n3.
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
    if (l == 3)
      continue;
    w[l][i] = w[l][i] + p[i][j];
    w[l][j] = w[l][j] + p[j][i];
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      t[i][j] = w[i][j + 1] - w[i][0];
  return det3(t);
}
// Floating-point heuristic only. The chosen partition is checked in single().
Part best(const Matrix &p) {
  double v[6][3];
  for (int e = 0; e < 6; e++) {
    double w[4] = {};
    int i = ei[e], j = ej[e];
    w[i] = p[i][j].b;
    w[j] = p[j][i].b;
    for (int j = 0; j < 3; j++)
      v[e][j] = w[j + 1] - w[0];
  }
  double top = -1;
  Part result{};
  for (auto &h : parts) {
    double a[4][3] = {};
    for (int e = 0; e < 6; e++)
      for (int j = 0; j < 3; j++)
        a[h[e]][j] += v[e][j];
    double z = 0;
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, k = (i + 2) % 3;
      z += a[0][i] * (a[1][j] * a[2][k] - a[1][k] * a[2][j]);
    }
    if (abs(z) > top) {
      top = abs(z);
      result = h;
    }
  }
  return result;
}
// The simplex proposal routine is adapted from the verify.cpp supplied
// with A bound of 128/21 for the volume ratio of enclosing tetrahedra.
// Its result never serves as an acceptance criterion.
static const int LPM = 12, LPN = 120;
static thread_local double LT[LPM + 1][LPN + LPM + 1];
// columns are given as col[c][0..m-1]
static bool solve_lp(int m, int n, double col[][LPM], double *dual, double &obj) {
  int W = n + m + 1;
  for (int r = 0; r <= m; r++)
    for (int c = 0; c < W; c++)
      LT[r][c] = 0;
  for (int r = 0; r < m; r++) {
    for (int c = 0; c < n; c++)
      LT[r][c] = col[c][r];
    LT[r][n + r] = 1;
    LT[r][n + m] = 1;
  }
  for (int c = 0; c < n; c++)
    LT[m][c] = -1;
  for (int it = 0; it < 500; it++) {
    int pc = -1;
    double best = -1e-10;
    for (int c = 0; c < n + m; c++)
      if (LT[m][c] < best) {
        best = LT[m][c];
        pc = c;
      }
    if (pc < 0)
      break;
    int pr = -1;
    double br = 1e300;
    for (int r = 0; r < m; r++)
      if (LT[r][pc] > 1e-11) {
        double ratio = LT[r][n + m] / LT[r][pc];
        if (ratio < br - 1e-14) {
          br = ratio;
          pr = r;
        }
      }
    if (pr < 0)
      return false;
    double pv = 1 / LT[pr][pc];
    for (int c = 0; c < W; c++)
      LT[pr][c] *= pv;
    for (int r = 0; r <= m; r++)
      if (r != pr) {
        double f = LT[r][pc];
        if (f != 0) {
          for (int c = 0; c < W; c++)
            LT[r][c] -= f * LT[pr][c];
        }
      }
  }
  for (int r = 0; r < m; r++)
    dual[r] = LT[m][n + r];
  obj = LT[m][n + m];
  return true;
}

// ---------------- nodes ----------------
struct Box {
  Z c[5], w[5];
};
struct Stats {
  long long n[10] = {};
  int depth = 0;
};
constexpr int cut = 26;
static thread_local Stats rec;
Z R3;
// Each iteration tries a *single* integer vector at all 192 tests.
// Failed tests add constraints to a floating point proposal problem.
bool lp(int n, Z score[12][6][32]) {
  if (n == 0)
    return false;
  double x[12] = {};
  for (int k = 0; k < n; k++)
    x[k] = 1. / n;
  static thread_local double col[LPN][LPM];
  int count = 0;
  for (int it = 0; it < 18; it++) {
    Z weight[12] = {}, sum = 0;
    for (int k = 0; k < n; k++) {
      if (!(x[k] >= 0 && x[k] < 2))
        return false;
      weight[k] = Z(x[k] * Q);
      sum += weight[k];
    }
    if (!sum)
      return false;
    assert(n <= 12 && count + 6 <= LPN);
    bool win = true;
    for (int e = 0; e < 6; e++) {
      W worst = 0;
      int j = -1;
      for (int v = 0; v < 32; v++) {
        W t = 0;
        for (int k = 0; k < n; k++)
          t += W(weight[k]) * score[k][e][v];
        if (t <= worst) {
          j = v;
          worst = t;
        }
      }
      if (j < 0)
        continue;
      bool poss = false;
      for (int k = 0; k < n; k++) {
        Z s = score[k][e][j];
        if (s > 0)
          poss = true;
        col[count][k] = double(s) / Q + 10.;
      }
      if (!poss)
        return false;
      count++;
      win = false;
    }
    if (win) {

      return true;
    }
    double dual[LPM], obj;
    if (!solve_lp(n, count, col, dual, obj))
      return false;
    double t = 0;
    for (int k = 0; k < n; k++)
      t += dual[k];
    if (!(t > 0 && 1 / t > 10.000000001))
      return false;
    for (int k = 0; k < n; k++)
      x[k] = max(0., dual[k] / t);
  }
  return false;
}
// Auxiliary outward-rounded scalars
Z up(Z a, Z b) {
  assert(a >= 0 && b >= 0);
  return mul(a, b) + 1;
}
Z sqrtup(Z x) {
  assert(x >= 0 && x < cap);
  W t = W(x) * Q;
  Z k = Z(sqrt(double(x) / Q) * Q);
  assert(k >= 0 && k < 128 * Q);
  while (W(k) * k < t)
    ++k;
  assert(k >= 0 && W(k) * k >= t);
  return k;
}
Z mag(const F &x) { return abs(x.b) + x.rad(); }
// Taylor enclosure of the cube root around u^3. The second derivative
// divided by two is bounded in magnitude by 1 / (9 l^5).
F cubef(const F &x) {
  Z t = root(x.b), l = root(x.lo());
  F u{t};
  F dif = x - u * u * u;
  F y = u + ratio(dif, times(u * u, 3));
  Z den = mul(mul(l, l), mul(l, mul(l, l)));
  assert(den > 0);
  y.r += ceildiv(up(mag(dif), mag(dif)), 9 * den) + 20;
  return y;
}
using Vec = array<F, 3>;
Z norm(const Vec &a) {
  Z t = 0;
  for (auto &x : a)
    t += up(mag(x), mag(x));
  return sqrtup(t);
}
constexpr int signv[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
constexpr Z eta = Q * 176 / 256;
// Upper bound for -min (p*r^2 - d*r), 0 <= r <= rho
Z cost(Z p, Z d, Z rho) {
  if (p > 0 && mul(2 * p, rho) >= d)
    return ceildiv(up(d, d), 4 * p);
  return up(d, rho) - mul(p, mul(rho, rho) + (p < 0 ? 1 : 0));
}
using Mat3 = array<Vec, 3>;
struct Star {
  F c[3], a[3], T;
  int l[3], e[3];
};
#include "direct.hpp"
// The last four possible rows are the matchings and weighted sum.
// Fields prefixed with big accumulate the weighted sum over all 12 flags.
// B[l] is the coordinate b_l of W_i(0), dB[l] its skew gradient.
// Y[l] and dY[l] represent the constant and linear parts of y_l.
// The curvature penalty and the scale gain cover all skew vectors in
// the ball of radius rho. Every scalar bound is rounded outwards.
int tilted(const Mat3 &M, const Matrix &p, const F &det, const F &mass, int n, Z score[][6][32], Z beta=0) {
  if (det.lo() < Q / 4 || mass.lo() <= 0)
    return n;
  const F E{eta};
  Z L = 0;
  for (int i = 0; i < 3; i++)
    L = max(L, M[i][i].hi() + mag(M[i][(i + 1) % 3]) + mag(M[i][(i + 2) % 3]));
  Z b = beta ? beta : ceildiv(R - R0, R0);
  Z kap = ceildiv(up(L, 3 * Q + 3 * b + up(b, b)), det.lo());
  Z rho = sqrtup(up(kap, b));
  F s = ratio(secant(det), F{3 * Q}).low();
  if (s.lo() <= 0)
    return n;
  F lam = ratio(F{Q}, s).high();
  Z q = mul(R0, s.lo());
  Mat3 inv;
  for (int i = 0; i < 3; i++)
    for (int j = i; j < 3; j++) {
      int k = (i + 1) % 3, l = (i + 2) % 3, u = (j + 1) % 3, v = (j + 2) % 3;
      inv[i][j] = inv[j][i] = ratio(M[k][u] * M[l][v] - M[k][v] * M[l][u], det);
    }
  Star st[4];
  for (int m = 0; m < 4; m++) {
    auto &o = st[m];
    o.T = F{-Q};
    for (int l = 0; l < 3; l++) {
      int j = m ^ (l + 1);
      o.l[l] = j;
      o.e[l] = edge[m][j];
      o.c[l] = p[j][m];
      if (o.c[l].lo() <= Q / 4)
        return n;
      o.a[l] = ratio(p[m][j], o.c[l]);
      o.T = o.T + o.a[l];
    }
    if (o.T.lo() <= Q / 2)
      return n;
  }
  F U[4];
  for (int m = 0; m < 4; m++)
    for (int h = 0; h < 3; h++)
      U[m] = U[m] + times(M[(h + 1) % 3][(h + 2) % 3], signv[m][h]);
  F bigB = times(E * lam, -9), bigC[6]{};
  Vec bigL{}, bigD[6]{};
  Z bigQ = 0;
  bool agg = true;
  for (int h = 0; h < 3; h++) {
    F base = times(E * lam, -3);
    Vec lin{};
    Z quad = 0;
    F coeff[6]{};
    Vec dc[6]{};
    bool good = true;
    for (int m = 0; m < 4 && good; m++) {
      const auto &o = st[m];
      int i = o.l[h];
      // h is the zero-based coordinate fixed by the edge mi.
      F alpha =
          F{Q} + F{3 * Q / 8} * (times(U[m], 3) + U[i]) + F{((1360 * (Z(1)<<32)) / 704) * (Q>>32)} * (M[h][h] - F{Q});
      if (alpha.lo() < 0)
        agg = false;
      F B[3], Y[3], D{};
      Vec dB[3], dY[3], dD{};
      for (int l = 0; l < 3; l++) {
        int j = o.l[l];
        for (int a = 0; a < 3; a++) {
          int r = (a + 1) % 3, t = (a + 2) % 3;
          for (int k = 0; k < 3; k++)
            B[l] = B[l] + times(inv[a][k], (signv[j][a] - signv[m][a]) * signv[i][k] / 2);
          dB[l][a] = F{(signv[i][r] * (signv[j][t] - signv[m][t]) -
                        signv[i][t] * (signv[j][r] - signv[m][r])) *
                       (Q / 4)};
        }
        B[l] = B[l] * F{Q / 2};
        D = D + o.a[l] * B[l];
        for (int a = 0; a < 3; a++)
          dD[a] = dD[a] + o.a[l] * dB[l][a];
      }
      D = ratio(D, o.T);
      for (int a = 0; a < 3; a++)
        dD[a] = ratio(dD[a], o.T);
      Z rel[3];
      for (int l = 0; l < 3; l++) {
        Y[l] = F{Q} + E * (D - B[l]);
        for (int a = 0; a < 3; a++)
          dY[l][a] = E * (dD[a] - dB[l][a]);
        Z normd = norm(dY[l]);
        if (Y[l].lo() <= Q / 10 || Y[l].lo() <= up(normd, rho)) {
          good = false;
          break;
        }
        rel[l] = ceildiv(normd, Y[l].lo());
        int e = o.e[l];
        F co = ratio(Y[l], o.c[l]);
        coeff[e] = coeff[e] + co;
        bigC[e] = bigC[e] + alpha * co;
        for (int a = 0; a < 3; a++) {
          F vv = ratio(dY[l][a], o.c[l]);
          dc[e][a] = dc[e][a] + vv;
          bigD[e][a] = bigD[e][a] + alpha * vv;
        }
      }
      if (!good)
        break;
      int j = (h + 1) % 3, k = (h + 2) % 3;
      F prod = o.T * Y[j] * Y[k];
      if (prod.lo() <= Q / 10) {
        good = false;
        break;
      }
      F g = secant(prod);
      F one = g - o.T - F{Q};
      Vec dl{};
      // sum z_l*(1+a_l) / 4
      for (int l = 0; l < 3; l++) {
        F slope = (F{Q} + o.a[l]) * F{Q / 4};
        one = one + (F{Q} - Y[l]) * slope;
        for (int a = 0; a < 3; a++)
          dl[a] = dl[a] - dY[l][a] * slope;
      }
      // Cube root for the derivatives via a linear approximation with a certified residual.
      F G = cubef(prod);
      for (int l : {j, k}) {
        F weight = ratio(G, Y[l]);
        for (int a = 0; a < 3; a++)
          dl[a] = dl[a] + weight * dY[l][a];
      }
      Z r = up(rho, max(rel[j], rel[k]));
      if (r >= Q * 8 / 10) {
        good = false;
        break;
      }
      Z v = ceildiv(G.hi(), Q - r);
      Z curv = up(v, up(rel[j], rel[j]) + up(rel[k], rel[k])) / 2 + 1;
      quad += curv;
      bigQ += up(mag(alpha), curv);
      base = base + one;
      bigB = bigB + alpha * one;
      for (int a = 0; a < 3; a++) {
        lin[a] = lin[a] + dl[a];
        bigL[a] = bigL[a] + alpha * dl[a];
      }
    }
    if (!good) {
      agg = false;
      continue;
    }
    F B = base.low();
    for (int e = 0; e < 6; e++) {
      F val = B - (mass * coeff[e]).high();
      Vec g;
      for (int a = 0; a < 3; a++)
        g[a] = lin[a] - mass * dc[e][a];
      Z minc = max(Z(0), coeff[e].lo() - up(rho, norm(dc[e])));
      Z gain = mul(q, minc) - 3 * up(eta, lam.hi());
      Z pen = cost(divq(max(Z(0), gain), kap) - quad, norm(g), rho) - mul(min(Z(0), gain), b);
      for (int j = 0; j < 32; j++)
        score[n][e][j] = val.vertex(j) - pen;
    }
    n++;
  }
  if (agg) {
    F B = bigB.low();
    for (int e = 0; e < 6; e++) {
      F val = B - (mass * bigC[e]).high();
      Vec g;
      for (int a = 0; a < 3; a++)
        g[a] = bigL[a] - mass * bigD[e][a];
      Z minc = max(Z(0), bigC[e].lo() - up(rho, norm(bigD[e])));
      Z gain = mul(q, minc) - 9 * up(eta, lam.hi());
      Z pen = cost(divq(max(Z(0), gain), kap) - bigQ, norm(g), rho) - mul(min(Z(0), gain), b);
      for (int j = 0; j < 32; j++)
        score[n][e][j] = val.vertex(j) - pen;
    }
    n++;
  }
  return n;
}

// Each vertex gives at most two rows before the tilted tests.
// Return 5 for a single bound, 6 for a certificate using these rows,
// 7 for a certificate after adding tilted rows, 8 with the local test, or 0 to subdivide.
// For each edge, evaluate the support at the contact q_i.  The
// centroid constraints on the other contacts give H_i >= p_ki.
// Affine lower bounds for tau can also be added directly.
bool floors_test(const Matrix &p, const F &A){
  F s=ratio(A,F{R}).high();
  if(s.lo()<=0)return false;
  F H[4]{};
  for(int m=0;m<4;m++) for(int i:other[m])
    if(p[i][m].b>H[m].b)H[m]=p[i][m];
  if((H[0]+H[1]+H[2]+H[3]-times(s,3)-F{3*Q}).lo()>0)return true;
  F total{};
  for(int e=0;e<6;e++){
    int i=ei[e],j=ej[e];
    F t=p[i][j]*H[i]+p[j][i]*H[j]-p[i][j]*p[j][i];
    if(t.lo()<=0)continue;
    F l=(ratio(t,s)-p[i][j]-p[j][i]).low();
    if(l.b>0){ total=total+l; }
  }
  if((total+F{3*Q}-A).lo()>=0)return true;
  // Use both ends of an opposite pair with a common lower coefficient.
  for(int e=0;e<3;e++){
    F w[4]{}, t{};
    for(int f:{e,5-e}){
      int i=ei[f],j=ej[f];
      w[i]=p[i][j]; w[j]=p[j][i];
      t=t-p[i][j]*p[j][i];
    }
    Z c=min({w[0].lo(),w[1].lo(),w[2].lo(),w[3].lo()});
    F sum{};
    for(int i=0;i<4;i++){
      t=t+(w[i]-F{c})*H[i]; sum=sum+w[i];
    }
    t=t+F{3*c};
    if(t.lo()>0 && (ratio(t,s)+F{3*c+3*Q}-sum-A).lo()>=0)return true;
  }
  return false;
}
int stars(const Mat3 &M, const F &det, const Matrix &p, const F &A, const Box &box, bool basic=false) {

  F mass = A - F{3 * Q};
  if (mass.hi() <= 0)
    return 5;
  if (!basic && R!=R0 && *max_element(box.w,box.w+5)<=Q/32 && det.lo()>Q*4/10 &&
      direct_test(p,det)) return 8;
  if(!basic && det.b<8*Q/10 && floors_test(p,A))return 5;
  Z score[12][6][32];
  int n = 0;
  for (int m = 0; m < 4; m++) {
    F r[3], c[3], N[3], cc[3];
    int edge_id[3];
    for (int a = 0; a < 3; a++) {
      int i = other[m][a], j = other[m][(a + 1) % 3], k = other[m][(a + 2) % 3];
      r[a] = p[m][i];
      c[a] = p[i][m];
      edge_id[a] = edge[i][j];
      N[a] = p[j][k] * p[k][i] + p[i][k] * p[k][j] - p[i][k] * p[j][k];
    }
    F t{-Q};
    bool ok = true;
    for (int a = 0; a < 3; a++) {
      cc[a] = c[(a + 1) % 3] * c[(a + 2) % 3];
      if (c[a].lo() < Q / 10)
        ok = false;
      else
        t = t + ratio(r[a], c[a]);
    }
    if (ok && t.lo() > Q / 50) {
      F val = secant(t, true) - F{Q};
      for (int e = 0; e < 6; e++) {
        F y = val;
        if (ei[e] == m || ej[e] == m)
          y = y - ratio(mass, p[ei[e] + ej[e] - m][m]).high();
        for (int v = 0; v < 32; v++)
          score[n][e][v] = y.vertex(v);
      }
      n++;
    }
    // D = sum_i r_i c_j c_k - c_1 c_2 c_3. Split the subtraction to
    // limit interval errors in the three products.
    F D{};
    for (int a = 0; a < 3; a++)
      D = D + cc[a] * (r[a] - half(c[a]));
    D = D + half(c[0]) * cc[0];
    if (D.lo() < Q / 50)
      continue;
    F base = secant(D) - A;
    if (base.lo() > 0)
      return 5;
    for (int e = 0; e < 6; e++)
      for (int v = 0; v < 32; v++)
        score[n][e][v] = base.vertex(v);
    if (min({N[0].lo(), N[1].lo(), N[2].lo()}) > Q / 10) {
      for (int a = 0; a < 3; a++) {
        int e = edge_id[a];
        F num = mass * N[a];
        F y[3];
        for (int j = 0; j < 3; j++)
          y[j] = (j == a ? mass : ratio(num, N[j]).low());
        for (int v = 0; v < 32; v++)
          score[n][e][v] += min({y[0].vertex(v), y[1].vertex(v), y[2].vertex(v)});
      }
    }
    n++;
  }
  if (lp(n, score))
    return 6;
  if (basic || R == R0 || *max_element(box.w, box.w + 5) > Q / 64)
    return 0;

  if(*max_element(box.w,box.w+5)>Q/128 && det.lo()>Q*9/10)return 0;
  int nn = tilted(M, p, det, mass, n, score);
  if(nn>n && lp(nn,score))return 7;
  Z max_w = *max_element(box.w, box.w + 5);
  if (det.lo() > Q * 4 / 10)
    for (Z beta : {Q / 256, Q / 128, Q / 64, Q / 32, 3 * Q / 64, Q / 16, 3 * Q / 32}) {
      nn = tilted(M, p, det, mass, n, score, beta);
      if (nn <= n || !lp(nn, score))
        break;
      if (direct_test(p, det, beta) ||
          stars(M, det, p, ratio(A, F{Q + beta}).high(), box, true) ||
          direct_deep_test(M, p, det, max_w, beta))
        return 9;
    }
  if (direct_deep_test(M, p, det, max_w))
    return 8;
  return 0;
}
bool single(const Matrix &p, const F &det) {
  F d = group(p, best(p));
  if (d.b < 0)
    d = times(d, -1);
  return (times(d, 27) - F{R3} * det).lo() > 0;
}
// All potential minimizers are retained, including ties. A distinct
// partition is allowed for every map from columns to minimizing rows.
bool signedcase(const Matrix &p, const F &det, int m, int id[]) {
  if (m == 4) {
    Matrix q;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        q[i][j] = p[id[i]][j] - p[id[j]][j];
    return single(q, det);
  }
  Z hi = 0;
  for (int i = 0; i < 4; i++)
    hi = min(hi, p[i][m].hi());
  for (int i = 0; i < 4; i++)
    if (p[i][m].lo() <= hi) {
      id[m] = i;
      if (!signedcase(p, det, m + 1, id))
        return false;
    }
  return true;
}
int test(const Box &b) {
  F t[5];
  for (int i = 0; i < 5; i++) {
    t[i].b = b.c[i];
    t[i].g[i] = b.w[i];
  }
  F a = t[0] - t[1], h = t[0] + t[1], c = F{3 * Q} - times(t[0], 2), x = t[2], y = t[3], z = t[4];
  if (a.hi() <= 0 || a.lo() > h.hi() || h.lo() > c.hi() || c.hi() <= 0)
    return 1;
  if ((a * h - z * z).hi() <= 0 || (h * c - x * x).hi() <= 0 || (a * c - y * y).hi() <= 0)
    return 2;
  F dt = a * h * c + times(x * y * z, 2) - a * x * x - h * y * y - c * z * z;
  if (dt.hi() < Q * 18 / 100)
    return 2;
  if (*max_element(b.w, b.w + 5) > Q / 4)
    return 0;
  Mat3 M = {{{a, z, y}, {z, h, x}, {y, x, c}}};
  // p_ij = <u_j-u_i, M u_j>, u_i = sign_i/2
  const int s[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  Matrix p{};
  bool neg = false;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      if (i != j) {
        F g{};
        for (int l = 0; l < 3; l++)
          if (s[i][l] != s[j][l])
            for (int k = 0; k < 3; k++)
              g = g + times(M[l][k], s[j][l] * s[j][k]);
        p[i][j] = half(g);
        if (p[i][j].lo() <= 0)
          neg = true;
      }
  if (neg) {
    int id[4];
    return signedcase(p, dt, 0, id) ? 3 : 0;
  }
  if (single(p, dt))
    return 4;
  if (*max_element(b.w, b.w + 5) > Q / 16 || dt.b < Q * 18 / 100)
    return 0;
  Z v = root(dt.b);
  F A = (F{R} * ratio(F{2 * v} + ratio(dt, F{mul(v, v)}), F{3 * Q})).high();
  return stars(M, dt, p, A, b);
}
void visit(Box b, int d, vector<Box> *tasks = nullptr) {
  if (tasks && d == cut) {
    tasks->push_back(b);
    return;
  }
  rec.depth = max(rec.depth, d);
  int kind = test(b);
  rec.n[kind]++;
  if (kind)
    return;
  if (d >= 95) {
    for (int i = 0; i < 5; i++)
      fprintf(stderr, " %.10f", double(b.c[i]) / Q);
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
void run(Z target) {
  R = target;
  R3 = mul(mul(R, R) + 1, R) + 1;

  Box b = {{Q / 2, Q / 2, Q, Q, 0}, {Q / 2, Q / 2, Q, Q, 2 * Q}};
  vector<Box> tasks;
  rec = Stats{};
  visit(b, 0, &tasks);
  auto head = rec;
  // Put the boxes nearest the identity first for load balancing.
  auto radius = [](const Box &v) {
    Z d = abs(v.c[0] - Q);
    for (int i = 1; i < 5; i++)
      d += abs(v.c[i]);
    return d;
  };
  stable_sort(tasks.begin(), tasks.end(),
              [&](const Box &x, const Box &y) { return radius(x) < radius(y); });
  long long done = 0;
  Stats all = head;
  fprintf(stderr, "queue %zu\n", tasks.size());
#pragma omp parallel
  {
    rec = Stats{};
#pragma omp for schedule(dynamic, 1)
    for (size_t i = 0; i < tasks.size(); i++) {
      visit(tasks[i], cut);
      long long k;
#pragma omp atomic capture
      k = ++done;
      if (k % 500 == 0)
        fprintf(stderr, "%lld / %zu\n", k, tasks.size());
    }
#pragma omp critical
    {
      all.depth = max(all.depth, rec.depth);
      for (int i = 0; i < 10; i++)
        all.n[i] += rec.n[i];
    }
  }
  assert(done == (long long)tasks.size());
  const char *names[] = {
      "Bisections",    "Order or diagonal",   "Minor or determinant",  "Possible reassignment",
      "One partition", "Single affine bound", "Weighted inequalities", "Tilted planes","Signed projections","Split scale"};
  printf("Target R = %s, %lld / 2^%d\n", R == R0 ? "9/2" : "103/20 (rounded up)",
         (long long)R, K);
  long long n = 0;
  for (int i = 0; i <= 9; i++) {
    printf("%-23s %12lld\n", names[i], all.n[i]);
    n += all.n[i];
  }
  assert(n == 2 * all.n[0] + 1);
  printf("Nodes                   %12lld\nLeaves                  %12lld\nMaximum depth        "
         "   %12d\nSubtrees                %12lld\nPASS\n",
         n, n - all.n[0], all.depth, done);
}

int main() {
  init();
  run(R0);
  run(Rtarget);
  return 0;
}
