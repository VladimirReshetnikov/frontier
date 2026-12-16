// Bounding the enclosing tetrahedron ratio by symmetric matrix optimization.
// Integer certificate checker with a floating-point search for multipliers.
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
// A Z represents the rational Z / 2^32. Products are widened before
// rescaling. Build with the overflow checks in run.sh and with assertions.
using Z = int64_t;
using W = __int128_t;
constexpr int K = 32;
constexpr Z Q = Z(1) << K;
constexpr Z R = (564 * Q + 124) / 125;
constexpr Z cap = 10000 * Q;
static_assert((W(-3) >> 1) == -2);
inline Z narrow(W x) {
  assert(x > -W(1LL << 61) && x < W(1LL << 61));
  return Z(x);
}
inline Z mul(Z a, Z b) {
  return narrow((W(a) * b) >> K);
}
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
  Z rad() const {
    return abs(g[0]) + abs(g[1]) + abs(g[2]) + abs(g[3]) + abs(g[4]) + r;
  }
  Z lo() const {
    return b - rad();
  }
  Z hi() const {
    return b + rad();
  }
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
constexpr int cut = 33;
static bool save_samples = false;
static vector<string> records;
// Optionally save a deterministic selection of weighted leaves for the
// Python replay. Each key is made from the five dyadic center coordinates.
void record(const Box &b, int mask, int n, int label[], Z w[]) {
  uint64_t key = 0;
  for (Z v : b.c) {
    key += uint64_t(v) + 0x9e3779b97f4a7c15ULL;
    key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
    key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
    key ^= key >> 31;
  }
  if (key % 75001 != 0)
    return;
  Z weights[8] = {};
  for (int i = 0; i < n; i++)
    weights[label[i]] = w[i];
  ostringstream line;
  for (auto t : b.c)
    line << t << ' ';
  for (auto t : b.w)
    line << t << ' ';
  line << mask;
  for (auto t : weights)
    line << ' ' << t;
#pragma omp critical
  {
    records.push_back(line.str());
  }
}
static thread_local Stats rec;
const Z R3 = mul(mul(R, R) + 1, R) + 1;
// Each iteration tries a *single* integer vector at all 192 tests.
// Failed tests add constraints to a floating point proposal problem.
bool lp(int n, Z score[10][6][32], const Box &box, int label[], int mask) {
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
    assert(n <= 8 && count + 6 <= LPN);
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
      if (save_samples)
        record(box, mask, n, label, weight);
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
// Return 5 for a single bound, 6 for an integer combination, 0 to split.
// The even labels denote direct tests, the odd ones denote groupings.
int stars(const Matrix &p, const F &A, const Box &box) {
  int label[10] = {}, mask = 0;
  F mass = A - F{3 * Q};
  if (mass.hi() <= 0)
    return 5;
  Z score[10][6][32];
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
      label[n] = 2 * m;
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
    label[n] = 2 * m + 1;
    for (int e = 0; e < 6; e++)
      for (int v = 0; v < 32; v++)
        score[n][e][v] = base.vertex(v);
    if (min({N[0].lo(), N[1].lo(), N[2].lo()}) > Q / 10) {
      mask |= 1 << m;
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
  return lp(n, score, box, label, mask) ? 6 : 0;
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
  F a = t[0] - t[1], h = t[0] + t[1], c = F{3 * Q} - times(t[0], 2), x = t[2], y = t[3],
    z = t[4];
  if (a.hi() <= 0 || a.lo() > h.hi() || h.lo() > c.hi() || c.hi() <= 0)
    return 1;
  if ((a * h - z * z).hi() <= 0 || (h * c - x * x).hi() <= 0 || (a * c - y * y).hi() <= 0)
    return 2;
  F dt = a * h * c + times(x * y * z, 2) - a * x * x - h * y * y - c * z * z;
  if (dt.hi() < Q * 29 / 100)
    return 2;
  if (*max_element(b.w, b.w + 5) > Q / 4)
    return 0;
  F M[3][3] = {{a, z, y}, {z, h, x}, {y, x, c}};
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
  if (*max_element(b.w, b.w + 5) > Q / 16 || dt.b < Q / 5)
    return 0;
  Z v = root(dt.b);
  F A = (F{R} * ratio(F{2 * v} + ratio(dt, F{mul(v, v)}), F{3 * Q})).high();
  return stars(p, A, b);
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
int main(int argc, char **argv) {
  assert(argc <= 2);
  save_samples = argc == 2;
  init();
  Box b = {{Q / 2, Q / 2, Q, Q, 0}, {Q / 2, Q / 2, Q, Q, 2 * Q}};
  vector<Box> tasks;
  visit(b, 0, &tasks);
  long long done = 0;
  Stats all;
  fprintf(stderr, "queue %zu\n", tasks.size());
#pragma omp parallel
  {
#pragma omp for schedule(dynamic, 1)
    for (size_t i = 0; i < tasks.size(); i++) {
      visit(tasks[i], cut);
      long long k;
#pragma omp atomic capture
      k = ++done;
      if (k % 50000 == 0)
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
  if (save_samples) {
    sort(records.begin(), records.end());
    ofstream output(argv[1]);
    assert(output);
    for (const auto &s : records)
      output << s << '\n';
    output.close();
    assert(output);
    printf("Replay records          %12zu\n", records.size());
  }
  const char *names[] = {
      "Bisections",    "Order or diagonal",   "Minor or determinant", "Possible reassignment",
      "One partition", "Single affine bound", "Weighted inequalities"};
  printf("Target R = 564/125\n");
  long long n = 0;
  for (int i = 0; i <= 6; i++) {
    printf("%-23s %12lld\n", names[i], all.n[i]);
    n += all.n[i];
  }
  assert(n == 2 * all.n[0] + 1);
  printf("Nodes                   %12lld\nLeaves                  %12lld\nMaximum depth        "
         "   %12d\nSubtrees                %12lld\nPASS\n",
         n, n - all.n[0], all.depth, done);
}
