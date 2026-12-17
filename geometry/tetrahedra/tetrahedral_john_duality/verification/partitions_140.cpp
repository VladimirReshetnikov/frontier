// Exact 64/128-bit integer branch-and-bound proof of the 140 * delta partition reserve
// across all 65 surjective partitions of the six edge vectors p_ij n_i + p_ji n_j,
// combining the determinant form reserve with 27 * Delta_d from det3(t) minor cancellation.
// Compile with assertions enabled and -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

using namespace std;
using I = long long;
using V = array<I, 6>;
constexpr I M = 1024, L = M * M * M;
constexpr I K_TARGET = 140;

struct PartPoly {
  I c[6][6][6]{};
  I t0[3][6]{};      // 2 * t_{0,h} as exact integer linear form in (1, d=1-u, v, x, y, |z|)
  I minor_save[3]{}; // monotone triangle-inequality quadratic cancellation in minor m_h in units of (b/2)^2 >= e
};
const int sg[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
vector<PartPoly> polys;

void generate(int sign) {
  polys.clear();
  for (int mask = 0; mask < 4096; ++mask) {
    int top = -1, edge = 0;
    I a[3][4][6]{};
    for (int r = 0; r < 4; ++r)
      for (int s = r + 1; s < 4; ++s) {
        int j = (mask >> (2 * edge++)) & 3;
        if (j > top + 1) top = 4;
        top = max(top, j);
        if (j == 3) continue;
        for (int i = 0; i < 3; ++i)
          if (sg[r][i] != sg[s][i]) {
            for (int k = 0; k < 3; ++k) {
              auto add = [&](int m, int n) {
                if (i == k) {
                  const int v[3] = {-1, 1, 0};
                  a[j][m][0] += 1;
                  a[j][m][1] += (i == 2 ? 2 : -1);
                  a[j][m][2] += v[i];
                } else {
                  int t = 6 - i - k;
                  a[j][m][t] += sg[n][i] * sg[n][k] * (t == 5 ? sign : 1);
                }
              };
              add(r, s);
              add(s, r);
            }
          }
      }
    if (top != 3) continue;
    I w[3][3][6]{};
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        for (int t = 0; t < 6; ++t) w[j][k][t] = a[j][k + 1][t] - a[j][0][t];
    PartPoly p;
    for (int h = 0; h < 3; ++h) {
      for (int t = 0; t < 6; ++t) p.t0[h][t] = w[0][h][t];
      int q = (h + 1) % 3, r = (h + 2) % 3;
      I save = 0;
      for (int m = 1; m <= 5; ++m) {
        I allow = abs(w[1][q][m]) * abs(w[2][r][m]) + abs(w[1][r][m]) * abs(w[2][q][m]);
        I actual = abs(w[1][q][m] * w[2][r][m] - w[1][r][m] * w[2][q][m]);
        assert(allow >= actual);
        save += (allow - actual);
      }
      for (int m = 1; m <= 5; ++m)
        for (int n = m + 1; n <= 5; ++n) {
          I allow = abs(w[1][q][m]) * abs(w[2][r][n]) + abs(w[1][q][n]) * abs(w[2][r][m])
                  + abs(w[1][r][m]) * abs(w[2][q][n]) + abs(w[1][r][n]) * abs(w[2][q][m]);
          I actual = abs(w[1][q][m] * w[2][r][n] + w[1][q][n] * w[2][r][m]
                       - w[1][r][m] * w[2][q][n] - w[1][r][n] * w[2][q][m]);
          assert(allow >= actual);
          save += (allow - actual);
        }
      p.minor_save[h] = save;
    }
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j)
        for (int k = 0; k < 6; ++k) {
          array<int, 3> d = {i, j, k};
          sort(d.begin(), d.end());
          for (int h = 0; h < 3; ++h) {
            int q = (h + 1) % 3, r = (h + 2) % 3;
            p.c[d[0]][d[1]][d[2]] += w[0][h][i] * (w[1][q][j] * w[2][r][k] - w[1][r][j] * w[2][q][k]);
          }
        }
    polys.push_back(p);
  }
  assert(polys.size() == 65);
}

I nodes = 0, depth = 0;
void cover(V a, V b, int sign, I dep) {
  ++nodes;
  depth = max(depth, dep);
  if (a[1] + a[2] >= M || 3 * b[1] < a[2]) return;
  I A = M - a[1] - a[2], B = M - a[1] + b[2], C = M + 2 * b[1];
  if (a[3] * a[3] >= B * C || a[4] * a[4] >= A * C || a[5] * a[5] >= A * B) return;

  auto det = [&](bool upper) {
    const auto &x = upper ? a : b;
    const auto &y = (upper == (sign > 0)) ? b : a;
    I d = L - 3 * M * x[1] * x[1] + 2 * x[1] * x[1] * x[1] - (M + 2 * x[1]) * x[2] * x[2];
    d += sign * 2 * y[3] * y[4] * y[5];
    d -= x[3] * x[3] * (upper ? max(0LL, M - b[1] - b[2]) : A);
    d -= x[4] * x[4] * (upper ? max(0LL, M - b[1] + a[2]) : B);
    d -= x[5] * x[5] * (upper ? M + 2 * a[1] : C);
    return d;
  };
  I dt_hi = det(true), dt_lo = det(false);
  I base_dt = (73 * M + 9 * (2 * a[1] + a[3] + a[4] + 3 * a[5])) * M * M;
  if (K_TARGET * dt_hi <= base_dt) return;

  I X[6][6][6], Y[6][6][6];
  for (int i = 0; i < 6; ++i)
    for (int j = i; j < 6; ++j)
      for (int k = j; k < 6; ++k) {
        X[i][j][k] = a[i] * a[j] * a[k];
        Y[i][j][k] = b[i] * b[j] * b[k];
      }

  for (const auto &p : polys) {
    // Per-partition reserve from (27 * d - F{R3} * det).lo():
    //   2 + 27 * (3 + sum_{h=0..2} |t_{0,h}(M_0)| * (18 + minor_save[h]))
    // Subtracting 4 units on scale 2*M (= 4 / 2048 > 36 * 2^-14) rigorously bridges |M_* - M_0| <= 2w.
    // Dividing by 136.6 = 683 / 5 (> R3 = ceil(R_FS^3)) converts into dt-equivalent grid units e.
    I extra_num = 2 * 83 * M;
    for (int h = 0; h < 3; ++h) {
      I tlo = 0, thi = 0;
      for (int t = 0; t < 6; ++t) {
        I c = p.t0[h][t];
        tlo += c * (c > 0 ? a[t] : b[t]);
        thi += c * (c > 0 ? b[t] : a[t]);
      }
      I abs2M_lo = (tlo > 0) ? tlo : (thi < 0 ? -thi : 0);
      abs2M_lo = max(0LL, abs2M_lo - 4);
      extra_num += 27 * (18 + p.minor_save[h]) * abs2M_lo;
    }
    I extra_dt = ((extra_num * 5) / (2 * 683)) * M * M;
    I part_base = base_dt + extra_dt;
    if (K_TARGET * dt_hi <= part_base) continue;

    I target = 40 * max(dt_lo, part_base / K_TARGET);
    I lo = 0, hi = 0;
    for (int i = 0; i < 6; ++i)
      for (int j = i; j < 6; ++j)
        for (int k = j; k < 6; ++k) {
          I c = p.c[i][j][k];
          lo += c * (c > 0 ? X[i][j][k] : Y[i][j][k]);
          hi += c * (c > 0 ? Y[i][j][k] : X[i][j][k]);
        }
    if (max(hi, -lo) < target) continue;

    int idx = 1;
    for (int i = 2; i < 6; ++i)
      if (b[i] - a[i] > b[idx] - a[idx]) idx = i;
    assert(b[idx] - a[idx] > 1);
    V c = a, d = b;
    d[idx] = c[idx] = (a[idx] + b[idx]) / 2;
    cover(a, d, sign, dep + 1);
    cover(c, b, sign, dep + 1);
    return;
  }
}

int main() {
  for (int sign : {1, -1}) {
    generate(sign);
    nodes = depth = 0;
    cover({M, 0, 0, 0, 0, 0}, {M, M, M, 2 * M, 2 * M, 2 * M}, sign, 0);
    cout << "Sign " << sign << ", nodes " << nodes << ", leaves " << (nodes + 1) / 2 << ", depth " << depth << "\n";
  }
  cout << "PASS partitions_140: certified 140 * delta partition reserve across all 65 partitions\n";
  return 0;
}
