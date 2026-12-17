// Exact 64/128-bit outward-rounded integer verifier for Isotropic Neighborhoods N(B)
// implementing Division-Free Cofactor John-Contact Section Floors, upper section-sum
// propagation, and sqrt(t)-graded relative scale sub-intervals.
// Usage: ./tiers_john <B * 2^20> <target_hundredths> <M_seg> [cap_num cap_den]
// Compile with assertions enabled and -fsanitize=signed-integer-overflow,undefined -fno-sanitize-recover=all.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <omp.h>

using namespace std;
using I = int64_t;
using W = __int128_t;
constexpr I Q = 1 << 20, QQ = Q * Q;
using V = array<I, 4>;
using U = array<I, 5>;
constexpr int edges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
constexpr int signv[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
constexpr int other4[4][3] = {{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}};

I R_target;
constexpr I R0_base = 9 * Q / 2;
I B_rad;

I cubert_dn(W x) {
  assert(x >= 0);
  if (x == 0) return 0;
  I r = (I)cbrtl((long double)x);
  assert(0 <= r && r < 16 * Q);
  while (W(r) * r * r > x) --r;
  while (W(r + 1) * (r + 1) * (r + 1) <= x) ++r;
  return r;
}
I sqrtn_dn(W x) {
  assert(x >= 0);
  if (x == 0) return 0;
  I r = (I)sqrtl((long double)x);
  assert(0 <= r && r < 64 * QQ);
  while (W(r) * r > x) --r;
  while (W(r + 1) * (r + 1) <= x) ++r;
  return r;
}
I sqrtn_up(W x) {
  I r = sqrtn_dn(x);
  return (W(r) * r < x) ? (r + 1) : r;
}
I ceil_div(W x, W y) {
  assert(y > 0);
  return x > 0 ? I((x + y - 1) / y) : I(x / y);
}

struct A {
  I c = 0;
  U g = {};
  I w() const { I r = 0; for (I a : g) r += abs(a); return r; }
  I lo() const { return c - w(); }
  I hi() const { return c + w(); }
  A& operator+=(const A& a) { c += a.c; for (int k = 0; k < 5; k++) g[k] += a.g[k]; return *this; }
};
struct Box { U c, w; };
struct Section { V lo, hi; };
struct Rate { V l{}; I b = 0; V bi{}; };

I endpoints(I p, I q, I s, I t, I l, I m) {
  assert(p > 0 && q > 0 && l > 0 && m > 0 && l <= q && m <= p);
  I z = p * q + ceil_div(W(l) * p * s, q) + ceil_div(W(m) * q * t, p);
  if (l * p + m * q <= p * q) return z;
  I h = l * p + m * q + (p - m) * s + (q - l) * t;
  I r = max(z, h);
  for (int b = 0; b < 2; b++) {
    if (s >= 0 && t < p && W(m) * s > W(q - l) * (p - t) && W(m) * (p - t) * q * q > W(q - l) * p * p * s)
      r = max(r, p * q + m * q + p * s - 2 * sqrtn_dn(W(q - l) * s * m * (p - t)));
    swap(p, q); swap(l, m); swap(s, t);
  }
  return r;
}

A secant(A p, A q, I s, I t, I l, I m) {
  I wp = p.w(), wq = q.w();
  I a = endpoints(p.lo(), q.lo(), s, t, l, m);
  I b = endpoints(p.hi(), q.lo(), s, t, l, m);
  I c = endpoints(p.lo(), q.hi(), s, t, l, m);
  I d = endpoints(p.hi(), q.hi(), s, t, l, m);
  I x = b + d - a - c, y = c + d - a - b;
  A out;
  out.c = ceil_div(a + b + c + d + abs(a + d - b - c), 4) + 10;
  for (int k = 0; k < 5; k++)
    out.g[k] = (wp ? I(W(x) * p.g[k] / (4 * wp)) : 0) + (wq ? I(W(y) * q.g[k] / (4 * wq)) : 0);
  if (s < 0) out.c += ceil_div(W(-s) * l * p.hi() * wq * wq, W(q.lo()) * q.lo() * q.hi());
  if (t < 0) out.c += ceil_div(W(-t) * m * q.hi() * wp * wp, W(p.lo()) * p.lo() * p.hi());
  return out;
}

struct Iv { I lo, hi; };
Iv iv_add(Iv a, Iv b) { return {a.lo + b.lo, a.hi + b.hi}; }
Iv iv_sub(Iv a, Iv b) { return {a.lo - b.hi, a.hi - b.lo}; }
Iv iv_mul(Iv a, Iv b) {
  W p1 = W(a.lo) * b.lo, p2 = W(a.lo) * b.hi, p3 = W(a.hi) * b.lo, p4 = W(a.hi) * b.hi;
  W mn = min({p1, p2, p3, p4}), mx = max({p1, p2, p3, p4});
  I lo = (mn >= 0) ? I(mn / Q) : -I((-mn + Q - 1) / Q);
  I hi = (mx >= 0) ? I((mx + Q - 1) / Q) : -I((-mx) / Q);
  return {lo, hi};
}

struct Hybrid {
  A p[4][4];
  I amin, amax;
  V lm, hm, B_john;
  Box bx;
  I t_lo_cur, t_hi_cur;

  bool init(Box box, I t_lo, I t_hi) {
    bx = box;
    t_lo_cur = t_lo; t_hi_cur = t_hi;
    for (int i = 0; i < 5; i++)
      if (box.w[i] < 0 || abs(box.c[i]) + box.w[i] > 2 * Q) return false;
    for (int i = 0; i < 4; i++) {
      hm[i] = 0;
      for (int j = 0; j < 4; j++) if (i != j) {
        I co[5] = {0, 0, 0, 0, 0}, cn = 0;
        for (int u = 0; u < 3; u++) if (signv[i][u] != signv[j][u]) {
          if (u == 2) cn += 3;
          co[0] += (u == 2 ? -2 : 1);
          co[1] += (u == 0 ? -1 : (u == 1 ? 1 : 0));
          for (int v = 0; v < 3; v++) if (v != u) co[5 - u - v] += signv[j][u] * signv[j][v];
        }
        A& f = p[i][j]; f.c = cn * Q;
        for (int k = 0; k < 5; k++) {
          f.c += box.c[k] * co[k];
          if ((box.w[k] * co[k]) % 2) return false;
          f.g[k] = box.w[k] * co[k] / 2;
        }
        if (f.c % 2) return false;
        f.c /= 2;
        if (f.lo() < Q / 3 || f.hi() > 2 * Q) return false;
      }
    }
    for (int i = 0; i < 4; i++) {
      lm[i] = 3 * Q;
      for (int j = 0; j < 4; j++) if (j != i) {
        lm[i] = min(lm[i], p[j][i].lo());
        hm[i] = max(hm[i], p[j][i].lo());
      }
    }

    Iv u_iv = {box.c[0] - box.w[0], box.c[0] + box.w[0]};
    Iv v_iv = {box.c[1] - box.w[1], box.c[1] + box.w[1]};
    Iv Miv[3][3];
    Miv[0][0] = iv_sub(u_iv, v_iv);
    Miv[1][1] = iv_add(u_iv, v_iv);
    Miv[2][2] = {3 * Q - 2 * u_iv.hi, 3 * Q - 2 * u_iv.lo};
    Miv[1][2] = Miv[2][1] = {box.c[2] - box.w[2], box.c[2] + box.w[2]};
    Miv[0][2] = Miv[2][0] = {box.c[3] - box.w[3], box.c[3] + box.w[3]};
    Miv[0][1] = Miv[1][0] = {box.c[4] - box.w[4], box.c[4] + box.w[4]};

    U d = box.c; d[0] -= Q;
    I normHi = 0, normLo = 0;
    for (int k = 0; k < 5; k++) {
      I a = abs(d[k]) + box.w[k], b = max(I(0), abs(d[k]) - box.w[k]);
      normHi += a * a * (k ? 1 : 3);
      normLo += b * b * (k ? 1 : 3);
    }
    I norm = sqrtn_dn(2 * normHi) + 1;
    if (norm > Q * 4 / 5) return false;
    W detlo_w = W(QQ) * Q - W(Q + (2 * norm + 2) / 3) * normHi;
    W dethi_w = min(W(QQ) * Q, W(QQ) * Q - W(Q - (2 * norm + 2) / 3) * normLo);
    if (detlo_w <= 0) return false;
    if (I(detlo_w / QQ) <= Q / 4) return false;

    I s_lo = cubert_dn(detlo_w);
    I s_hi = min(Q, cubert_dn(dethi_w) + 1);
    I a1 = I((W(s_lo) * R0_base) / R_target);
    I a2 = I((W(s_lo) * Q) / (Q + t_hi));
    amin = max(a1, a2);
    amax = min(Q, ceil_div(W(s_hi) * Q, Q + t_lo));
    if (amin > amax) return true;

    // Division-free cofactor John-contact section floor B_j^John(M, t_hi):
    Iv cof[3][3];
    for (int r = 0; r < 3; r++)
      for (int c = r; c < 3; c++) {
        int r1 = (r + 1) % 3, r2 = (r + 2) % 3, c1 = (c + 1) % 3, c2 = (c + 2) % 3;
        cof[r][c] = cof[c][r] = iv_sub(iv_mul(Miv[r1][c1], Miv[r2][c2]), iv_mul(Miv[r1][c2], Miv[r2][c1]));
      }
    I det_hi_q = I((dethi_w + QQ - 1) / QQ);
    I t2_up = ceil_div(W(t_hi) * t_hi, Q);
    I t3_up = ceil_div(W(t2_up) * t_hi, Q);
    I tpoly_up = 3 * t_hi + 3 * t2_up + t3_up;
    I det_tpoly_up = ceil_div(W(det_hi_q) * tpoly_up, Q);

    for (int j = 0; j < 4; j++) {
      I sum_cof_lo = 0;
      for (int a = 0; a < 3; a++)
        for (int c = 0; c < 3; c++) {
          int sg = signv[j][a] * signv[j][c];
          sum_cof_lo += (sg > 0) ? cof[a][c].lo : -cof[a][c].hi;
        }
      I bar_tb_lo = sum_cof_lo / 3;
      if (bar_tb_lo <= Q / 16) { B_john[j] = 3 * Q; continue; }

      I max_diff_hi = 0;
      for (int ik = 0; ik < 3; ik++) {
        int k = other4[j][ik];
        for (int im = 0; im < 3; im++) if (im != ik) {
          int m = other4[j][im];
          I diff0_4_hi = 0;
          for (int a = 0; a < 3; a++)
            for (int c = 0; c < 3; c++) {
              int coeff = (signv[m][a] - signv[k][a]) * (-signv[j][c]);
              if (coeff > 0) diff0_4_hi += coeff * cof[a][c].hi;
              else if (coeff < 0) diff0_4_hi += coeff * cof[a][c].lo;
            }
          I d0_hi = ceil_div(diff0_4_hi, 4);
          I g_vec[3];
          for (int a = 0; a < 3; a++) {
            int r1 = (a + 1) % 3, r2 = (a + 2) % 3;
            g_vec[a] = ((signv[m][r1] - signv[k][r1]) * signv[j][r2] - (signv[m][r2] - signv[k][r2]) * signv[j][r1]) * (Q / 4);
          }
          I gMg_hi = 0;
          for (int a = 0; a < 3; a++)
            for (int c = 0; c < 3; c++) {
              Iv prod = iv_mul({g_vec[a], g_vec[a]}, iv_mul({g_vec[c], g_vec[c]}, Miv[a][c]));
              gMg_hi += prod.hi;
            }
          gMg_hi = max(I(0), gMg_hi);
          I rad = (det_tpoly_up == 0) ? 0 : sqrtn_up(W(det_tpoly_up) * gMg_hi);
          max_diff_hi = max(max_diff_hi, max(I(0), d0_hi + rad));
        }
      }
      I theta_max = ceil_div(W(max_diff_hi) * Q, bar_tb_lo);
      I slack_y = max(I(0), 3 * amax - hm[j]);
      B_john[j] = min(3 * Q, ceil_div(W(theta_max) * slack_y, Q));
    }
    return true;
  }

  bool check(const Section& h, const Rate& w) const {
    if (amin > amax) return true;
    A e[6][4];
    I A0 = 0, B0 = 9 * QQ - 3 * Q * w.b;
    I elt[4][2];
    for (int i = 0; i < 4; i++) {
      I l = w.l[i], b = w.bi[i];
      if (!(0 < l && l <= lm[i] && 0 < b && b <= w.b && w.b <= 6 * Q)) return false;
      A0 += 3 * cubert_dn(W(l) * l * b);
      B0 += (w.b - b) * hm[i];
      elt[i][0] = (l + b) * h.lo[i];
      elt[i][1] = (l + b) * h.hi[i];
    }
    A0 -= 3 * w.b;
    I total = B0 + min(amin * A0 - ceil_div(W(R_target) * amin * amin, Q),
                       amax * A0 - ceil_div(W(R_target) * amax * amax, Q));
    for (int r = 0; r < 6; r++) {
      auto [i, j] = edges[r];
      for (int b = 0; b < 4; b++)
        e[r][b] = secant(p[i][j], p[j][i], b & 1 ? h.hi[i] : h.lo[i], b & 2 ? h.hi[j] : h.lo[j], w.l[i], w.l[j]);
    }
    for (int mask = 0; mask < 16; mask++) {
      A E;
      for (int i = 0; i < 4; i++) E.c -= elt[i][mask >> i & 1];
      for (int r = 0; r < 6; r++) {
        auto [i, j] = edges[r];
        E += e[r][(mask >> i & 1) + 2 * (mask >> j & 1)];
      }
      if (E.hi() > total) return false;
    }
    return true;
  }

  Rate rates(const Section& h, I l, I m = 0, int k = -1) const {
    Rate w;
    double L = 0, D = 3 + 3 * double(amax) / Q;
    for (int i = 0; i < 4; i++) {
      w.l[i] = max(I(1), min(lm[i], Q * (i == k ? m : l) / 1000));
      D -= double(h.lo[i] + h.hi[i]) / (2 * Q);
      L += pow(double(w.l[i]) / Q, 2. / 3);
    }
    double b = pow(L / max(D, .15), 1.5) * amax;
    w.b = clamp((I)b, Q / 25, 6 * Q);
    for (int i = 0; i < 4; i++) w.bi[i] = w.b;
    return w;
  }

  Rate optimize(Section h) const {
    double L[4], pr[4][4], s[4], u[4], alpha = double(amax) / Q;
    for (int i = 0; i < 4; i++) {
      s[i] = double(h.hi[i] + h.lo[i]) / (2 * Q);
      u[i] = double(lm[i]) / Q;
      L[i] = min(.60, u[i]);
      for (int j = 0; j < 4; j++) pr[i][j] = double(p[i][j].c) / Q;
    }
    auto score = [&](Rate *out = nullptr) {
      double D = 3 + 3 * alpha, sum = 0, ans = 0;
      for (int i = 0; i < 4; i++) { D -= s[i]; sum += cbrt(L[i] * L[i]); ans += L[i] * s[i]; }
      double b = clamp(alpha * pow(sum / max(.1, D), 1.5), .015, 5.8);
      if (out) out->b = llround(b * Q);
      ans -= b * D;
      for (int i = 0; i < 4; i++) {
        double bi = b, a = double(hm[i]) / Q;
        if (a - s[i] > .04) bi = min(b, L[i] * pow(alpha / (a - s[i]), 1.5));
        bi = max(0.005, bi);
        ans += 3 * alpha * cbrt(L[i] * L[i] * bi) + (b - bi) * (a - s[i]);
        if (out) {
          out->l[i] = clamp((I)llround(L[i] * Q), I(1), lm[i]);
          out->bi[i] = clamp((I)llround(bi * Q), I(1), out->b);
        }
      }
      for (auto [i, j] : edges) {
        double P = pr[i][j], Qj = pr[j][i], a = s[i], d = s[j], l = L[i], m = L[j];
        double E = P * Qj + l * P * a / Qj + m * Qj * d / P;
        if (l * P + m * Qj > P * Qj) {
          E = max(E, l * P + m * Qj + (P - m) * a + (Qj - l) * d);
          for (int z = 0; z < 2; z++) {
            if (a >= 0 && d < P && m * a > (Qj - l) * (P - d) && m * (P - d) * Qj * Qj > (Qj - l) * P * P * a)
              E = max(E, P * Qj + m * Qj + P * a - 2 * sqrt((Qj - l) * a * m * (P - d)));
            swap(a, d); swap(l, m); swap(P, Qj);
          }
        }
        ans -= E;
      }
      return ans;
    };
    double best = score();
    for (double step : {.3, .15, .075, .05, .025, .0125}) {
      for (int k = 0; k < 6; k++) {
        int win = -1; double val = 0;
        for (int i = 0; i < 4; i++) {
          double old = L[i];
          for (int sign : {-1, 1}) {
            L[i] = clamp(old + sign * step, .005, u[i]);
            double z = score();
            if (z > best + 1e-8) best = z, win = i, val = L[i];
          }
          L[i] = old;
        }
        if (win < 0) break;
        L[win] = val;
      }
    }
    Rate out; score(&out); return out;
  }

  Section tightened_bounds(Section h) const {
    for (int pass = 0; pass < 2; pass++) {
      for (int i = 0; i < 4; i++) {
        h.lo[i] = max({h.lo[i], hm[i] - 3 * amax, -B_john[i]});
        I H_max = 3 * Q + 3 * amax;
        for (int j = 0; j < 4; j++) if (j != i) H_max -= hm[j];
        I sum_other_lo = 0;
        for (int j = 0; j < 4; j++) if (j != i) sum_other_lo += h.lo[j];
        h.hi[i] = min({h.hi[i], H_max, 3 * Q + 3 * amax - sum_other_lo});
      }
      for (int i = 1; i < 4; i++) h.lo[i] = max(h.lo[i], h.lo[i - 1]);
      for (int i = 2; i >= 0; i--) h.hi[i] = min(h.hi[i], h.hi[i + 1]);
    }
    return h;
  }

  bool go(Section h, int dep, long long &loc_nodes, long long &loc_shapes, int &loc_dep) const {
    loc_nodes++;
    loc_dep = max(loc_dep, dep);
    if (amin > amax) return true;
    h = tightened_bounds(h);
    for (int i = 0; i < 4; i++) if (h.lo[i] > h.hi[i]) return true;

    int k = 0, j = 0, u = 0;
    for (int i = 1; i < 4; i++) {
      if (h.hi[i] + h.lo[i] > h.hi[k] + h.lo[k]) k = i;
      if (h.hi[i] - h.lo[i] > h.hi[j] - h.lo[j]) j = i;
      if (h.hi[i] + h.lo[i] < h.hi[u] + h.lo[u]) u = i;
    }
    if (h.lo[u] < Q / 10 && check(h, rates(h, 180, 820, u))) return true;
    for (I l : {500, 650, 1000}) if (check(h, rates(h, l))) return true;
    if (h.hi[k] + h.lo[k] >= Q) {
      for (auto [l, m] : vector<pair<I, I>>{{550, 350}, {750, 400}, {900, 350}})
        if (check(h, rates(h, l, m, k))) return true;
    }
    I width = h.hi[j] - h.lo[j];
    if (width <= Q / 2 && check(h, optimize(h))) return true;

    int axis = max_element(bx.w.begin(), bx.w.end()) - bx.w.begin();
    if (bx.w[axis] >= Q / 1024 && width < 4 * bx.w[axis]) {
      loc_shapes++;
      for (int sign : {-1, 1}) {
        Box y = bx;
        assert(y.w[axis] % 2 == 0);
        y.w[axis] /= 2; y.c[axis] += sign * y.w[axis];
        if (max(I(0), abs(y.c[0] - Q) - y.w[0]) + max(I(0), abs(y.c[1]) - y.w[1]) > 2 * B_rad) continue;
        Hybrid next;
        if (!next.init(y, t_lo_cur, t_hi_cur)) return false;
        if (!next.go(h, dep + 1, loc_nodes, loc_shapes, loc_dep)) return false;
      }
      return true;
    }
    if (width < Q / 1024) return false;
    Section a = h, b = h;
    a.hi[j] = b.lo[j] = (h.hi[j] + h.lo[j]) / 2;
    return go(a, dep + 1, loc_nodes, loc_shapes, loc_dep) && go(b, dep + 1, loc_nodes, loc_shapes, loc_dep);
  }
};

int main(int argc, char **argv) {
  assert(argc == 4 || argc == 6);
  B_rad = atoll(argv[1]);
  I T_hund = atoll(argv[2]);
  int M_seg = atoi(argv[3]);
  I cap_num = (argc == 6) ? atoll(argv[4]) : 1;
  I cap_den = (argc == 6) ? atoll(argv[5]) : 1;
  assert(0 <= B_rad && B_rad <= Q / 8 && 500 <= T_hund && T_hund <= 550);
  assert(1 <= M_seg && M_seg <= 32 && 0 < cap_num && cap_num <= cap_den && cap_den <= 10000);

  R_target = (T_hund * Q + 99) / 100;
  I t_start = I((W(cap_den - cap_num) * Q) / cap_num);
  I b_max = ceil_div(W(R_target - R0_base) * Q, R0_base);
  assert(t_start < b_max);
  I span = b_max - t_start;

  long long tot_nodes = 0, tot_shapes = 0;
  int max_depth = 0;
  bool all_pass = true;

  #pragma omp parallel for schedule(dynamic, 1) reduction(+:tot_nodes,tot_shapes) reduction(max:max_depth)
  for (int k = 1; k <= M_seg; k++) {
    I t0 = t_start + ((k == 1) ? 0 : I((W(span) * (k - 1) * (k - 1)) / (M_seg * M_seg)));
    I t1 = (k == M_seg) ? b_max : (t_start + I((W(span) * k * k) / (M_seg * M_seg)));
    Box root_bx = {{Q, 0, 0, 0, 0}, {B_rad, 2 * B_rad, B_rad, B_rad, B_rad}};
    Hybrid s;
    long long ln = 0, ls = 0;
    int ld = 0;
    bool ok = s.init(root_bx, t0, t1);
    if (ok) {
      Section h{};
      for (int i = 0; i < 4; i++) { h.lo[i] = max(s.hm[i] - 3 * s.amax, -s.B_john[i]); h.hi[i] = 3 * Q; }
      ok = s.go(h, 0, ln, ls, ld);
    }
    if (!ok) {
      #pragma omp critical
      all_pass = false;
    }
    tot_nodes += ln;
    tot_shapes += ls;
    max_depth = max(max_depth, ld);
  }

  if (!all_pass) {
    printf("FAIL target %lld/%lld B=%lld cap=%lld/%lld\n",
           (long long)R_target, (long long)Q, (long long)B_rad, (long long)cap_num, (long long)cap_den);
    return 1;
  }
  printf("PASS target %lld/%lld B=%lld cap=%lld/%lld M_seg=%d nodes=%lld shapes=%lld depth=%d\n",
         (long long)R_target, (long long)Q, (long long)B_rad, (long long)cap_num, (long long)cap_den,
         M_seg, tot_nodes, tot_shapes, max_depth);
  return 0;
}
