long long cnt_dt=0, cnt_cover=0, cnt_build=0, cnt_cdual=0, cnt_tay=0, cnt_pos=0, cnt_t15=0, cnt_t2=0;
// Outward-rounded adaptive projection test with John contact-plane star
// bounds, scale-interval covering, per-vertex rational Hermite minorants,
// threshold simplex-box decomposition, simultaneous active-multiplier scaling,
// and exact 128-bit integer hyperplane-convexity + knapsack-dual certificates.

constexpr int CS = 14;
constexpr Z CW = Z(1) << CS;

inline W div_q_up(W x) { return x >= 0 ? (x + Q - 1) / Q : -((-x) / Q); }
inline W abs128(W x) { return x < 0 ? -x : x; }

F shrink(F x, int d) {
  assert(x.r == 0);
  x.b = (x.b >> d) - 5;
  for (auto &g : x.g)
    g >>= d;
  return x;
}

struct Form { F a[7][7]{}; Z lo[7][7]{}; };
void init_form_lo(Form &H) {
  for(int e=0;e<7;e++) for(int f=0;f<=e;f++) H.lo[e][f]=H.lo[f][e]=H.a[e][f].lo();
}
bool positive_rec(Form &H, int d, int max_d) {
  int neg_mask[7]{};
  for(int e=0;e<7;e++){
    if(H.lo[e][e]<=0)return false;
    for(int f=0;f<e;f++) if(H.lo[e][f]<=0){ neg_mask[e]|=(1<<f); neg_mask[f]|=(1<<e); }
  }
  int act = 0x7f;
  while(true){
    int drop = 0;
    for(int e=0;e<7;e++) if((act&(1<<e)) && !(neg_mask[e]&act)) drop|=(1<<e);
    if(!drop) break;
    act &= ~drop;
  }
  if(!act) return true;
  int cnt = __builtin_popcount(act);
  if(cnt == 2){
    int u = __builtin_ctz(act), v = __builtin_ctz(act ^ (1<<u));
    W neg = -W(H.lo[u][v]);
    if(neg * neg < W(H.lo[u][u]) * H.lo[v][v]) return true;
  }
  if(cnt == 3){
    // Exact 128-bit 3x3 Hadamard-Simpson copositivity check when all off-diagonals are nonpositive.
    int u0 = __builtin_ctz(act), rem1 = act ^ (1<<u0);
    int u1 = __builtin_ctz(rem1), u2 = __builtin_ctz(rem1 ^ (1<<u1));
    W a00=H.lo[u0][u0], a11=H.lo[u1][u1], a22=H.lo[u2][u2];
    W a01=H.lo[u0][u1], a02=H.lo[u0][u2], a12=H.lo[u1][u2];
    bool pairs_ok = (a01>0 || (-a01)*(-a01) < a00*a11) &&
                    (a02>0 || (-a02)*(-a02) < a00*a22) &&
                    (a12>0 || (-a12)*(-a12) < a11*a22);
    if(pairs_ok){
      if(a01<=0 && a02<=0 && a12<=0){
        W det3 = a00*(a11*a22 - a12*a12) - a01*(a01*a22 - a12*a02) + a02*(a01*a12 - a11*a02);
        if(det3 > 0) return true;
        
      }
    }
  }
  Z bad=1; int i=-1,j=-1;
  for(int e=0;e<7;e++) if(act&(1<<e))
    for(int f=0;f<e;f++) if((act&(1<<f)) && H.lo[e][f]<bad) bad=H.lo[e][f],i=e,j=f;
  if(i<0)return true;
  if(d>=max_d)return false;
  F mid=shrink(H.a[i][i]+times(H.a[i][j],2)+H.a[j][j],2);
  Z mid_lo=mid.lo();
  if(mid_lo<=0)return false;
  F avg[7]; Z avg_lo[7];
  for(int e=0;e<7;e++) if(e!=i && e!=j) {
    avg[e]=shrink(H.a[i][e]+H.a[j][e],1);
    avg_lo[e]=avg[e].lo();
  }
  F half_ij = shrink(H.a[i][i]+H.a[i][j],1);
  // Child 1: replace i with midpoint
  F save_a[7]; Z save_lo[7];
  for(int e=0;e<7;e++){ save_a[e]=H.a[i][e]; save_lo[e]=H.lo[i][e]; }
  for(int e=0;e<7;e++) if(e!=i && e!=j) { H.a[i][e]=H.a[e][i]=avg[e]; H.lo[i][e]=H.lo[e][i]=avg_lo[e]; }
  H.a[i][j]=H.a[j][i]=shrink(save_a[j]+H.a[j][j],1); H.lo[i][j]=H.lo[j][i]=H.a[i][j].lo();
  H.a[i][i]=mid; H.lo[i][i]=mid_lo;
  bool ok1 = positive_rec(H, d+1, max_d);
  for(int e=0;e<7;e++){ H.a[i][e]=H.a[e][i]=save_a[e]; H.lo[i][e]=H.lo[e][i]=save_lo[e]; }
  if(!ok1) return false;
  // Child 2: replace j with midpoint
  for(int e=0;e<7;e++){ save_a[e]=H.a[j][e]; save_lo[e]=H.lo[j][e]; }
  for(int e=0;e<7;e++) if(e!=i && e!=j) { H.a[j][e]=H.a[e][j]=avg[e]; H.lo[j][e]=H.lo[e][j]=avg_lo[e]; }
  H.a[j][i]=H.a[i][j]=half_ij; H.lo[j][i]=H.lo[i][j]=half_ij.lo();
  H.a[j][j]=mid; H.lo[j][j]=mid_lo;
  bool ok2 = positive_rec(H, d+1, max_d);
  for(int e=0;e<7;e++){ H.a[j][e]=H.a[e][j]=save_a[e]; H.lo[j][e]=H.lo[e][j]=save_lo[e]; }
  return ok2;
}
bool positive(Form H, int d=0, int max_d=13){ 
  init_form_lo(H);
  for(int e=0;e<7;e++) if(H.lo[e][e]<=0) return false;
  // Necessary positivity check at the four opposite triangles and four vertex stars.
  const int triples[8][3] = {{0,1,3},{0,2,4},{1,2,5},{3,4,5},{0,1,2},{0,3,4},{1,3,5},{2,4,5}};
  for(const auto &tr : triples){
    int a=tr[0], b=tr[1], c=tr[2];
    F s = H.a[a][a]+H.a[b][b]+H.a[c][c]+times(H.a[a][b]+H.a[a][c]+H.a[b][c],2);
    if(s.lo() <= 0) return false;
  }
  return positive_rec(H, d, max_d);
}

inline W abs128_fast(W x) { return x < 0 ? -x : x; }

// Exact 128-bit hyperplane-convexity + simplex-dual positivity certificate on Delta_7.
bool fast_half_dual(const Form &H) {
  constexpr Z CS0 = 14, CW0 = Z(1) << CS0;
  Z H0[7][7], GradSum[7][7];
  for (int e = 0; e < 7; e++) {
    if (H.a[e][e].r != 0) return false;
    H0[e][e] = H.a[e][e].b;
    GradSum[e][e] = H.a[e][e].rad();
    for (int f = 0; f < e; f++) {
      if (H.a[e][f].r != 0) return false;
      H0[e][f] = H0[f][e] = H.a[e][f].b;
      GradSum[e][f] = GradSum[f][e] = H.a[e][f].rad();
    }
  }
  // On [0, 1/2]^6 x [0, 1], add mu * pi_e * (pi_e - 1/2) <= 0 for e = 0..5 (mu = Q / 4):
  const Z mu = 0;
  Z H2[7][7];
  for (int e = 0; e < 7; e++) {
    H2[e][e] = H0[e][e] + (e < 6 ? mu / 2 : 0);
    if (H2[e][e] <= 0) return false;
  }
  for (int e = 0; e < 7; e++) {
    for (int f = 0; f < e; f++) {
      Z sub = ((e < 6 ? mu / 2 : 0) + (f < 6 ? mu / 2 : 0) + 1) / 2;
      Z v = H0[e][f] - sub;
      if (e == 6) {
        v = min(v, Q / 5);
      } else if (v > 0) {
        Z cap_z = Z(0.93 * sqrt(double(H2[e][e]) * double(H2[f][f])));
        if (v > cap_z) v = cap_z;
      }
      H2[e][f] = H2[f][e] = v;
    }
  }
  constexpr Z LS = Z(1) << 14;
  constexpr W LS2 = W(LS) * LS;
  Z P[7][7];
  double Pd[7][7], Ld[7][7]{}, Dd[7]{};
  for (int i = 0; i < 7; i++)
    for (int j = 0; j < 7; j++) {
      P[i][j] = H2[i][j] + 8 * Q;
      Pd[i][j] = double(P[i][j]) - (i == j ? double(Q >> 9) : 0.0);
    }
  for (int k = 0; k < 7; k++) {
    double d = Pd[k][k];
    for (int s = 0; s < k; s++) d -= Ld[k][s] * Ld[k][s] * Dd[s];
    if (!(d > 1.0)) return false;
    Dd[k] = d; Ld[k][k] = 1.0;
    for (int i = k + 1; i < 7; i++) {
      double sum = Pd[i][k];
      for (int s = 0; s < k; s++) sum -= Ld[i][s] * Ld[k][s] * Dd[s];
      Ld[i][k] = sum / d;
      if (!(abs(Ld[i][k]) < 64.0)) return false;
    }
  }
  Z Li[7][7]{}, Di[7]{};
  for (int k = 0; k < 7; k++) {
    Di[k] = Z(Dd[k]); if (Di[k] <= 0) return false;
    Li[k][k] = LS;
    for (int i = k + 1; i < 7; i++) Li[i][k] = Z(llround(Ld[i][k] * LS));
  }
  for (int i = 0; i < 7; i++) {
    W diag_r = 0, off = 0;
    for (int j = 0; j < 7; j++) {
      W ldl = 0; int m = min(i, j);
      for (int k = 0; k <= m; k++) ldl += W(Li[i][k]) * W(Li[j][k]) * W(Di[k]);
      W rij = LS2 * W(P[i][j]) - ldl;
      if (i == j) diag_r = rij; else off += abs128_fast(rij);
    }
    if (diag_r <= off) return false;
  }
  // Minimize pi^T H2 pi on [0, 1/2]^6 x [0, 1] cap Delta_7 (8 FW steps)
  double hd[7][7], x[7] = {1./6, 1./6, 1./6, 1./6, 1./6, 1./6, 0.0};
  const double hi_d[7] = {1,1,1,1,1,1,1};
  for (int e = 0; e < 7; e++) for (int f = 0; f < 7; f++) hd[e][f] = double(H2[e][f]) / Q;
  for (int it = 0; it < 6; it++) {
    double g[7]{};
    for (int e = 0; e < 7; e++) for (int f = 0; f < 7; f++) g[e] += hd[e][f] * x[f];
    int ord[7] = {0,1,2,3,4,5,6};
    sort(ord, ord + 7, [&](int a, int b) { return g[a] < g[b]; });
    double y[7]{}, ra = 1.0;
    for (int k = 0; k < 7 && ra > 0; k++) { int e = ord[k]; double tk = min(ra, hi_d[e]); y[e] = tk; ra -= tk; }
    double d[7], gd = 0, dHd = 0;
    for (int e = 0; e < 7; e++) { d[e] = y[e] - x[e]; gd += g[e] * d[e]; }
    if (gd >= -1e-9) break;
    for (int e = 0; e < 7; e++) for (int f = 0; f < 7; f++) dHd += d[e] * hd[e][f] * d[f];
    double step = (dHd > 1e-12) ? min(1.0, -gd / dHd) : 1.0;
    for (int e = 0; e < 7; e++) x[e] += step * d[e];
  }
  const Z hi_z[7] = {CW0,CW0,CW0,CW0,CW0,CW0,CW0};
  Z p0[7], sp0 = 0;
  for (int e = 0; e < 7; e++) { p0[e] = clamp(Z(llround(x[e] * CW0)), Z(0), hi_z[e]); sp0 += p0[e]; }
  while (sp0 < CW0) { for (int e = 0; e < 7; e++) if (p0[e] < hi_z[e]) { p0[e]++; sp0++; break; } }
  while (sp0 > CW0) { for (int e = 0; e < 7; e++) if (p0[e] > 0) { p0[e]--; sp0--; break; } }
  assert(sp0 == CW0);
  for (int e = 0; e < 7; e++) assert(p0[e] >= 0 && p0[e] <= hi_z[e]);
  W V[7]{}, C0 = 0;
  for (int e = 0; e < 7; e++) {
    for (int f = 0; f < 7; f++) V[e] += W(H2[e][f]) * p0[f];
    C0 += W(p0[e]) * V[e];
  }
  int ord[7] = {0,1,2,3,4,5,6};
  sort(ord, ord + 7, [&](int a, int b) { return V[a] < V[b]; });
  Z ys[7]{}, ra = CW0;
  for (int k = 0; k < 7 && ra > 0; k++) { int e = ord[k]; Z tk = min(ra, hi_z[e]); ys[e] = tk; ra -= tk; }
  W lmin = 0;
  for (int e = 0; e < 7; e++) lmin += 2 * V[e] * ys[e];
  if (lmin <= C0) return false;
  Z Delta[7];
  for (int e = 0; e < 7; e++) Delta[e] = max(p0[e], hi_z[e] - p0[e]);
  W Vg[7][5]{}, F0g[5]{};
  for (int e = 0; e < 7; e++) {
    for (int f = 0; f < 7; f++) if (p0[f]) for (int s = 0; s < 5; s++) Vg[e][s] += W(p0[f]) * H.a[e][f].g[s];
    if (p0[e]) for (int s = 0; s < 5; s++) F0g[s] += W(p0[e]) * Vg[e][s];
  }
  W sloss = 0;
  for (int s = 0; s < 5; s++) sloss += abs128_fast(F0g[s]);
  Z sum_up = 0, sum_dn = 0;
  for (int e = 0; e < 7; e++) { sum_up += (hi_z[e] - p0[e]); sum_dn += p0[e]; }
  Z Tmax = min({CW0, sum_up, sum_dn});
  W lin_box = 0, vmax_up = 0, vmax_dn = 0;
  W quad_box = 0;
  Z gmax = 0;
  for (int e = 0; e < 7; e++) if (Delta[e]) {
    W vr = 0; for (int s = 0; s < 5; s++) vr += abs128_fast(Vg[e][s]);
    lin_box += 2 * vr * Delta[e];
    if (hi_z[e] > p0[e] && vr > vmax_up) vmax_up = vr;
    if (p0[e] > 0 && vr > vmax_dn) vmax_dn = vr;
    for (int f = 0; f < 7; f++) if (Delta[f]) {
      quad_box += W(GradSum[e][f]) * W(Delta[e]) * Delta[f];
      if (GradSum[e][f] > gmax) gmax = GradSum[e][f];
    }
  }
  W lin_l1 = 2 * W(Tmax) * (vmax_up + vmax_dn);
  W quad_l1 = 4 * W(Tmax) * W(Tmax) * gmax;
  sloss += min(lin_box, lin_l1) + min(quad_box, quad_l1);
  return lmin - C0 - sloss > 0;
}


// Six exact rational Hermite minorants 3(1+z)^{2/3} >= 3 + a(q)z - b(q)z^2 (z >= 0)
// tangent at z_0 = q^3 - 1 for q in {21/20, 10/9, 7/6, 5/4, 4/3, 3/2}.
struct HermiteEntry {
  Z a_num, a_den, b_num, b_den;
  double z0;
};
constexpr HermiteEntry HERM_TAB[6] = {
    {52880, 26481, 9760000, 33392541, 0.157625},
    {2691, 1355, 91854, 367205, 0.371742},
    {1752, 889, 24624, 112903, 0.587963},
    {592, 305, 3328, 18605, 0.953125},
    {141, 74, 405, 2738, 1.370370},
    {104, 57, 112, 1083, 2.375000},
};

struct PiBox {
  Z lo[7], hi[7];
};

bool tighten_pibox(PiBox &B) {
  for (int pass = 0; pass < 2; pass++) {
    Z sum_lo = 0, sum_hi = 0;
    for (int f = 0; f < 7; f++) {
      if (B.lo[f] > B.hi[f])
        return false;
      sum_lo += B.lo[f];
      sum_hi += B.hi[f];
    }
    if (sum_lo > CW || sum_hi < CW)
      return false;
    for (int f = 0; f < 7; f++) {
      Z new_lo = max(B.lo[f], CW - (sum_hi - B.hi[f]));
      Z new_hi = min(B.hi[f], CW - (sum_lo - B.lo[f]));
      if (new_lo > new_hi)
        return false;
      sum_lo += new_lo - B.lo[f];
      sum_hi += new_hi - B.hi[f];
      B.lo[f] = new_lo;
      B.hi[f] = new_hi;
    }
  }
  return true;
}

// Exact 128-bit integer PSD-on-hyperplane + knapsack linear dual certificate
// for pi^T H(xi) pi > 0 over all xi in [-1,1]^5 and all pi in B cap Delta_7.
bool certify_pibox_convex_dual(const Form &H, const PiBox &B) { 
  Z H0[7][7], GradSum[7][7];
  for (int e = 0; e < 7; e++) {
    assert(H.a[e][e].r == 0);
    H0[e][e] = H.a[e][e].b;
    GradSum[e][e] = H.a[e][e].rad();
    for (int f = 0; f < e; f++) {
      assert(H.a[e][f].r == 0);
      H0[e][f] = H0[f][e] = H.a[e][f].b;
      GradSum[e][f] = GradSum[f][e] = H.a[e][f].rad();
    }
  }

  for (Z mu_val : {3 * Q / 5, 5 * Q / 4}) {
    Z H2[7][7];
    Z mu_sum_up[7]{};
    Z const_lohi_lo = 0;
    for (int e = 0; e < 7; e++) {
      if (mu_val > 0 && B.hi[e] > B.lo[e]) {
        // Exact downward bound on mu_val * (B.lo[e]/CW) * (B.hi[e]/CW):
        W lohi_q = (W(B.lo[e]) * B.hi[e] * Q) / (W(CW) * CW);
        const_lohi_lo += mul(mu_val, Z(lohi_q));
      }
    }
    for (int e = 0; e < 7; e++) {
      if (mu_val > 0 && B.hi[e] > B.lo[e]) {
        // 1 - (lo_e + hi_e)/CW can be positive or negative. Round mu_val * (1 - (lo_e+hi_e)/CW) DOWNWARD:
        Z sum_lh = B.lo[e] + B.hi[e];
        Z diag_shift;
        if (sum_lh <= CW) {
          Z pos_q = ((CW - sum_lh) * Q) / CW;
          diag_shift = mul(mu_val, pos_q);
        } else {
          Z neg_q = ceildiv(sum_lh - CW, CW);
          diag_shift = -up(mu_val, neg_q);
        }
        H2[e][e] = H0[e][e] + const_lohi_lo + diag_shift;
        Z sum_lh_hi_q = ceildiv(sum_lh, CW);
        mu_sum_up[e] = up(mu_val, sum_lh_hi_q);
      } else {
        H2[e][e] = H0[e][e] + const_lohi_lo;
      }
      if (H2[e][e] <= 0)
        goto next_mu;
    }
    for (Z c6_cap : {Q / 6, Z(0)}) {
      for (int e = 0; e < 7; e++) {
        for (int f = 0; f < e; f++) {
          Z sub = (mu_sum_up[e] + mu_sum_up[f] + 1) / 2;
          Z v = H0[e][f] + const_lohi_lo - sub;
          if (e == 6) {
            v = min(v, Z(c6_cap));
          } else if (v > 0) {
            double cap_d = 0.93 * sqrt(double(H2[e][e]) * double(H2[f][f]));
            Z cap_z = Z(cap_d);
            if (v > cap_z)
              v = cap_z;
          }
          H2[e][f] = H2[f][e] = v;
        }
      }

      // 1. Check P = H2 + 8*Q * 1*1^T > 0 on R^7 by exact 128-bit integer LDL^T + Gershgorin.
      constexpr Z LS = Z(1) << 14;
      constexpr W LS2 = W(LS) * LS;
      Z P[7][7];
      double Pd[7][7], Ld[7][7]{}, Dd[7]{};
      for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) {
          P[i][j] = H2[i][j] + 8 * Q;
          Pd[i][j] = double(P[i][j]) - (i == j ? double(Q >> 9) : 0.0);
        }
      bool chol_ok = true;
      for (int k = 0; k < 7; k++) {
        double d = Pd[k][k];
        for (int s = 0; s < k; s++)
          d -= Ld[k][s] * Ld[k][s] * Dd[s];
        if (!(d > 1.0)) {
          chol_ok = false;
          break;
        }
        Dd[k] = d;
        Ld[k][k] = 1.0;
        for (int i = k + 1; i < 7; i++) {
          double sum = Pd[i][k];
          for (int s = 0; s < k; s++)
            sum -= Ld[i][s] * Ld[k][s] * Dd[s];
          Ld[i][k] = sum / d;
          if (!(abs(Ld[i][k]) < 64.0)) {
            chol_ok = false;
            break;
          }
        }
        if (!chol_ok)
          break;
      }
      if (!chol_ok)
        continue;

      Z Li[7][7]{}, Di[7]{};
      for (int k = 0; k < 7; k++) {
        Di[k] = Z(Dd[k]);
        if (Di[k] <= 0)
          chol_ok = false;
        Li[k][k] = LS;
        for (int i = k + 1; i < 7; i++)
          Li[i][k] = Z(llround(Ld[i][k] * LS));
      }
      if (!chol_ok)
        continue;

      W Rres[7][7];
      for (int i = 0; i < 7; i++)
        for (int j = 0; j <= i; j++) {
          W ldl = 0;
          int m = min(i, j);
          for (int k = 0; k <= m; k++)
            ldl += W(Li[i][k]) * W(Li[j][k]) * W(Di[k]);
          Rres[i][j] = Rres[j][i] = LS2 * W(P[i][j]) - ldl;
        }
      bool gersh_ok = true;
      for (int i = 0; i < 7; i++) {
        W off = 0;
        for (int j = 0; j < 7; j++)
          if (j != i)
            off += abs128(Rres[i][j]);
        if (Rres[i][i] <= off) {
          gersh_ok = false;
          break;
        }
      }
      if (!gersh_ok)
        continue;

      // 2. Propose approximate minimizer pi0 of pi^T H2 pi on B cap Delta_7 (Frank-Wolfe),
      // round to integer vector p0 summing to CW, and check exact 128-bit knapsack dual > 0.
      double hd[7][7], x[7], lo_d[7], hi_d[7];
      Z rem0 = CW, sl0 = 0;
      for (int e = 0; e < 7; e++) {
        lo_d[e] = double(B.lo[e]) / CW;
        hi_d[e] = double(B.hi[e]) / CW;
        rem0 -= B.lo[e];
        sl0 += (B.hi[e] - B.lo[e]);
        for (int f = 0; f < 7; f++)
          hd[e][f] = double(H2[e][f]) / Q;
      }
      for (int e = 0; e < 7; e++)
        x[e] = lo_d[e] + (sl0 > 0 ? (double(rem0) / CW) * (hi_d[e] - lo_d[e]) / (double(sl0) / CW) : 0.0);

      for (int it = 0; it < 6; it++) {
        double g[7]{};
        for (int e = 0; e < 7; e++)
          for (int f = 0; f < 7; f++)
            g[e] += hd[e][f] * x[f];
        int ord[7] = {0, 1, 2, 3, 4, 5, 6};
        sort(ord, ord + 7, [&](int a, int b) { return g[a] < g[b]; });
        double y[7], r_a = 1.0;
        for (int e = 0; e < 7; e++) {
          y[e] = lo_d[e];
          r_a -= lo_d[e];
        }
        for (int k = 0; k < 7 && r_a > 0; k++) {
          int e = ord[k];
          double tk = min(r_a, hi_d[e] - lo_d[e]);
          y[e] += tk;
          r_a -= tk;
        }
        double d[7], gd = 0, dHd = 0;
        for (int e = 0; e < 7; e++) {
          d[e] = y[e] - x[e];
          gd += g[e] * d[e];
        }
        if (gd >= -1e-9)
          break;
        for (int e = 0; e < 7; e++)
          for (int f = 0; f < 7; f++)
            dHd += d[e] * hd[e][f] * d[f];
        double step = (dHd > 1e-12) ? min(1.0, -gd / dHd) : 1.0;
        for (int e = 0; e < 7; e++)
          x[e] += step * d[e];
      }

      Z p0[7], sum_p0 = 0;
      for (int e = 0; e < 7; e++) {
        p0[e] = clamp(Z(llround(x[e] * CW)), B.lo[e], B.hi[e]);
        sum_p0 += p0[e];
      }
      while (sum_p0 < CW) {
        int best = -1;
        for (int e = 0; e < 7; e++)
          if (p0[e] < B.hi[e]) { best = e; break; }
        assert(best >= 0);
        p0[best]++;
        sum_p0++;
      }
      while (sum_p0 > CW) {
        int best = -1;
        for (int e = 0; e < 7; e++)
          if (p0[e] > B.lo[e]) { best = e; break; }
        assert(best >= 0);
        p0[best]--;
        sum_p0--;
      }
      assert(sum_p0 == CW);

      W V[7]{}, C0 = 0;
      for (int e = 0; e < 7; e++) {
        for (int f = 0; f < 7; f++)
          V[e] += W(H2[e][f]) * p0[f];
        C0 += W(p0[e]) * V[e];
      }
      int ord[7] = {0, 1, 2, 3, 4, 5, 6};
      sort(ord, ord + 7, [&](int a, int b) { return V[a] < V[b]; });
      Z y_star[7], r_alloc = CW;
      for (int e = 0; e < 7; e++) {
        y_star[e] = B.lo[e];
        r_alloc -= B.lo[e];
      }
      for (int k = 0; k < 7 && r_alloc > 0; k++) {
        int e = ord[k];
        Z take = min(r_alloc, B.hi[e] - B.lo[e]);
        y_star[e] += take;
        r_alloc -= take;
      }
      assert(r_alloc == 0);
      W lin_min = 0;
      for (int e = 0; e < 7; e++)
        lin_min += 2 * V[e] * y_star[e];

      // Exact slope-cancelled variation bound over xi in [-1, 1]^5 around p0:
      Z Delta[7];
      for (int e = 0; e < 7; e++)
        Delta[e] = max(p0[e] - B.lo[e], B.hi[e] - p0[e]);
      W Vg[7][5]{}, F0g[5]{};
      for (int e = 0; e < 7; e++) {
        for (int f = 0; f < 7; f++) {
          Z pf = p0[f];
          if (!pf) continue;
          for (int s = 0; s < 5; s++)
            Vg[e][s] += W(pf) * H.a[e][f].g[s];
        }
        Z pe = p0[e];
        if (pe)
          for (int s = 0; s < 5; s++)
            F0g[s] += W(pe) * Vg[e][s];
      }
      W slope_loss = 0;
      for (int s = 0; s < 5; s++)
        slope_loss += abs128(F0g[s]);
      Z sum_up = 0, sum_dn = 0;
      for (int e = 0; e < 7; e++) { sum_up += (B.hi[e] - p0[e]); sum_dn += (p0[e] - B.lo[e]); }
      Z Tmax = min({CW, sum_up, sum_dn});
      W lin_box = 0, vmax_up = 0, vmax_dn = 0, quad_box = 0;
      Z gmax = 0;
      for (int e = 0; e < 7; e++) {
        if (!Delta[e]) continue;
        W vrad = 0;
        for (int s = 0; s < 5; s++)
          vrad += abs128(Vg[e][s]);
        lin_box += 2 * vrad * Delta[e];
        if (B.hi[e] > p0[e] && vrad > vmax_up) vmax_up = vrad;
        if (p0[e] > B.lo[e] && vrad > vmax_dn) vmax_dn = vrad;
        for (int f = 0; f < 7; f++)
          if (Delta[f]) {
            quad_box += W(GradSum[e][f]) * W(Delta[e]) * Delta[f];
            if (GradSum[e][f] > gmax) gmax = GradSum[e][f];
          }
      }
      slope_loss += min(lin_box, 2 * W(Tmax) * (vmax_up + vmax_dn)) +
                    min(quad_box, 4 * W(Tmax) * W(Tmax) * gmax);
      if (lin_min - C0 - slope_loss > 0)
        return true;
    }
  next_mu:;
  }
  return false;
}

// Exact 128-bit affine-slope-preserving Taylor + knapsack positivity certificate.
bool certify_pibox_taylor(const Form &H, const PiBox &B) { 
  Z p0[7], rem = CW, slack = 0;
  for (int e = 0; e < 7; e++) {
    p0[e] = B.lo[e];
    rem -= B.lo[e];
    slack += (B.hi[e] - B.lo[e]);
  }
  assert(rem >= 0 && slack >= rem);
  if (slack > 0 && rem > 0) {
    for (int e = 0; e < 7; e++) {
      Z add = min(rem, Z((W(rem) * (B.hi[e] - B.lo[e])) / slack));
      p0[e] += add;
      rem -= add;
    }
    for (int e = 0; e < 7 && rem > 0; e++) {
      Z add = min(rem, B.hi[e] - p0[e]);
      p0[e] += add;
      rem -= add;
    }
  }
  assert(rem == 0);

  Z Delta[7];
  for (int e = 0; e < 7; e++)
    Delta[e] = max(p0[e] - B.lo[e], B.hi[e] - p0[e]);

  W Vb[7]{}, Vg[7][5]{};
  for (int e = 0; e < 7; e++) {
    for (int f = 0; f < 7; f++) {
      Z pf = p0[f];
      if (!pf)
        continue;
      const F &hef = H.a[e][f];
      assert(hef.r == 0);
      Vb[e] += W(pf) * hef.b;
      for (int s = 0; s < 5; s++)
        Vg[e][s] += W(pf) * hef.g[s];
    }
  }
  W F0b = 0, F0g[5]{};
  for (int e = 0; e < 7; e++) {
    Z pe = p0[e];
    if (!pe)
      continue;
    F0b += W(pe) * Vb[e];
    for (int s = 0; s < 5; s++)
      F0g[s] += W(pe) * Vg[e][s];
  }
  W F0_lo = F0b;
  for (int s = 0; s < 5; s++)
    F0_lo -= abs128(F0g[s]);

  W lin_rad_loss = 0;
  for (int e = 0; e < 7; e++) {
    W vrad = 0;
    for (int s = 0; s < 5; s++)
      vrad += abs128(Vg[e][s]);
    lin_rad_loss += 2 * vrad * Delta[e];
  }

  int ord[7] = {0, 1, 2, 3, 4, 5, 6};
  sort(ord, ord + 7, [&](int a, int b) { return Vb[a] < Vb[b]; });
  Z y_star[7], r_alloc = CW;
  for (int e = 0; e < 7; e++) {
    y_star[e] = B.lo[e];
    r_alloc -= B.lo[e];
  }
  for (int k = 0; k < 7 && r_alloc > 0; k++) {
    int e = ord[k];
    Z take = min(r_alloc, B.hi[e] - B.lo[e]);
    y_star[e] += take;
    r_alloc -= take;
  }
  assert(r_alloc == 0);
  W lin_min = 0;
  for (int e = 0; e < 7; e++)
    lin_min += 2 * Vb[e] * (y_star[e] - p0[e]);

  W quad_loss = 0;
  for (int e = 0; e < 7; e++) {
    if (!Delta[e])
      continue;
    Z diag_lo = H.a[e][e].lo();
    W off_sum = 0;
    for (int f = 0; f < 7; f++)
      if (f != e)
        off_sum += W(mag(H.a[e][f])) * Delta[f];
    W row_loss = W(Delta[e]) * off_sum - W(diag_lo) * W(Delta[e]) * Delta[e];
    if (row_loss > 0)
      quad_loss += row_loss;
  }
  return F0_lo + lin_min - lin_rad_loss - quad_loss > 0;
}

Form apply_upper_caps_fast(Form Hp, const PiBox &B, Z mu_val) {
  Z r = CW;
  for (int e = 0; e < 7; e++) r -= B.lo[e];
  if (r <= 0 || mu_val <= 0) return Hp;
  Z u[7], mu[7], prod_up[7];
  for (int e = 0; e < 7; e++) {
    Z span = B.hi[e] - B.lo[e];
    u[e] = (span >= r) ? Q : ceildiv(span, r);
    mu[e] = (u[e] < Q) ? mu_val : 0;
    prod_up[e] = mu[e] ? up(mu[e], u[e]) : 0;
  }
  for (int e = 0; e < 7; e++) {
    if (mu[e]) Hp.a[e][e].b += mul(mu[e], Q - u[e]);
    for (int f = 0; f < e; f++) {
      Z sub = (prod_up[e] + prod_up[f] + 1) / 2;
      Hp.a[e][f].b -= sub;
      Hp.a[f][e].b -= sub;
    }
  }
  return Hp;
}

Form pullback_pibox(const Form &H, const PiBox &B) {
  Z r = CW;
  for (int f = 0; f < 7; f++)
    r -= B.lo[f];
  assert(r >= 0 && r <= CW);
  W Vb[7]{}, Vg[7][5]{};
  for (int e = 0; e < 7; e++)
    for (int f = 0; f < 7; f++) {
      Z lf = B.lo[f];
      if (!lf)
        continue;
      const F &hef = H.a[e][f];
      assert(hef.r == 0);
      Vb[e] += W(lf) * hef.b;
      for (int s = 0; s < 5; s++)
        Vg[e][s] += W(lf) * hef.g[s];
    }
  W S0b = 0, S0g[5]{};
  for (int e = 0; e < 7; e++) {
    Z le = B.lo[e];
    if (!le)
      continue;
    S0b += W(le) * Vb[e];
    for (int s = 0; s < 5; s++)
      S0g[s] += W(le) * Vg[e][s];
  }
  Form out;
  constexpr int SH = 2 * CS;
  W r2 = W(r) * r;
  for (int u = 0; u < 7; u++)
    for (int v = 0; v <= u; v++) {
      const F &huv = H.a[u][v];
      W wb = S0b + W(r) * (Vb[u] + Vb[v]) + r2 * huv.b;
      F res{};
      res.b = narrow(wb >> SH) - 5;
      for (int s = 0; s < 5; s++) {
        W wgs = S0g[s] + W(r) * (Vg[u][s] + Vg[v][s]) + r2 * huv.g[s];
        res.g[s] = narrow(wgs >> SH);
      }
      out.a[u][v] = out.a[v][u] = res;
    }
  return out;
}

// Fast-tier single-interval check (identical overhead to baseline direct.hpp).
bool direct_fast_tier(const F &s_base, const Matrix &p, const F P[6], const F &B0_aff,
                      const F C[4][6], const F r[4], const F g[4], const F T[4], const F &G,
                      Z beta, Z t_hi = -1, const Z (*th_in)[4] = nullptr) {
  F s = beta ? ratio(s_base, F{Q + beta}) : s_base;
  F D = F{R} * s * s - B0_aff;
  if (D.hi() <= 0)
    return true;
  if (D.lo() < Q / 32)
    return false;
  F o = times(s * G, 3) - F{3 * Q};
  if (o.lo() <= 0)
    return false;
  Z a1 = narrow((W(R0) * (Q + beta)) / R);
  Z a2 = (t_hi > beta) ? narrow((W(Q) * (Q + beta)) / (Q + t_hi)) : a1;
  Z arel_lo = max(a1, a2);
  Z R_plus_lo = max(R + R0, mul(R, Q + arel_lo));
  F gain = ratio(F{R_plus_lo} * s * o, D) - times(G, 3);
  if (gain.lo() < 0)
    return false;
  Z invcap = max(5 * Q / 4, (ratio(D, o)).hi() + Q / 50);
  Z k[7]{}, alt[6]{}, aa[6], bb[6], cc[6]{};
  for (int e = 0; e < 6; e++) {
    int m = ei[e], i = ej[e];
    Z a = invcap, b = 0;
    Z cap = D.hi();
    if (P[e].lo() < Q * 8 / 10)
      for (int j : other[m])
        for (int l : other[i]) {
          Z h = 0;
          for (int x : {m, i})
            h = max(h, (times(s * (x == m ? p[m][i] : p[i][m]), 3) + P[e] - p[m][i] * p[j][m] -
                        p[i][m] * p[l][i])
                           .hi());
          cap = min(cap, h);
        }
    for (int t = 0; t < 2; t++) {
      a = max(a, (T[m] * p[i][m]).hi());
      F weight = T[m] * C[i][e] - C[m][e];
      cc[e] = max(cc[e], up(min(cap, D.hi()), max(Z(0), weight.hi())));
      b = max(b, (D * weight).hi());
      swap(i, m);
    }
    k[e] = divq(Q, max(a, min(cc[e], (b + 1) / 2)));
    aa[e] = a;
    bb[e] = b;
    alt[e] = divq(Q, max(a, min(cc[e], b)));
    if (alt[e] <= 0)
      return false;
    k[6] = max(k[6], k[e]);
  }
  Z limits[6][2], U[4][6]{};
  for (int e = 0; e < 6; e++) {
    int m = ei[e], i = ej[e];
    for (int t = 0; t < 2; t++) {
      limits[e][t] = (T[m] * p[i][m]).hi();
      U[m][e] = (C[m][e] * D).hi();
      swap(m, i);
    }
  }
  auto fix = [&]() {
    Z proposed[6];
    copy(k, k + 6, proposed);
    Z low = *min_element(k, k + 6);
    for (int e = 0; e < 6; e++)
      k[e] = low;
    for (int pass = 0; pass < 4; pass++)
      for (int e = 0; e < 6; e++) {
        int m = ei[e], i = ej[e];
        Z a = proposed[e];
        for (int t = 0; t < 2; t++) {
          for (int v : other[m])
            if (v != i) {
              int f = edge[m][v];
              Z u = U[m][f];
              Z th = (th_in && th_in[m][v] <= Q) ? th_in[m][v] : Q;
              if (th == Q)
                a = min(a, divq(Q + mul(k[f], u), limits[e][t] + u));
              else
                a = min(a, divq(Q + mul(max(Z(0), k[f] - 4), u), limits[e][t] + up(th, u)));
            }
          swap(m, i);
        }
        k[e] = max(k[e], a);
      }
    for (int e = 0; e < 6; e++) {
      int m = ei[e], i = ej[e];
      assert(k[e] > 0 && k[e] <= proposed[e]);
      for (int t = 0; t < 2; t++) {
        for (int v : other[m])
          if (v != i) {
            int f = edge[m][v];
            Z th = (th_in && th_in[m][v] <= Q) ? th_in[m][v] : Q;
            Z th_ke = (th == Q) ? k[e] : up(th, k[e]);
            assert(W(k[e]) * limits[e][t] + W(max(Z(0), th_ke - k[f])) * U[m][f] <= W(Q) * Q);
          }
        swap(m, i);
      }
    }
    k[6] = *max_element(k, k + 6);
  };
  const F a{1752 * Q / 889}, b{24624 * Q / 112903 + 1};
  F D2 = D * D;
  F lin[7], gradients[7], diag[7];
  Form H;
  Z ds = min(ceildiv(up(s.hi(), R - R0), R), up(s.hi(), Q - arel_lo));
  auto row = [&](int e) {
    F l{-k[e]}, q{}, grad{}, ke{k[e]};
    if (e < 6) {
      q = ratio(ke, P[e]);
      for (int m : {ei[e], ej[e]}) {
        F h = a * ke * g[m];
        l = l + (s * h - r[m]) * C[m][e];
        grad = grad + h * C[m][e];
        q = q - (ke * r[m] + s * b * g[m] * ke * ke) * C[m][e] * C[m][e];
      }
    }
    gradients[e] = grad;
    Z over = max((F{2 * R} * s * q).hi(), (F{R_plus_lo} * s * q).hi());
    F residual = gain - D * (grad + F{over});
    Z penalty = mul(min(Z(0), residual.lo()), ds);
    lin[e] = (D * l) * F{Q / 2};
    diag[e] = o + times(lin[e], 2) + D2 * q + F{penalty};
    H.a[e][e] = diag[e].low();
  };
  auto cross = [&](int e, int f) {
    F z = o + lin[e] + lin[f], q{};
    if (e < 6 && f < 6 && e + f != 5) {
      int m = (ei[e] == ei[f] || ei[e] == ej[f]) ? ei[e] : ej[e];
      assert(m == ei[f] || m == ej[f]);
      F v = r[m] * F{k[e] + k[f]} * F{Q / 2} + s * b * g[m] * F{k[e]} * F{k[f]};
      q = q - v * C[m][e] * C[m][f];
    }
    F residual = gain - D * ((gradients[e] + gradients[f]) * F{Q / 2} + F{R_plus_lo} * s * q);
    Z penalty = mul(min(Z(0), residual.lo()), ds);
    H.a[e][f] = H.a[f][e] = (z + D2 * q).low() + F{penalty};
  };
  Z base[7];
  copy(k, k + 7, base);
  fix();
  auto fill = [&]() {
    for (int e = 0; e < 7; e++) {
      row(e);
      for (int f = 0; f < e; f++)
        cross(e, f);
    }
  };
  fill();
  if (!fast_half_dual(H) && !positive(H, 0, 12))
    return false;
  for (int e = 0; e < 6; e++)
    if (alt[e] != base[e]) {
      for (int h = 4; h < 8; h++) {
        copy(base, base + 7, k);
        k[e] = divq(Q, max(aa[e], min(cc[e], (bb[e] * (h + 1) + 7) / 8)));
        if (k[e] == base[e])
          continue;
        fix();
        fill();
        Form restrictH;
        for (int i = 0; i < 7; i++)
          for (int j = 0; j <= i; j++)
            restrictH.a[i][j] = restrictH.a[j][i] =
                shrink(times(H.a[i][j], (8 - h) * (8 - h)) +
                           times(H.a[e][i] + H.a[e][j], h * (8 - h)) + times(H.a[e][e], h * h),
                       6);
        if (!fast_half_dual(restrictH) && !positive(restrictH, 0, 12))
          return false;
      }
    }
  return true;
}

struct DirectShapeCtx {
  const Mat3 *M;
  const Matrix *p;
  F det, s_base, P[6], B0_aff, C[4][6]{}, r[4], g[4], T[4], G{-Q};
  Z L_hi[4][6]{}, W_pos_hi[4][6]{}, inv_p_lo[4][6]{}, inv_p_hi[4][6]{};
  Z Z0_lo[4][3]{}, Z0_hi[4][3]{}, gMg_hi[4][3]{};
  F herm_a[6], herm_b[6], inv_P[6], CC[4][6][6]{};

  void init_john_and_hermite() {
    for (int h = 0; h < 6; h++) {
      herm_a[h] = F{narrow((W(HERM_TAB[h].a_num) * Q) / HERM_TAB[h].a_den)};
      herm_b[h] = F{narrow((W(HERM_TAB[h].b_num) * Q + HERM_TAB[h].b_den - 1) / HERM_TAB[h].b_den)};
    }
    for (int e = 0; e < 6; e++) inv_P[e] = ratio(F{Q}, P[e]);
    for (int m = 0; m < 4; m++)
      for (int e = 0; e < 6; e++)
        for (int f = 0; f <= e; f++)
          CC[m][e][f] = CC[m][f][e] = C[m][e] * C[m][f];
    for (int e = 0; e < 6; e++) {
      int m = ei[e], i = ej[e];
      for (int t = 0; t < 2; t++) {
        L_hi[m][e] = (T[m] * (*p)[i][m]).hi();
        W_pos_hi[m][e] = max(Z(0), (T[m] * C[i][e] - C[m][e]).hi());
        inv_p_lo[m][e] = divq(Q, (*p)[i][m].hi());
        inv_p_hi[m][e] = ceildiv(Q, (*p)[i][m].lo());
        swap(m, i);
      }
    }
    Mat3 inv;
    for (int i = 0; i < 3; i++)
      for (int j = i; j < 3; j++) {
        int k = (i + 1) % 3, l = (i + 2) % 3, u = (j + 1) % 3, v = (j + 2) % 3;
        inv[i][j] = inv[j][i] =
            ratio((*M)[k][u] * (*M)[l][v] - (*M)[k][v] * (*M)[l][u], det);
      }
    for (int m = 0; m < 4; m++) {
      F B[3], a_l[3], D_star{};
      Vec dB[3], dD_star{};
      for (int idx = 0; idx < 3; idx++) {
        int l = other[m][idx];
        a_l[idx] = ratio((*p)[m][l], (*p)[l][m]);
        F acc{};
        for (int a = 0; a < 3; a++) {
          int r_ax = (a + 1) % 3, t_ax = (a + 2) % 3;
          for (int c = 0; c < 3; c++)
            acc = acc + times(inv[a][c], (signv[l][a] - signv[m][a]) * signv[m][c] / 2);
          dB[idx][a] =
              F{(signv[m][r_ax] * signv[l][t_ax] - signv[m][t_ax] * signv[l][r_ax]) * (Q / 4)};
        }
        B[idx] = acc * F{Q / 2};
        D_star = D_star + a_l[idx] * B[idx];
        for (int a = 0; a < 3; a++)
          dD_star[a] = dD_star[a] + a_l[idx] * dB[idx][a];
      }
      D_star = ratio(D_star, T[m]);
      for (int a = 0; a < 3; a++)
        dD_star[a] = ratio(dD_star[a], T[m]);
      for (int idx = 0; idx < 3; idx++) {
        F Z0 = B[idx] - D_star;
        Z0_lo[m][idx] = Z0.lo();
        Z0_hi[m][idx] = Z0.hi();
        Vec gv;
        for (int a = 0; a < 3; a++)
          gv[a] = dB[idx][a] - dD_star[a];
        F qf{};
        for (int a = 0; a < 3; a++) {
          F Mga{};
          for (int c = 0; c < 3; c++)
            Mga = Mga + (*M)[a][c] * gv[c];
          qf = qf + gv[a] * Mga;
        }
        gMg_hi[m][idx] = max(Z(0), qf.hi());
      }
    }
  }
};

struct ScaleIntervalCtx {
  const DirectShapeCtx *sc;
  F s_hi, D, D2, o, gain;
  Z t_lo, t_hi, arel_lo, R_plus_lo, ds_hi, D_lo, D_hi;
  Z Z_cap[6], theta[4][4];
  Form H_half, H_full;
  bool have_H_half = false, have_H_full = false;

  bool edge_ok_on_pibox(int e, Z cand_e, const Z k[6], const PiBox &B, const Z th[4][4]) const {
    if (cand_e <= 0 || cand_e >= 16 * Q)
      return false;
    int m = ei[e], i = ej[e];
    W z_hi_e = min(W(CW) * Z_cap[e], W(D_hi) * B.hi[e]);
    for (int rot = 0; rot < 2; rot++) {
      int a0 = rot ? i : m, b0 = rot ? m : i;
      W rhs_t = W(CW) * Q;
      for (int l : other[a0])
        if (l != b0) {
          int f = edge[a0][l];
          Z kf = (f == e) ? cand_e : k[f];
          W bonus = (W(kf) * sc->inv_p_lo[a0][f]) / Q;
          bonus = (bonus * D_lo) / Q;
          rhs_t += bonus * B.lo[f];
        }
      W lhs_t = div_q_up(W(cand_e) * div_q_up(z_hi_e * sc->W_pos_hi[a0][e]));
      if (lhs_t > rhs_t)
        return false;

      W kl = W(CW) * div_q_up(W(cand_e) * sc->L_hi[a0][e]);
      W sum3 = 0;
      bool all_neg = true;
      W rates[3]{};
      int f_inc[3]{};
      for (int idx = 0; idx < 3; idx++) {
        int l = other[a0][idx];
        int f = edge[a0][l];
        f_inc[idx] = f;
        Z kf = (f == e) ? cand_e : k[f];
        W diff = W(th[a0][l]) * cand_e - W(kf) * Q;
        if (diff > 0) {
          all_neg = false;
          W z_hi_f = min(W(CW) * Z_cap[f], W(D_hi) * B.hi[f]);
          W term = div_q_up(diff) * W(sc->inv_p_hi[a0][f]);
          sum3 += div_q_up(div_q_up(term) * z_hi_f);
        } else {
          W neg = (-diff) / Q;
          W term = (neg * W(sc->inv_p_lo[a0][f])) / Q;
          rates[idx] = (term * D_lo) / Q;
          sum3 -= rates[idx] * B.lo[f];
        }
      }
      if (all_neg) {
        Z sum_lo_inc = B.lo[f_inc[0]] + B.lo[f_inc[1]] + B.lo[f_inc[2]];
        Z sum_hi_out = B.hi[6];
        for (int f = 0; f < 6; f++)
          if (f != f_inc[0] && f != f_inc[1] && f != f_inc[2])
            sum_hi_out += B.hi[f];
        Z star_lo = max(sum_lo_inc, CW - sum_hi_out);
        if (star_lo > sum_lo_inc) {
          W rmin = min({rates[0], rates[1], rates[2]});
          sum3 -= rmin * (star_lo - sum_lo_inc);
        }
      }
      bool ok_k = (kl + sum3 <= W(CW) * Q);
      if (!ok_k && th[a0][b0] <= Q) {
        W self_bonus = (W(Q - th[a0][b0]) * cand_e) / Q;
        self_bonus = (self_bonus * sc->inv_p_lo[a0][e]) / Q;
        self_bonus = (self_bonus * D_lo) / Q;
        W base = kl - self_bonus * B.lo[e];
        bool bok = true;
        for (int l : other[a0])
          if (l != b0) {
            int f = edge[a0][l];
            Z kf = (f == e) ? cand_e : k[f];
            W diff = W(th[a0][l]) * cand_e - W(kf) * Q;
            W pen = 0;
            if (diff > 0) {
              W u_hi = div_q_up(W(D_hi) * sc->inv_p_hi[a0][f]);
              pen = W(CW) * div_q_up(div_q_up(diff) * u_hi);
            }
            if (base + pen > W(CW) * Q)
              bok = false;
          }
        if (bok)
          ok_k = true;
      }
      if (!ok_k)
        return false;
    }
    return true;
  }

  bool check_all_k_on_pibox(const Z k[6], const PiBox &B, const Z th[4][4]) const {
    for (int e = 0; e < 6; e++)
      if (!edge_ok_on_pibox(e, k[e], k, B, th))
        return false;
    return true;
  }

  bool build_pibox_form(const PiBox &B, Form &H_out) const { 
    Z r_rem = CW;
    for (int f = 0; f < 7; f++)
      r_rem -= B.lo[f];
    Z slack_sum = 0;
    for (int f = 0; f < 7; f++)
      slack_sum += (B.hi[f] - B.lo[f]);
    double pi_bar[7];
    for (int f = 0; f < 7; f++) {
      double add = (slack_sum > 0) ? double(r_rem) * double(B.hi[f] - B.lo[f]) / double(slack_sum) : 0.0;
      pi_bar[f] = (double(B.lo[f]) + add) / CW;
    }
    double s_d = double(s_hi.b) / Q;
    double D_d = double(D.b) / Q;
    double gm_d[4], rm_d[4], Pe_d[6];
    for (int m = 0; m < 4; m++) {
      gm_d[m] = double(sc->g[m].b) / Q;
      rm_d[m] = double(sc->r[m].b) / Q;
    }
    for (int e = 0; e < 6; e++)
      Pe_d[e] = double(sc->P[e].b) / Q;

    Z unit_th[4][4];
    for (int m = 0; m < 4; m++)
      for (int l = 0; l < 4; l++)
        unit_th[m][l] = Q;

    Z best_k[6]{};
    bool have_any = false;
    double best_score = -1e30;

    for (int mode = 0; mode < 2; mode++) {
      const Z (*th)[4] = (mode == 0) ? theta : unit_th;
      if (mode == 1 && have_any) {
        bool need_unit = false;
        for (int m = 0; m < 4; m++)
          for (int l : other[m])
            if (theta[m][l] > Q)
              need_unit = true;
        if (!need_unit)
          continue;
      }

      double kd[6];
      for (int e = 0; e < 6; e++) {
        int m = ei[e], i = ej[e];
        double lmax = max(double(sc->L_hi[m][e]) / Q, double(sc->L_hi[i][e]) / Q);
        kd[e] = 0.95 / max(0.5, lmax);
      }
      for (int it = 0; it < 6; it++) {
        double Sm[4]{}, Sp[4]{};
        for (int m = 0; m < 4; m++)
          for (int l : other[m]) {
            int f = edge[m][l];
            double zf = D_d * pi_bar[f] / (double((*sc->p)[l][m].b) / Q);
            Sm[m] += zf;
            Sp[m] += kd[f] * zf;
          }
        for (int e = 0; e < 6; e++) {
          if (B.hi[e] == 0)
            continue;
          int m = ei[e], i = ej[e];
          double c_m = Q / double((*sc->p)[i][m].b);
          double c_i = Q / double((*sc->p)[m][i].b);
          double pe_use = max(pi_bar[e], 0.02);
          double rhs_slope =
              1.0 - (D_d * pe_use) / Pe_d[e] + rm_d[m] * Sm[m] * c_m + rm_d[i] * Sm[i] * c_i + 0.4 * pi_bar[6];
          if (rhs_slope <= 0.05) {
            kd[e] = 1.6;
            continue;
          }
          double cur_lhs =
              2.0 * s_d * (c_m * gm_d[m] / cbrt(1.0 + Sp[m]) + c_i * gm_d[i] / cbrt(1.0 + Sp[i]));
          double rx = max(0.05, cur_lhs / rhs_slope); double ratio_step = rx * sqrt(rx);
          kd[e] = clamp(kd[e] * (0.4 + 0.6 * ratio_step), 0.1, 2.0);
        }
      }

      Z prop[6], k[6];
      Z max_L = Q;
      for (int e = 0; e < 6; e++) {
        prop[e] = max(Z(Q / 16), min(Z(2 * Q), Z(kd[e] * Q)));
        int m = ei[e], i = ej[e];
        max_L = max({max_L, sc->L_hi[m][e], sc->L_hi[i][e]});
        Z wmax = max(sc->W_pos_hi[m][e], sc->W_pos_hi[i][e]);
        Z z_e_hi = Z(min(W(Z_cap[e]), (W(D_hi) * B.hi[e] + CW - 1) / CW));
        max_L = max(max_L, up(z_e_hi, wmax));
        for (int rot = 0; rot < 2; rot++) {
          int a0 = rot ? i : m;
          Z extra = 0;
          for (int l : other[a0])
            if (th[a0][l] > Q) {
              int f = edge[a0][l];
              extra += up(th[a0][l] - Q, up(D_hi, sc->inv_p_hi[a0][f]));
            }
          max_L = max(max_L, sc->L_hi[a0][e] + extra);
        }
      }
      Z k0 = divq(Q - 32, max_L + 32);
      if (k0 <= 0)
        continue;
      for (int e = 0; e < 6; e++)
        k[e] = min(k0, prop[e]);
      if (!check_all_k_on_pibox(k, B, th))
        continue;

      // Step A: Simultaneous uniform scaling k <- min(prop, scale * k) across all 6 edges.
      // Raising all edges together preserves (th * k_e - k_f) <= 0 so star_lo unlocks.
      {
        Z s_lo = Q, s_hi_mult = 3 * Q;
        for (int bit = 0; bit < 6; bit++) {
          Z s_mid = (s_lo + s_hi_mult) / 2;
          Z k_try[6];
          for (int e = 0; e < 6; e++)
            k_try[e] = min(prop[e], mul(k[e], s_mid));
          if (check_all_k_on_pibox(k_try, B, th))
            s_lo = s_mid;
          else
            s_hi_mult = s_mid;
        }
        if (s_lo > Q) {
          for (int e = 0; e < 6; e++)
            k[e] = min(prop[e], mul(k[e], s_lo));
        }
      }

      // Step B: Monotone coordinate-by-coordinate upward refinement (4 sweeps).
      for (int sweep = 0; sweep < 2; sweep++) {
        for (int e = 0; e < 6; e++) {
          if (k[e] >= prop[e])
            continue;
          if (edge_ok_on_pibox(e, prop[e], k, B, th)) {
            k[e] = prop[e];
          } else {
            Z lo_k = k[e], hi_k = prop[e];
            for (int bit = 0; bit < 5 && hi_k - lo_k > (Q >> 8); bit++) {
              Z mid_k = lo_k + (hi_k - lo_k) / 2;
              if (edge_ok_on_pibox(e, mid_k, k, B, th))
                lo_k = mid_k;
              else
                hi_k = mid_k;
            }
            k[e] = lo_k;
          }
        }
      }
      assert(check_all_k_on_pibox(k, B, th));

      if (B.hi[6] > 0) {
        Z active_max = 0;
        for (int e = 0; e < 6; e++)
          if (B.lo[e] > 0 || B.hi[e] >= CW / 8)
            active_max = max(active_max, k[e]);
        if (active_max > 0) {
          Z k_trim[6];
          for (int e = 0; e < 6; e++)
            k_trim[e] = (B.hi[e] < CW / 16) ? min(k[e], active_max) : k[e];
          if (check_all_k_on_pibox(k_trim, B, th))
            copy(k_trim, k_trim + 6, k);
        }
      }

      double Sm[4]{}, Sp[4]{};
      for (int m = 0; m < 4; m++)
        for (int l : other[m]) {
          int f = edge[m][l];
          double zf = D_d * pi_bar[f] / (double((*sc->p)[l][m].b) / Q);
          Sm[m] += zf;
          Sp[m] += (double(k[f]) / Q) * zf;
        }
      double sc_val = -3.0 * s_d - 3.0;
      for (int m = 0; m < 4; m++)
        sc_val += 3.0 * s_d * gm_d[m] * pow(1.0 + Sp[m], 2.0 / 3.0) - rm_d[m] * Sm[m] * (1.0 + Sp[m]);
      double kmax_d = 0;
      for (int e = 0; e < 6; e++) {
        double ke_d = double(k[e]) / Q;
        kmax_d = max(kmax_d, ke_d);
        double ze = D_d * pi_bar[e];
        sc_val -= ke_d * ze * (1.0 - ze / Pe_d[e]);
      }
      sc_val -= kmax_d * D_d * pi_bar[6];
      if (!have_any || sc_val > best_score) {
        have_any = true;
        best_score = sc_val;
        copy(k, k + 6, best_k);
      }
    }
    if (!have_any)
      return false;

    Z k_all[7];
    copy(best_k, best_k + 6, k_all);
    k_all[6] = *max_element(best_k, best_k + 6);

    int hm[4];
    for (int m = 0; m < 4; m++) {
      double sp_m = 0;
      for (int l : other[m]) {
        int f = edge[m][l];
        sp_m += (double(k_all[f]) / Q) * (D_d * pi_bar[f]) / (double((*sc->p)[l][m].b) / Q);
      }
      int best_h = 0;
      double best_diff = 1e9;
      for (int h = 0; h < 6; h++) {
        double d = abs(HERM_TAB[h].z0 - sp_m);
        if (d < best_diff) {
          best_diff = d;
          best_h = h;
        }
      }
      hm[m] = best_h;
    }

    Form H_root;
    F lin[7], gradients[7];
    for (int e = 0; e < 7; e++) {
      F l{-k_all[e]}, q{}, grad{}, ke{k_all[e]};
      if (e < 6) {
        q = ratio(ke, sc->P[e]);
        for (int m : {ei[e], ej[e]}) {
          const F &am = sc->herm_a[hm[m]];
          const F &bm = sc->herm_b[hm[m]];
          F h = am * ke * sc->g[m];
          l = l + (s_hi * h - sc->r[m]) * sc->C[m][e];
          grad = grad + h * sc->C[m][e];
          q = q - (ke * sc->r[m] + s_hi * bm * sc->g[m] * ke * ke) * sc->CC[m][e][e];
        }
      }
      gradients[e] = grad;
      Z over = max((F{2 * R} * s_hi * q).hi(), (F{R_plus_lo} * s_hi * q).hi());
      F residual = gain - D * (grad + F{over});
      Z penalty = mul(min(Z(0), residual.lo()), ds_hi);
      lin[e] = (D * l) * F{Q / 2};
      H_root.a[e][e] = (o + times(lin[e], 2) + D2 * q + F{penalty}).low();

      for (int f = 0; f < e; f++) {
        F z = o + lin[e] + lin[f], qf{};
        if (e < 6 && f < 6 && e + f != 5) {
          int m = (ei[e] == ei[f] || ei[e] == ej[f]) ? ei[e] : ej[e];
          assert(m == ei[f] || m == ej[f]);
          const F &bm = sc->herm_b[hm[m]];
          F v = sc->r[m] * F{k_all[e] + k_all[f]} * F{Q / 2} +
                s_hi * bm * sc->g[m] * F{k_all[e]} * F{k_all[f]};
          qf = qf - v * sc->CC[m][e][f];
        }
        F res_ef = gain - D * ((gradients[e] + gradients[f]) * F{Q / 2} + F{R_plus_lo} * s_hi * qf);
        Z pen_ef = mul(min(Z(0), res_ef.lo()), ds_hi);
        H_root.a[e][f] = H_root.a[f][e] = (z + D2 * qf).low() + F{pen_ef};
      }
    }
    H_out = H_root;
    return true;
  }

  bool cover_pibox(PiBox B, int pdep, int max_pdep) const { 
    if (!tighten_pibox(B))
      return true;

    bool fits_half = have_H_half;
    for (int e = 0; e < 6 && fits_half; e++)
      if (B.hi[e] > CW / 2)
        fits_half = false;

    // Fast cheap check before any peeling.
    if (fits_half) {
      Form Hp0 = pullback_pibox(H_half, B);
      if (positive(Hp0, 0, 2))
        return true;
    } else if (have_H_full && B.lo[6] > 0) {
      Form Hp1 = pullback_pibox(H_full, B);
      if (positive(Hp1, 0, 4))
        return true;
    }

    // Check if all 4 vertices already have star_lo >= CW / 8: if so, no further TAU peeling needed.
    bool all_stars_pos = true;
    for (int m = 0; m < 4; m++) {
      int e0 = edge[m][other[m][0]], e1 = edge[m][other[m][1]], e2 = edge[m][other[m][2]];
      Z sum_lo_inc = B.lo[e0] + B.lo[e1] + B.lo[e2];
      Z sum_hi_out = B.hi[6];
      for (int f = 0; f < 6; f++)
        if (f != e0 && f != e1 && f != e2)
          sum_hi_out += B.hi[f];
      if (max(sum_lo_inc, CW - sum_hi_out) < CW / 8) {
        all_stars_pos = false;
        break;
      }
    }

    constexpr Z TAU = 7 * CW / 32;
    int peel_f = -1;
    if (!all_stars_pos) {
      // Peel f = 6 FIRST so pi_6 >= 7/32 is 1 single branch instead of 35.
      if (B.lo[6] == 0 && B.hi[6] > TAU) {
        peel_f = 6;
      } else {
        for (int f = 0; f < 6; f++) {
          if (B.lo[f] == 0 && B.hi[f] > TAU) {
            peel_f = f;
            break;
          }
        }
      }
    }

    if (peel_f >= 0) {
      if (pdep >= max_pdep)
        return false;
      PiBox L = B, R_box = B;
      L.hi[peel_f] = TAU;
      R_box.lo[peel_f] = TAU;
      return cover_pibox(R_box, pdep, max_pdep) && cover_pibox(L, pdep, max_pdep);
    }

    if (fits_half) {
      if (certify_pibox_taylor(H_half, B))
        return true;
      Form Hp0 = pullback_pibox(H_half, B);
      if (positive(Hp0, 0, 4) || positive(apply_upper_caps_fast(Hp0, B, 2 * Q / 5), 0, 4))
        return true;
    } else if (have_H_full) {
      if (certify_pibox_taylor(H_full, B))
        return true;
      Form Hp1 = pullback_pibox(H_full, B);
      if (positive(Hp1, 0, 4) || positive(apply_upper_caps_fast(Hp1, B, 2 * Q / 5), 0, 4))
        return true;
    }
    Form H_root;
    if (build_pibox_form(B, H_root)) {
      if (certify_pibox_taylor(H_root, B))
        return true;
      Form Hp = pullback_pibox(H_root, B);
      if (positive(Hp, 0, 5) || positive(apply_upper_caps_fast(Hp, B, 2 * Q / 5), 0, 5))
        return true;
      if (certify_pibox_convex_dual(H_root, B))
        return true;
    }
    if (pdep >= max_pdep)
      return false;

    int split_f = -1;
    Z best_w = 3;
    for (int f = 0; f < 7; f++) {
      Z w = B.hi[f] - B.lo[f];
      if (w > best_w) {
        best_w = w;
        split_f = f;
      }
    }
    if (split_f < 0)
      return false;
    Z split_pt = (B.lo[split_f] + B.hi[split_f]) / 2;
    PiBox L = B, R_box = B;
    L.hi[split_f] = split_pt;
    R_box.lo[split_f] = split_pt;
    return cover_pibox(L, pdep + 1, max_pdep) && cover_pibox(R_box, pdep + 1, max_pdep);
  }

  bool prove_interval(int max_pdep) {
    if (direct_fast_tier(sc->s_base, *sc->p, sc->P, sc->B0_aff, sc->C, sc->r, sc->g, sc->T, sc->G, t_lo, t_hi))
      return true;
    if (max_pdep == 0)
      return false;
    s_hi = (t_lo > 0) ? ratio(sc->s_base, F{Q + t_lo}) : sc->s_base;
    D = F{R} * s_hi * s_hi - sc->B0_aff;
    if (D.hi() <= 0)
      return true;
    if (D.lo() < Q / 64)
      return false;
    D2 = D * D;
    D_hi = D.hi();
    Z a1 = narrow((W(R0) * (Q + t_lo)) / R);
    Z a2 = narrow((W(Q) * (Q + t_lo)) / (Q + t_hi));
    arel_lo = max(a1, a2);
    assert(arel_lo > 0 && arel_lo <= Q);
    R_plus_lo = mul(R, Q + arel_lo);
    ds_hi = up(s_hi.hi(), Q - arel_lo);
    Z alpha_min = mul(arel_lo, max(Z(0), s_hi.lo()));
    Z alpha_min_sq = mul(alpha_min, alpha_min);
    D_lo = max(Z(0), mul(R, alpha_min_sq) - sc->B0_aff.hi());

    o = times(s_hi * sc->G, 3) - F{3 * Q};
    if (o.lo() <= 0)
      return false;
    gain = ratio(F{R_plus_lo} * s_hi * o, D) - times(sc->G, 3);
    if (gain.lo() < 0)
      return false;

    for (int e = 0; e < 6; e++) {
      int m = ei[e], i = ej[e];
      Z cap = D_hi;
      if (sc->P[e].lo() < Q * 8 / 10)
        for (int j : other[m])
          for (int l : other[i]) {
            Z h = 0;
            for (int x : {m, i})
              h = max(h, (times(s_hi * (x == m ? (*sc->p)[m][i] : (*sc->p)[i][m]), 3) + sc->P[e] -
                          (*sc->p)[m][i] * (*sc->p)[j][m] - (*sc->p)[i][m] * (*sc->p)[l][i])
                             .hi());
            cap = min(cap, h);
          }
      Z_cap[e] = min(D_hi, max(Z(0), cap));
    }

    Z t_poly = up(t_hi, 3 * Q + 3 * t_hi + up(t_hi, t_hi));
    Z Cr_hi = (t_hi == 0) ? 0 : ceildiv(t_poly, sc->det.lo());
    for (int m = 0; m < 4; m++) {
      for (int l = 0; l < 4; l++)
        theta[m][l] = Q;
      Z Zhi[3], Zlo[3];
      for (int idx = 0; idx < 3; idx++) {
        Z rad = sqrtup(up(Cr_hi, sc->gMg_hi[m][idx]));
        Zhi[idx] = sc->Z0_hi[m][idx] + rad;
        Zlo[idx] = sc->Z0_lo[m][idx] - rad;
      }
      Z Zstar = max({Zhi[0], Zhi[1], Zhi[2]});
      Z Zmin = min({Zlo[0], Zlo[1], Zlo[2]});
      if (Zstar > Q / 16 && Zmin > -2 * Zstar) {
        for (int idx = 0; idx < 3; idx++) {
          int l = other[m][idx];
          if (Zlo[idx] >= 0)
            theta[m][l] = ceildiv(Zstar - Zlo[idx], Zstar);
          else
            theta[m][l] = Q + ceildiv(-Zlo[idx], Zstar);
        }
      }
    }

    PiBox half_box{};
    for (int e = 0; e < 6; e++) { half_box.lo[e] = 0; half_box.hi[e] = CW / 2; }
    half_box.lo[6] = 0; half_box.hi[6] = CW;
    have_H_half = build_pibox_form(half_box, H_half);

    PiBox root{};
    for (int f = 0; f < 7; f++) {
      root.lo[f] = 0;
      root.hi[f] = CW;
    }
    have_H_full = build_pibox_form(root, H_full);
    return cover_pibox(root, 0, max_pdep);
  }
};

bool cover_scale_range(const DirectShapeCtx &sc, Z t_lo, Z t_hi, int sdep, int max_sdep) {
  ScaleIntervalCtx ic{};
  ic.sc = &sc;
  ic.t_lo = t_lo;
  ic.t_hi = t_hi;
  int mp = (sdep < max_sdep) ? 0 : 10;
  if (ic.prove_interval(mp))
    return true;
  if (sdep >= max_sdep || t_hi - t_lo < (Q >> 10))
    return false;
  Z t_mid = t_lo + (t_hi - t_lo) / 2;
  if (t_mid <= t_lo || t_mid >= t_hi)
    return false;
  return cover_scale_range(sc, t_lo, t_mid, sdep + 1, max_sdep) &&
         cover_scale_range(sc, t_mid, t_hi, sdep + 1, max_sdep);
}

// Fast single-interval projection check (used first and inside beta scale-split loop).
bool direct_test(const Matrix &p, const F &det, Z beta = 0) { 
  F P[6], C[4][6]{}, r[4], g[4], T[4], G{-Q}, sumP{};
  for (int e = 0; e < 6; e++) {
    int i = ei[e], j = ej[e];
    P[e] = p[i][j] * p[j][i];
    if (P[e].lo() < Q / 8)
      return false;
    sumP = sumP + P[e];
    for (int l = 0; l < 4; l++)
      if (l != i && l != j)
        if ((p[l][i] * p[i][j] + p[l][j] * p[j][i] - P[e]).lo() < 0)
          return false;
  }
  for (int m = 0; m < 4; m++) {
    T[m] = F{-Q};
    for (int i : other[m]) {
      if (p[i][m].lo() < Q / 5)
        return false;
      T[m] = T[m] + ratio(p[m][i], p[i][m]);
      C[m][edge[m][i]] = ratio(F{Q}, p[i][m]);
    }
    if (T[m].lo() < Q / 3)
      return false;
    r[m] = ratio(F{Q}, T[m]);
    if (r[m].lo() < Q / 12)
      return false;
    F w = cubef(r[m]);
    g[m] = w * w;
    G = G + g[m];
  }
  F s_base = cubef(det);
  F B0_aff = F{9 * Q} - sumP;
  return direct_fast_tier(s_base, p, P, B0_aff, C, r, g, T, G, beta);
}

// Deep John-contact-plane + simplex-box projection test, invoked at the end of
// stars() ONLY when all cheaper exterior and single-interval tests failed.
bool direct_deep_test(const Mat3 &M, const Matrix &p, const F &det, Z max_w, Z beta = 0) {
  if (max_w > Q / 128 || det.lo() < Q * 45 / 100)
    return false;
  Z b_max = ceildiv(R - R0, R0);
  if (beta >= b_max)
    return true;

  DirectShapeCtx sc;
  sc.M = &M;
  sc.p = &p;
  sc.det = det;
  F sumP{};
  for (int e = 0; e < 6; e++) {
    int i = ei[e], j = ej[e];
    sc.P[e] = p[i][j] * p[j][i];
    if (sc.P[e].lo() < Q / 8)
      return false;
    sumP = sumP + sc.P[e];
    for (int l = 0; l < 4; l++)
      if (l != i && l != j)
        if ((p[l][i] * p[i][j] + p[l][j] * p[j][i] - sc.P[e]).lo() < 0)
          return false;
  }
  for (int m = 0; m < 4; m++) {
    sc.T[m] = F{-Q};
    for (int i : other[m]) {
      if (p[i][m].lo() < Q / 5)
        return false;
      sc.T[m] = sc.T[m] + ratio(p[m][i], p[i][m]);
      sc.C[m][edge[m][i]] = ratio(F{Q}, p[i][m]);
    }
    if (sc.T[m].lo() < Q / 3)
      return false;
    sc.r[m] = ratio(F{Q}, sc.T[m]);
    if (sc.r[m].lo() < Q / 12)
      return false;
    F w = cubef(sc.r[m]);
    sc.g[m] = w * w;
    sc.G = sc.G + sc.g[m];
  }
  sc.s_base = cubef(det);
  sc.B0_aff = F{9 * Q} - sumP;
  sc.init_john_and_hermite();

   // Tier 1.5: 15-microsecond 4-subinterval fast check with John contact-plane theta <= Q.
  {
    int n_seg = (beta == 0) ? 4 : 2;
    bool all_fast_ok = true;
    for (int seg = 0; seg < n_seg; seg++) {
      Z t0 = beta + ((b_max - beta) * seg) / n_seg;
      Z t1 = (seg + 1 == n_seg) ? b_max : (beta + ((b_max - beta) * (seg + 1)) / n_seg);
      if (t0 >= t1) continue;
      Z tp = up(t1, 3 * Q + 3 * t1 + up(t1, t1));
      Z cr = (t1 == 0) ? 0 : ceildiv(tp, sc.det.lo());
      Z jth[4][4];
      for (int m = 0; m < 4; m++) {
        for (int l = 0; l < 4; l++) jth[m][l] = Q;
        Z zhi[3], zlo[3];
        for (int idx = 0; idx < 3; idx++) {
          Z rad = sqrtup(up(cr, sc.gMg_hi[m][idx]));
          zhi[idx] = sc.Z0_hi[m][idx] + rad;
          zlo[idx] = sc.Z0_lo[m][idx] - rad;
        }
        Z zs = max({zhi[0], zhi[1], zhi[2]}), zm = min({zlo[0], zlo[1], zlo[2]});
        if (zs > Q / 16 && zm > 0)
          for (int idx = 0; idx < 3; idx++)
            jth[m][other[m][idx]] = min(Q, ceildiv(zs - zlo[idx], zs));
      }
      if (!direct_fast_tier(sc.s_base, p, sc.P, sc.B0_aff, sc.C, sc.r, sc.g, sc.T, sc.G, t0, t1, jth)) {
        all_fast_ok = false;
        break;
      }
    }
    if (all_fast_ok)
      return true;
  }

  // Tier 2: localized PiBox decomposition, needed ONLY near M = I (det > 0.78) on fine boxes.
  if (max_w > Q / 128 || det.lo() < Q * 78 / 100)
    return false;

  int max_sdep = (beta == 0) ? (max_w <= Q / 2048 ? 4 : 3) : 2;
  // Fail-fast 5-microsecond probe: check a narrow neighborhood of the 4 triangle faces on the first leaf t-interval.
  {
    ScaleIntervalCtx probe{};
    probe.sc = &sc;
    probe.t_lo = beta;
    probe.t_hi = beta + max(Z(1), (b_max - beta) >> max_sdep);
    probe.s_hi = (probe.t_lo > 0) ? ratio(sc.s_base, F{Q + probe.t_lo}) : sc.s_base;
    probe.D = F{R} * probe.s_hi * probe.s_hi - sc.B0_aff;
    if (probe.D.hi() > 0) {
      if (probe.D.lo() < Q / 64) return false;
      probe.D2 = probe.D * probe.D;
      probe.D_hi = probe.D.hi();
      Z a1 = narrow((W(R0) * (Q + probe.t_lo)) / R);
      Z a2 = narrow((W(Q) * (Q + probe.t_lo)) / (Q + probe.t_hi));
      probe.arel_lo = max(a1, a2);
      probe.R_plus_lo = mul(R, Q + probe.arel_lo);
      probe.ds_hi = up(probe.s_hi.hi(), Q - probe.arel_lo);
      Z amin = mul(probe.arel_lo, max(Z(0), probe.s_hi.lo()));
      probe.D_lo = max(Z(0), mul(R, mul(amin, amin)) - sc.B0_aff.hi());
      probe.o = times(probe.s_hi * sc.G, 3) - F{3 * Q};
      if (probe.o.lo() <= 0) return false;
      probe.gain = ratio(F{probe.R_plus_lo} * probe.s_hi * probe.o, probe.D) - times(sc.G, 3);
      if (probe.gain.lo() < 0) return false;
      for (int e = 0; e < 6; e++) probe.Z_cap[e] = probe.D_hi;
      Z tp = up(probe.t_hi, 3 * Q + 3 * probe.t_hi + up(probe.t_hi, probe.t_hi));
      Z cr = (probe.t_hi == 0) ? 0 : ceildiv(tp, sc.det.lo());
      for (int m = 0; m < 4; m++) {
        for (int l = 0; l < 4; l++) probe.theta[m][l] = Q;
        Z zhi[3], zlo[3];
        for (int idx = 0; idx < 3; idx++) {
          Z rad = sqrtup(up(cr, sc.gMg_hi[m][idx]));
          zhi[idx] = sc.Z0_hi[m][idx] + rad;
          zlo[idx] = sc.Z0_lo[m][idx] - rad;
        }
        Z zs = max({zhi[0], zhi[1], zhi[2]}), zm = min({zlo[0], zlo[1], zlo[2]});
        if (zs > Q / 16 && zm > -2 * zs)
          for (int idx = 0; idx < 3; idx++)
            probe.theta[m][other[m][idx]] = (zlo[idx] >= 0) ? ceildiv(zs - zlo[idx], zs) : (Q + ceildiv(-zlo[idx], zs));
      }
      // Test the 4 triangle small boxes [5/16, 6/16]^3 x [0, 1/32]^4: if any fails, box is still too wide.
      const int tris[4][3] = {{0,1,3}, {0,2,4}, {1,2,5}, {3,4,5}};
      for (int tr = 0; tr < 4; tr++) {
        PiBox tb{};
        for (int f = 0; f < 7; f++) { tb.lo[f] = 0; tb.hi[f] = CW / 64; }
        for (int j = 0; j < 3; j++) { tb.lo[tris[tr][j]] = 5 * CW / 16; tb.hi[tris[tr][j]] = 6 * CW / 16; }
        if (!tighten_pibox(tb)) continue;
        Form htr;
        if (!probe.build_pibox_form(tb, htr) || !(certify_pibox_taylor(htr, tb) || certify_pibox_convex_dual(htr, tb)))
          return false;
      }
    }
  }
   return cover_scale_range(sc, beta, b_max, 0, max_sdep);
}
