// Exact 64/128-bit integer 4-state asymmetric-rate certificate for Large Opposite Enclosures.
// Proves H_P >= 5.40001 (m(K)/|K| < 2700000/540001 < 5) for 3.8398 <= A <= 3.87.
#include <cassert>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <array>
#include <iostream>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using I = int64_t;
using W = __int128_t;

constexpr I S = 10000;
constexpr I STEP = 10;
constexpr I T_TARGET = 540001000;

I root3(W x) {
    if (x <= 0) return 0;
    I z = (I)cbrtl((long double)x);
    while (W(z)*z*z > x) --z;
    while (W(z+1)*(z+1)*(z+1) <= x) ++z;
    assert(z >= 0 && W(z)*z*z <= x && x < W(z+1)*(z+1)*(z+1));
    return z;
}

unordered_map<I, vector<I>> pt_cache;
const vector<I>& get_points(I V) {
    assert(V > 3 * S);
    auto it = pt_cache.find(V);
    if (it != pt_cache.end()) return it->second;
    vector<I> res;
    res.reserve((3*S - S)/STEP + 1);
    for (I x = S; x <= 3*S; x += STEP) {
        W arg = W(27) * x * x * (V - x) * S * S * S;
        res.push_back(root3(arg) / 2 + (x * x) / 2);
    }
    return pt_cache.emplace(V, move(res)).first->second;
}

I price(I A, I b, I c, I lo = S, I hi = 24000) {
    I V = A + 2 * c;
    if (V <= 3 * S) return -1000000000000000LL;
    const auto& P = get_points(V);
    I best = 1000000000000000000LL;
    int i_lo = (lo - S) / STEP;
    int i_hi = (hi - S) / STEP;
    for (int i = i_lo; i <= i_hi; ++i) {
        I v = P[i] + b * (S + i * STEP);
        if (v < best) best = v;
    }
    return best - (STEP * STEP + 7) / 8;
}

struct Col {
    int8_t xp=0, yp=0, xnf=0, ynf=0, xnr=0, ynr=0;
    bool operator<(const Col& o) const {
        return tie(xp,yp,xnf,ynf,xnr,ynr) < tie(o.xp,o.yp,o.xnf,o.ynf,o.xnr,o.ynr);
    }
    bool operator==(const Col& o) const {
        return tie(xp,yp,xnf,ynf,xnr,ynr) == tie(o.xp,o.yp,o.xnf,o.ynf,o.xnr,o.ynr);
    }
};
struct Pat {
    array<Col, 4> cols;
    int8_t np=0, nnf=0, nnr=0;
    bool operator<(const Pat& o) const { return tie(cols, np, nnf, nnr) < tie(o.cols, o.np, o.nnf, o.nnr); }
    bool operator==(const Pat& o) const { return tie(cols, np, nnf, nnr) == tie(o.cols, o.np, o.nnf, o.nnr); }
};

vector<Pat> build_patterns() {
    const int code_of[4] = {0, 1, 1, 2};
    vector<Pat> cur = {Pat{}};
    for (int i = 0; i < 4; ++i) {
        vector<Pat> rows_i;
        for (int s0 = 0; s0 < 4; ++s0)
        for (int s1 = 0; s1 < 4; ++s1)
        for (int s2 = 0; s2 < 4; ++s2) {
            int st[3] = {s0, s1, s2};
            int csum = code_of[s0] + code_of[s1] + code_of[s2];
            bool has_1R = (s0 == 2 || s1 == 2 || s2 == 2);
            int zc[4], p = 0;
            for (int j = 0; j < 4; ++j) zc[j] = (j == i) ? -1 : st[p++];
            Pat r{};
            if (csum >= 5) {
                r.np = 1;
                for (int j = 0; j < 4; ++j) { r.cols[j].xp = (zc[j] == 3); r.cols[j].yp = (zc[j] == 1 || zc[j] == 2); }
            } else if (!has_1R) {
                r.nnf = 1;
                for (int j = 0; j < 4; ++j) { r.cols[j].xnf = (zc[j] == 3); r.cols[j].ynf = (zc[j] == 1); }
            } else {
                r.nnr = 1;
                for (int j = 0; j < 4; ++j) { r.cols[j].xnr = (zc[j] == 3); r.cols[j].ynr = (zc[j] == 1 || zc[j] == 2); }
            }
            rows_i.push_back(r);
        }
        sort(rows_i.begin(), rows_i.end());
        rows_i.erase(unique(rows_i.begin(), rows_i.end()), rows_i.end());
        vector<Pat> nxt;
        nxt.reserve(cur.size() * rows_i.size());
        for (const auto& a : cur)
            for (const auto& b : rows_i) {
                Pat m{};
                for (int j = 0; j < 4; ++j) {
                    m.cols[j].xp  = a.cols[j].xp  + b.cols[j].xp;
                    m.cols[j].yp  = a.cols[j].yp  + b.cols[j].yp;
                    m.cols[j].xnf = a.cols[j].xnf + b.cols[j].xnf;
                    m.cols[j].ynf = a.cols[j].ynf + b.cols[j].ynf;
                    m.cols[j].xnr = a.cols[j].xnr + b.cols[j].xnr;
                    m.cols[j].ynr = a.cols[j].ynr + b.cols[j].ynr;
                }
                m.np = a.np + b.np; m.nnf = a.nnf + b.nnf; m.nnr = a.nnr + b.nnr;
                nxt.push_back(m);
            }
        sort(nxt.begin(), nxt.end());
        nxt.erase(unique(nxt.begin(), nxt.end()), nxt.end());
        cur = move(nxt);
    }
    for (auto& p : cur) sort(p.cols.begin(), p.cols.end());
    sort(cur.begin(), cur.end());
    cur.erase(unique(cur.begin(), cur.end()), cur.end());
    return cur;
}

bool check_interval(const vector<Pat>& pats, I A_lo, I A_hi, I d_s, I t_n, I t_d, I& worst_out) {
    I G0 = d_s / 4;
    I G1 = (d_s * t_n) / (4 * (2 * t_d - t_n));
    assert(G0 > 0 && G1 > 0 && G1 <= G0);
    assert(W(4) * (2 * t_d - t_n) * G1 <= W(d_s) * t_n);

    bool ok_w = false;
    for (I mu = 22800; mu <= 24200 && !ok_w; mu += 20) {
        I v1 = mu*(A_lo+3*S) - 3*S*A_lo + 3*price(A_lo,-mu,0,S,3*S) + price(A_lo,-mu,0,24000,3*S);
        I v2 = mu*(A_hi+3*S) - 3*S*A_hi + 3*price(A_hi,-mu,0,S,3*S) + price(A_hi,-mu,0,24000,3*S);
        if (min(v1, v2) >= T_TARGET) { ok_w = true; worst_out = min(worst_out, min(v1, v2)); }
    }
    if (!ok_w) return false;

    bool ok_d = false;
    for (I b = 2500; b <= 3500 && !ok_d; b += 50)
    for (I mu = 23300; mu <= 24200 && !ok_d; mu += 20) {
        I v1 = mu*(A_lo+3*S) - 3*S*A_lo + 3*price(A_lo,-mu,0) + price(A_lo,b-mu,-b) - b*d_s;
        I v2 = mu*(A_hi+3*S) - 3*S*A_hi + 3*price(A_hi,-mu,0) + price(A_hi,b-mu,-b) - b*d_s;
        if (min(v1, v2) >= T_TARGET) { ok_d = true; worst_out = min(worst_out, min(v1, v2)); }
    }
    if (!ok_d) return false;

    bool ok_t = false;
    for (I c = 4000; c <= 5200 && !ok_t; c += 50)
    for (I mu = 23200; mu <= 24100 && !ok_t; mu += 20) {
        I b_t = -((c * t_n + t_d - 1) / t_d);
        I v1 = mu*(A_lo+3*S) - 3*S*A_lo + 3*price(A_lo,-mu,0) + price(A_lo,b_t-mu,c);
        I v2 = mu*(A_hi+3*S) - 3*S*A_hi + 3*price(A_hi,-mu,0) + price(A_hi,b_t-mu,c);
        if (min(v1, v2) >= T_TARGET) { ok_t = true; worst_out = min(worst_out, min(v1, v2)); }
    }
    if (!ok_t) return false;

    struct Mult { I gp, gnf, gnr; };
    vector<Mult> mults;
    for (I gp : {G1, (G1 * 3) / 4, G1 / 2, I(0)})
    for (I gnf : {G1, min(G0, (G1 * 3) / 2), min(G0, G1 * 2), min(G0, G1 * 3), G0, G1 / 2, I(0)})
    for (I gnr : {G1, (G1 * 3) / 4, G1 / 2, I(0)})
        mults.push_back({gp, gnf, gnr});
    const I mus[] = {23600, 23500, 23700, 23400, 23800, 23300, 23900, 23200, 24000, 23100, 24100, 22950, 24250};

    for (const auto& p : pats) {
        bool ok = false;
        for (const auto& m : mults) {
            I zg = m.gp * p.np - m.gnf * p.nnf - m.gnr * p.nnr;
            I x[4], y[4];
            for (int j = 0; j < 4; ++j) {
                x[j] = m.gp * p.cols[j].xp - m.gnf * p.cols[j].xnf - m.gnr * p.cols[j].xnr;
                y[j] = m.gp * p.cols[j].yp - m.gnf * p.cols[j].ynf - m.gnr * p.cols[j].ynr;
            }
            for (I mu : mus) {
                I v1 = mu*(A_lo+3*S) - (3*S + zg)*A_lo;
                I v2 = mu*(A_hi+3*S) - (3*S + zg)*A_hi;
                for (int j = 0; j < 4; ++j) {
                    v1 += price(A_lo, x[j] + y[j] - mu, -y[j]);
                    v2 += price(A_hi, x[j] + y[j] - mu, -y[j]);
                }
                I vm = min(v1, v2);
                if (vm >= T_TARGET) { ok = true; worst_out = min(worst_out, vm); break; }
            }
            if (ok) break;
        }
        if (!ok) return false;
    }
    return true;
}

int main() {
    auto pats = build_patterns();
    assert(pats.size() == 38159);
    I worst = 1000000000000000LL;
    assert(check_interval(pats, 38400, 38700, 5900, 400, 1000, worst));
    assert(check_interval(pats, 38398, 38400, 5895, 400, 1000, worst));
    assert(worst >= T_TARGET);
    cout << "PASS far_4state: certified [38398/10000, 38700/10000] across 38159 4-state patterns, min_bound*10^8 = " << worst << "\n";
    return 0;
}
