// verify_certificates_R5.cpp
// Standalone Zero-Floating-Point Exact Integer Verifier for
// Minimum-Volume Enclosing Simplices in R^5.
//
// Compile:
//   g++ -O3 -std=c++17 -Wall -Wextra -Werror
//       -fsanitize=signed-integer-overflow -fno-sanitize-recover=all
//       verify_certificates_R5.cpp -o verify_certificates_R5
//
// Uses exclusively fixed-width exact integer arithmetic (int64_t, __int128_t,
// and an exact 4-limb unsigned 256-bit integer helper u256 for degree-10 checks),
// with zero float, double, long double, or <cmath>.

#include <cstdint>
#include <iostream>
#include <array>
#include <vector>
#include <algorithm>

using i64  = std::int64_t;
using u64  = std::uint64_t;
using i128 = __int128_t;
using u128 = unsigned __int128;

// Exact 256-bit unsigned integer for degree-10 polynomial & fifth-power checks
struct u256 {
    std::array<u64, 4> w{0, 0, 0, 0};

    static u256 from_u64(u64 v) { return u256{{v, 0, 0, 0}}; }
    static u256 from_u128(u128 v) {
        return u256{{static_cast<u64>(v), static_cast<u64>(v >> 64), 0, 0}};
    }
};

static bool u256_lt(const u256& a, const u256& b) {
    for (int i = 3; i >= 0; --i) {
        if (a.w[i] != b.w[i]) return a.w[i] < b.w[i];
    }
    return false;
}

static u256 u256_add(const u256& a, const u256& b) {
    u256 r;
    u128 carry = 0;
    for (int i = 0; i < 4; ++i) {
        u128 s = static_cast<u128>(a.w[i]) + b.w[i] + carry;
        r.w[i] = static_cast<u64>(s);
        carry = s >> 64;
    }
    return r;
}

static u256 u256_mul_u64(const u256& a, u64 b) {
    u256 r;
    u128 carry = 0;
    for (int i = 0; i < 4; ++i) {
        u128 p = static_cast<u128>(a.w[i]) * b + carry;
        r.w[i] = static_cast<u64>(p);
        carry = p >> 64;
    }
    return r;
}

static u256 u256_mul(const u256& a, const u256& b) {
    u256 r;
    for (int i = 0; i < 4; ++i) {
        u128 carry = 0;
        for (int j = 0; i + j < 4; ++j) {
            u128 p = static_cast<u128>(a.w[i]) * b.w[j] + r.w[i + j] + carry;
            r.w[i + j] = static_cast<u64>(p);
            carry = p >> 64;
        }
    }
    return r;
}

static u256 u256_pow(u64 base, int exp) {
    u256 r = u256::from_u64(1);
    for (int i = 0; i < exp; ++i) r = u256_mul_u64(r, base);
    return r;
}

static i128 ipow4(i128 x) {
    i128 x2 = x * x;
    return x2 * x2;
}

static i128 ipow5(i128 x) {
    return ipow4(x) * x;
}

// Conservative integer floor of fifth root: largest r >= 0 with r^5 <= n (n >= 0).
static i64 isqrt5_floor(i128 n) {
    if (n <= 0) return 0;
    i64 lo = 0, hi = 40000000LL; // (4e7)^5 = 1.024e38 < 2^127 - 1
    while (lo < hi) {
        i64 mid = lo + (hi - lo + 1) / 2;
        i128 m2 = static_cast<i128>(mid) * mid;
        i128 m4 = m2 * m2;
        if (m4 > n / mid) {
            hi = mid - 1;
        } else {
            lo = mid;
        }
    }
    return lo;
}

// Bareiss exact integer determinant for n x n integer matrices (zero division truncation)
static i64 exact_det5(std::array<std::array<i128, 5>, 5> M) {
    i128 sign = 1;
    i128 prev = 1;
    for (int k = 0; k < 5; ++k) {
        int piv = -1;
        for (int i = k; i < 5; ++i) {
            if (M[i][k] != 0) { piv = i; break; }
        }
        if (piv < 0) return 0;
        if (piv != k) {
            std::swap(M[piv], M[k]);
            sign = -sign;
        }
        for (int i = k + 1; i < 5; ++i) {
            for (int j = k + 1; j < 5; ++j) {
                M[i][j] = (M[k][k] * M[i][j] - M[i][k] * M[k][j]) / prev;
            }
            M[i][k] = 0;
        }
        prev = M[k][k];
    }
    return static_cast<i64>(sign * M[4][4]);
}

// ============================================================================
// PART 1: Exact Integer Verification of Analytic, Algebraic & Discrete Theorems
// ============================================================================
// Part 1B. Outward enclosures of the envelope on a narrow root bracket.
// All scaled powers lie in [0,D]. Products before division are <= D^2.
// Cross multiplication below stays below 2000 * D^2 * 10^6 < 2^111.
static constexpr bool envelope_above(i128 millionths) {
    constexpr i128 D = 1000000000000LL;
    constexpr i128 a = 887236160300LL, b = 887236160400LL;
    auto power = [=](i128 x, int n, bool up) {
        i128 y = D;
        for (int k = 0; k < n; ++k)
            y = (y*x + (up ? D-1 : 0)) / D;
        return y;
    };
    auto poly = [=](i128 x, bool up) {
        return 48*power(x,10,up) - 40*power(x,6,!up)
             - 54*power(x,5,!up) - 15*x + 48*D;
    };
    if (poly(a,false) <= 0 || poly(b,true) >= 0) return false;
    const i128 f = 24*D + 5*a - 6*power(b,5,true);
    const i128 g =  6*D - 5*b + 6*power(a,5,false);
    return f > 0 && g > 0 && 2*f*g*1000000 > millionths*25*b*b;
}
static_assert(envelope_above(12422159));
static_assert(!envelope_above(12422160));


static bool verify_analytic_and_discrete() {
    std::cout << "[Part 1] Verifying exact integer bounds for analytic & discrete theorems...\n";

    // 1A. 30-Gap / 7776-Arborescence Theorem:
    // H(K) >= 5 * 24^(1/5) in (9.440875, 9.440876), v_5 <= 625 / 24^(1/5) < 331.007451.
    // Check 9440875^5 < 3125 * 24 * 10^30 < 9440876^5 using u256:
    const u256 mid_1a = u256_mul_u64(u256_pow(1000000ULL, 5), 75000ULL);
    const u256 lo_1a  = u256_pow(9440875ULL, 5);
    const u256 hi_1a  = u256_pow(9440876ULL, 5);
    if (!(u256_lt(lo_1a, mid_1a) && u256_lt(mid_1a, hi_1a) &&
          u256_lt(u256_pow(625000000ULL, 5),
                  u256_mul_u64(u256_pow(331007451ULL, 5), 24)))) {
        std::cerr << "FAIL: 30-Gap radical check failed.\n";
        return false;
    }
    std::cout << "  [OK] 30-Gap theorem: 5 * 24^(1/5) in (9.440875, 9.440876)\n"
              << "       => v_5 <= 625 / 24^(1/5) < 331.007451.\n";

    // 1B. Global Unrestricted Six-Section Envelope Psi_opt(s):
    // Psi_opt(s) = 2 * (24 + 5*s - 6*s^5) * (6 - 5*s + 6*s^5) / (25 * s^2),
    // d/ds Psi_opt(s) = -12 * P_10(s) / (25 * s^3) where
    //   P_10(s) = 48*s^10 - 40*s^6 - 54*s^5 - 15*s + 48.
    // On s in [0, 1], 40*s^6 + 54*s^5 + 15*s is strictly increasing, and verify P_10(s)
    // crosses zero strictly inside (s_lo, s_hi) = (887236 / 10^6, 887237 / 10^6):
    // For S = 10^6 * s, D = 10^6:
    //   pos(S) = 48 * S^10 + 48 * D^10
    //   neg(S) = 40 * S^6 * D^4 + 54 * S^5 * D^5 + 15 * S * D^9.
    const u64 D = 1000000ULL;
    auto eval_P10_sign = [&](u64 S) -> int {
        u256 pos = u256_add(u256_mul_u64(u256_pow(S, 10), 48ULL),
                            u256_mul_u64(u256_pow(D, 10), 48ULL));
        u256 t1 = u256_mul_u64(u256_mul(u256_pow(S, 6), u256_pow(D, 4)), 40ULL);
        u256 t2 = u256_mul_u64(u256_mul(u256_pow(S, 5), u256_pow(D, 5)), 54ULL);
        u256 t3 = u256_mul_u64(u256_mul(u256::from_u64(S), u256_pow(D, 9)), 15ULL);
        u256 neg = u256_add(u256_add(t1, t2), t3);
        if (u256_lt(neg, pos)) return +1; // P_10 > 0 => Psi_opt' < 0
        if (u256_lt(pos, neg)) return -1; // P_10 < 0 => Psi_opt' > 0
        return 0;
    };
    const u64 S_lo = 887236ULL;
    const u64 S_hi = 887237ULL;
    if (!(eval_P10_sign(S_lo) == +1 && eval_P10_sign(S_hi) == -1)) {
        std::cerr << "FAIL: Degree-10 envelope root s_* bracket failed.\n";
        return false;
    }
    if (!envelope_above(12422159)) {
        std::cerr << "FAIL: Envelope lower bound Psi_opt(s_*) > 12422159/10^6 failed.\n";
        return false;
    }
    std::cout << "  [OK] Global unrestricted six-section envelope root s_* in (0.887236, 0.887237)\n"
              << "       => H(K) >= H_2(K) > 12422159 / 10^6 = 12.422159\n"
              << "       => v_5 <= 3125000000 / 12422159 < 251.566576.\n";

    // 1C. Large opposite-enclosure thresholds via Psi_0(A):
    // - At A = 7 (nu <= 5/7): m = 2, u = 5, v = 2 => Psi_0(7) = 49 + 3*(-28 + 4 + 5*(5*16)^(1/5)) = 15*(80)^(1/5) - 23!
    //   Check 15*(80)^(1/5) - 23 > 13033733 / 10^6 <=> (15 * 10^6)^5 * 80 > (36033733)^5:
    const u256 lhs_A7 = u256_mul_u64(u256_pow(15000000ULL, 5), 80ULL);
    const u256 rhs_A7 = u256_pow(36033733ULL, 5);
    if (!u256_lt(rhs_A7, lhs_A7)) {
        std::cerr << "FAIL: Psi_0(7) check failed.\n";
        return false;
    }
    // - At A = 10 (nu <= 1/2): m = 5/2, u = 15/2, v = 5/2 => Psi_0(10) = 100 + 3*(-50 + 25/4 + (25/2)*(3)^(1/5)) = (75/2)*3^(1/5) - 125/4!
    //   Check (75/2)*3^(1/5) - 125/4 > 15464910 / 10^6 <=> (150 * 10^6)^5 * 3 > (4 * 15464910 + 125 * 10^6)^5 = (186859640)^5:
    const u256 lhs_A10 = u256_mul_u64(u256_pow(150000000ULL, 5), 3ULL);
    const u256 rhs_A10 = u256_pow(186859640ULL, 5);
    // Also check the ratio directly. For t = 202070364/10^6,
    // 3125/t < Psi_0(10) iff 12500+125*t < 150*t*3^(1/5).
    constexpr u64 t10 = 202070364ULL;
    if (!u256_lt(rhs_A10, lhs_A10) ||
        !u256_lt(u256_pow(12500*D + 125*t10, 5),
                 u256_mul_u64(u256_pow(150*t10, 5), 3))) {
        std::cerr << "FAIL: Psi_0(10) check failed.\n";
        return false;
    }
    std::cout << "  [OK] Large opposite-enclosure bounds: nu <= 5/7 => H_2 > 13.033733 (rho_5 < 239.762469);\n"
              << "       nu <= 1/2 => H_2 > 15.464910 (rho_5 < 202.070364).\n";

    // 1D. Equal opposite-enclosure (nu = 1) exact saddle root r_* in (0.824491, 0.824492):
    // Unique root in (0, 5/3) of (5 - r)^4 * (5/3 - r) = 256 <=> (5 - r)^4 * (5 - 3*r) = 768.
    const u256 target_1d = u256_mul_u64(u256_pow(D, 5), 768ULL);
    const u64 R_lo = 824491ULL;
    const u64 R_hi = 824492ULL;
    const u256 val_lo = u256_mul_u64(u256_pow(5 * D - R_lo, 4), 5 * D - 3 * R_lo);
    const u256 val_hi = u256_mul_u64(u256_pow(5 * D - R_hi, 4), 5 * D - 3 * R_hi);
    if (!(u256_lt(target_1d, val_lo) && u256_lt(val_hi, target_1d))) {
        std::cerr << "FAIL: Equal opposite-enclosure quintic root r_* bracket failed.\n";
        return false;
    }
    // 25 - 15 * r_*^2 > 25 - 15 * (824492 / 10^6)^2:
    const i64 h2_nu1_1e12 = 25000000000000LL - 15LL * static_cast<i64>(R_hi) * static_cast<i64>(R_hi);
    if (!(h2_nu1_1e12 > 14803194000000LL)) {
        std::cerr << "FAIL: 25 - 15*r_*^2 lower bound failed.\n";
        return false;
    }
    std::cout << "  [OK] Equal opposite-enclosure quintic root r_* in (0.824491, 0.824492)\n"
              << "       => H_2(K) >= 25 - 15*r_*^2 > 14.803194 > 7401/500\n"
              << "       => rho_5(K) <= 3125 / (25 - 15*r_*^2) < 211.1031.\n";

    // 1E. Centrally Symmetric Self-Dual Atomic 20-Triple Theorem & Exhaustive 7,570 Digraph Check:
    // Verify (50/3) * 3^(1/5) in (20.762182, 20.762183) <=> (50 * 10^6)^5 * 3 vs (3 * 20762182)^5:
    const u256 lhs_sym = u256_mul_u64(u256_pow(50000000ULL, 5), 3ULL);
    const u256 rhs_sym_lo = u256_pow(3ULL * 20762182ULL, 5);
    const u256 rhs_sym_hi = u256_pow(3ULL * 20762183ULL, 5);
    if (!(u256_lt(rhs_sym_lo, lhs_sym) && u256_lt(lhs_sym, rhs_sym_hi) &&
          u256_lt(u256_pow(375*D, 5),
                  u256_mul_u64(u256_pow(2*150514044ULL, 5), 3)))) {
        std::cerr << "FAIL: Symmetric atomic 20-triple radical check failed.\n";
        return false;
    }
    // Exhaustively enumerate ALL 2-regular zero-diagonal {0,1}-matrices B in {0,1}^{6x6}
    // and verify |det((I_6 + B)|_{1^perp})| <= 3!
    // Note: For M = I_6 + B with row sums 3 and col sums 3, in basis (n_1..n_5) (using n_0 = -(n_1+..+n_5)),
    // row r (r = 1..5) of U = M N has entry j (j = 1..5) equal to M_{r,j} - M_{r,0}!
    std::vector<std::array<int, 6>> row_cands[6];
    for (int r = 0; r < 6; ++r) {
        for (int a = 0; a < 6; ++a) {
            if (a == r) continue;
            for (int b = a + 1; b < 6; ++b) {
                if (b == r) continue;
                std::array<int, 6> v{0,0,0,0,0,0};
                v[a] = 1; v[b] = 1;
                row_cands[r].push_back(v);
            }
        }
    }
    std::array<int, 6> col_sum{0,0,0,0,0,0};
    std::array<std::array<int, 6>, 6> B_cur{};
    i64 digraph_count = 0;
    i64 max_digraph_det = 0;
    auto dfs_digraph = [&](auto& self, int r) -> void {
        if (r == 6) {
            for (int c = 0; c < 6; ++c) if (col_sum[c] != 2) return;
            ++digraph_count;
            std::array<std::array<i128, 5>, 5> U5{};
            for (int i = 1; i <= 5; ++i) {
                int m_i0 = B_cur[i][0];
                for (int j = 1; j <= 5; ++j) {
                    int m_ij = (i == j ? 1 : 0) + B_cur[i][j];
                    U5[i - 1][j - 1] = m_ij - m_i0;
                }
            }
            i64 d = exact_det5(U5);
            if (d < 0) d = -d;
            if (d > max_digraph_det) max_digraph_det = d;
            return;
        }
        int rem = 6 - r;
        for (const auto& v : row_cands[r]) {
            bool ok = true;
            for (int c = 0; c < 6; ++c) {
                int ns = col_sum[c] + v[c];
                if (ns > 2 || ns + (rem - 1) < 2) { ok = false; break; }
            }
            if (ok) {
                for (int c = 0; c < 6; ++c) col_sum[c] += v[c];
                B_cur[r] = v;
                self(self, r + 1);
                for (int c = 0; c < 6; ++c) col_sum[c] -= v[c];
            }
        }
    };
    dfs_digraph(dfs_digraph, 0);
    if (!(digraph_count == 7570 && max_digraph_det == 3)) {
        std::cerr << "FAIL: 2-regular digraph enumeration mismatch.\n";
        return false;
    }
    std::cout << "  [OK] Exhaustively checked all " << digraph_count
              << " two-regular 6-vertex digraphs: sharp max |det_n| = " << max_digraph_det << "\n"
              << "       => H_{1,2}(K) >= (50/3)*3^(1/5) in (20.762182, 20.762183)\n"
              << "       => v_5^{sym} <= 375 / (2 * 3^(1/5)) < 150.514044.\n";

    // 1F. Certified rational floors for 6D Pentagon + Five-Tilts branch-and-bound:
    //   S_{sigma,0} = (25/2)*2^(1/5) - 10 >= 4358729 / 10^6 <=> (28717458)^5 <= (25 * 10^6)^5 * 2 * 32 = 64 * 25^5 * 10^30?
    //   Wait: (4358729/10^6 + 10) * (2/25) = 14358729 / (12500000) <= 2^(1/5) <=> 14358729^5 <= 2 * 12500000^5!
    if (!u256_lt(u256_pow(14358729ULL, 5), u256_mul_u64(u256_pow(12500000ULL, 5), 2ULL))) {
        std::cerr << "FAIL: S0_LOW <= (25/2)*2^(1/5) - 10 check failed.\n";
        return false;
    }
    //   W5 = 10*(3/2)^(1/5) - 5 >= 5844717 / 10^6 <=> (10844717 / 10^7)^5 <= 3/2 <=> 2 * 10844717^5 <= 3 * 10000000^5!
    if (!u256_lt(u256_mul_u64(u256_pow(10844717ULL, 5), 2ULL),
                 u256_mul_u64(u256_pow(10000000ULL, 5), 3ULL))) {
        std::cerr << "FAIL: W5_LOW <= 10*(3/2)^(1/5) - 5 check failed.\n";
        return false;
    }

    // 1G. Exact 5-Orthoplex B_1^5 Primal & Polar Integer Certificates:
    //   Primal edge-midpoint matrix U_orth5 (sum = 0, sum ||u_i||_inf = 20):
    std::array<std::array<i128, 5>, 5> U_orth5{{
        {{-4,  4, -2,  4,  2}},
        {{ 3,  3,  3, -3, -3}},
        {{-3, -3,  3, -3, -3}},
        {{-2,  2, -4, -4,  4}},
        {{ 3, -3, -3,  3, -3}}
    }};
    i64 det_orth5 = exact_det5(U_orth5);
    if (det_orth5 < 0) det_orth5 = -det_orth5;
    if (det_orth5 != 7776) {
        std::cerr << "FAIL: |det(U_orth5)| != 7776.\n";
        return false;
    }
    //   Polar exhaustive check across all C(31, 5) = 169,911 nonzero 5x5 {0,1}-matrices: max |det| = 5!
    i64 max_det01 = 0;
    i64 bin_count = 0;
    for (int a = 1; a <= 27; ++a)
    for (int b = a + 1; b <= 28; ++b)
    for (int c = b + 1; c <= 29; ++c)
    for (int d = c + 1; d <= 30; ++d)
    for (int e = d + 1; e <= 31; ++e) {
        ++bin_count;
        int masks[5] = {a, b, c, d, e};
        std::array<std::array<i128, 5>, 5> M01{};
        for (int r = 0; r < 5; ++r)
            for (int col = 0; col < 5; ++col)
                M01[r][col] = (masks[r] >> col) & 1;
        i64 dv = exact_det5(M01);
        if (dv < 0) dv = -dv;
        if (dv > max_det01) max_det01 = dv;
    }
    if (!(bin_count == 169911 && max_det01 == 5)) {
        std::cerr << "FAIL: Binary 5x5 determinant check failed.\n";
        return false;
    }
    std::cout << "  [OK] 5-Orthoplex B_1^5 exact integer certificates:\n"
              << "       Primal |det(U_orth5)| = 7776 = 6^5 => rho_5(B_1^5) <= 3125/243 = (5/3)^5;\n"
              << "       Polar max |det| across all " << bin_count << " binary 5x5 matrices = 5 (|det H_6| <= 160)\n"
              << "       => rho_5(B_1^5) >= 729/80 = 9.1125.\n\n";
    return true;
}

// ============================================================================
// PART 2: Zero-FPU 128-Bit Integer 6D Separately-Concave Pentagon + Five-Tilts
//         Branch-and-Bound Certificate on H_2^{sym}(K) >= 15 in R^5
// ============================================================================
static constexpr i64 G = 65536LL;     // 2^16 dyadic grid
static constexpr i64 M = 10000LL;     // multiplier denominator
static constexpr i64 K_ROOT = 100LL;  // 5th-root precision scale (K_ROOT^5 = 10^10)
static constexpr i128 G2 = static_cast<i128>(G) * G;
static constexpr i128 TARGET_H2_SYM = static_cast<i128>(15 * M) * G2; // H_2 >= 15

struct SBox6 {
    std::array<i64, 6> lo;
    std::array<i64, 6> hi;
};

static bool tighten_sbox6(SBox6& b) {
    for (int i = 1; i < 6; ++i) if (b.lo[i] < b.lo[i - 1]) b.lo[i] = b.lo[i - 1];
    for (int i = 4; i >= 0; --i) if (b.hi[i] > b.hi[i + 1]) b.hi[i] = b.hi[i + 1];
    for (int i = 0; i < 6; ++i) if (b.lo[i] > b.hi[i]) return false;

    const i128 GF = 4096LL;
    const i128 GF4 = ipow4(GF);
    const i128 GF8 = GF4 * GF4;
    i128 min_sum = 0;
    for (int i = 0; i < 6; ++i) {
        i128 lof = b.lo[i] / 16; // conservative floor <= s_i * 4096
        i128 denom = ipow4(5 * GF - lof);
        i128 t_rcap = (static_cast<i128>(256) * GF8) / denom;
        i128 term1 = GF4;
        i128 term2 = lof * (GF * GF * GF) + t_rcap;
        min_sum += (term1 > term2) ? term1 : term2;
    }
    return min_sum <= static_cast<i128>(10) * GF4;
}

static bool verify_box6_multipliers(
    const SBox6& box,
    i64 c_m, i64 beta_m,
    const std::array<i64, 6>& gam_m,
    const std::array<i64, 6>& lam_m,
    i64 b_m
) {
    if (c_m < M / 2 || c_m > M || beta_m < 0) return false;
    const i64 w2c_m = 2 * c_m - M;
    i64 bij_m[6][6] = {};
    for (int i = 0; i < 6; ++i) {
        if (gam_m[i] < 0 || lam_m[i] < 0 || b_m <= 3 * gam_m[i]) return false;
        if (c_m + lam_m[i] > 75000LL || b_m > 75000LL) return false;
        for (int j = i + 1; j < 6; ++j) {
            i64 x = beta_m + gam_m[i] + gam_m[j];
            if (x > w2c_m) return false;
            bij_m[i][j] = x;
        }
    }

    i128 cst = static_cast<i128>(10 * M) * G2
             + (static_cast<i128>(beta_m) * 4358729LL * G2) / 1000000LL
             - static_cast<i128>(10 * b_m) * G2;

    const i128 K5 = ipow5(K_ROOT);
    for (int i = 0; i < 6; ++i) {
        cst += (static_cast<i128>(gam_m[i]) * 5844717LL * G2) / 1000000LL;
        cst -= static_cast<i128>(5 * lam_m[i]) * G2;
        i128 rad = static_cast<i128>(3125) * K5
                 * ipow4(c_m + lam_m[i])
                 * static_cast<i128>(b_m - 3 * gam_m[i]);
        i64 qi = isqrt5_floor(rad);
        cst += (static_cast<i128>(qi) * G2) / K_ROOT;
    }

    // Check all 2^6 = 64 vertices of the 6D box in exact units of 1 / (M * G^2):
    for (int mask = 0; mask < 64; ++mask) {
        i64 sg[6];
        for (int i = 0; i < 6; ++i) sg[i] = (mask & (1 << i)) ? box.hi[i] : box.lo[i];
        i128 val = cst;
        for (int i = 0; i < 6; ++i) {
            i64 coeff = b_m - 4 * c_m + lam_m[i] - 3 * gam_m[i];
            val += static_cast<i128>(coeff) * sg[i] * G;
        }
        if (w2c_m > 0) {
            for (int i = 0; i < 6; ++i) {
                for (int j = i + 1; j < 6; ++j) {
                    i64 mg = (sg[i] < sg[j]) ? sg[i] : sg[j];
                    i64 Mg = (sg[i] < sg[j]) ? sg[j] : sg[i];
                    i64 bm_ij = bij_m[i][j];
                    i128 cost_ij;
                    if (static_cast<i128>(bm_ij) * G <= static_cast<i128>(Mg) * w2c_m) {
                        cost_ij = static_cast<i128>(G - mg)
                                * (static_cast<i128>(w2c_m) * (G - Mg) + static_cast<i128>(bm_ij) * G);
                    } else {
                        cost_ij = static_cast<i128>(G)
                                * (static_cast<i128>(w2c_m) * (G - mg - Mg) + static_cast<i128>(bm_ij) * G);
                    }
                    val -= cost_ij;
                }
            }
        }
        if (val < TARGET_H2_SYM) return false;
    }
    return true;
}

static bool certify_sbox6(const SBox6& box) {
    i64 sm[6], sum_sm = 0;
    for (int i = 0; i < 6; ++i) { sm[i] = (box.lo[i] + box.hi[i]) / 2; sum_sm += sm[i]; }
    i64 rem_G = 10 * G - sum_sm;
    if (rem_G <= G / 20) return false;

    {
        std::array<i64, 6> z = {0,0,0,0,0,0};
        static constexpr i64 b_half[] = {2500, 3500, 4800, 6500, 8800, 12000, 16000};
        for (i64 bm : b_half) if (verify_box6_multipliers(box, 5000, 0, z, z, bm)) return true;
    }

    static constexpr i64 c_list[]  = {10000, 8800, 7500};
    static constexpr i64 bf_list[] = {80, 65, 45, 0};
    static constexpr i64 gb_list[] = {0, 1200, 2400};
    static constexpr i64 ls_list[] = {0, 5000, 18000, 55000};

    for (i64 cm : c_list) {
        i64 w2c = 2 * cm - M;
        for (i64 bf : bf_list) {
            i64 betam = (w2c * bf) / 100;
            for (i64 gb : gb_list) {
                std::array<i64, 6> gam = {0,0,0,0,0,0};
                if (gb > 0) {
                    i64 room = ((w2c - betam) * 49) / 100;
                    gam[0] = (room < gb) ? room : gb;
                    if (sm[1] * 100 < 76 * G) { i64 g1 = (gb * 7) / 10; gam[1] = (room < g1) ? room : g1; }
                }
                i64 max_g = 0;
                for (int i = 0; i < 6; ++i) if (gam[i] > max_g) max_g = gam[i];

                for (i64 ls : ls_list) {
                    std::array<i64, 6> lam = {0,0,0,0,0,0};
                    i64 sum_q45 = 0;
                    for (int i = 0; i < 6; ++i) {
                        if (ls > 0 && sm[i] * 100 > 75 * G) {
                            i128 num = static_cast<i128>(ls) * ipow4(sm[i]);
                            i64 li = static_cast<i64>(num / (G2 * G2));
                            if (cm + li > 74000) li = 74000 - cm;
                            lam[i] = li;
                        }
                        i128 r5 = static_cast<i128>(10000000000LL) * ipow4(cm + lam[i]);
                        sum_q45 += isqrt5_floor(r5);
                    }
                    i64 R_1000 = static_cast<i64>((static_cast<i128>(sum_q45) * G * 1000LL) / (static_cast<i128>(158489LL) * rem_G));
                    i64 rt4 = 1;
                    while ((rt4 + 1) * (rt4 + 1) * (rt4 + 1) * (rt4 + 1) <= R_1000 * 10LL) ++rt4;
                    i64 b_base = R_1000 * rt4;
                    if (b_base < 1000) b_base = 1000;

                    static constexpr i64 mp_list[] = {92, 104, 118, 136};
                    for (i64 mp : mp_list) {
                        i64 bm = (b_base * mp) / 100 + (3 * max_g) / 2;
                        if (bm <= 3 * max_g + 500) bm = 3 * max_g + 500;
                        if (bm > 74000) bm = 74000;
                        if (verify_box6_multipliers(box, cm, betam, gam, lam, bm)) return true;
                    }
                }
            }
        }
    }
    return false;
}

struct CertStats6 {
    i64 nodes = 0;
    i64 pruned_infeasible = 0;
    i64 certified_leaves = 0;
    int max_depth = 0;
};

static bool verify_tree6(SBox6 b, int depth, CertStats6& st) {
    ++st.nodes;
    if (depth > st.max_depth) st.max_depth = depth;
    if (!tighten_sbox6(b)) {
        ++st.pruned_infeasible;
        return true;
    }
    if (certify_sbox6(b)) {
        ++st.certified_leaves;
        return true;
    }
    if (depth >= 36) return false;

    int best_i = -1;
    i64 max_w = 0;
    for (int i = 0; i < 6; ++i) {
        i64 w = b.hi[i] - b.lo[i];
        if (w > max_w) { max_w = w; best_i = i; }
    }
    if (best_i < 0 || max_w <= 1) return false;

    i64 mid = (b.lo[best_i] + b.hi[best_i]) / 2;
    SBox6 bL = b, bR = b;
    bL.hi[best_i] = mid;
    bR.lo[best_i] = mid;
    return verify_tree6(bL, depth + 1, st) && verify_tree6(bR, depth + 1, st);
}

int main() {
    std::cout << "====================================================================\n"
              << "Exact Zero-FPU Integer Verifier for Enclosing 5-Simplices in R^5\n"
              << "====================================================================\n\n";

    if (!verify_analytic_and_discrete()) {
        return 1;
    }

    std::cout << "[Part 2] Running zero-FPU 128-bit integer 6D separately-concave\n"
              << "         Pentagon + Five-Tilts branch-and-bound for H_2^{sym}(K)...\n";

    SBox6 root{{0, 0, 0, 0, 0, 0}, {G, G, G, G, G, G}};
    CertStats6 st;
    if (!verify_tree6(root, 0, st)) {
        std::cerr << "FAIL: 6D branch-and-bound failed to certify H_2 >= 15.\n";
        return 1;
    }

    std::cout << "  [OK] Certified H_2(K) >= 15 across all ordered\n"
              << "       6-tuples 0 <= s_0 <= s_1 <= s_2 <= s_3 <= s_4 <= s_5 <= 1!\n"
              << "       Total tree nodes visited : " << st.nodes << "\n"
              << "       Infeasible boxes pruned  : " << st.pruned_infeasible << "\n"
              << "       Certified terminal boxes : " << st.certified_leaves << "\n"
              << "       Maximum tree depth       : " << st.max_depth << " (dyadic grid G = " << G << ")\n"
              << "       => H_2-level symmetric bound: rho_5 <= 3125 / 15 = 625 / 3 = 208.333333...\n"
              << "       (Superseded globally by Part 1E self-dual atomic H_{1,2} >= (50/3)*3^(1/5)\n"
              << "        => v_5^{sym} <= 375 / (2 * 3^(1/5)) = 150.51404283...)\n\n"
              << "ALL EXACT INTEGER CERTIFICATES PASSED SUCCESSFULLY.\n";
    return 0;
}
