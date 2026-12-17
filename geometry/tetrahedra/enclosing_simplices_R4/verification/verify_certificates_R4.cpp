// verify_certificates_R4.cpp
// Standalone Zero-Floating-Point Exact 128-Bit Integer Verifier for
// Improved Minimum-Volume Enclosing Simplex Bounds in R^4.
//
// Compile:
//   g++ -O3 -std=c++17 -Wall -Wextra -Werror
//       -fsanitize=signed-integer-overflow -fno-sanitize-recover=all
//       verify_certificates_R4.cpp -o verify_certificates_R4
//
// Uses exclusively int64_t and __int128_t arithmetic (zero float/double/cmath).

#include <cstdint>
#include <iostream>
#include <array>
#include <algorithm>

using i64  = std::int64_t;
using i128 = __int128_t;

static i128 ipow4(i128 x) {
    i128 x2 = x * x;
    return x2 * x2;
}

static i128 ipow3(i128 x) {
    return x * x * x;
}

// Conservative integer floor of fourth root: returns largest r >= 0 with r^4 <= n (for n >= 0).
static i64 isqrt4_floor(i128 n) {
    if (n <= 0) return 0;
    i64 lo = 0, hi = 2000000000LL; // (2e9)^4 = 1.6e37 < 2^127
    while (lo < hi) {
        i64 mid = lo + (hi - lo + 1) / 2;
        i128 m2 = static_cast<i128>(mid) * static_cast<i128>(mid);
        // Guard overflow: if m2 > 1.3e19, m2*m2 could exceed 2^127-1 (~1.7014e38)
        if (m2 > 1300000000000000000LL || m2 * m2 > n) {
            hi = mid - 1;
        } else {
            lo = mid;
        }
    }
    return lo;
}

// ============================================================================
// PART 1: Exact Integer Verification of Pure Analytic Radical & Root Theorems
// ============================================================================
static bool verify_analytic_constants() {
    std::cout << "[Part 1] Verifying exact integer bounds for analytic theorems...\n";

    // 1A. Global unrestricted Theorem (kappa = 1/19):
    // H_2(K) >= (8/19)*(54 * 41^3)^(1/4) - 984/95.
    // Check > 8135758 / 10^6 (and hence > 1627 / 200 = 8.135):
    // Equivalent to: (8/19)*(3721734)^(1/4) > 8135758/10^6 + 984/95
    // Multiply by 95 * 10^6:
    //   40 * 10^6 * (3721734)^(1/4) > 95 * 8135758 + 984 * 10^6 = 772897010 + 984000000 = 1756897010.
    const i128 rad_unrest = static_cast<i128>(54) * 41 * 41 * 41; // 3,721,734
    const i128 lhs_1a = ipow4(40000000LL) * rad_unrest;
    const i128 rhs_1a = ipow4(95LL * 8135758LL + 984000000LL);
    if (!(lhs_1a > rhs_1a)) {
        std::cerr << "FAIL: Global unrestricted radical lower check failed.\n";
        return false;
    }
    // Also upper bracket < 8135759 / 10^6 to confirm 7-digit accuracy:
    const i128 rhs_1a_hi = ipow4(95LL * 8135759LL + 984000000LL);
    if (!(lhs_1a < rhs_1a_hi)) {
        std::cerr << "FAIL: Global unrestricted radical upper bracket failed.\n";
        return false;
    }
    std::cout << "  [OK] Continuous estimate at kappa=1/19: (8/19)*(54*41^3)^(1/4) - 984/95 in "
              << "(8.135758, 8.135759) > 1627/200 = 8.135\n"
              << "       => v_4 <= 6080 / (10*(54*41^3)^(1/4) - 246) < 31.466029 < 51200/1627.\n";

    // 1B. Unrestricted large opposite-enclosure (nu <= 8/9, A >= 9/2):
    // H_2(K) >= (137564)^(1/4) - 2155/200.
    // The six-place bracket alone does not imply the stated ratio.
    // The largest fourth power here is below 2^124.
    const i128 lhs_1b = ipow4(100000000LL) * 137564LL;
    const i128 rhs_1b_lo = ipow4(848366589LL + 1077500000LL);
    const i128 rhs_1b_hi = ipow4(848366590LL + 1077500000LL);
    if (!(lhs_1b > rhs_1b_lo && lhs_1b < rhs_1b_hi &&
          848366589LL * 30175635LL > 256LL * 100000000LL * 1000000LL)) {
        std::cerr << "FAIL: Large opposite-enclosure radical bracket failed.\n";
        return false;
    }
    std::cout << "  [OK] Large opposite enclosure (nu <= 8/9): (137564)^(1/4) - 2155/200 in "
              << "(8.48366589, 8.48366590) > 169/20 = 8.45\n"
              << "       => rho_4(K) < 30.175635.\n";

    // 1C. Equal opposite-enclosure (nu = 1) & pure analytic symmetric bound:
    // Unique root r_* in (0, 1) of 3*(8/5 - r)^(-1/3) + r = 4, i.e.,
    //   27 = (4 - r)^3 * (8/5 - r).
    // Multiply by 5 * 10^24 with R = 10^6 * r:
    //   135 * 10^24 vs (4*10^6 - R)^3 * (8*10^6 - 5*R).
    // Note (4 - r)^3 * (8/5 - r) is strictly decreasing on r in [0, 8/5].
    const i128 target_1c = static_cast<i128>(135) * 1000000000000LL * 1000000000000LL;
    const i64 R_lo = 786424LL;
    const i64 R_hi = 786425LL;
    const i128 val_lo = ipow3(4000000LL - R_lo) * (8000000LL - 5LL * R_lo);
    const i128 val_hi = ipow3(4000000LL - R_hi) * (8000000LL - 5LL * R_hi);
    if (!(val_lo > target_1c && val_hi < target_1c)) {
        std::cerr << "FAIL: Equal opposite-enclosure r_* bracket failed.\n";
        return false;
    }
    // Hence 16 - 10 * r_*^2 > 16 - 10 * (786425 / 10^6)^2:
    // In units of 10^-12: 16*10^12 - 10 * 786425^2 = 16000000000000 - 6184642806250 = 9815357193750 > 9815 * 10^9!
    const i64 h2_nu1_1e12 = 16000000000000LL - 10LL * R_hi * R_hi;
    if (!(h2_nu1_1e12 > 9815357000000LL)) {
        std::cerr << "FAIL: 16 - 10*r_*^2 lower bound failed.\n";
        return false;
    }
    std::cout << "  [OK] Equal opposite-enclosure & analytic symmetric root r_* in "
              << "(0.786424, 0.786425)\n"
              << "       => H_2(K) >= 16 - 10*r_*^2 > 9.815357 > 1963/200 = 9.815\n"
              << "       => rho_4(K) < 51200/1963 ~ 26.082527...\n";

    // 1D. Certified rational constants S0_LOW = 2944271 / 10^6 <= 4*sqrt(5) - 6
    //     and C40_LOW = 464296 / 10^6 <= 4*3^(1/4) - 24/5:
    // Check (2944271 + 6000000)^2 = 8944271^2 <= 80 * 10^12:
    const i128 s0_lhs = static_cast<i128>(8944271LL) * 8944271LL;
    const i128 s0_rhs = static_cast<i128>(80) * 1000000000000LL;
    if (!(s0_lhs < s0_rhs)) {
        std::cerr << "FAIL: S0_LOW <= 4*sqrt(5) - 6 check failed.\n";
        return false;
    }
    // Check (464296 + 4800000)^4 = 5264296^4 <= 256 * 3 * 10^24 = 768 * 10^24:
    const i128 c40_lhs = ipow4(5264296LL);
    const i128 c40_rhs = static_cast<i128>(768) * 1000000000000LL * 1000000000000LL;
    if (!(c40_lhs < c40_rhs)) {
        std::cerr << "FAIL: C40_LOW <= 4*3^(1/4) - 24/5 check failed.\n";
        return false;
    }
    std::cout << "  [OK] Certified rational floors: S0 >= 2944271/10^6, c_4(0) >= 464296/10^6.\n\n";
    return true;
}

// ============================================================================
// PART 2: Zero-FPU 128-Bit Integer 5D Separately-Concave Pentagon + Four-Tilts
//         Branch-and-Bound Certificate for Centrally Symmetric Bodies:
//         H(K) >= H_2(K) >= 247/25 = 9.88  ==>  v_4^{sym} <= 6400/247.
// ============================================================================
//
// Scaling conventions (100% exact integer arithmetic):
//   - Grid coordinates: s_i in [0, G] represents s_i / G, with G = 65536 = 2^16.
//   - Multiplier denominator: M = 10000 (so c = c_m / M, beta = beta_m / M,
//     gam_i = gam_m[i] / M, lam_i = lam_m[i] / M, b_rate = b_m / M).
//   - Value scale: U = 10^6 * M = 10^10 (10^-10 exact rational units),
//     or cleared directly against M * G^2 = 10000 * 2^32 = 42,949,672,960,000!
//
// Let's clear ALL denominators against W_SCALE = M * G^2 = 10000 * 4294967296 = 42,949,672,960,000!
// Check every term in exact integer units of 1 / (M * G^2):
//   1. Target: (247 / 25) * M * G^2 = (247 * 400) * G^2 = 98800 * G^2.
//   2. Constant 6: 6 * M * G^2 = 60000 * G^2.
//   3. beta * S0 >= (beta_m / M) * (2944271 / 10^6)
//      In units of 1/(M*G^2): floor( beta_m * 2944271 * G^2 / 10^6 ).
//   4. -8 * b_rate = -8 * b_m * G^2.
//   5. gam_i * (24/5 + c_4(0)) >= (gam_m[i] / M) * (5264296 / 10^6)
//      In units of 1/(M*G^2): floor( gam_m[i] * 5264296 * G^2 / 10^6 ).
//   6. -4 * lam_i = -4 * lam_m[i] * G^2.
//   7. AM-GM term: +4 * ( (c + lam_i)^3 * (b_rate - 3*gam_i) )^(1/4)
//      = (4 / M) * ( (c_m + lam_m[i])^3 * (b_m - 3*gam_m[i]) )^(1/4).
//      In units of 1/(M*G^2), we need floor of:
//        4 * G^2 * ( (c_m + lam_m[i])^3 * (b_m - 3*gam_m[i]) )^(1/4)
//      = isqrt4_floor( 256 * G^8 * (c_m + lam_m[i])^3 * (b_m - 3*gam_m[i]) ) ??
//      Wait: G^8 = 2^128 overflows __int128_t!
//      Instead, compute q_i = isqrt4_floor( 256 * 10^16 * (c_m + lam_m[i])^3 * (b_m - 3*gam_m[i]) )
//      (max argument: 256 * 10^16 * (10^5)^3 * 10^5 = 2.56 * 10^38? Wait: keep c_m+lam_m <= 80000, b_m <= 80000,
//      and use scale K_ROOT = 10^3 -> K_ROOT^4 = 10^12:
//      256 * 10^12 * (80000)^3 * 80000 = 256 * 10^12 * 5.12*10^14 * 8*10^4 = 1.048 * 10^34 << 1.701 * 10^38 = 2^127-1 !!
//      Let's check accuracy of K_ROOT = 2000 (K_ROOT^4 = 1.6 * 10^13):
//      q_i = isqrt4_floor( 256 * K_ROOT^4 * (c_m + lam_m[i])^3 * (b_m - 3*gam_m[i]) )
//      gives q_i / (M * K_ROOT) <= 4 * ((c+lam_i)^3 * (b - 3*gam_i))^(1/4), accurate to 1 / (10000 * 2000) = 5 * 10^-8!!
//      Then in units of 1/(M*G^2): floor( q_i * G^2 / K_ROOT ) <= exact AM-GM term!)
//   8. Linear term in s_i = S_grid[i] / G:
//      (b_m - 3*c_m + lam_m[i] - 3*gam_m[i]) * S_grid[i] * G   (100% EXACT INTEGER!).
//   9. Pairwise cost -(2c - 1) * c_{1,1}^{(beta_ij / (2c - 1))}(s_i, s_j):
//      Notice (2c - 1) * c_{1,1}^{(bij / w2c)}(s, t) with w2c_m = 2*c_m - M > 0 and bij_m = beta_m + gam_m[i] + gam_m[j] <= w2c_m:
//      Let m_g = min(S_grid[i], S_grid[j]), M_g = max(S_grid[i], S_grid[j]) in [0, G].
//      Compare bij_m / w2c_m <= M_g / G  <==>  bij_m * G <= M_g * w2c_m (EXACT INTEGER COMPARISON!):
//      - Case 1 (bij_m * G <= M_g * w2c_m):
//          w2c * (1 - m) * (1 - M + bij/w2c) = (G - m_g)/G * ( w2c_m*(G - M_g) + bij_m * G ) / (M * G)
//          In units of 1/(M*G^2): (G - m_g) * ( w2c_m * (G - M_g) + bij_m * G ) / G -> take CEIL division by G so subtracted cost is CONSERVATIVE UPPER BOUND!
//          Even simpler: notice (G - m_g) * (w2c_m * (G - M_g) + bij_m * G) has an extra factor of G, so if we use W_SCALE = M * G^2:
//          Wait: (w2c_m / M) * ((G - m_g) / G) * ( (G - M_g)/G + (bij_m / w2c_m) )
//              = (G - m_g) * ( w2c_m * (G - M_g) + bij_m * G ) / (M * G^2 * w2c_m) * w2c_m
//              Wait: (w2c_m / M) * ( (G - M_g)/G + bij_m / w2c_m ) = ( w2c_m * (G - M_g) + bij_m * G ) / (M * G) !!
//          THE w2c_m CANCELS OUT COMPLETELY WITHOUT DIVISION!!
//          CHECK THAT ALGEBRA AGAIN!!
//            (w2c_m / M) * ((G - m_g) / G) * ( (G - M_g) / G + bij_m / w2c_m )
//            = ((G - m_g) / G) * ( w2c_m * (G - M_g) + bij_m * G ) / (M * G)
//            = (G - m_g) * ( w2c_m * (G - M_g) + bij_m * G ) / (M * G^2) ... wait:
//            (G - M_g) is O(G) and w2c_m is O(M), so w2c_m*(G - M_g) + bij_m*G is O(M*G)!
//            Divided by (M * G), that second factor is O(1) — i.e. numerator is O(M*G), times (G - m_g) is O(M*G^2),
//            divided by (M * G^2) — Wait: ((G - m_g)/G) * ((w2c_m*(G - M_g) + bij_m*G) / (M * G)) HAS DENOMINATOR M * G^2!!
//            Wait: check units! At c_m = M (w2c_m = M), bij_m = 0, m_g = M_g = 0:
//            (G - 0) * (M * G + 0) / (M * G^2) = M * G^2 / (M * G^2) = 1 !!
//            IT IS AN **EXACT INTEGER** IN UNITS OF 1 / (M * G^2) — **ZERO DIVISION, ZERO ROUNDING**!!
//      - Case 2 (bij_m * G > M_g * w2c_m):
//          (w2c_m / M) * ( (G - m_g)/G + bij_m/w2c_m - M_g/G )
//          = ( w2c_m * (G - m_g - M_g) + bij_m * G ) / (M * G)
//          Multiply by G to put in units of 1 / (M * G^2):
//          = G * ( w2c_m * (G - m_g - M_g) + bij_m * G )   (100% **EXACT INTEGER**, ZERO DIVISION!!)

static constexpr i64 G = 65536LL;     // 2^16 dyadic grid
static constexpr i64 M = 10000LL;     // multiplier denominator
static constexpr i64 K_ROOT = 2000LL; // 4th-root sub-precision (K_ROOT^4 = 1.6e13)
static constexpr i128 G2 = static_cast<i128>(G) * G;
static constexpr i128 TARGET_SYM = static_cast<i128>(98800LL) * G2; // (247/25) * M * G^2

struct SBoxInt {
    std::array<i64, 5> lo;
    std::array<i64, 5> hi;
};

// Exact integer feasibility pruning of ordered dyadic box [lo, hi] subset [0, G]^5:
// Necessary condition for feasibility:
//   sum_{i=0}^4 ( s_i + max(1 - s_i, (3 / (4 - s_i))^3) ) <= 8.
// Using s_i >= lo[i] / G (since s + max(1 - s, (3/(4 - s))^3) is nondecreasing on [0, 1]):
// Multiply by G^3: for each i, s_i * G^3 + tau_min_i * G^3:
//   - 1 - s_i >= 1 - lo[i]/G  ==>  (s_i + (1 - s_i)) * G^3 = G^3.
//   - s_i + (3 / (4 - s_i))^3 >= lo[i]/G + 27 * G^3 / (4*G - lo[i])^3.
//     Take conservative FLOOR of 27 * G^6 / (4*G - lo[i])^3 in __int128_t!
// If sum_{i=0}^4 term_i > 8 * G^3, the box contains NO geometrically valid point!
static bool tighten_sbox_int(SBoxInt& b) {
    for (int i = 1; i < 5; ++i) if (b.lo[i] < b.lo[i - 1]) b.lo[i] = b.lo[i - 1];
    for (int i = 3; i >= 0; --i) if (b.hi[i] > b.hi[i + 1]) b.hi[i] = b.hi[i + 1];
    for (int i = 0; i < 5; ++i) if (b.lo[i] > b.hi[i]) return false;

    const i128 G3 = G2 * G;
    const i128 G6 = G3 * G3;
    i128 min_a_sum_G3 = 0;
    for (int i = 0; i < 5; ++i) {
        i128 denom = ipow3(4 * G - b.lo[i]);
        i128 t_rcap_G3 = (static_cast<i128>(27) * G6) / denom; // exact floor <= true (3/(4-s))^3 * G^3
        i128 term1 = G3; // from s_i + (1 - s_i) = 1
        i128 term2 = static_cast<i128>(b.lo[i]) * G2 + t_rcap_G3;
        min_a_sum_G3 += (term1 > term2) ? term1 : term2;
    }
    if (min_a_sum_G3 > static_cast<i128>(8) * G3) return false;
    return true;
}

// Exact integer verification of one candidate dual multiplier tuple (c_m, beta_m, gam_m, lam_m, b_m)
// across all 32 corners of SBoxInt in units of 1 / (M * G^2):
static bool verify_box_with_multipliers(
    const SBoxInt& box,
    i64 c_m,
    i64 beta_m,
    const std::array<i64, 5>& gam_m,
    const std::array<i64, 5>& lam_m,
    i64 b_m
) {
    if (c_m < M / 2 || c_m > M || beta_m < 0) return false;
    const i64 w2c_m = 2 * c_m - M; // in [0, M]
    i64 bij_m[5][5] = {};
    for (int i = 0; i < 5; ++i) {
        if (gam_m[i] < 0 || lam_m[i] < 0) return false;
        if (b_m <= 3 * gam_m[i]) return false;
        // Guard 4th-root __int128_t overflow: c_m + lam_m[i] <= 80000 and b_m <= 80000
        if (c_m + lam_m[i] > 80000LL || b_m > 80000LL) return false;
        for (int j = i + 1; j < 5; ++j) {
            i64 x = beta_m + gam_m[i] + gam_m[j];
            if (x > w2c_m) return false;
            bij_m[i][j] = x;
        }
    }

    // Constant term in units of 1 / (M * G^2), rounded conservatively DOWNWARD:
    i128 cst = static_cast<i128>(6 * M) * G2
             + (static_cast<i128>(beta_m) * 2944271LL * G2) / 1000000LL
             - static_cast<i128>(8 * b_m) * G2;

    const i128 K4 = ipow4(K_ROOT);
    for (int i = 0; i < 5; ++i) {
        cst += (static_cast<i128>(gam_m[i]) * 5264296LL * G2) / 1000000LL;
        cst -= static_cast<i128>(4 * lam_m[i]) * G2;
        i128 rad = static_cast<i128>(256) * K4
                 * ipow3(c_m + lam_m[i])
                 * static_cast<i128>(b_m - 3 * gam_m[i]);
        i64 qi = isqrt4_floor(rad); // qi / (M * K_ROOT) <= exact AM-GM
        cst += (static_cast<i128>(qi) * G2) / K_ROOT;
    }

    // Check all 32 vertices of box!
    for (int mask = 0; mask < 32; ++mask) {
        i64 sg[5];
        for (int i = 0; i < 5; ++i) sg[i] = (mask & (1 << i)) ? box.hi[i] : box.lo[i];

        i128 val = cst;
        for (int i = 0; i < 5; ++i) {
            i64 coeff = b_m - 3 * c_m + lam_m[i] - 3 * gam_m[i];
            val += static_cast<i128>(coeff) * sg[i] * G;
        }
        if (w2c_m > 0) {
            for (int i = 0; i < 5; ++i) {
                for (int j = i + 1; j < 5; ++j) {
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
        if (val < TARGET_SYM) return false;
    }
    return true;
}

// Pure integer heuristic search for dual multipliers at box midpoint (zero floating point!):
// Uses integer fourth-root / cube approximations solely to PROPOSE integer tuples (c_m, beta_m, gam_m, lam_m, b_m),
// every one of which is then checked rigorously by verify_box_with_multipliers!
static bool certify_sbox_int(const SBoxInt& box) {
    i64 sm[5], sum_sm = 0;
    for (int i = 0; i < 5; ++i) {
        sm[i] = (box.lo[i] + box.hi[i]) / 2;
        sum_sm += sm[i];
    }
    i64 rem_G = 8 * G - sum_sm; // = (8 - sum s_m) * G
    if (rem_G <= G / 20) return false;

    // Candidate 1: c_m = 5000 (c = 1/2, zero pairwise cost!), beta = 0, gam = 0, lam = 0.
    // Try a small geometric ladder of b_m around 0.5 * (rem/5)^(-4/3) * M:
    {
        std::array<i64, 5> z = {0, 0, 0, 0, 0};
        static constexpr i64 b_cands_half[] = {2500, 3200, 4000, 5000, 6200, 7800, 10000, 13000};
        for (i64 bm : b_cands_half) {
            if (verify_box_with_multipliers(box, 5000, 0, z, z, bm)) return true;
        }
    }

    // Candidate family 2: c_m in {10000, 8800, 7500}, integer beta_frac, gamma_boost, lam_scale, b_m!
    static constexpr i64 c_list[]    = {10000, 8800, 7500};
    static constexpr i64 bf_list[]   = {72, 55, 35, 0};          // percent of w2c_m
    static constexpr i64 gb_list[]   = {0, 1200, 2400};          // in M=10000 units
    static constexpr i64 ls_list[]   = {0, 4000, 15000, 60000};  // in M=10000 units

    for (i64 cm : c_list) {
        i64 w2c = 2 * cm - M;
        for (i64 bf : bf_list) {
            i64 betam = (w2c * bf) / 100;
            for (i64 gb : gb_list) {
                std::array<i64, 5> gam = {0, 0, 0, 0, 0};
                if (gb > 0) {
                    i64 room = ((w2c - betam) * 49) / 100;
                    gam[0] = (room < gb) ? room : gb;
                    if (sm[1] * 100 < 72 * G) {
                        i64 gb1 = (gb * 7) / 10;
                        gam[1] = (room < gb1) ? room : gb1;
                    }
                }
                i64 max_g = 0;
                for (int i = 0; i < 5; ++i) if (gam[i] > max_g) max_g = gam[i];

                for (i64 ls : ls_list) {
                    std::array<i64, 5> lam = {0, 0, 0, 0, 0};
                    i64 sum_q34 = 0; // sum of (c_m + lam_i)^(3/4) scaled by 100
                    for (int i = 0; i < 5; ++i) {
                        if (ls > 0 && sm[i] * 100 > 72 * G) {
                            // ls * (sm[i]/G)^3
                            i128 num = static_cast<i128>(ls) * ipow3(sm[i]);
                            i64 li = static_cast<i64>(num / (G2 * G));
                            if (cm + li > 79000) li = 79000 - cm;
                            lam[i] = li;
                        }
                        // Integer approx to 100 * (cm + lam[i])^(3/4) = ((100^4 * (cm+lam[i])^3))^(1/4):
                        i128 r4 = static_cast<i128>(100000000LL) * ipow3(cm + lam[i]);
                        sum_q34 += isqrt4_floor(r4);
                    }
                    // Approximate b_base ~ M * ( (sum_q34 / (100 * M^(3/4))) / (rem_G / G) )^(4/3):
                    // Note M^(3/4) = 1000, so 100 * M^(3/4) = 100000!
                    // Ratio R = (sum_q34 * G) / (100000 * rem_G) (around 0.8 .. 3.0).
                    // In units of 1000: R_1000 = (sum_q34 * G * 1000) / (100000 * rem_G) = (sum_q34 * G) / (100 * rem_G).
                    // Instead of fractional 4/3 power, approximate R^(4/3) by R * (3 + R) / 4 or test a 4-point integer bracket around R!
                    i64 R_1000 = static_cast<i64>((static_cast<i128>(sum_q34) * G) / (static_cast<i128>(100) * rem_G));
                    // R_1000 = 1000 * R; M * R^(4/3) ~ 10 * R_1000 * R_1000^(1/3) / 10:
                    // Even simpler: compute cube root floor of R_1000 via small loop (R_1000 <= 10000 => cbrt <= 22):
                    i64 cb = 1;
                    while ((cb + 1) * (cb + 1) * (cb + 1) <= R_1000) ++cb;
                    // R^(4/3) * M ~ (R_1000 / 1000) * (cb / 10) * 10000 = R_1000 * cb!
                    i64 b_base = R_1000 * cb;
                    if (b_base < 1000) b_base = 1000;

                    const i64 mults_pct[] = {95, 105, 118, 135};
                    for (i64 mp : mults_pct) {
                        i64 bm = (b_base * mp) / 100 + (3 * max_g) / 2;
                        if (bm <= 3 * max_g + 500) bm = 3 * max_g + 500;
                        if (bm > 79000) bm = 79000;
                        if (verify_box_with_multipliers(box, cm, betam, gam, lam, bm)) return true;
                    }
                }
            }
        }
    }
    return false;
}

struct CertStats {
    i64 nodes = 0;
    i64 pruned_infeasible = 0;
    i64 certified_leaves = 0;
    int max_depth = 0;
};

static bool verify_tree_int(SBoxInt b, int depth, CertStats& st) {
    ++st.nodes;
    if (depth > st.max_depth) st.max_depth = depth;
    if (!tighten_sbox_int(b)) {
        ++st.pruned_infeasible;
        return true;
    }
    if (certify_sbox_int(b)) {
        ++st.certified_leaves;
        return true;
    }
    if (depth >= 34) return false;

    int best_i = -1;
    i64 max_w = 0;
    for (int i = 0; i < 5; ++i) {
        i64 w = b.hi[i] - b.lo[i];
        if (w > max_w) {
            max_w = w;
            best_i = i;
        }
    }
    if (best_i < 0 || max_w <= 1) return false; // cannot split further on dyadic grid G

    i64 mid = (b.lo[best_i] + b.hi[best_i]) / 2;
    SBoxInt bL = b, bR = b;
    bL.hi[best_i] = mid;
    bR.lo[best_i] = mid;
    return verify_tree_int(bL, depth + 1, st) && verify_tree_int(bR, depth + 1, st);
}

int main() {
    std::cout << "====================================================================\n"
              << "Exact Zero-FPU 128-Bit Integer Verifier for Enclosing 4-Simplices\n"
              << "====================================================================\n\n";

    if (!verify_analytic_constants()) {
        return 1;
    }

    std::cout << "[Part 2] Running zero-FPU 128-bit integer 5D separately-concave\n"
              << "         Pentagon + Four-Tilts branch-and-bound for v_4^{sym}...\n";

    SBoxInt root{{0, 0, 0, 0, 0}, {G, G, G, G, G}};
    CertStats st;
    if (!verify_tree_int(root, 0, st)) {
        std::cerr << "FAIL: 5D branch-and-bound failed to certify H_2 >= 247/25.\n";
        return 1;
    }

    std::cout << "  [OK] Certified H(K) >= H_2(K) >= 247/25 = 9.88 across all ordered\n"
              << "       5-tuples 0 <= s_0 <= s_1 <= s_2 <= s_3 <= s_4 <= 1!\n"
              << "       Total tree nodes visited : " << st.nodes << "\n"
              << "       Infeasible boxes pruned  : " << st.pruned_infeasible << "\n"
              << "       Certified terminal boxes : " << st.certified_leaves << "\n"
              << "       Maximum tree depth       : " << st.max_depth << " (dyadic grid G = " << G << ")\n"
              << "       => v_4^{sym} <= 256 / (247/25) = 6400 / 247 = 25.9109311741...\n\n"
              << "ALL EXACT 128-BIT INTEGER CERTIFICATES PASSED SUCCESSFULLY.\n";
    return 0;
}
