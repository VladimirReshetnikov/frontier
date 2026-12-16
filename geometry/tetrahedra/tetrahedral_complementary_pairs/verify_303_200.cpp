// Exact continuous-depth certificate, theta = 303/200.
// Adapted from the supplied below-eight verifier; new cap graph and
// sum-preserving outer polygons. Build with g++ -O3 -std=c++17.
// No external certificate or floating-point acceptance rule.
// Keep assertions enabled. See paper for soundness and coverage.

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;

constexpr Integer SCALE = Integer(1) << 24;
constexpr Integer THETA_NUM = 303;
constexpr Integer THETA_DEN = 200;
constexpr Integer BNUM = 231, BDEN = 500;
bool star = true;
constexpr int MAX_DEPTH = 80;

struct Interval {
    Integer lower, upper;
};
struct Box {
    std::array<Interval, 4> depth;
};
struct RowLower {
    std::array<Integer, 4> coordinate{};
};

std::uint64_t nodes = 0, proof_leaves = 0, empty_leaves = 0;
int maximum_depth = 0;

// The quotients occurring here fit in Integer. All divisors are positive.
Integer floor_div(Wide numerator, Wide denominator) {
    assert(denominator > 0);
    if (numerator >= 0)
        return static_cast<Integer>(numerator / denominator);
    return -static_cast<Integer>((-numerator + denominator - 1) / denominator);
}
Integer ceil_div(Wide numerator, Wide denominator) {
    return -floor_div(-numerator, denominator);
}

// Preserve all real solutions with nonnegative depths, sum two,
// and a[1] >= a[2] >= a[3]. The distinguished index 0 is not sorted.
// A further necessary condition is (1+a_i)^2 <= 3 theta, obtained from
// the upper bound theta/(1+a_i) on each of the three off-diagonal coordinates.
bool contract(Box& box) {
    auto& a = box.depth;
    for (int pass = 0; pass < 5; ++pass) {
        for (auto& x : a) {
            x.lower = std::max(x.lower, Integer(0));
            x.upper = std::min(x.upper, ceil_div(114 * Wide(SCALE),100));
            if (x.lower > x.upper) return false;
        }
        for (int i = 1; i < 3; ++i) {
            a[i].lower = std::max(a[i].lower, a[i + 1].lower);
            a[i + 1].upper = std::min(a[i + 1].upper, a[i].upper);
        }
        for (int i = 0; i < 4; ++i) {
            Integer other_lower = 0, other_upper = 0;
            for (int j = 0; j < 4; ++j) if (j != i) {
                other_lower += a[j].lower;
                other_upper += a[j].upper;
            }
            a[i].lower = std::max(a[i].lower, 2 * SCALE - other_upper);
            a[i].upper = std::min(a[i].upper, 2 * SCALE - other_lower);
        }
        for (const auto& x : a) {
            if (x.lower > x.upper) return false;
            if (THETA_DEN * Wide(SCALE + x.lower) * (SCALE + x.lower)
                > 3 * THETA_NUM * Wide(SCALE) * SCALE) return false;
        }
    }
    return true;
}

// Outer row polygon: each real row has sum 3 and lies between
// max(0,a_i+a_j-cap_ij) and min(1,theta/(1+a_i))+a_j.
// Outward-rounded endpoints give one polygon enclosing all such rows
// across the depth box. Enumerate every possible vertex of that polygon.
// The retained triples have integer coordinates summing to 3*SCALE.
std::vector<RowLower> vertex_lower_bounds(const Box& box, int i) {
    const auto& a = box.depth;
    const Interval u{
        std::min(SCALE, floor_div(THETA_NUM * Wide(SCALE) * SCALE,
                                  THETA_DEN * (SCALE + a[i].upper))),
        std::min(SCALE, ceil_div(THETA_NUM * Wide(SCALE) * SCALE,
                                 THETA_DEN * (SCALE + a[i].lower)))
    };
    std::array<int, 3> indices{};
    int position = 0;
    for (int j = 0; j < 4; ++j) if (j != i) indices[position++] = j;
    std::array<Interval, 3> lower_bound, upper_bound;
    
    for (int j = 0; j < 3; ++j) {
        const auto& other = a[indices[j]];
        bool small = star ? (i==0 || indices[j]==0) : (i!=0 && indices[j]!=0);
        Integer num = small ? -BNUM : THETA_DEN-THETA_NUM;
        Integer den = small ? BDEN : THETA_DEN;
        Integer constant_lower = floor_div(Wide(num)*SCALE,den);
        Integer constant_upper = ceil_div(Wide(num)*SCALE,den);
        lower_bound[j] = {
            std::max(Integer(0), a[i].lower + other.lower + constant_lower),
            std::max(Integer(0), a[i].upper + other.upper + constant_upper)
        };
        upper_bound[j] = {u.lower + other.lower, u.upper + other.upper};
    }

    std::vector<RowLower> result;
    for (int j = 0; j < 3; ++j) for (int k = j + 1; k < 3; ++k) {
        const int ell = 3 - j - k;
        for (int sj = 0; sj < 2; ++sj) for (int sk = 0; sk < 2; ++sk) {
            const Integer x = sj ? upper_bound[j].upper : lower_bound[j].lower;
            const Integer y = sk ? upper_bound[k].upper : lower_bound[k].lower;
            const Integer residual = 3*SCALE-x-y;
            if (residual < lower_bound[ell].lower || residual > upper_bound[ell].upper) continue;
            RowLower row;
            row.coordinate[indices[j]] = x;
            row.coordinate[indices[k]] = y;
            row.coordinate[indices[ell]] = residual;
            result.push_back(row);
        }
    }
    return result;
}

// The corner determinant for rows i,j,k, in units SCALE^3.
Wide cycle(const RowLower& x, const RowLower& y, const RowLower& z,
           int i, int j, int k) {
    return Wide(x.coordinate[j]) * y.coordinate[k] * z.coordinate[i]
         + Wide(x.coordinate[k]) * y.coordinate[i] * z.coordinate[j];
}

// Prove sum_m (2-a_m) T_m >= 6*theta. The weights sum to six.
// Lower-bound each weight, then allocate the remaining slack to the
// smallest of the four cycle scores. This is a lower bound at each vertex
// tuple; separate affinity applies to the original weighted polynomial.
bool prove_box(const Box& box) {
    std::array<std::vector<RowLower>, 4> rows;
    for (int i = 0; i < 4; ++i) {
        rows[i] = vertex_lower_bounds(box, i);
        if (rows[i].empty()) return true;
    }
    std::array<Integer, 4> weight;
    for (int i = 0; i < 4; ++i)
        weight[i] = 2*SCALE - box.depth[i].upper;
    const Integer weight_sum_upper = 6 * SCALE;
    const Wide target = THETA_NUM * Wide(weight_sum_upper) * SCALE * SCALE * SCALE;
    for (const auto& x : rows[0]) for (const auto& y : rows[1])
        for (const auto& z : rows[2]) {
            const Wide t3 = cycle(x,y,z,0,1,2);
            for (const auto& t : rows[3]) {
                const Wide t2=cycle(x,y,t,0,1,3), t1=cycle(x,z,t,0,2,3), t0=cycle(y,z,t,1,2,3);
                const Wide lower=weight[3]*t3+weight[2]*t2+weight[1]*t1+weight[0]*t0
                    + (6*SCALE-weight[0]-weight[1]-weight[2]-weight[3])*std::min({t0,t1,t2,t3});
                if (THETA_DEN * lower < target) return false;
            }
        }
    return true;
}

bool visit(Box box, int depth) {
    ++nodes;
    maximum_depth = std::max(maximum_depth, depth);
    if (!contract(box)) {
        ++empty_leaves;
        return true;
    }
    if (prove_box(box)) {
        ++proof_leaves;
        return true;
    }
    if (depth >= MAX_DEPTH) {
        std::fprintf(stderr, "Unproved box at the depth limit\n");
        return false;
    }
    // Only three depths are free. The fourth is controlled by their sum.
    int coordinate = 0;
    for (int j = 1; j < 3; ++j)
        if (box.depth[j].upper - box.depth[j].lower
            > box.depth[coordinate].upper - box.depth[coordinate].lower)
            coordinate = j;
    const Integer midpoint = (box.depth[coordinate].lower
                              + box.depth[coordinate].upper) / 2;
    if (midpoint <= box.depth[coordinate].lower
        || midpoint >= box.depth[coordinate].upper) {
        std::fprintf(stderr, "Unproved box at the endpoint resolution limit\n");
        return false;
    }
    Box left = box, right = box;
    left.depth[coordinate].upper = midpoint;
    right.depth[coordinate].lower = midpoint;
    return visit(left, depth + 1) && visit(right, depth + 1);
}

int main() {
    static_assert((2*BDEN+BNUM)*(2*BDEN+BNUM)*THETA_DEN > 4*BDEN*BDEN*THETA_NUM);
    static_assert(214*214*THETA_DEN >= 3*THETA_NUM*10000);
    for (bool shape : {true,false}) {
        star=shape; nodes=proof_leaves=empty_leaves=0; maximum_depth=0;
        Box root; for (auto& x : root.depth) x={0,ceil_div(114*Wide(SCALE),100)};
        if (!visit(root,0)) return 1;
        assert(nodes==2*(proof_leaves+empty_leaves)-1);
        printf("%s: nodes=%llu proof=%llu empty=%llu depth=%d\n",star?"star":"triangle",(unsigned long long)nodes,(unsigned long long)proof_leaves,(unsigned long long)empty_leaves,maximum_depth); fflush(stdout);
    }
    puts("ALL EXACT CHECKS PASSED");
    return 0;
}
