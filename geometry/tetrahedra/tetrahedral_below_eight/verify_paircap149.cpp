// Exact three-depth verification for theta = 149/100.
//
// Build: g++ -O3 -std=c++17 verify_paircap149.cpp -o verify_paircap149
// Run:   ./verify_paircap149
//
// This executable constructs and checks the entire subdivision tree. It has
// no input certificate and uses no floating-point arithmetic in proof checks.
// Endpoint numerators represent real intervals, not a restriction to a grid.
// The independent Python verifier uses arbitrary-size integers and groups the
// polynomial terms differently. Both traversals must have identical counts.

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;

constexpr Integer SCALE = Integer(1) << 24;
constexpr Integer THETA_NUM = 149;
constexpr Integer THETA_DEN = 100;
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

// Preserve all real solutions of sorted nonnegative depths with sum two.
// A further necessary condition is (1+a_i)^2 <= 3 theta, obtained from
// the upper bound theta/(1+a_i) on each of the three off-diagonal coordinates.
bool contract(Box& box) {
    auto& a = box.depth;
    for (int pass = 0; pass < 5; ++pass) {
        for (auto& x : a) {
            x.lower = std::max(x.lower, Integer(0));
            x.upper = std::min(x.upper, 2 * SCALE);
            if (x.lower > x.upper) return false;
        }
        for (int i = 0; i < 3; ++i) {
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

// For a fixed depth vector, row i lies in the plane sum Y_ij = 3, with
// max(0,1+a_i+a_j-theta) <= Y_ij <= min(1,theta/(1+a_i))+a_j.
// Every vertex has two coordinates at a lower or upper bound. We enclose
// every such description over the entire depth box. The returned rows are
// coordinatewise lower bounds on possible vertices; they need not themselves
// be feasible rows or have sum three.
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
    const Integer constant_lower = floor_div(Wide(THETA_DEN - THETA_NUM) * SCALE,
                                             THETA_DEN);
    const Integer constant_upper = ceil_div(Wide(THETA_DEN - THETA_NUM) * SCALE,
                                            THETA_DEN);
    for (int j = 0; j < 3; ++j) {
        const auto& other = a[indices[j]];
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
            const Interval x = sj ? upper_bound[j] : lower_bound[j];
            const Interval y = sk ? upper_bound[k] : lower_bound[k];
            Interval residual{3 * SCALE - x.upper - y.upper,
                              3 * SCALE - x.lower - y.lower};
            if (residual.upper < lower_bound[ell].lower
                || residual.lower > upper_bound[ell].upper) continue;
            residual.lower = std::max(residual.lower, lower_bound[ell].lower);
            residual.upper = std::min(residual.upper, upper_bound[ell].upper);
            if (residual.lower > residual.upper) continue;
            RowLower row;
            row.coordinate[indices[j]] = x.lower;
            row.coordinate[indices[k]] = y.lower;
            row.coordinate[indices[ell]] = residual.lower;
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

// Prove sum_m (1-a_m)_+ T_m >= theta * sum_m (1-a_m)_+.
// The depth sum and ordering imply sum weights = 2+(a_0-1)_+.
// All coefficients and vertex coordinates used below are nonnegative.
bool prove_box(const Box& box) {
    std::array<std::vector<RowLower>, 4> rows;
    for (int i = 0; i < 4; ++i) {
        rows[i] = vertex_lower_bounds(box, i);
        if (rows[i].empty()) return true;
    }
    std::array<Integer, 4> weight;
    for (int i = 0; i < 4; ++i)
        weight[i] = std::max(Integer(0), SCALE - box.depth[i].upper);
    const Integer weight_sum_upper = 2 * SCALE
        + std::max(Integer(0), box.depth[0].upper - SCALE);
    const Wide target = THETA_NUM * Wide(weight_sum_upper) * SCALE * SCALE * SCALE;
    for (const auto& x : rows[0]) for (const auto& y : rows[1])
        for (const auto& z : rows[2]) {
            const Wide first = weight[3] * cycle(x, y, z, 0, 1, 2);
            for (const auto& t : rows[3]) {
                const Wide lower = first
                    + weight[2] * cycle(x, y, t, 0, 1, 3)
                    + weight[1] * cycle(x, z, t, 0, 2, 3)
                    + weight[0] * cycle(y, z, t, 1, 2, 3);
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
    const auto start = std::chrono::steady_clock::now();
    Box root;
    for (auto& x : root.depth) x = {0, 2 * SCALE};
    if (!visit(root, 0)) return 1;
    assert(nodes == 2 * (proof_leaves + empty_leaves) - 1);
    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    std::printf("Threshold theta: 149/100\nEndpoint denominator: 2^24\n");
    std::printf("Nodes: %llu Proof leaves: %llu Empty leaves: %llu\n",
                static_cast<unsigned long long>(nodes),
                static_cast<unsigned long long>(proof_leaves),
                static_cast<unsigned long long>(empty_leaves));
    std::printf("Maximum subdivision depth: %d\n", maximum_depth);
    std::printf("Upper bound: 9*(100/149)^(1/3)\nElapsed seconds: %.3f\n", elapsed);
    std::printf("ALL EXACT CHECKS PASSED\n");
}
