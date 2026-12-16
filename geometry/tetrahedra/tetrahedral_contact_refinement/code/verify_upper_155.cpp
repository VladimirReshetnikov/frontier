// Exact enclosure bound verification for theta=31/20.
// Complementary excursions are covered by 125 products of rectangles.
// Every proof decision uses integers. Endpoints enclose real intervals.
//
// Build: g++ -O3 -std=c++17 verify_upper_155.cpp -o verify_upper_155
// Run: ./verify_upper_155
//
// A separately implemented checker is supplied, with optional GMP arithmetic.
// This verifier reconstructs its entire proof tree without an input certificate.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;

constexpr Integer SCALE = Integer(1) << 24;
// theta=77500/50000=31/20. Original pair-excursion caps are
// .55, .44446, .525, .47932, .5, each expressed over 50000.
// Actual contact-row bounds also incorporate kappa=25/26 and epsilon=1/78.
constexpr Integer THETA_NUM = 77500;
constexpr Integer THETA_DEN = 50000;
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
int pattern=0;
Integer pair_cap(int i,int j) {
 if(i>j) std::swap(i,j);
 int k=(i==0?j-1: (i==1&&j==2?2:(i==1&&j==3?1:0)));
 bool side=(i==0);
 int digit=(pattern/(k==0?1:k==1?5:25))%5;
 if(digit==4) return 25000;
 if(digit==0) return side ? 27500 : 22223;
 if(digit==1) return side ? 22223 : 27500;
 if(digit==2) return side ? 26250 : 23966;
 return side ? 23966 : 26250;
}

// The quotients occurring here fit in Integer. All divisors are positive.
Integer floor_div(Wide numerator, Wide denominator) {
    if(denominator<=0) { std::fputs("FAIL: nonpositive divisor\n",stderr); std::exit(1); }
    if (numerator >= 0)
        return static_cast<Integer>(numerator / denominator);
    return -static_cast<Integer>((-numerator + denominator - 1) / denominator);
}
Integer ceil_div(Wide numerator, Wide denominator) {
    return -floor_div(-numerator, denominator);
}

// Preserve all real solutions of sorted nonnegative depths with sum two.
// A further necessary condition is
// (1+a_i)^2 + (1+a_i)/13 <= 3 theta,
// obtained by summing the three off-diagonal caps beta_i-2/78.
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
            if (THETA_DEN * Wide(SCALE + x.lower) * (78*(SCALE + x.lower)+6*SCALE)
                > 3 * THETA_NUM * 78 * Wide(SCALE) * SCALE) return false;
        }
    }
    return true;
}

// For a fixed depth vector, row i lies in the plane sum Y_ij = 3, with
// max(1/78, a_i+a_j-(75 cap_ij-1)/78) <= Y_ij
//       <= min(1,theta/(1+a_i))+a_j-2/78.
// cap_ij is an ORIGINAL excursion cap for K, before normalization.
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
    for (int j = 0; j < 3; ++j) {
        const auto& other = a[indices[j]];
        const Integer constant_lower = floor_div((Wide(THETA_DEN)-75*Wide(pair_cap(i,indices[j])))*SCALE, 78*THETA_DEN);
        const Integer constant_upper = ceil_div((Wide(THETA_DEN)-75*Wide(pair_cap(i,indices[j])))*SCALE, 78*THETA_DEN);
        lower_bound[j] = {
            std::max(floor_div(SCALE,78), a[i].lower + other.lower + constant_lower),
            std::max(ceil_div(SCALE,78), a[i].upper + other.upper + constant_upper)
        };
        upper_bound[j] = {u.lower + other.lower-ceil_div(2*SCALE,78), u.upper + other.upper-floor_div(2*SCALE,78)};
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
    // Dropping a componentwise larger lower row is sound because every
    // weighted cycle polynomial has nonnegative coefficients in the rows.
    std::sort(result.begin(),result.end(),[](const RowLower&x,const RowLower&y){return x.coordinate<y.coordinate;});
    result.erase(std::unique(result.begin(),result.end(),[](const RowLower&x,const RowLower&y){return x.coordinate==y.coordinate;}),result.end());
    std::vector<RowLower> minimal;
    for(size_t i=0;i<result.size();i++) {
        bool redundant=false;
        for(size_t j=0;j<result.size()&&!redundant;j++) if(i!=j) {
            bool le=true;
            for(int k=0;k<4;k++) if(result[j].coordinate[k]>result[i].coordinate[k]) le=false;
            if(le) redundant=true;
        }
        if(!redundant) minimal.push_back(result[i]);
    }
    return minimal;
}

// The corner determinant for rows i,j,k, in units SCALE^3.
Wide cycle(const RowLower& x, const RowLower& y, const RowLower& z,
           int i, int j, int k) {
    return Wide(x.coordinate[j]) * y.coordinate[k] * z.coordinate[i]
         + Wide(x.coordinate[k]) * y.coordinate[i] * z.coordinate[j];
}

// Prove that one of thirteen nonnegative weight choices satisfies
// sum_m w_m T_m >= theta * sum_m w_m over the ENTIRE depth box.
// Choices are w_m=2-a_m, or w_m=k_m(2-a_m), where all k_m=2
// except one coefficient equal to 0, 1, or 3. A candidate is discarded if
// even one row-vertex tuple fails. It cannot change between vertex tuples.
bool prove_box(const Box& box) {
    std::array<std::vector<RowLower>, 4> rows;
    for (int i = 0; i < 4; ++i) {
        rows[i] = vertex_lower_bounds(box, i);
        if (rows[i].empty()) return true;
    }
    std::array<std::array<Integer,4>,13> weights;
    std::array<Wide,13> targets;
    std::array<bool,13> active;
    int alive=13;
    for(int c=0;c<13;c++) {
        int m=c? (c-1)/3 : -1;
        constexpr int special[3]={0,1,3};
        int type=c? special[(c-1)%3] : -1;
        for(int i=0;i<4;i++) {
            Integer k=c==0?1 : (i==m?type:2);
            weights[c][i]=k*std::max(Integer(0),2*SCALE-box.depth[i].upper);
        }
        Integer wsum=6*SCALE;
        if(c) {
            Integer coeff=type-2;
            wsum=12*SCALE+coeff*(2*SCALE-(coeff<0?box.depth[m].upper:box.depth[m].lower));
        }
        targets[c]=THETA_NUM*Wide(wsum)*SCALE*SCALE*SCALE;
        active[c]=true;
    }
    for (const auto& x : rows[0]) for (const auto& y : rows[1])
        for (const auto& z : rows[2]) {
            const Wide c3=cycle(x,y,z,0,1,2);
            for(const auto& t:rows[3]) {
                const std::array<Wide,4> cyc={cycle(y,z,t,1,2,3),cycle(x,z,t,0,2,3),cycle(x,y,t,0,1,3),c3};
                for(int c=0;c<13;c++) if(active[c]) {
                    Wide val=0;
                    for(int j=0;j<4;j++) val+=weights[c][j]*cyc[j];
                    if(THETA_DEN*val<targets[c]) {
                        active[c]=false;
                        if(--alive==0) return false;
                    }
                }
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
        std::fprintf(stderr, "FAIL: Unproved box at the depth limit\n");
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
        std::fprintf(stderr, "Unproved box at endpoint limit, pattern %d\n",pattern); for(auto t:box.depth) std::fprintf(stderr,"[%g,%g] ",double(t.lower)/SCALE,double(t.upper)/SCALE); std::fprintf(stderr,"\n");
        return false;
    }
    Box left = box, right = box;
    left.depth[coordinate].upper = midpoint;
    right.depth[coordinate].lower = midpoint;
    return visit(left, depth + 1) && visit(right, depth + 1);
}

int main(int argc,char**argv) {
    // For b>=.5, lambda=11/20 bounds c by220/459<.47932.
    // For b>=.525, lambda=2/3 bounds c by4/9<.44446.
    if(Wide(23966)*459 < Wide(220)*50000 || Wide(22223)*9 < Wide(4)*50000) return 1;
    const auto start = std::chrono::steady_clock::now();
    Box root;
    for (auto& x : root.depth) x = {0, 2 * SCALE};
    int begin=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):125;
    if(begin<0 || begin>=end || end>125) {
        std::fprintf(stderr,"FAIL: expected 0 <= begin < end <= 125\n");
        return 1;
    }
    for(pattern=begin;pattern<end;pattern++) { if(!visit(root,0)) return 1; std::printf("Pattern %d done nodes=%llu\n",pattern,(unsigned long long)nodes); std::fflush(stdout); }
    if(nodes != 2 * (proof_leaves + empty_leaves) - (end-begin)) {
        std::fprintf(stderr,"FAIL: tree accounting mismatch\n");return 1;
    }
    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    std::printf("Threshold theta: 31/20\nFive-rectangle full-mix caps: .44446,.55; .47932,.525; .5,.5; kappa25/26,epsilon1/78\nEndpoint denominator: 2^24\n");
    std::printf("Nodes: %llu Proof leaves: %llu Empty leaves: %llu\n",
                static_cast<unsigned long long>(nodes),
                static_cast<unsigned long long>(proof_leaves),
                static_cast<unsigned long long>(empty_leaves));
    std::printf("Maximum subdivision depth: %d\n", maximum_depth);
    std::printf("Upper bound: 9*(20/31)^(1/3)\nElapsed seconds: %.3f\n", elapsed);
    std::printf("Cases verified: [%d,%d) out of 125\n",begin,end);
    if(begin==0 && end==125) std::printf("FULL CERTIFICATE VERIFIED\n");
    else std::printf("PARTIAL CHECK PASSED; full proof requires all 125 cases\n");
}
