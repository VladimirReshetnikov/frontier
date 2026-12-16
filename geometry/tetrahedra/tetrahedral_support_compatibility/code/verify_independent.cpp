// Independent verifier for the retained-depth and contact-defect enclosure bound.
// Fixed target: theta=1621/1000, total depth=135527/65536 (e=4455/65536).
// This adapts the supplied independent checker; the new analytic gap and
// five-rectangle cover are checked separately from the primary implementation.
// Native exact run:
//   g++ -O3 -std=c++17 verify_chambers_independent.cpp -o verify_independent
// GMP arbitrary-precision run:
//   g++ -O3 -std=c++17 -DUSE_GMP verify_chambers_independent.cpp -lgmpxx -lgmp -o verify_independent_gmp
// Arguments: first_case end_case; the full certificate requires cases 0,...,124.
// Every interval endpoint and acceptance comparison is exact. The native
// polynomial arithmetic fits in signed 128 bits for the fixed parameters.
// Independent range proof bounds all polynomial partial sums below 2^124.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef USE_GMP
#include <gmpxx.h>
using Big=mpz_class;
std::int64_t small(const Big& value) { return value.get_si(); }
#else
using Big=__int128_t;
std::int64_t small(const Big& value) { return std::int64_t(value); }
#endif
using Small=std::int64_t;
using Row=std::array<Small,4>;

constexpr Small scale=Small(1)<<20;
constexpr Small vertex_scale=6*scale;
constexpr Small cap_scale=1000000;
constexpr Small volume_scale=1000;
constexpr Small tn=1621,td=1000,dn=135527,dd=65536;
Small depth_sum,row_sum,volume_n;
std::array<std::array<Small,2>,5> rectangles;
constexpr int matching[3][2][2]={{{0,1},{2,3}},{{0,2},{1,3}},{{0,3},{1,2}}};

struct Interval { Small low,high; };
struct Cell {
    std::array<Interval,4> depth;
    std::array<int,4> least;
    unsigned generation;
};
struct Statistics {
    std::uint64_t nodes=0,proof=0,empty=0,binary=0,ternary=0,defect=0;
    unsigned deepest=0;
};
struct Inequality { Small first,second,bound; };
struct Candidate {std::array<int,4> k;Small multiplier;bool live=true;};
enum class Decision {empty,proof,defect,unresolved};

Small ceil_positive(const Big& n,const Big& d) {
    if(n<0 || d<=0) throw std::logic_error("Invalid positive quotient");
    Big result=(n+d-1)/d;
    return small(result);
}

void set_constants() {
    if(scale%dd!=0) throw std::logic_error("Depth denominator is not dyadic");
    depth_sum=dn*(scale/dd);
    row_sum=scale+depth_sum;
    Small en=dn-2*dd;
    if(en<=0 || Big(100)*en>Big(7)*dd || Big(2500)*tn>Big(4107)*td)
        throw std::logic_error("Capped-contact gap hypotheses fail");
    // F(e)=[1650-4950e+5391e^2-3510e^3+1100e^4]/825.
    Big gap=Big(1650)*dd*dd*dd*dd-Big(4950)*en*dd*dd*dd
        +Big(5391)*en*en*dd*dd-Big(3510)*en*en*en*dd
        +Big(1100)*en*en*en*en;
    if(Big(td)*gap<Big(tn)*825*dd*dd*dd*dd)
        throw std::logic_error("Capped-contact depth gap is insufficient");
    volume_n=3000;
    while(Big(td)*volume_n*volume_n*volume_n<
          Big(27)*tn*volume_scale*volume_scale*volume_scale) ++volume_n;
    if(volume_n!=3525) throw std::logic_error("Unexpected volume cap");
    // Two closed bins with fixed rational mixing weights.  These numbers
    // are independently checked below, without the primary's optimizing loop.
    constexpr Small cuts[]={546400,583700,621000};
    constexpr Small weights[]={500,642};
    constexpr Small expected[]={546340,500380};
    if(Big(td)*(2*cap_scale+cuts[0])*(2*cap_scale+cuts[0])
          <Big(tn)*4*cap_scale*cap_scale)
        throw std::logic_error("Central excursion square is too small");
    if(Big(td)*cuts[2]<Big(tn-td)*cap_scale)
        throw std::logic_error("Individual excursion cap is too small");
    for(int bin=0;bin<2;++bin) {
        if(cuts[bin]>=cuts[bin+1]) throw std::logic_error("Non-increasing bins");
        Small w=weights[bin];
        Big numerator=Big(1000)*(Big(tn)*1000*cap_scale
                        -Big(td)*(1000*cap_scale+w*cuts[bin]));
        Big denominator=Big(td)*(1000-w)*(1000*cap_scale+w*cuts[bin]);
        Small other=ceil_positive(numerator*cap_scale,denominator);
        if(other!=expected[bin]) throw std::logic_error("Unexpected smaller cap");
        int index=2*(1-bin);
        rectangles[index]={cuts[bin+1],other};
        rectangles[index+1]={other,cuts[bin+1]};
    }
    rectangles[4]={cuts[0],cuts[0]};
    if(Big(81)*td<=Big(48)*tn)
        throw std::logic_error("The safe depth cap 5/4 is insufficient");
}

std::array<std::array<Small,4>,4> excursion_caps(int number) {
    std::array<std::array<Small,4>,4> caps{};
    for(int m=0;m<3;++m) {
        int choice=number%5;number/=5;
        for(int side=0;side<2;++side) {
            int i=matching[m][side][0],j=matching[m][side][1];
            caps[i][j]=caps[j][i]=rectangles[choice][side];
        }
    }
    return caps;
}

bool contract(Cell& cell) {
    bool change;
    do {
        auto previous=cell.depth;
        for(int i=0;i<4;++i) {
            cell.depth[i].low=std::max(Small(0),cell.depth[i].low);
            cell.depth[i].high=std::min(depth_sum,cell.depth[i].high);
            for(int j=i+1;j<4;++j)
                cell.depth[i].low=std::max(cell.depth[i].low,cell.depth[j].low);
            for(int j=0;j<i;++j)
                cell.depth[i].high=std::min(cell.depth[i].high,cell.depth[j].high);
        }
        for(int i=0;i<4;++i) {
            Small low=0,high=0;
            for(int j=0;j<4;++j) if(j!=i) {
                low+=cell.depth[j].low;high+=cell.depth[j].high;
            }
            cell.depth[i].low=std::max(cell.depth[i].low,depth_sum-high);
            cell.depth[i].high=std::min(cell.depth[i].high,depth_sum-low);
        }
        change=false;
        for(int i=0;i<4;++i) {
            auto& a=cell.depth[i];
            if(a.low>a.high) return false;
            if(Big(td)*(scale+a.low)*(scale+a.low)>Big(3)*tn*scale*scale)
                return false;
            change |= a.low!=previous[i].low || a.high!=previous[i].high;
        }
    } while(change);
    return true;
}

std::vector<Row> polygon_vertices(const Cell& cell,int row,
                                 const std::array<Small,4>& caps) {
    std::array<int,3> columns{};int count=0;
    for(int j=0;j<4;++j) if(j!=row) columns[count++]=j;
    std::vector<Inequality> inequalities;
    // Eliminate the third coordinate: y2=row_sum-y0-y1. Every remaining
    // inequality is A*y0+B*y1<=C. This is independent of the primary
    // checker's three-dimensional Cramer-rule construction.
    auto add=[&](const std::array<Small,3>& a,Small b) {
        inequalities.push_back({a[0]-a[2],a[1]-a[2],b-a[2]*row_sum});
    };
    Small beta=std::min(scale,ceil_positive(Big(tn)*scale*scale,
                                          Big(td)*(scale+cell.depth[row].low)));
    for(int j=0;j<3;++j) {
        int col=columns[j];
        Small lower=std::max(Small(0),cell.depth[row].low+cell.depth[col].low
                              -ceil_positive(Big(caps[col])*scale,cap_scale));
        Small upper=cell.depth[col].high+beta;
        if(lower>upper) return {};
        std::array<Small,3> a{};a[j]=1;add(a,upper);
        a[j]=-1;add(a,-lower);
    }
    if(cell.least[row]>=0) {
        int m=0;while(columns[m]!=cell.least[row]) ++m;
        for(int j=0;j<3;++j) if(j!=m) {
            std::array<Small,3> a{};a[m]=1;a[j]=-1;
            add(a,cell.depth[columns[m]].high-cell.depth[columns[j]].low);
        }
    }
    std::vector<Row> result;
    for(std::size_t p=0;p<inequalities.size();++p)
    for(std::size_t q=p+1;q<inequalities.size();++q) {
        const auto& a=inequalities[p];const auto& b=inequalities[q];
        Small determinant=a.first*b.second-b.first*a.second;
        if(determinant==0) continue;
        if(6%std::abs(determinant)!=0)
            throw std::logic_error("Unrepresented row-vertex denominator");
        Small y0=(6/determinant)*(a.bound*b.second-b.bound*a.second);
        Small y1=(6/determinant)*(a.first*b.bound-b.first*a.bound);
        bool feasible=true;
        for(const auto& h:inequalities)
            if(h.first*y0+h.second*y1>6*h.bound) {feasible=false;break;}
        if(!feasible) continue;
        Small y2=6*row_sum-y0-y1;
        if(y0<0 || y1<0 || y2<0) throw std::logic_error("Negative row coordinate");
        Row vertex{};vertex[columns[0]]=y0;vertex[columns[1]]=y1;vertex[columns[2]]=y2;
        result.push_back(vertex);
    }
    std::sort(result.begin(),result.end());
    result.erase(std::unique(result.begin(),result.end()),result.end());
    return result;
}

// Test nonnegativity of constant+sum coefficient_i*A_i for all integer or
// real A_i in the box with sum A_i=depth_sum. Ordering is deliberately
// discarded. Start at all lower endpoints and allocate the remaining
// depth to the smallest coefficients, subject to upper capacities.
bool affine_nonnegative(const Cell& cell,Big constant,
                        const std::array<Big,4>& coefficient) {
    Small left=depth_sum;
    Big least=coefficient[0];
    for(int i=0;i<4;++i) {
        constant+=cell.depth[i].low*coefficient[i];
        left-=cell.depth[i].low;
        if(coefficient[i]<least) least=coefficient[i];
    }
    if(left<0) throw std::logic_error("Invalid lower depth sum");
    // A cheap rigorous bound often avoids sorting. It ignores capacities.
    if(constant+left*least>=0) return true;
    std::array<int,4> order{0,1,2,3};
    for(int pos=1;pos<4;++pos) {
        int value=order[pos],j=pos;
        while(j>0 && coefficient[value]<coefficient[order[j-1]]) {
            order[j]=order[j-1];--j;
        }
        order[j]=value;
    }
    for(int i:order) {
        Small amount=std::min(left,cell.depth[i].high-cell.depth[i].low);
        constant+=amount*coefficient[i];left-=amount;
    }
    if(left!=0) throw std::logic_error("Invalid upper depth sum");
    return constant>=0;
}

Decision certify(const Cell& cell,const std::array<std::array<Small,4>,4>& caps) {
    std::array<std::vector<Row>,4> vertices;
    for(int i=0;i<4;++i) {
        vertices[i]=polygon_vertices(cell,i,caps[i]);
        if(vertices[i].empty()) return Decision::empty;
    }
    std::vector<std::pair<int,int>> pairs;
    for(int i=0;i<4;++i) for(int j=i+1;j<4;++j)
        if(cell.least[i]==j && cell.least[j]==i) pairs.emplace_back(i,j);
    if(pairs.size()>2) throw std::logic_error("Mutual minima must form a matching");
    constexpr Small multipliers[]={0,2,4,6,8,12,16};
    std::vector<Candidate> candidates;
    std::array<std::array<int,4>,13> weights;
    weights[0]={1,1,1,1};
    constexpr int alternatives[]={0,1,3};
    for(int i=0;i<4;++i) for(int j=0;j<3;++j) {
        auto& w=weights[1+3*i+j];w={2,2,2,2};w[i]=alternatives[j];
    }
    for(auto w:weights) for(Small mu:multipliers)
        if(mu==0 || !pairs.empty()) candidates.push_back({w,mu,true});
    if(!pairs.empty()) {
        std::array<int,4> extra{7,11,20,20};
        do {candidates.push_back({extra,54,true});}
        while(std::next_permutation(extra.begin(),extra.end()));
        extra={1,2,3,3};
        do {candidates.push_back({extra,11,true});}
        while(std::next_permutation(extra.begin(),extra.end()));
    }
    int remaining=candidates.size();
    const Big cube=Big(vertex_scale)*vertex_scale*vertex_scale;
    const Big target=tn*cube;
    const Big defect_constant=(Big(volume_n)*scale
                       -volume_scale*(scale+depth_sum))*cube;
    auto cycle=[](const Row& a,const Row& b,const Row& c,int i,int j,int k)->Big {
        return Big(a[j])*b[k]*c[i]+Big(a[k])*b[i]*c[j];
    };
    for(const Row& a:vertices[0]) for(const Row& b:vertices[1])
    for(const Row& c:vertices[2]) {
        const Big d3=td*cycle(a,b,c,0,1,2)-target;
        for(const Row& d:vertices[3]) {
            std::array<Big,4> deficits={td*cycle(b,c,d,1,2,3)-target,
                td*cycle(a,c,d,0,2,3)-target,
                td*cycle(a,b,d,0,1,3)-target,d3};
            const std::array<const Row*,4> rows{&a,&b,&c,&d};
            Row linear{};Big products=0;
            for(auto edge:pairs) {
                int i=edge.first,j=edge.second;
                linear[i]+=(*rows[i])[j];linear[j]+=(*rows[j])[i];
                products+=Big((*rows[i])[j])*(*rows[j])[i];
            }
            // The raw defect equals sum a_i*Y_ij - sum Y_ij*Y_ji.
            // All terms below have common scale TD*RD*Q*(6Q)^3.
            Big defect_offset=-(Big(volume_scale)*scale*vertex_scale*products
                                +defect_constant);
            for(auto& candidate:candidates) if(candidate.live) {
                Big constant=candidate.multiplier*td*defect_offset;
                std::array<Big,4> coefficients;
                for(int i=0;i<4;++i) {
                    Big corner=volume_scale*candidate.k[i]*deficits[i];
                    constant+=depth_sum*corner;
                    coefficients[i]=-corner
                        +Big(candidate.multiplier)*td*volume_scale*linear[i]
                                                   *vertex_scale*vertex_scale;
                }
                if(!affine_nonnegative(cell,constant,coefficients)) {
                    candidate.live=false;
                    if(--remaining==0) return Decision::unresolved;
                }
            }
        }
    }
    for(const auto& candidate:candidates) if(candidate.live)
        return candidate.multiplier==0?Decision::proof:Decision::defect;
    throw std::logic_error("Lost all accepted candidates");
}

Statistics prove_case(int code) {
    const auto caps=excursion_caps(code);
    Cell initial;initial.generation=0;initial.least.fill(-1);
    Small safe_cap=ceil_positive(Big(5)*scale,4);
    for(auto& a:initial.depth) a={0,safe_cap};
    std::vector<Cell> pending{initial};
    Statistics result;
    while(!pending.empty()) {
        Cell cell=pending.back();pending.pop_back();
        ++result.nodes;result.deepest=std::max(result.deepest,cell.generation);
        if(!contract(cell)) {++result.empty;continue;}
        Decision decision=certify(cell,caps);
        if(decision==Decision::empty) {++result.empty;continue;}
        if(decision!=Decision::unresolved) {
            ++result.proof;if(decision==Decision::defect) ++result.defect;continue;
        }
        int widest=0;
        for(int i=1;i<3;++i)
            if(cell.depth[i].high-cell.depth[i].low>
               cell.depth[widest].high-cell.depth[widest].low) widest=i;
        Small midpoint=cell.depth[widest].low
                     +(cell.depth[widest].high-cell.depth[widest].low)/2;
        int unassigned=-1;
        for(int i=0;i<4;++i) if(cell.least[i]<0) {unassigned=i;break;}
        if(unassigned>=0 && (cell.generation>=12 ||
                             midpoint<=cell.depth[widest].low ||
                             midpoint>=cell.depth[widest].high)) {
            ++result.ternary;
            for(int j=3;j>=0;--j) if(j!=unassigned) {
                Cell child=cell;++child.generation;child.least[unassigned]=j;
                pending.push_back(child);
            }
            continue;
        }
        if(cell.generation>=90 || midpoint<=cell.depth[widest].low ||
           midpoint>=cell.depth[widest].high) {
            std::cerr<<"UNRESOLVED case="<<code<<" depth="<<cell.generation<<'\n';
            throw std::runtime_error("Proof traversal incomplete");
        }
        ++result.binary;
        Cell upper=cell,lower=cell;++upper.generation;++lower.generation;
        upper.depth[widest].low=midpoint;lower.depth[widest].high=midpoint;
        pending.push_back(upper);pending.push_back(lower);
    }
    if(result.nodes!=1+2*result.binary+3*result.ternary ||
       result.nodes!=result.proof+result.empty+result.binary+result.ternary)
        throw std::logic_error("Tree-accounting mismatch");
    return result;
}

int main(int argc,char**argv) {
    try {
        int first=argc>1?std::atoi(argv[1]):0;
        int end=argc>2?std::atoi(argv[2]):125;
        if(argc>3 || first<0 || first>=end || end>125)
            throw std::logic_error("Expected optional range 0 <= first < end <= 125");
        set_constants();
        auto start=std::chrono::steady_clock::now();
        std::cout<<"INDEPENDENT: theta="<<tn<<'/'<<td<<" total_depth="<<dn<<'/'<<dd
                 <<" volume_cap="<<volume_n<<"/1000 scale=2^20\n";
#ifdef USE_GMP
        std::cout<<"Arithmetic: GMP arbitrary-precision integers\n";
#else
        std::cout<<"Arithmetic: signed 128-bit integers\n";
#endif
        std::cout<<"Rectangles:";
        for(auto r:rectangles) std::cout<<" ("<<r[0]<<','<<r[1]<<")/1000000";
        std::cout<<'\n'<<std::flush;
        Statistics total;
        for(int code=first;code<end;++code) {
            auto s=prove_case(code);
            total.nodes+=s.nodes;total.proof+=s.proof;total.empty+=s.empty;
            total.binary+=s.binary;total.ternary+=s.ternary;total.defect+=s.defect;
            total.deepest=std::max(total.deepest,s.deepest);
            std::cout<<"case="<<code<<" nodes="<<s.nodes<<" proof="<<s.proof
                     <<" empty="<<s.empty<<" binary="<<s.binary<<" ternary="<<s.ternary
                     <<" defect="<<s.defect<<" depth="<<s.deepest<<'\n'<<std::flush;
        }
        if(total.nodes!=(end-first)+2*total.binary+3*total.ternary ||
           total.nodes!=total.proof+total.empty+total.binary+total.ternary)
            throw std::logic_error("Forest-accounting mismatch");
        double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<(first==0 && end==125?"FULL INDEPENDENT CERTIFICATE VERIFIED":"PARTIAL INDEPENDENT RANGE VERIFIED")
                 <<": range=["<<first<<','<<end<<") nodes="<<total.nodes
                 <<" proof="<<total.proof<<" empty="<<total.empty<<" binary="<<total.binary
                 <<" ternary="<<total.ternary<<" defect="<<total.defect
                 <<" maxdepth="<<total.deepest<<" seconds="<<seconds<<'\n';
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<"FAIL: "<<error.what()<<'\n';return 1;
    }
}
