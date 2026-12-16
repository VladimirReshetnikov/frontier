// Independent continuous-domain checker for reflected tetrahedral budgets.
// Optimized candidate-first evaluator; exact lower-endpoint objective unchanged.
// Uses 2D half-plane intersections, fixed-point depth contraction, and an
// affine objective expanded about the LOWER depth endpoints.
// Main verifier: 3D Cramer's rule and upper-endpoint deficit allocation.
// Build native: g++ -O3 -std=c++17 verify_budget_independent.cpp -o checker
// Build GMP: g++ -O3 -std=c++17 -DUSE_GMP verify_budget_independent.cpp -lgmpxx -lgmp -o checker_gmp
// Args: first end [theta_num theta_den normalized_depth_num depth_den gap_depth_num]
// Polynomial decisions are exact; elapsed time is diagnostic only.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <utility>
#ifdef USE_GMP
#include <gmpxx.h>
using Big=mpz_class;
std::int64_t small(const Big& x) { return x.get_si(); }
#else
using Big=__int128_t;
std::int64_t small(const Big& x) { return std::int64_t(x); }
#endif
using Small=std::int64_t;
using Row=std::array<Small,4>;
#ifndef ENDPOINT_BITS
#define ENDPOINT_BITS 19
#endif
constexpr Small q=Small(1)<<ENDPOINT_BITS;
constexpr Small s=6*q;
constexpr Small cap_den=1000000, volume_den=10000, defect_den=1000000;
constexpr int cover_size=5, case_count=cover_size*cover_size*cover_size;
Small tn=163,td=100,dn=16929,dd=8192,gn=16929;
Small depth_sum,row_sum,rn,eps_floor,twice_eps_floor,u_floor,u_ceil,gnum,gden;
std::array<std::array<Small,2>,cover_size> rectangles;
constexpr int matchings[3][2][2]={{{0,1},{2,3}},{{0,2},{1,3}},{{0,3},{1,2}}};
struct Interval {Small low,high;};
struct Cell {std::array<Interval,4> a,m; std::array<int,4> least,bin; unsigned generation;};
struct Statistics {
 std::uint64_t nodes=0,proof=0,empty=0,depth_splits=0,bin_splits=0,chambers=0,defect=0;
 unsigned deepest=0;
};
struct Halfplane {Small x,y,rhs;};
struct Candidate {std::array<int,4> weights;Small mu;bool live=true;};
enum class Decision {empty,proof,defect,unresolved};
using Caps=std::array<std::array<Small,4>,4>;

Small down(const Big& n,const Big& d) {
 if(d<=0)throw std::logic_error("Nonpositive divisor");
 Big z;
 if(n>=0)z=n/d;else z=-((-n+d-1)/d);
 return small(z);
}
Small up(const Big& n,const Big& d) {return -down(-n,d);}

void set_constants() {
 if((ENDPOINT_BITS!=18 && ENDPOINT_BITS!=19) || td<=0 || td>200 || tn<=td || Big(tn)*50>Big(83)*td ||
    dd<=0 || dd>8192 || q%dd!=0 || dn<2*dd || dn>gn || gn<=2*dd ||
    Big(gn-2*dd)*100>Big(7)*dd)
   throw std::logic_error("Unsupported parameter range");
 if(Big(81)*td<=Big(48)*tn)throw std::logic_error("Safe depth cap 5/4 invalid");
 // New weighted-tangent / shifted-product gap Psi(en/dd).
 // Only this analytic authorization gate differs from the supplied engine.
 const Small en=gn-2*dd;
 if(Big(tn)*2500>Big(4107)*td || Big(en)*5000<Big(321)*dd)
   throw std::logic_error("Weighted analytic gap parameter range is invalid");
 // 625 Psi(e) = 1250-3750e+4500e^2-3040e^3+1208e^4-250e^5+20e^6.
 constexpr Small gap_coefficients[7]={1250,-3750,4500,-3040,1208,-250,20};
 std::array<Big,7> ep,dp;ep[0]=1;dp[0]=1;
 for(int k=1;k<=6;++k){ep[k]=ep[k-1]*en;dp[k]=dp[k-1]*dd;}
 Big gap_numerator=0;
 for(int k=0;k<=6;++k)gap_numerator+=Big(gap_coefficients[k])*ep[k]*dp[6-k];
 if(gap_numerator*td<Big(625)*tn*dp[6])
   throw std::logic_error("Weighted analytic depth gap is insufficient");
 depth_sum=dn*(q/dd);row_sum=q+depth_sum;
 rn=30000;
 while(Big(td)*rn*rn*rn<Big(27)*tn*volume_den*volume_den*volume_den)++rn;
 eps_floor=down(Big(gn-dn)*q,Big(3)*gn);
 twice_eps_floor=down(Big(2)*(gn-dn)*q,Big(3)*gn);
 u_floor=down(Big(gn-dn)*defect_den,Big(3)*gn);
 u_ceil=up(Big(gn-dn)*defect_den,Big(3)*gn);
 gnum=tn*tn+3*tn*td-2*td*td;gden=td*(tn+td);
 if(Big(gnum)*volume_den>=Big(rn)*gden)
   throw std::logic_error("Uniform reflected budget must be below R");
 // Outer cover: two bins above a central square, both orientations.
 Small root=0;
 while(Big(td)*(20000+root)*(20000+root)<Big(tn)*400000000)++root;
 Small central=100*root,largest=up(Big(tn-td)*cap_den,td);
 if(central<0 || central>largest)throw std::logic_error("Invalid cover");
 auto secondary=[](Small point) {
   Small best=up(Big(tn-td)*cap_den,td);
   for(Small weight=1;weight<1000;++weight) {
     const Big first=Big(1000)*cap_den+weight*point;
     const Big numerator=Big(1000)*(Big(tn)*1000*cap_den-td*first)*cap_den;
     const Big denominator=Big(td)*(1000-weight)*first;
     best=std::min(best,up(numerator,denominator));
   }
   return best;
 };
 constexpr int bins=(cover_size-1)/2;
 for(int bin=0;bin<bins;++bin) {
   const Small lower=central+(largest-central)*bin/bins;
   const Small upper=central+up(Big(largest-central)*(bin+1),bins);
   const Small secondary_cap=secondary(lower);
   rectangles[2*(bins-1-bin)]={upper,secondary_cap};
   rectangles[2*(bins-1-bin)+1]={secondary_cap,upper};
 }
 rectangles[cover_size-1]={central,central};
}

Caps excursion_caps(int code) {
 Caps result{};
 for(int k=0;k<3;++k) {
   int digit=code%cover_size;code/=cover_size;
   for(int side=0;side<2;++side) {
     int i=matchings[k][side][0],j=matchings[k][side][1];
     result[i][j]=result[j][i]=rectangles[digit][side];
   }
 }
 return result;
}

bool contract(Cell& cell,const Caps& caps) {
 bool changed;
 do {
   auto previous=cell.a;
   for(int i=0;i<4;++i) {
     cell.a[i].low=std::max(Small(0),cell.a[i].low);
     cell.a[i].high=std::min(depth_sum,cell.a[i].high);
     for(int j=i+1;j<4;++j)cell.a[i].low=std::max(cell.a[i].low,cell.a[j].low);
     for(int j=0;j<i;++j)cell.a[i].high=std::min(cell.a[i].high,cell.a[j].high);
   }
   for(int i=0;i<4;++i) {
     Small lower=0,upper=0;
     for(int j=0;j<4;++j)if(i!=j){lower+=cell.a[j].low;upper+=cell.a[j].high;}
     cell.a[i].low=std::max(cell.a[i].low,depth_sum-upper);
     cell.a[i].high=std::min(cell.a[i].high,depth_sum-lower);
   }
   changed=false;
   for(int i=0;i<4;++i) {
     const auto& a=cell.a[i];
     if(a.low>a.high)return false;
     const Big shifted=q+a.low;
     if(Big(td)*shifted*(Big(gn)*shifted+Big(2)*(gn-dn)*q)>
        Big(3)*tn*gn*q*q)return false;
     changed|=a.low!=previous[i].low || a.high!=previous[i].high;
   }
 }while(changed);
 for(int i=0;i<4;++i)if(cell.least[i]>=0) {
   const int j=cell.least[i];
   const Small cap=up(Big(dn)*caps[i][j]*q,Big(gn)*cap_den);
   cell.m[i].low=std::max(cell.m[i].low,cell.a[i].low-cap+eps_floor);
   cell.m[i].low=std::max(cell.m[i].low,eps_floor-cell.a[j].high);
   cell.m[i].high=std::min(cell.m[i].high,up(Big(q)+cell.a[i].high,3));
   if(cell.bin[i]>0)cell.m[i].low=std::max(cell.m[i].low,cell.bin[i]*(q/8));
   if(cell.bin[i]>=0 && cell.bin[i]<3)cell.m[i].high=std::min(cell.m[i].high,(cell.bin[i]+1)*(q/8));
   if(cell.m[i].low>cell.m[i].high)return false;
 }
 return true;
}

std::vector<Row> vertices(const Cell& cell,int row,const Row& caps) {
 std::array<int,3> columns;int count=0;
 for(int j=0;j<4;++j)if(j!=row)columns[count++]=j;
 std::vector<Halfplane> halfplanes;
 // Eliminate y_2=row_sum-y_0-y_1, then intersect pairs of 2D lines.
 auto add=[&](const std::array<Small,3>& coefficient,Small rhs) {
   halfplanes.push_back({coefficient[0]-coefficient[2],coefficient[1]-coefficient[2],
                        rhs-coefficient[2]*row_sum});
 };
 Small beta=std::min(q,up(Big(tn)*q*q,Big(td)*(q+cell.a[row].low)));
 for(int k=0;k<3;++k) {
   int j=columns[k];
   Small lower=eps_floor+std::max(Small(0),cell.a[row].low+cell.a[j].low
                   -up(Big(dn)*caps[j]*q,Big(gn)*cap_den));
   Small upper=cell.a[j].high+beta-twice_eps_floor;
   if(cell.least[row]==j) {
     lower=std::max(lower,cell.m[row].low+cell.a[j].low);
     upper=std::min(upper,cell.m[row].high+cell.a[j].high);
   }
   if(lower>upper)return {};
   std::array<Small,3> normal{};normal[k]=1;add(normal,upper);
   normal[k]=-1;add(normal,-lower);
 }
 if(cell.least[row]>=0) {
   int selected=0;while(columns[selected]!=cell.least[row])++selected;
   for(int k=0;k<3;++k)if(k!=selected) {
     std::array<Small,3> normal{};normal[selected]=1;normal[k]=-1;
     add(normal,cell.a[columns[selected]].high-cell.a[columns[k]].low);
   }
 }
 std::vector<Row> result;
 for(std::size_t i=0;i<halfplanes.size();++i)
 for(std::size_t j=i+1;j<halfplanes.size();++j) {
   const auto& a=halfplanes[i];const auto& b=halfplanes[j];
   const Small det=a.x*b.y-b.x*a.y;
   if(det==0)continue;
   if(6%std::abs(det)!=0)throw std::logic_error("Unsupported vertex denominator");
   const Small x=(6/det)*(a.rhs*b.y-b.rhs*a.y);
   const Small y=(6/det)*(a.x*b.rhs-b.x*a.rhs);
   bool feasible=true;
   for(const auto& h:halfplanes)if(h.x*x+h.y*y>6*h.rhs){feasible=false;break;}
   if(!feasible)continue;
   Small z=6*row_sum-x-y;
   if(x<0 || y<0 || z<0)throw std::logic_error("Negative polygon vertex");
   Row r{};r[columns[0]]=x;r[columns[1]]=y;r[columns[2]]=z;result.push_back(r);
 }
 std::sort(result.begin(),result.end());
 result.erase(std::unique(result.begin(),result.end()),result.end());
 return result;
}

// Deliberately evaluate the positive terms separately and round each upward.
// This differs from the primary common-denominator budget evaluator, adding
// at most two units of q^-1 to a face bound while preserving soundness.
Small mixed_budget(const Cell& cell,const Caps& caps,int missing) {
 Small faces=0;
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)if(i!=missing && j!=missing)faces+=caps[i][j];
 const Small uniform=up(Big(dn)*rn*q,Big(gn)*volume_den)
                    +up(Big(gn-dn)*gnum*q,Big(gn)*gden);
 auto face_endpoint=[&](Small numerator,Small denominator) {
   return up(Big(numerator)*rn*q,Big(denominator)*volume_den)
     +up(Big(denominator-numerator)*(2*cap_den+faces)*q,Big(3)*denominator*cap_den)
     +up(Big(2)*cell.a[missing].high*(denominator-numerator),Big(3)*numerator);
 };
 const Small first=face_endpoint(dn,gn);
 const Small last=face_endpoint(dn*volume_den,dd*(rn-volume_den));
 return std::min(uniform,std::max(first,last));
}

bool affine_nonnegative(const Cell& cell,Big constant,const std::array<Big,4>& coefficient) {
 Small left=depth_sum;Big least=coefficient[0];
 for(int i=0;i<4;++i) {
   constant+=cell.a[i].low*coefficient[i];left-=cell.a[i].low;
   if(coefficient[i]<least)least=coefficient[i];
 }
 if(left<0)throw std::logic_error("Invalid lower depth sum");
 if(constant+left*least>=0)return true;
 std::array<int,4> order{0,1,2,3};
 for(int k=1;k<4;++k) {
   int value=order[k],j=k;
   while(j>0 && coefficient[value]<coefficient[order[j-1]]){order[j]=order[j-1];--j;}
   order[j]=value;
 }
 for(int i:order) {
   Small take=std::min(left,cell.a[i].high-cell.a[i].low);
   constant+=take*coefficient[i];left-=take;
 }
 if(left!=0)throw std::logic_error("Invalid upper depth sum");
 return constant>=0;
}

std::vector<Candidate> candidate_family(bool extended,bool defects) {
 std::vector<Candidate> output;
 if(defects)output.push_back({{0,0,0,0},1,true});
 const std::vector<Small> mus=extended?std::vector<Small>{0,2,4,6,7,8,10,11,12,14,16,17,18,20,24,28,30,32}
                                        :std::vector<Small>{0,2,4,6,7,8,12,16};
 std::vector<std::array<int,4>> weights{{1,1,1,1}};
 for(int exceptional=0;exceptional<4;++exceptional)for(int value:{0,1,3}) {
   std::array<int,4> w{2,2,2,2};w[exceptional]=value;weights.push_back(w);
 }
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){std::array<int,4> w{2,2,2,2};w[i]=w[j]=1;weights.push_back(w);}
 if(extended)for(std::array<int,4> w:{std::array<int,4>{1,3,5,5},std::array<int,4>{2,1,3,3},
      std::array<int,4>{2,3,5,5},std::array<int,4>{1,1,2,2},std::array<int,4>{2,5,6,6}}) {
   std::sort(w.begin(),w.end());do{weights.push_back(w);}while(std::next_permutation(w.begin(),w.end()));
 }
 for(auto w:weights)for(Small mu:mus)if(mu==0 || defects)output.push_back({w,mu,true});
 if(defects){std::array<int,4> w{1,2,3,3};do{for(Small mu:{10,11,12})output.push_back({w,mu,true});}
             while(std::next_permutation(w.begin(),w.end()));}
 return output;
}

Decision certify_phase(const Cell& cell,const Caps& caps,
                       const std::array<std::vector<Row>,4>& row_vertices,bool extended) {
 std::vector<std::pair<int,int>> pairs;
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)
   if(cell.least[i]==j && cell.least[j]==i)pairs.emplace_back(i,j);
 if(pairs.size()>2)throw std::logic_error("Selected edges are not a matching");
 auto candidates=candidate_family(extended,!pairs.empty());
 const Big cube=Big(s)*s*s;
 std::array<Big,4> target;
 for(int i=0;i<4;++i) {
   const Small budget=mixed_budget(cell,caps,i),scaled=6*budget;
   const Big reflected=Big(td)*scaled*scaled*scaled;
   const Big original=Big(27)*tn*cube;
   target[i]=reflected<original?reflected:original;
 }
 const Small count=pairs.size();
 const Big denominator=Big(9)*gn*gn*volume_den*dd;
 const Big c1=Big(9)*dn*dn*(rn-volume_den)*dd;
 const Big c2=Big(9)*dn*dn*gn*volume_den;
 const Big c3=Big(count)*(gn-dn)*(gn-dn)*volume_den*dd;
 const Small cn=up((c1-c2+c3)*defect_den,denominator);
 auto cycle=[](const Row& a,const Row& b,const Row& c,int i,int j,int k)->Big {
   return Big(a[j])*b[k]*c[i]+Big(a[k])*b[i]*c[j];
 };
 struct TupleData {
   std::array<Big,4> corner,defect_coefficient;
   Big defect_constant;
 };
 const std::size_t total=row_vertices[0].size()*row_vertices[1].size()*row_vertices[2].size()*row_vertices[3].size();
 std::vector<TupleData> cache;cache.reserve(std::min(total,std::size_t(16)));
 auto append=[&]() {
   std::size_t ordinal=cache.size();std::array<std::size_t,4> indices;
   for(int i=3;i>=0;--i){indices[i]=ordinal%row_vertices[i].size();ordinal/=row_vertices[i].size();}
   if(ordinal!=0)throw std::logic_error("Tuple index overflow");
   const Row& a=row_vertices[0][indices[0]];
   const Row& b=row_vertices[1][indices[1]];
   const Row& c=row_vertices[2][indices[2]];
   const Row& d=row_vertices[3][indices[3]];
   TupleData data;
   data.corner={Big(defect_den)*(Big(27)*td*cycle(b,c,d,1,2,3)-target[0]),
     Big(defect_den)*(Big(27)*td*cycle(a,c,d,0,2,3)-target[1]),
     Big(defect_den)*(Big(27)*td*cycle(a,b,d,0,1,3)-target[2]),
     Big(defect_den)*(Big(27)*td*cycle(a,b,c,0,1,2)-target[3])};
   std::array<const Row*,4> rows{&a,&b,&c,&d};
   Row linear{},degree{};Big products=0;
   for(auto edge:pairs) {
     int i=edge.first,j=edge.second;
     linear[i]+=(*rows[i])[j];linear[j]+=(*rows[j])[i];
     ++degree[i];++degree[j];products+=Big((*rows[i])[j])*(*rows[j])[i];
   }
   Big offset=-Big(defect_den)*q*s*products-Big(cn)*q*cube;
   for(int i=0;i<4;++i)offset+=Big(u_floor)*q*linear[i]*s*s;
   data.defect_constant=Big(27)*td*offset;
   for(int i=0;i<4;++i)data.defect_coefficient[i]=Big(27)*td*
      (Big(defect_den)*linear[i]*s*s-Big(u_ceil)*degree[i]*cube);
   cache.push_back(std::move(data));
 };
 // One candidate must work for ALL tuples. The candidate-first order and
 // lazy exact cache preserve both quantifiers and every acceptance predicate.
 for(const auto& candidate:candidates) {
   bool survives=true;
   for(std::size_t index=0;index<total;++index) {
     if(index==cache.size())append();
     const auto& data=cache[index];
     Big constant=candidate.mu*data.defect_constant;
     std::array<Big,4> coefficient;
     for(int i=0;i<4;++i) {
       Big corner=candidate.weights[i]*data.corner[i];
       constant+=depth_sum*corner;
       coefficient[i]=-corner+candidate.mu*data.defect_coefficient[i];
     }
     if(!affine_nonnegative(cell,constant,coefficient)){survives=false;break;}
   }
   if(survives)return candidate.mu==0?Decision::proof:Decision::defect;
 }
 return Decision::unresolved;
}

bool direct_defect(const Cell& cell) {
 Small count=0,minimum_sum=0;Big raw=0;
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)
 if(cell.least[i]==j && cell.least[j]==i) {
   ++count;minimum_sum+=cell.m[i].low+cell.m[j].low;
   Big largest=Big(cell.m[i].low)*cell.m[j].low;
   for(Small x:{cell.m[i].low,cell.m[i].high})
   for(Small y:{cell.m[j].low,cell.m[j].high}) {
     Big product=Big(x)*y;if(product>largest)largest=product;
   }
   raw+=Big(cell.a[i].low)*cell.a[j].low-largest;
 }
 if(count==0)return false;
 // Exact, unrounded F_J(kappa) lower bound. Common denominator is
 // 9*gn^2*dd*volume_den*q^2, positive. Products of minimum-coordinate
 // intervals are maximized at their rectangle corners.
 Big bound=Big(9)*gn*gn*dd*volume_den*raw;
 bound+=Big(3)*(gn-dn)*gn*dd*volume_den*q*minimum_sum;
 bound-=Big(count)*(gn-dn)*(gn-dn)*dd*volume_den*q*q;
 bound-=Big(9)*dn*dn*(rn-volume_den)*dd*q*q;
 bound+=Big(9)*dn*dn*gn*volume_den*q*q;
 return bound>=0;
}

bool row_defect(const Cell& cell,const std::array<std::vector<Row>,4>& rows) {
 std::vector<std::pair<int,int>> pairs;
 std::array<std::array<Small,2>,4> ends{};
 std::array<Small,4> degree{};
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)if(cell.least[i]==j && cell.least[j]==i){
   pairs.emplace_back(i,j);degree[i]=degree[j]=1;
 }
 if(pairs.empty())return false;
 for(int i=0;i<4;++i)if(degree[i]) {
   const int j=cell.least[i];ends[i]={10*s,-10*s};
   for(const auto& row:rows[i]){ends[i][0]=std::min(ends[i][0],row[j]);ends[i][1]=std::max(ends[i][1],row[j]);}
 }
 const Big cube=Big(s)*s*s;
 const Big denominator=Big(9)*gn*gn*volume_den*dd;
 const Big numerator=Big(9)*dn*dn*(rn-volume_den)*dd-Big(9)*dn*dn*gn*volume_den
                    +Big(Small(pairs.size()))*(gn-dn)*(gn-dn)*volume_den*dd;
 const Small cn=up(numerator*defect_den,denominator);
 for(int bits=0;bits<16;++bits) {
   Row y;for(int i=0;i<4;++i)y[i]=ends[i][(bits>>i)&1];
   Big products=0;for(auto edge:pairs)products+=Big(y[edge.first])*y[edge.second];
   Big constant=-Big(defect_den)*q*s*products-Big(cn)*q*cube;
   std::array<Big,4> coefficients;
   for(int i=0;i<4;++i) {
     constant+=Big(u_floor)*q*y[i]*s*s;
     coefficients[i]=Big(defect_den)*y[i]*s*s-Big(u_ceil)*degree[i]*cube;
   }
   if(!affine_nonnegative(cell,constant,coefficients))return false;
 }
 return true;
}

Decision certify(const Cell& cell,const Caps& caps) {
 std::array<std::vector<Row>,4> all;
 for(int i=0;i<4;++i){all[i]=vertices(cell,i,caps[i]);if(all[i].empty())return Decision::empty;}
 if(row_defect(cell,all))return Decision::defect;
 // A single corner involves only three rows. Test these certificates on
 // triples directly, avoiding enumeration of the irrelevant fourth row.
 for(int omitted=0;omitted<4;++omitted) {
   std::array<int,3> index;int count=0;
   for(int i=0;i<4;++i)if(i!=omitted)index[count++]=i;
   const Small scaled=6*mixed_budget(cell,caps,omitted);
   const Big first=Big(td)*scaled*scaled*scaled;
   const Big second=Big(27)*tn*s*s*s;
   const Big threshold=first<second?first:second;
   bool valid=true;
   for(const Row& a:all[index[0]]) {
     if(!valid)break;
     for(const Row& b:all[index[1]]) {
       if(!valid)break;
       for(const Row& c:all[index[2]]) {
         const Big value=Big(a[index[1]])*b[index[2]]*c[index[0]]
                        +Big(a[index[2]])*b[index[0]]*c[index[1]];
         if(Big(27)*td*value<threshold){valid=false;break;}
       }
     }
   }
   if(valid)return Decision::proof;
 }
 auto first=certify_phase(cell,caps,all,false);
 if(first!=Decision::unresolved)return first;
 for(int i=0;i<4;++i)if(cell.least[i]<0 || cell.a[i].high-cell.a[i].low>q/16
                         || cell.m[i].high-cell.m[i].low>q/4)
   return Decision::unresolved;
 return certify_phase(cell,caps,all,true);
}

Statistics prove_case(int code) {
 const Caps caps=excursion_caps(code);
 Cell initial;initial.generation=0;initial.least.fill(-1);initial.bin.fill(-1);
 for(auto& a:initial.a)a={0,up(Big(5)*q,4)};
 for(auto& m:initial.m)m={-q,q};
 std::vector<Cell> pending{initial};Statistics result;
 while(!pending.empty()) {
   Cell cell=pending.back();pending.pop_back();
   ++result.nodes;result.deepest=std::max(result.deepest,cell.generation);
   if(!contract(cell,caps)){++result.empty;continue;}
   const auto decision=direct_defect(cell)?Decision::defect:certify(cell,caps);
   if(decision==Decision::empty){++result.empty;continue;}
   if(decision!=Decision::unresolved){++result.proof;if(decision==Decision::defect)++result.defect;continue;}
   int widest=0;
   for(int i=1;i<3;++i)if(cell.a[i].high-cell.a[i].low>cell.a[widest].high-cell.a[widest].low)widest=i;
   const Small midpoint=cell.a[widest].low+(cell.a[widest].high-cell.a[widest].low)/2;
   int unset=-1;for(int i=0;i<4;++i)if(cell.least[i]<0){unset=i;break;}
   if(unset>=0 && (cell.generation>=12 || midpoint<=cell.a[widest].low || midpoint>=cell.a[widest].high)) {
     ++result.chambers;
     for(int j=3;j>=0;--j)if(j!=unset){Cell child=cell;++child.generation;child.least[unset]=j;pending.push_back(child);}
     continue;
   }
   int unbinned=-1;for(int i=0;i<4;++i)if(cell.bin[i]<0){unbinned=i;break;}
   Small max_width=0;for(const auto& a:cell.a)max_width=std::max(max_width,a.high-a.low);
   if(unset<0 && unbinned>=0 && (cell.generation>=24 || max_width<=q/32
      || midpoint<=cell.a[widest].low || midpoint>=cell.a[widest].high)) {
     ++result.bin_splits;
     for(int bin=3;bin>=0;--bin){Cell child=cell;++child.generation;child.bin[unbinned]=bin;pending.push_back(child);}
     continue;
   }
   if(cell.generation>=130 || midpoint<=cell.a[widest].low || midpoint>=cell.a[widest].high) {
     std::cerr<<"UNRESOLVED case="<<code<<" generation="<<cell.generation<<'\n';
     throw std::runtime_error("Incomplete proof traversal");
   }
   ++result.depth_splits;
   Cell upper=cell,lower=cell;++upper.generation;++lower.generation;
   upper.a[widest].low=midpoint;lower.a[widest].high=midpoint;
   pending.push_back(upper);pending.push_back(lower);
 }
 if(result.nodes!=1+2*result.depth_splits+4*result.bin_splits+3*result.chambers ||
    result.nodes!=result.proof+result.empty+result.depth_splits+result.bin_splits+result.chambers)
   throw std::logic_error("Tree accounting mismatch");
 return result;
}

int main(int argc,char** argv) {
 try {
   int first=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):case_count;
   if(argc>3)tn=std::atoll(argv[3]);if(argc>4)td=std::atoll(argv[4]);
   if(argc>5)dn=std::atoll(argv[5]);if(argc>6)dd=std::atoll(argv[6]);if(argc>7)gn=std::atoll(argv[7]);
   if(first<0 || end>case_count || first>=end)throw std::logic_error("Invalid range");
   set_constants();
   const auto start=std::chrono::steady_clock::now();
   std::cout<<"INDEPENDENT theta="<<tn<<'/'<<td<<" D="<<dn<<'/'<<dd<<" gapD="<<gn<<'/'<<dd
     <<" R="<<rn<<'/'<<volume_den<<" Q=2^"<<ENDPOINT_BITS<<'\n';
#ifdef USE_GMP
   std::cout<<"Arithmetic: GMP arbitrary precision\n";
#else
   std::cout<<"Arithmetic: signed 128-bit integers\n";
#endif
   std::cout<<"Cover:";for(auto x:rectangles)std::cout<<" ("<<x[0]<<','<<x[1]<<")/1000000";
   std::cout<<'\n'<<std::flush;
   Statistics total;
   for(int code=first;code<end;++code) {
     auto v=prove_case(code);
     total.nodes+=v.nodes;total.proof+=v.proof;total.empty+=v.empty;
     total.depth_splits+=v.depth_splits;total.bin_splits+=v.bin_splits;total.chambers+=v.chambers;
     total.defect+=v.defect;total.deepest=std::max(total.deepest,v.deepest);
     std::cout<<"case="<<code<<" nodes="<<v.nodes<<" proof="<<v.proof<<" empty="<<v.empty
       <<" depth_splits="<<v.depth_splits<<" bin_splits="<<v.bin_splits<<" chambers="<<v.chambers
       <<" defect="<<v.defect<<" maxdepth="<<v.deepest<<'\n'<<std::flush;
   }
   if(total.nodes!=(end-first)+2*total.depth_splits+4*total.bin_splits+3*total.chambers ||
      total.nodes!=total.proof+total.empty+total.depth_splits+total.bin_splits+total.chambers)
     throw std::logic_error("Forest accounting mismatch");
   double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
   std::cout<<(first==0 && end==case_count?"FULL INDEPENDENT PASS":"PARTIAL INDEPENDENT PASS")
     <<" range=["<<first<<','<<end<<") nodes="<<total.nodes<<" proof="<<total.proof<<" empty="<<total.empty
     <<" depth_splits="<<total.depth_splits<<" bin_splits="<<total.bin_splits<<" chambers="<<total.chambers
     <<" defect="<<total.defect<<" maxdepth="<<total.deepest<<" seconds="<<elapsed<<'\n';
   return 0;
 }catch(const std::exception& error){std::cerr<<"FAIL: "<<error.what()<<'\n';return 1;}
}
