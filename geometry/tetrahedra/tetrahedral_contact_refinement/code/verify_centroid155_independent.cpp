// Independent verifier for theta=31/20, centroid-contracted contact rows.
// Optional arbitrary-precision arithmetic: compile with -DUSE_GMP -lgmpxx -lgmp.
// Native arithmetic safety: every retained row coordinate is in [0,3Q],
// every base weight is in [0,2Q]. Each weighted corner C_i <=108 Q^4,
// B<=432Q^4, and TD times any candidate is <=19440 Q^4 <2^111.
// Right-hand sides <=465Q^4; integer interval calculations are <2^63.
// Thus unsigned128 polynomial arithmetic and signed64 endpoints are exact.
// Independently implemented exact enclosure certificate.
// Build: g++ -std=c++17 -O3 verify_centroid155_independent.cpp -o verify_centroid155_independent
// No floating-point operation is used in any proof decision.
#ifdef USE_GMP
#include <gmpxx.h>
#endif
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I=long;
static_assert(sizeof(I)==8,"This verifier requires a 64-bit long integer.");
#ifdef USE_GMP
using Big=mpz_class;
#else
using Big=unsigned __int128;
#endif
constexpr I Q=I(1)<<24;
constexpr I TN=31,TD=20;
struct Span {I l,h;};
using Cell=std::array<Span,4>;
using Row=std::array<I,4>;
I down(I n,I d){if(d<=0)throw std::runtime_error("bad divisor");I z=n/d;if(n<0 && n%d)--z;return z;}
I up(I n,I d){return -down(-n,d);}
std::array<std::array<Span,4>,4> caps;
constexpr int pairs[3][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2}};
void set_case(int k){
 for(int p=0;p<3;++p){int t=k%5;k/=5;
  I nums[5][2]={{11,22223},{22223,11},{21,11983},{11983,21},{1,1}};
  I dens[5][2]={{20,50000},{50000,20},{40,25000},{25000,40},{2,2}};
  for(int e=0;e<2;++e){int i=pairs[p][2*e],j=pairs[p][2*e+1];
   I n=75*nums[t][e]-dens[t][e],d=78*dens[t][e];
   caps[i][j]=caps[j][i]={down(n*Q,d),up(n*Q,d)};
  }
 }
}

bool tighten(Cell& b){
 for(int pass=0;pass<5;++pass){
  for(auto &s:b){s.l=std::max(s.l,I(0));s.h=std::min(s.h,2*Q);if(s.l>s.h)return false;}
  for(int i=0;i<3;++i){b[i].l=std::max(b[i].l,b[i+1].l);b[i+1].h=std::min(b[i+1].h,b[i].h);}
  for(int i=0;i<4;++i){I sl=0,sh=0;for(int j=0;j<4;++j)if(i!=j){sl+=b[j].l;sh+=b[j].h;}b[i].l=std::max(b[i].l,2*Q-sh);b[i].h=std::min(b[i].h,2*Q-sl);}
  for(auto s:b){if(s.l>s.h)return false;if(TD*(Q+s.l)*(78*(Q+s.l)+6*Q)>3*TN*78*Q*Q)return false;}
 }
 return true;
}
std::vector<Row> vertex_lower_bounds(const Cell& b,int i){
 int idx[3],n=0;for(int j=0;j<4;++j)if(i!=j)idx[n++]=j;
 Span low[3],high[3];
 I u0=std::min(Q,down(TN*Q*Q,TD*(Q+b[i].h)));
 I u1=std::min(Q,up(TN*Q*Q,TD*(Q+b[i].l)));
 for(int t=0;t<3;++t){int j=idx[t];low[t]={std::max(down(Q,78),b[i].l+b[j].l-caps[i][j].h),std::max(up(Q,78),b[i].h+b[j].h-caps[i][j].l)};high[t]={u0-down(Q+38,39)+b[j].l,u1-down(Q,39)+b[j].h};}
 std::vector<Row> out;
 for(int free=0;free<3;++free){int fixed[2],k=0;for(int j=0;j<3;++j)if(j!=free)fixed[k++]=j;
  for(int mask=0;mask<4;++mask){Span v[3];v[fixed[0]]=(mask&1)?high[fixed[0]]:low[fixed[0]];v[fixed[1]]=(mask&2)?high[fixed[1]]:low[fixed[1]];
   v[free]={3*Q-v[fixed[0]].h-v[fixed[1]].h,3*Q-v[fixed[0]].l-v[fixed[1]].l};
   v[free].l=std::max(v[free].l,low[free].l);v[free].h=std::min(v[free].h,high[free].h);
   if(v[free].l>v[free].h)continue;
   Row r{};for(int j=0;j<3;++j)r[idx[j]]=v[j].l;out.push_back(r);
  }
 }
 // Remove only duplicates and componentwise dominated lower vectors. Every
 // polynomial used below has nonnegative coefficients in row coordinates.
 std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());
 std::vector<Row> minimal;
 for(size_t a=0;a<out.size();++a){bool redundant=false;for(size_t b0=0;b0<out.size()&&!redundant;++b0)if(a!=b0){bool le=true;for(int j=0;j<4;++j)if(out[b0][j]>out[a][j])le=false;if(le)redundant=true;}if(!redundant)minimal.push_back(out[a]);}
 return minimal;
}
struct Weight{Row w;Big rhs;};
std::vector<Weight> weight_options(const Cell& b){
 std::vector<Weight> out;Big q3=Big(Q)*Q*Q;
 Row base;for(int i=0;i<4;++i)base[i]=2*Q-b[i].h;
 out.push_back({base,Big(TN)*6*Q*q3});
 for(int special=0;special<4;++special)for(I factor:{I(0),I(1),I(3)}){
  Row w;for(int i=0;i<4;++i)w[i]=base[i]*(i==special?factor:2);
  I sumupper=12*Q+(factor-2)*(2*Q-(factor<2?b[special].h:b[special].l));
  out.push_back({w,Big(TN)*sumupper*q3});
 }
 return out;
}
Big triple(I a,I b,I c){return Big(a)*b*c;}
bool proves(const Cell& b){
 std::array<std::vector<Row>,4> rv;
 for(int i=0;i<4;++i){rv[i]=vertex_lower_bounds(b,i);if(rv[i].empty())return true;}
 auto ws=weight_options(b);unsigned valid=(1u<<ws.size())-1;
 for(const auto&r0:rv[0])for(const auto&r1:rv[1])for(const auto&r2:rv[2]){
  Big c3=triple(r0[1],r1[2],r2[0])+triple(r0[2],r1[0],r2[1]);
  for(const auto&r3:rv[3]){
   Big c0=triple(r1[2],r2[3],r3[1])+triple(r1[3],r2[1],r3[2]);
   Big c1=triple(r0[2],r2[3],r3[0])+triple(r0[3],r2[0],r3[2]);
   Big c2=triple(r0[1],r1[3],r3[0])+triple(r0[3],r1[0],r3[1]);
   // Group by omitted role, independently of the primary evaluator.
   // The same thirteen nonnegative-weight polynomials are tested, but
   // multiplication is done once per corner and the active-set mask retains
   // only candidates which have passed every preceding row-vertex tuple.
   std::array<Big,4> C={Big(2*Q-b[0].h)*c0,Big(2*Q-b[1].h)*c1,
                        Big(2*Q-b[2].h)*c2,Big(2*Q-b[3].h)*c3};
   Big B=C[0]+C[1]+C[2]+C[3];
   for(unsigned w=0;w<ws.size();++w)if(valid&(1u<<w)){
    Big value;
    if(w==0)value=B;
    else {unsigned m=(w-1)/3,k=(w-1)%3;
     if(k==0)value=2*(B-C[m]);
     else if(k==1)value=2*B-C[m];
     else value=2*B+C[m];
    }
    if(TD*value<ws[w].rhs)valid&=~(1u<<w);
   }
   if(!valid)return false;
  }
 }
 return valid!=0;
}
struct Counts{unsigned long long nodes=0,proof=0,empty=0;int depth=0;};
void walk(Cell b,int depth,Counts&c){
 ++c.nodes;c.depth=std::max(c.depth,depth);
 if(!tighten(b)){++c.empty;return;}
 if(proves(b)){++c.proof;return;}
 if(depth>=80)throw std::runtime_error("unresolved depth limit");
 int cut=0;for(int i=1;i<3;++i)if(b[i].h-b[i].l>b[cut].h-b[cut].l)cut=i;
 I mid=down(b[cut].h+b[cut].l,2);if(mid<=b[cut].l||mid>=b[cut].h)throw std::runtime_error("resolution exhausted");
 Cell left=b,right=b;left[cut].h=mid;right[cut].l=mid;walk(left,depth+1,c);walk(right,depth+1,c);
}
int main(int argc,char**argv){
 try{
  // Full complementary-pair constraints cover (b,c) by five rectangles.
  // If max<=1/2 use the square. Otherwise the other excursion is at most
  // 220/459 via lambda=11/20. If max>21/40 it is at most4/9 via lambda=2/3.
  if(Big(11983)*459<Big(220)*25000 || Big(22223)*9<Big(4)*50000)throw std::runtime_error("invalid pair cover");
  if(Big(31)*15625>Big(24334)*20)throw std::runtime_error("depth-gap applicability");
  int start=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):125;
  if(start<0||end>125||start>=end)throw std::runtime_error("bad case range");
  Counts all;auto now=std::chrono::steady_clock::now();
  for(int k=start;k<end;++k){set_case(k);Cell root;for(auto&s:root)s={0,2*Q};Counts c;walk(root,0,c);if(c.nodes!=2*(c.proof+c.empty)-1)throw std::runtime_error("bad tree identity");all.nodes+=c.nodes;all.proof+=c.proof;all.empty+=c.empty;all.depth=std::max(all.depth,c.depth);
   std::cout<<"case "<<k<<" nodes "<<c.nodes<<" proof "<<c.proof<<" empty "<<c.empty<<" depth "<<c.depth<<" elapsed "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-now).count()<<"\n"<<std::flush;
  }
  std::cout<<"VERIFIED theta 31/20 cases "<<start<<":"<<end<<" nodes "<<all.nodes<<" proof "<<all.proof<<" empty "<<all.empty<<" depth "<<all.depth<<"\n";
 }catch(const std::exception&e){std::cerr<<"FAILED: "<<e.what()<<"\n";return 1;}
}
