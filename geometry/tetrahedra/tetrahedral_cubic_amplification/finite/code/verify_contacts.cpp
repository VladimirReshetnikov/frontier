// Exact depth and minimum-coordinate chamber certificate for tetrahedral enclosure.
// All acceptance decisions are signed 128-bit integer calculations.
// The accompanying complete run records certify the stated parameter set.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using I=std::int64_t; using W=__int128_t;
constexpr I Q=I(1)<<20; constexpr I S=6*Q;
I TN=8,TD=5, DN=16971, DD=8192, DQ=DN*(Q/DD);
constexpr I CD=1000000, RD=10000, FD=1000000;
I GN=16939; // A proved lower bound GN/DD on original depth sum.
I CN=0; // Outward numerator of the defect budget over FD.
I gnum=0,gden=1;
I RN=3509;
constexpr int NC=5;
std::array<std::array<I,2>,NC> rect;
int pattern=0;
struct Box {std::array<I,4> lo,hi; std::array<int,4> min,bin;};
using Row=std::array<I,4>;
std::uint64_t nodes=0,good=0,empty=0,bsplit=0,tsplit=0,qsplit=0,defgood=0;
int maxdepth=0;
I fl(W x,W d){assert(d>0);return x>=0?I(x/d):-I((-x+d-1)/d);}
I ce(W x,W d){return -fl(-x,d);}
I cap(int i,int j){if(i>j)std::swap(i,j);int k=i==0?j-1:(i==1&&j==2?2:(i==1&&j==3?1:0));int dg=(pattern/(k==0?1:k==1?NC:NC*NC))%NC;return rect[dg][i==0?0:1];}
bool contract(Box&b){
 for(int p=0;p<5;p++){
  for(int i=0;i<4;i++){b.lo[i]=std::max(I(0),b.lo[i]);b.hi[i]=std::min(DQ,b.hi[i]);if(b.lo[i]>b.hi[i])return false;}
  for(int i=0;i<3;i++){b.lo[i]=std::max(b.lo[i],b.lo[i+1]);b.hi[i+1]=std::min(b.hi[i+1],b.hi[i]);}
  for(int i=0;i<4;i++){I sl=0,sh=0;for(int j=0;j<4;j++)if(j!=i){sl+=b.lo[j];sh+=b.hi[j];}b.lo[i]=std::max(b.lo[i],DQ-sh);b.hi[i]=std::min(b.hi[i],DQ-sl);}
  for(int i=0;i<4;i++){if(b.lo[i]>b.hi[i])return false;if(TD*W(Q+b.lo[i])*(3*GN*(Q+b.lo[i])+6*(GN-DN)*Q)>9*TN*W(GN)*Q*Q)return false;}
 }
 return true;
}
I det(const std::array<std::array<I,3>,3>&a){return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);}
std::vector<Row> rows(const Box&b,int i){
 std::array<int,3> ids;int n=0;for(int j=0;j<4;j++)if(j!=i)ids[n++]=j;
 std::vector<std::array<I,3>> A;std::vector<I>B;
 I beta=std::min(Q,ce(TN*W(Q)*Q,TD*(Q+b.lo[i])));
 for(int v=0;v<3;v++){
  int j=ids[v];I l=fl(W(GN-DN)*Q,3*GN)+std::max(I(0),b.lo[i]+b.lo[j]-ce(W(DN)*cap(i,j)*Q,GN*CD));I u=b.hi[j]+beta-fl(2*W(GN-DN)*Q,3*GN);
  if(b.min[i]==j&&b.bin[i]>=0){
    int bn=b.bin[i];if(bn>0)l=std::max(l,b.lo[j]+bn*(Q/8));
    if(bn<3)u=std::min(u,b.hi[j]+(bn+1)*(Q/8));
  }
  if(l>u)return {};
  std::array<I,3>x{};x[v]=1;A.push_back(x);B.push_back(u);x[v]=-1;A.push_back(x);B.push_back(-l);
 }
 if(b.min[i]>=0){int m=0;while(ids[m]!=b.min[i])m++;for(int k=0;k<3;k++)if(k!=m){std::array<I,3>x{};x[m]=1;x[k]=-1;A.push_back(x);B.push_back(b.hi[ids[m]]-b.lo[ids[k]]);}}
 std::vector<Row> out;
 for(int j=0;j<(int)A.size();j++)for(int k=j+1;k<(int)A.size();k++){
  std::array<std::array<I,3>,3>M={std::array<I,3>{1,1,1},A[j],A[k]};I de=det(M);if(!de)continue;assert(6%std::abs(de)==0);
  std::array<I,3>vals;for(int c=0;c<3;c++){auto Z=M;Z[0][c]=Q+DQ;Z[1][c]=B[j];Z[2][c]=B[k];vals[c]=(6/de)*det(Z);}
  bool valid=true;for(int h=0;h<(int)A.size();h++){I val=0;for(int c=0;c<3;c++)val+=A[h][c]*vals[c];if(val>6*B[h]){valid=false;break;}}
  if(!valid)continue;Row r{};for(int c=0;c<3;c++){assert(vals[c]>=0);r[ids[c]]=vals[c];}assert(r[0]+r[1]+r[2]+r[3]==6*(Q+DQ));out.push_back(r);
 }
 std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());return out;
}
W cyc(const Row&x,const Row&y,const Row&z,int i,int j,int k){return W(x[j])*y[k]*z[i]+W(x[k])*y[i]*z[j];}
// Outward support budget in Q units, valid on this entire depth box.
I budget(const Box& b,int m){
 I B=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(i!=m&&j!=m)B+=cap(i,j);
 I full=ce((W(DN)*RN*gden+W(GN-DN)*gnum*RD)*Q,W(GN)*RD*gden);
 auto endpoint=[&](I u,I v){
  return ce(3*W(u)*u*RN*Q*CD+W(u)*(v-u)*(2*CD+B)*RD*Q+2*W(b.hi[m])*(v-u)*v*RD*CD,3*W(u)*v*RD*CD);
 };
 // lambda >= D/(R-1) = DN*RD/(DD*(RN-RD)).
 return std::min(full,std::max(endpoint(DN,GN),endpoint(DN*RD,DD*(RN-RD))));
}
struct Cand{std::array<I,4>k;I mu;bool alive=true;};
// dsum retains the mutually minimizing pairs of the current chamber.
// A fixed subset is valid because sum positive defects bounds any raw subset.
// Cheap exact interval certificate for matching defects.
bool pure_defect(const Box& b){
 W lower=0;bool have=false;
 I eps=fl(W(GN-DN)*Q,3*GN);
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(b.min[i]==j&&b.min[j]==i){
  have=true;
  auto bounds=[&](int x,int y){
   I l=eps+std::max(-b.hi[y],b.lo[x]-ce(W(DN)*cap(x,y)*Q,GN*CD));
   I h=std::min(Q,ce(TN*W(Q)*Q,TD*(Q+b.lo[x])))-fl(2*W(GN-DN)*Q,3*GN);
   if(b.bin[x]>0)l=std::max(l,b.bin[x]*(Q/8));
   if(b.bin[x]>=0&&b.bin[x]<3)h=std::min(h,(b.bin[x]+1)*(Q/8));
   return std::array<I,2>{l,h};
  };
  auto x=bounds(i,j),y=bounds(j,i);if(x[0]>x[1]||y[0]>y[1])return true;
  W prod=std::max({W(x[0])*y[0],W(x[0])*y[1],W(x[1])*y[0],W(x[1])*y[1]});
  lower+=W(b.lo[i])*b.lo[j]-prod;
 }
 return have&&FD*lower>=W(CN)*Q*Q;
}
// Exact pure-corner stage: only three row polygons are involved.
bool pure_corners(const Box& b,const std::array<std::vector<Row>,4>& r){
 for(int m=0;m<4;m++){
  int a[3],n=0;for(int i=0;i<4;i++)if(i!=m)a[n++]=i;
  I z=6*budget(b,m);W target=W(z)*z*z;bool ok=true;
  for(const Row& x:r[a[0]]){if(!ok)break;for(const Row& y:r[a[1]]){if(!ok)break;for(const Row& v:r[a[2]]){
    if(27*cyc(x,y,v,a[0],a[1],a[2])<target){ok=false;break;}
  }}}
  if(ok)return true;
 }
 return false;
}
// Matching defects use just one coordinate in each participating row.
// Their multilinear minimum lies at the endpoints of those four ranges.
bool pure_defect_rows(const Box& b,const std::array<std::vector<Row>,4>& r){
 std::array<std::array<I,2>,4> ends{};bool have=false;
 for(int i=0;i<4;i++){int j=b.min[i];if(j>=0&&b.min[j]==i){
   have=true;ends[i]={S*10,-S*10};for(const Row& x:r[i]){ends[i][0]=std::min(ends[i][0],x[j]);ends[i][1]=std::max(ends[i][1],x[j]);}
 }}
 if(!have)return false;
 I slack=-DQ;for(int i=0;i<4;i++)slack+=b.hi[i];assert(slack>=0);
 for(int mask=0;mask<16;mask++){
  std::array<I,4> y;for(int i=0;i<4;i++)y[i]=ends[i][(mask>>i)&1];
  W pair=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(b.min[i]==j&&b.min[j]==i)pair+=W(y[i])*y[j];
  W value=-FD*W(Q)*pair-CN*W(Q)*S*S;
  for(int i=0;i<4;i++)value+=FD*W(S)*b.hi[i]*y[i];
  I largest=*std::max_element(y.begin(),y.end());
  if(value-FD*W(S)*slack*largest>=0)continue;
  std::array<int,4> ord{0,1,2,3};std::sort(ord.begin(),ord.end(),[&](int i,int j){return y[i]>y[j];});
  I rest=slack;for(int i:ord){I take=std::min(rest,b.hi[i]-b.lo[i]);value-=FD*W(S)*take*y[i];rest-=take;}assert(rest==0);
  if(value<0)return false;
 }
 return true;
}
bool prove(const Box&b){
 if(pure_defect(b)){defgood++;return true;}
 std::array<std::vector<Row>,4>r;for(int i=0;i<4;i++){r[i]=rows(b,i);if(r[i].empty())return true;}
 if(pure_defect_rows(b,r)){defgood++;return true;}
 if(pure_corners(b,r))return true;
 std::vector<std::pair<int,int>>edges;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(b.min[i]==j&&b.min[j]==i)edges.emplace_back(i,j);
 std::vector<Cand>cs;
 constexpr I mus[]={0,2,4,6,7,8,12,16};
 for(int c=0;c<13;c++){
  Cand v;for(int i=0;i<4;i++){constexpr int sp[3]={0,1,3};v.k[i]=c==0?1:(i==(c-1)/3?sp[(c-1)%3]:2);}
  for(I mu:mus){if(mu&&!edges.size())continue;v.mu=mu;cs.push_back(v);}
 }
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
  Cand v;v.k.fill(2);v.k[i]=v.k[j]=1;
  for(I mu:mus){if(mu&&!edges.size())continue;v.mu=mu;cs.push_back(v);}
 }
 std::array<I,4> kw{1,2,3,3};
 do {Cand v;v.k=kw;for(I mu:{10,11,12}){if(!edges.size())continue;v.mu=mu;cs.push_back(v);}} while(std::next_permutation(kw.begin(),kw.end()));
 if(edges.size()){Cand v;v.k.fill(0);v.mu=1;cs.push_back(v);}
 // Additional nonnegative defect weights, tried after the original candidates.
 // These enrich certificate search without changing an acceptance condition.
 if(edges.size()){
  const std::size_t original_count=cs.size();
  for(std::size_t c=0;c<original_count;c++)if(cs[c].mu==0){
   for(I mu:{24,32,40,48,64}){Cand v=cs[c];v.mu=mu;cs.push_back(v);}
  }
 }
 I slack=-DQ;for(int i=0;i<4;i++)slack+=b.hi[i];assert(slack>=0);
 std::array<W,4>target;for(int i=0;i<4;i++){I v=6*budget(b,i);target[i]=W(v)*v*v;}
 W threshold=W(CN)*Q*S*S*S;
 struct Datum {std::array<W,4>d;std::array<I,4>sums;W db;};
 const std::size_t total=r[0].size()*r[1].size()*r[2].size()*r[3].size();
 std::vector<Datum> cache;cache.reserve(std::min(total,std::size_t(16)));
 W last_c3=0;
 auto append_datum=[&](){
  std::size_t n=cache.size();std::array<std::size_t,4> id;
  for(int i=3;i>=0;i--){id[i]=n%r[i].size();n/=r[i].size();}assert(n==0);
  const Row&x=r[0][id[0]],&y=r[1][id[1]],&z=r[2][id[2]],&t=r[3][id[3]];
  if(id[3]==0)last_c3=cyc(x,y,z,0,1,2);
  Datum data;
  data.d={27*cyc(y,z,t,1,2,3)-target[0],27*cyc(x,z,t,0,2,3)-target[1],27*cyc(x,y,t,0,1,3)-target[2],27*last_c3-target[3]};
  std::array<Row,4>rr={x,y,z,t};data.sums.fill(0);W pairprod=0;
  for(auto[i,j]:edges){data.sums[i]+=rr[i][j];data.sums[j]+=rr[j][i];pairprod+=W(rr[i][j])*rr[j][i];}
  data.db=-FD*W(Q)*S*pairprod-threshold;
  for(int i=0;i<4;i++)data.db+=FD*W(b.hi[i])*data.sums[i]*S*S;
  cache.push_back(data);
 };
 // Existential candidate / universal row tuple: evaluate candidates in turn.
 // Lazy tuple caching changes neither the arithmetic nor either quantifier.
 for(const Cand&c:cs){
  bool survives=true;
  for(std::size_t tuple=0;tuple<total;tuple++){
   if(tuple==cache.size())append_datum();
   const Datum&data=cache[tuple];
   W val=c.mu*27*data.db;std::array<W,4>coeff;
   for(int i=0;i<4;i++){W v=FD*c.k[i]*data.d[i];val+=(DQ-b.hi[i])*v;coeff[i]=v-c.mu*27*FD*W(data.sums[i])*S*S;}
   W cheapest=coeff[0];for(int i=1;i<4;i++)cheapest=std::min(cheapest,coeff[i]);
   if(val+W(slack)*cheapest>=0)continue;
   std::array<int,4>order{0,1,2,3};std::sort(order.begin(),order.end(),[&](int i,int j){return coeff[i]<coeff[j];});
   I rest=slack;for(int i:order){I take=std::min(rest,b.hi[i]-b.lo[i]);val+=take*coeff[i];rest-=take;}assert(rest==0);
   if(val<0){survives=false;break;}
  }
  if(survives){if(c.mu)defgood++;return true;}
 }
 return false;
}

bool visit(Box b,int depth){
 nodes++;if(nodes>20000000){std::fprintf(stderr,"NODECAP\n");return false;}maxdepth=std::max(maxdepth,depth);
 if(!contract(b)){empty++;return true;}
 if(prove(b)){good++;return true;}
 // Delay row chambers until the geometric depths have moderate resolution.
 int unset=-1;for(int i=0;i<4;i++)if(b.min[i]<0){unset=i;break;}
 int j=0;for(int i=1;i<3;i++)if(b.hi[i]-b.lo[i]>b.hi[j]-b.lo[j])j=i;
 I mid=(b.lo[j]+b.hi[j])/2;
 if(unset>=0&&(depth>=12||mid<=b.lo[j]||mid>=b.hi[j])){
  tsplit++;for(int j=0;j<4;j++)if(j!=unset){Box c=b;c.min[unset]=j;if(!visit(c,depth+1))return false;}return true;
 }
 int unbin=-1;for(int i=0;i<4;i++)if(b.bin[i]<0){unbin=i;break;}
 I maxwidth=0;for(int i=0;i<4;i++)maxwidth=std::max(maxwidth,b.hi[i]-b.lo[i]);
 if(unset<0&&unbin>=0&&(depth>=24||maxwidth<=Q/32||mid<=b.lo[j]||mid>=b.hi[j])){
  qsplit++;for(int k=0;k<4;k++){Box c=b;c.bin[unbin]=k;if(!visit(c,depth+1))return false;}return true;
 }
 if(depth>=90||mid<=b.lo[j]||mid>=b.hi[j]){
  std::fprintf(stderr,"FAIL pattern %d depth %d nodes %llu mins",pattern,depth,(unsigned long long)nodes);for(int i:b.min)std::fprintf(stderr," %d",i);std::fputs(" bins",stderr);for(int i:b.bin)std::fprintf(stderr," %d",i);std::fputs("\n",stderr);
  for(int i=0;i<4;i++)std::fprintf(stderr,"[%0.12f,%0.12f] ",double(b.lo[i])/Q,double(b.hi[i])/Q);std::fputs("\n",stderr);return false;
 }
 bsplit++;Box l=b,h=b;l.hi[j]=mid;h.lo[j]=mid;return visit(l,depth+1)&&visit(h,depth+1);
}
void cover(){
 I dd=ce((TN-TD)*W(CD),TD),s=0;
 while(TD*W(20000+s)*(20000+s)<TN*W(400000000))s++;
 I s0=s*100;
 auto optcap=[&](I b){I best=dd;for(I q=1;q<1000;q++){
  W num=W(1000)*(W(TN)*1000*CD-TD*(W(1000)*CD+q*b));W den=W(TD)*(1000-q)*(W(1000)*CD+q*b);
  best=std::min(best,ce(num*CD,den));}return best;};
 int nb=(NC-1)/2;
 for(int j=0;j<nb;j++){
   I lo=s0+(dd-s0)*j/nb, hi=s0+ce(W(dd-s0)*(j+1),nb),c=optcap(lo);
   rect[2*(nb-j-1)]={hi,c};rect[2*(nb-j-1)+1]={c,hi};
 }
 rect[NC-1]={s0,s0};
 std::printf("theta %lld/%lld D %lld/%lld R<=%lld/%lld Q=2^20 Cover",(long long)TN,(long long)TD,(long long)DN,(long long)DD,(long long)RN,(long long)RD);for(auto c:rect)std::printf(" (%lld,%lld)/%lld",(long long)c[0],(long long)c[1],(long long)CD);std::puts("");std::fflush(stdout);
}
int main(int argc,char**argv){
 int start=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):NC*NC*NC;
 if(argc>3)TN=std::atoll(argv[3]);if(argc>4)TD=std::atoll(argv[4]);if(argc>5)DN=std::atoll(argv[5]);if(argc>6)DD=std::atoll(argv[6]);
 assert(Q%DD==0);DQ=DN*(Q/DD);assert(2*DD<=DN&&DN<3*DD);assert(TN>TD&&TD>0);
 if(argc>7)GN=std::atoll(argv[7]);assert(DN<=GN);
 RN=30000;while(TD*W(RN)*RN*RN<27*TN*W(RD)*RD*RD)RN++;
 gnum=TN*TN+3*TN*TD-2*TD*TD;gden=TD*(TN+TD);
 // C = kappa^2(R-1)+D(1-2kappa), upward rounded to FD.
 CN=ce((W(DN)*DN*(RN-RD)*DD+W(DN)*(GN-2*DN)*GN*RD)*FD,W(GN)*GN*RD*DD);
 std::printf("gapdepth %lld/%lld kappa=%lld/%lld defect=%lld/%lld\n",(long long)GN,(long long)DD,(long long)DN,(long long)GN,(long long)CN,(long long)FD);
 cover();auto time=std::chrono::steady_clock::now();Box b;b.lo.fill(0);b.hi.fill(DQ);b.min.fill(-1);b.bin.fill(-1);
 for(pattern=start;pattern<end;pattern++){auto before=nodes;if(!visit(b,0))return 1;std::printf("pattern %d nodes=%llu total=%llu defectleaves=%llu\n",pattern,(unsigned long long)(nodes-before),(unsigned long long)nodes,(unsigned long long)defgood);std::fflush(stdout);}
 assert(nodes==good+empty+bsplit+tsplit+qsplit);assert(nodes==(end-start)+2*bsplit+3*tsplit+4*qsplit);
 std::printf("PASS cases[%d,%d) nodes=%llu good=%llu empty=%llu binary=%llu ternary=%llu quaternary=%llu defectleaves=%llu maxdepth=%d seconds=%.3f\n",start,end,(unsigned long long)nodes,(unsigned long long)good,(unsigned long long)empty,(unsigned long long)bsplit,(unsigned long long)tsplit,(unsigned long long)qsplit,(unsigned long long)defgood,maxdepth,std::chrono::duration<double>(std::chrono::steady_clock::now()-time).count());
}
