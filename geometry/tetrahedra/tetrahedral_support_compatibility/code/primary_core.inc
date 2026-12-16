// Exact depth and minimum-coordinate chamber certificate for tetrahedral enclosure.
// All acceptance decisions are signed 128-bit integer calculations.
// This is exploratory code until a complete successful execution is recorded.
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
constexpr I CD=1000000, RD=1000;
I RN=3509;
std::array<std::array<I,2>,5> rect;
std::array<std::array<I,2>,9> fine;
int pattern=0;
struct Box {std::array<I,4> lo,hi; std::array<int,4> min; std::array<std::array<I,2>,3> caps; std::array<bool,3> refined;};
using Row=std::array<I,4>;
std::uint64_t nodes=0,good=0,empty=0,bsplit=0,tsplit=0,defgood=0;
int maxdepth=0; std::uint64_t capnodes=0,capchildren=0;
I fl(W x,W d){assert(d>0);return x>=0?I(x/d):-I((-x+d-1)/d);}
I ce(W x,W d){return -fl(-x,d);}
I cap(const Box&b,int i,int j){if(i>j)std::swap(i,j);int k=i==0?j-1:(i==1&&j==2?2:(i==1&&j==3?1:0));return b.caps[k][i==0?0:1];}
bool contract(Box&b){
 for(int p=0;p<5;p++){
  for(int i=0;i<4;i++){b.lo[i]=std::max(I(0),b.lo[i]);b.hi[i]=std::min(DQ,b.hi[i]);if(b.lo[i]>b.hi[i])return false;}
  for(int i=0;i<3;i++){b.lo[i]=std::max(b.lo[i],b.lo[i+1]);b.hi[i+1]=std::min(b.hi[i+1],b.hi[i]);}
  for(int i=0;i<4;i++){I sl=0,sh=0;for(int j=0;j<4;j++)if(j!=i){sl+=b.lo[j];sh+=b.hi[j];}b.lo[i]=std::max(b.lo[i],DQ-sh);b.hi[i]=std::min(b.hi[i],DQ-sl);}
  for(int i=0;i<4;i++){if(b.lo[i]>b.hi[i])return false;if(TD*W(Q+b.lo[i])*(Q+b.lo[i])>3*TN*W(Q)*Q)return false;}
 }
 return true;
}
I det(const std::array<std::array<I,3>,3>&a){return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);}
std::vector<Row> rows(const Box&b,int i){
 std::array<int,3> ids;int n=0;for(int j=0;j<4;j++)if(j!=i)ids[n++]=j;
 std::vector<std::array<I,3>> A;std::vector<I>B;
 I beta=std::min(Q,ce(TN*W(Q)*Q,TD*(Q+b.lo[i])));
 for(int v=0;v<3;v++){
  int j=ids[v];I l=std::max(I(0),b.lo[i]+b.lo[j]-ce(W(cap(b,i,j))*Q,CD));I u=b.hi[j]+beta;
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
struct Cand{std::array<I,4>k;I mu;bool alive=true;};
// dsum retains the mutually minimizing pairs of the current chamber.
// A fixed subset is valid because sum positive defects bounds any raw subset.
bool prove(const Box&b){
 std::array<std::vector<Row>,4>r;for(int i=0;i<4;i++){r[i]=rows(b,i);if(r[i].empty())return true;}
 std::vector<std::pair<int,int>>edges;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(b.min[i]==j&&b.min[j]==i)edges.emplace_back(i,j);
 std::vector<Cand>cs;
 constexpr I mus[]={0,2,4,6,8,12,16};
 for(int c=0;c<13;c++){
  Cand v;for(int i=0;i<4;i++){constexpr int sp[3]={0,1,3};v.k[i]=c==0?1:(i==(c-1)/3?sp[(c-1)%3]:2);}
  for(I mu:mus){if(mu&&!edges.size())continue;v.mu=mu;cs.push_back(v);}
 }
 if(!edges.empty()){
  std::array<I,4> kk={7,11,20,20};
  do{Cand c;c.k=kk;c.mu=54;cs.push_back(c);}while(std::next_permutation(kk.begin(),kk.end()));
  kk={1,2,3,3};
  do{Cand c;c.k=kk;c.mu=11;cs.push_back(c);}while(std::next_permutation(kk.begin(),kk.end()));
 }
 static Cand cached{{1,1,1,1},0,true};
 auto test=[&](std::vector<Cand> candidates)->bool{
 auto &cs=candidates;
 int alive=cs.size();I slack=-DQ;for(int i=0;i<4;i++)slack+=b.hi[i];assert(slack>=0);
 W target=TN*W(S)*S*S,threshold=(W(Q)*RN-RD*(Q+DQ))*S*S*S;
 for(const auto&x:r[0])for(const auto&y:r[1])for(const auto&z:r[2]){W c3=cyc(x,y,z,0,1,2);for(const auto&t:r[3]){
  std::array<W,4>d={TD*cyc(y,z,t,1,2,3)-target,TD*cyc(x,z,t,0,2,3)-target,TD*cyc(x,y,t,0,1,3)-target,TD*c3-target};
  std::array<Row,4>rr={x,y,z,t};std::array<I,4>sums{};W pairprod=0;
  for(auto[i,j]:edges){sums[i]+=rr[i][j];sums[j]+=rr[j][i];pairprod+=W(rr[i][j])*rr[j][i];}
  W db=-RD*W(Q)*S*pairprod-threshold;for(int i=0;i<4;i++)db+=RD*W(b.hi[i])*sums[i]*S*S;
  for(auto&c:cs)if(c.alive){
   W val=c.mu*TD*db;std::array<W,4>coeff;
   for(int i=0;i<4;i++){W v=RD*c.k[i]*d[i];val+=(DQ-b.hi[i])*v;coeff[i]=v-c.mu*TD*RD*W(sums[i])*S*S;}
   // Exact minimization of the affine depth function over the box and sum plane.
   std::array<int,4>order{0,1,2,3};std::sort(order.begin(),order.end(),[&](int i,int j){return coeff[i]<coeff[j];});
   I rest=slack;for(int i:order){I take=std::min(rest,b.hi[i]-b.lo[i]);val+=take*coeff[i];rest-=take;}assert(rest==0);
   if(val<0){c.alive=false;if(--alive==0)return false;}
  }
 }}
 for(const auto&c:cs)if(c.alive){cached=c;if(c.mu)defgood++;return true;}assert(false);return false;
 };
 if(test({Cand{{1,1,1,1},0,true}}))return true;
 if((cached.k!=std::array<I,4>{1,1,1,1}||cached.mu)&&test({cached}))return true;
 return test(cs);
}
bool visit(Box b,int depth){
 nodes++;maxdepth=std::max(maxdepth,depth);
 if(!contract(b)){empty++;return true;}
 if(prove(b)){good++;return true;}
 // Delay row chambers until the geometric depths have moderate resolution.
 int unset=-1;for(int i=0;i<4;i++)if(b.min[i]<0){unset=i;break;}
 int j=0;for(int i=1;i<3;i++)if(b.hi[i]-b.lo[i]>b.hi[j]-b.lo[j])j=i;
 I mid=(b.lo[j]+b.hi[j])/2;
 if(unset>=0&&(depth>=12||mid<=b.lo[j]||mid>=b.hi[j])){
  tsplit++;for(int j=0;j<4;j++)if(j!=unset){Box c=b;c.min[unset]=j;if(!visit(c,depth+1))return false;}return true;
 }
 if(depth>=90||mid<=b.lo[j]||mid>=b.hi[j]){
  std::fprintf(stderr,"FAIL pattern %d depth %d nodes %llu mins",pattern,depth,(unsigned long long)nodes);for(int i:b.min)std::fprintf(stderr," %d",i);std::fputs("\n",stderr);
  for(int i=0;i<4;i++)std::fprintf(stderr,"[%0.12f,%0.12f] ",double(b.lo[i])/Q,double(b.hi[i])/Q);std::fputs("\n",stderr);return false;
 }
 bsplit++;Box l=b,h=b;l.hi[j]=mid;h.lo[j]=mid;return visit(l,depth+1)&&visit(h,depth+1);
}
void cover(){
 I dd=ce((TN-TD)*W(CD),TD),s=0;
 while(TD*W(20000+s)*(20000+s)<TN*W(400000000))s++;
 I s0=s*100,s1=(s0+dd+1)/2;
 auto optcap=[&](I b){I best=dd;for(I q=1;q<1000;q++){
  W num=W(1000)*(W(TN)*1000*CD-TD*(W(1000)*CD+q*b));W den=W(TD)*(1000-q)*(W(1000)*CD+q*b);
  best=std::min(best,ce(num*CD,den));}return best;};
 I c0=optcap(s0),c1=optcap(s1);
 rect={{{dd,c1},{c1,dd},{s1,c0},{c0,s1},{s0,s0}}};
 for(int j=0;j<4;j++){
  I low=s0+(W(dd-s0)*j)/4;
  I upper=s0+ce(W(dd-s0)*(j+1),4),v=optcap(low);
  int k=2*(3-j);fine[k]={upper,v};fine[k+1]={v,upper};
 }
 fine[8]={s0,s0};
 std::printf("theta %lld/%lld D %lld/%lld R<=%lld/%lld Q=2^20 Cover",(long long)TN,(long long)TD,(long long)DN,(long long)DD,(long long)RN,(long long)RD);for(auto c:rect)std::printf(" (%lld,%lld)/%lld",(long long)c[0],(long long)c[1],(long long)CD);std::puts("");std::fflush(stdout);
}
int recorded_parameterized_main(int argc,char**argv){
 int start=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):125;
 if(argc>3)TN=std::atoll(argv[3]);if(argc>4)TD=std::atoll(argv[4]);if(argc>5)DN=std::atoll(argv[5]);if(argc>6)DD=std::atoll(argv[6]);
 assert(Q%DD==0);DQ=DN*(Q/DD);assert(2*DD<=DN&&DN<3*DD);assert(TN>TD&&TD>0);
 RN=3000;while(TD*W(RN)*RN*RN<27*TN*W(RD)*RD*RD)RN++;
 cover();auto time=std::chrono::steady_clock::now();Box b;b.lo.fill(0);b.hi.fill(DQ);b.min.fill(-1);
 for(pattern=start;pattern<end;pattern++){for(int j=0;j<3;j++)b.caps[j]=rect[(pattern/(j==0?1:j==1?5:25))%5];b.refined.fill(false);auto before=nodes;if(!visit(b,0))return 1;std::printf("pattern %d nodes=%llu total=%llu defectleaves=%llu\n",pattern,(unsigned long long)(nodes-before),(unsigned long long)nodes,(unsigned long long)defgood);std::fflush(stdout);}
 assert(nodes==good+empty+bsplit+tsplit+capnodes);assert(nodes==(end-start)+2*bsplit+3*tsplit+capchildren);
 std::printf("CAP REFINEMENT nodes=%llu children=%llu\n",(unsigned long long)capnodes,(unsigned long long)capchildren);
 std::printf("PASS cases[%d,%d) nodes=%llu good=%llu empty=%llu binary=%llu ternary=%llu defectleaves=%llu maxdepth=%d seconds=%.3f\n",start,end,(unsigned long long)nodes,(unsigned long long)good,(unsigned long long)empty,(unsigned long long)bsplit,(unsigned long long)tsplit,(unsigned long long)defgood,maxdepth,std::chrono::duration<double>(std::chrono::steady_clock::now()-time).count());
 return 0;
}
