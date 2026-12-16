// Exact intermediate bound theta=159/100; D=265/128.
// Build: g++ -O3 -std=c++17 verify_intermediate.cpp -o verify_intermediate
// Run: ./verify_intermediate [first_case [one_past_last_case]]
// Full proof requires all125cases.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using I=std::int64_t;
using W=__int128_t;
constexpr I Q=I(1)<<24;
constexpr I TN=1590, TD=1000;
constexpr I CD=1000000;
constexpr I ED=78;
constexpr I D=265*Q/128;
constexpr I ROWSUM=Q+D;
I rect[5][2];
int pattern=0;
struct Box {std::array<I,4> lo,hi;};
using Row=std::array<I,4>;
std::uint64_t nodes=0,good=0,empty=0; int maxdepth=0;
I fl(W x,W d) {assert(d>0); return x>=0?I(x/d):-I((-x+d-1)/d);}
I ce(W x,W d) {return -fl(-x,d);}
I cap(int i,int j) {
 if(i>j)std::swap(i,j);
 int k=i==0?j-1:(i==1&&j==2?2:(i==1&&j==3?1:0));
 int digit=(pattern/(k==0?1:k==1?5:25))%5;
 return rect[digit][i==0?0:1];
}
bool contract(Box& b) {
 for(int pass=0;pass<5;pass++){
  for(int i=0;i<4;i++){b.lo[i]=std::max(I(0),b.lo[i]);b.hi[i]=std::min(D,b.hi[i]);if(b.lo[i]>b.hi[i])return false;}
  for(int i=0;i<3;i++){b.lo[i]=std::max(b.lo[i],b.lo[i+1]);b.hi[i+1]=std::min(b.hi[i+1],b.hi[i]);}
  for(int i=0;i<4;i++){
   I sl=0,sh=0;for(int j=0;j<4;j++)if(i!=j){sl+=b.lo[j];sh+=b.hi[j];}
   b.lo[i]=std::max(b.lo[i],D-sh);b.hi[i]=std::min(b.hi[i],D-sl);
  }
  for(int i=0;i<4;i++){
   if(b.lo[i]>b.hi[i])return false;
   I x=Q+b.lo[i];
   if(TD*W(x)*x>3*TN*W(Q)*Q)return false;
  }
 }
 return true;
}
std::vector<Row> rows(const Box& b,int i){
 std::array<I,4> l{},u{};
 std::array<int,3> js{};int n=0;
 I beta=std::min(Q,ce(TN*W(Q)*Q,TD*(Q+b.lo[i])));
 for(int j=0;j<4;j++)if(j!=i){
  js[n++]=j;
  l[j]=std::max(I(0),b.lo[i]+b.lo[j]-ce(W(cap(i,j))*Q,CD));
  u[j]=b.hi[j]+beta;
  if(l[j]>u[j])return {};
 }
 std::vector<Row> out;
 for(int j=0;j<3;j++)for(int k=j+1;k<3;k++)for(int s=0;s<2;s++)for(int t=0;t<2;t++){
  Row x{};int a=js[j],c=js[k],d=js[3-j-k];
  x[a]=s?u[a]:l[a];x[c]=t?u[c]:l[c];x[d]=ROWSUM-x[a]-x[c];
  if(x[d]<l[d]||x[d]>u[d])continue;
  out.push_back(x);
 }
 std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());return out;
}
W cyc(const Row& x,const Row& y,const Row& z,int i,int j,int k){return W(x[j])*y[k]*z[i]+W(x[k])*y[i]*z[j];}
bool prove(const Box& b){
 std::array<std::vector<Row>,4> r;for(int i=0;i<4;i++){r[i]=rows(b,i);if(r[i].empty())return true;}
 std::array<std::array<I,4>,13> k{};
 for(int c=0;c<13;c++)for(int i=0;i<4;i++){constexpr int sp[3]={0,1,3};k[c][i]=c==0?1:(i==(c-1)/3?sp[(c-1)%3]:2);}
 std::array<bool,13> alive;alive.fill(true);int count=13;
 std::array<I,4> w{};I slack=-D;
 for(int i=0;i<4;i++){w[i]=D-b.hi[i];slack+=b.hi[i];assert(w[i]>=0);}assert(slack>=0);
 W target=TN*W(Q)*Q*Q;
 for(const auto& x:r[0])for(const auto& y:r[1])for(const auto& z:r[2]){
  W c3=cyc(x,y,z,0,1,2);
  for(const auto& t:r[3]){
   std::array<W,4> d={TD*cyc(y,z,t,1,2,3)-target,TD*cyc(x,z,t,0,2,3)-target,TD*cyc(x,y,t,0,1,3)-target,TD*c3-target};
   for(int c=0;c<13;c++)if(alive[c]){
    W s=0,m=k[c][0]*d[0];for(int i=0;i<4;i++){W v=k[c][i]*d[i];s+=w[i]*v;m=std::min(m,v);}s+=slack*m;
    if(s<0){alive[c]=false;if(--count==0)return false;}
   }
  }
 }
 return true;
}
bool visit(Box b,int depth){
 nodes++;maxdepth=std::max(maxdepth,depth);
 if(!contract(b)){empty++;return true;}
 if(prove(b)){good++;return true;}
 int j=0;for(int i=1;i<3;i++)if(b.hi[i]-b.lo[i]>b.hi[j]-b.lo[j])j=i;
 I mid=(b.lo[j]+b.hi[j])/2;
 if(depth>=80||mid<=b.lo[j]||mid>=b.hi[j]){
  std::fprintf(stderr,"FAIL pattern %d at %d nodes %llu\n",pattern,depth,(unsigned long long)nodes);
  for(int i=0;i<4;i++)std::fprintf(stderr,"[%0.12f,%0.12f] ",double(b.lo[i])/Q,double(b.hi[i])/Q);std::fputs("\n",stderr);return false;
 }
 Box l=b,h=b;l.hi[j]=mid;h.lo[j]=mid;return visit(l,depth+1)&&visit(h,depth+1);
}
void cover(){
 I d=ce((TN-TD)*W(CD),TD);
 // Exact central threshold, rounded up to next .001.
 I s=0;while(TD*W(2000+s)*(2000+s)<TN*W(4000000))s++;
 I s0=s*1000, s1=(s0+d+1)/2;
 auto optcap=[&](I b){
  I best=d;
  for(I q=1;q<1000;q++){
   // weight q/1000 assigned to the larger excursion.
   W num=W(1000)*(W(TN)*1000*CD-TD*(W(1000)*CD+q*b));
   W den=W(TD)*(1000-q)*(W(1000)*CD+q*b);
   best=std::min(best,ce(num*CD,den));
  }return best;
 };
 I c0=optcap(s0),c1=optcap(s1);
 rect[0][0]=d;rect[0][1]=c1;rect[1][0]=c1;rect[1][1]=d;
 rect[2][0]=s1;rect[2][1]=c0;rect[3][0]=c0;rect[3][1]=s1;
 rect[4][0]=rect[4][1]=s0;
 std::printf("THETA %lld/%lld Dscaled %lld COVER ",(long long)TN,(long long)TD,(long long)D);
 for(int i=0;i<5;i++)std::printf("(%lld,%lld)/%lld ",(long long)rect[i][0],(long long)rect[i][1],(long long)CD);std::puts("");std::fflush(stdout);
}
int main(int argc,char**argv){
 static_assert(2*W(119)*119*119*TD>=TN*W(128)*128*128);
 int start=argc>1?std::atoi(argv[1]):0,end=argc>2?std::atoi(argv[2]):125;
 if(argc>3 || start<0 || start>=end || end>125)return 2;
 cover();auto time=std::chrono::steady_clock::now();Box b;b.lo.fill(0);b.hi.fill(D);
 for(pattern=start;pattern<end;pattern++){
  auto before=nodes;if(!visit(b,0))return 1;
  std::printf("pattern %d nodes %llu total %llu\n",pattern,(unsigned long long)(nodes-before),(unsigned long long)nodes);std::fflush(stdout);
 }
 assert(nodes==2*(good+empty)-(end-start));
 std::printf("PASS range [%d,%d) nodes=%llu good=%llu empty=%llu maxdepth=%d seconds=%.3f\n",start,end,(unsigned long long)nodes,(unsigned long long)good,(unsigned long long)empty,maxdepth,std::chrono::duration<double>(std::chrono::steady_clock::now()-time).count());
}
