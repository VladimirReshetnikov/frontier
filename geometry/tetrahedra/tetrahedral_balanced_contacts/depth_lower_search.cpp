#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
using I=long long;using Z=__int128_t;
constexpr I Q=1LL<<26;
I TN=10,TD=7,AMAX;
struct Iv{I lo,hi;};
using Box=std::array<Iv,4>;
struct Row{std::array<I,4> lo,hi;};
long long nodes=0,leaves=0,empty=0;int maxdepth=0;std::ofstream out;
I floor_div(I a,I b){return a>=0?a/b:-((-a+b-1)/b);}
I ceil_div(I a,I b){return -floor_div(-a,b);}
void contract(Box &b){
  for(int rep=0;rep<8;rep++){
    for(int i=0;i<4;i++){b[i].lo=std::max<I>(0,b[i].lo);b[i].hi=std::min<I>(AMAX,b[i].hi);}
    for(int i=0;i<3;i++){b[i].lo=std::max(b[i].lo,b[i+1].lo);b[i+1].hi=std::min(b[i+1].hi,b[i].hi);}
    for(int i=0;i<4;i++){
      I slo=0,shi=0;for(int j=0;j<4;j++)if(j!=i){slo+=b[j].lo;shi+=b[j].hi;}
      b[i].lo=std::max(b[i].lo,2*Q-shi);b[i].hi=std::min(b[i].hi,2*Q-slo);
      I before=0,after=0;for(int j=0;j<i;j++)before+=b[j].hi;for(int j=i+1;j<4;j++)after+=b[j].lo;
      b[i].lo=std::max(b[i].lo,floor_div(2*Q-before,4-i));
      b[i].hi=std::min(b[i].hi,ceil_div(2*Q-after,i+1));
    }
  }
}
std::vector<Row> rowopts(const Box &b,int i){
  std::vector<Row> r;std::array<Iv,4> cap,lower;std::vector<int> js;
  I dlo=floor_div((TN-TD)*Q,TD),dhi=ceil_div((TN-TD)*Q,TD);
  for(int j=0;j<4;j++)if(j!=i){
    I dnlo=TD*(Q+b[i].hi),dnhi=TD*(Q+b[i].lo);Z num=Z(TN)*Q*Q;
    cap[j]={b[j].lo+std::min<I>(Q,I(num/dnlo)),b[j].hi+std::min<I>(Q,I((num+dnhi-1)/dnhi))};
    lower[j]={std::max<I>(0,b[i].lo+b[j].lo-dhi),std::max<I>(0,b[i].hi+b[j].hi-dlo)};
    if(lower[j].lo>cap[j].hi)return {};
    js.push_back(j);
  }
  for(int free:js){std::vector<int> ot;for(int j:js)if(j!=free)ot.push_back(j);
    for(int mask=0;mask<4;mask++){
      Row v{};I slo=0,shi=0;
      for(int k=0;k<2;k++){
        Iv a=(mask&(1<<k))?cap[ot[k]]:lower[ot[k]];
        v.lo[ot[k]]=a.lo;v.hi[ot[k]]=a.hi;slo+=a.lo;shi+=a.hi;
      }
      I lo=3*Q-shi,hi=3*Q-slo;
      if(hi<lower[free].lo||lo>cap[free].hi)continue;
      v.lo[free]=std::max(lower[free].lo,lo);v.hi[free]=std::min(cap[free].hi,hi);
      if(v.lo[free]>v.hi[free])continue;
      r.push_back(v);
    }
  }
  return r;
}
Z tri(const Row&a,const Row&b,const Row&c,int i,int j,int k){return Z(a.lo[j])*b.lo[k]*c.lo[i]+Z(a.lo[k])*c.lo[j]*b.lo[i];}
bool good(const Box& b){
  std::array<std::vector<Row>,4> r;for(int i=0;i<4;i++)r[i]=rowopts(b,i);
  Z threshold=Z(4)*TN*Q*Q*Q;
  for(auto &a:r[0])for(auto &bb:r[1])for(auto &c:r[2]){
    Z abc=tri(a,bb,c,0,1,2);
    for(auto &d:r[3]){
      Z v=abc+tri(a,bb,d,0,1,3)+tri(a,c,d,0,2,3)+tri(bb,c,d,1,2,3);
      if(TD*v<threshold)return false;
    }
  }
  return true;
}
bool visit(Box b,int depth){
  nodes++;maxdepth=std::max(depth,maxdepth);contract(b);
  bool emp=false;for(int i=0;i<4;i++)if(b[i].lo>b[i].hi)emp=true;
  if(emp){out.put(0);empty++;return true;}
  if(good(b)){out.put(1);leaves++;if(leaves%10000==0)std::cerr<<"leaves "<<leaves<<" nodes "<<nodes<<" depth "<<maxdepth<<"\n";return true;}
  int split=0;for(int i=1;i<4;i++)if(b[i].hi-b[i].lo>b[split].hi-b[split].lo)split=i;
  I mid=(b[split].lo+b[split].hi)/2;
  if(depth>100||mid<=b[split].lo||mid>=b[split].hi){std::cerr<<"STUCK depth "<<depth<<"\n";for(auto v:b)std::cerr<<double(v.lo)/Q<<","<<double(v.hi)/Q<<" ";std::cerr<<"\n";return false;}
  out.put(char(2+split));Box left=b,right=b;left[split].hi=mid;right[split].lo=mid;
  return visit(left,depth+1)&&visit(right,depth+1);
}
int main(int argc,char**argv){
 if(argc>2){TN=atoll(argv[1]);TD=atoll(argv[2]);}
 std::string fname=argc>3?argv[3]:"depth_lower_10_7.bin";
 // Exact least integer cap; this search uses no floating-point decisions.
 I caplo=0,caphi=2*Q;
 while(caplo<caphi){I mid=(caplo+caphi)/2;
   if(Z(TD)*(Q+mid)*(Q+mid)>=Z(3)*TN*Q*Q)caphi=mid;
   else caplo=mid+1;
 }
 AMAX=caplo;
 out.open(fname,std::ios::binary);out<<"DEPTH2 "<<TN<<" "<<TD<<" "<<Q<<" "<<AMAX<<"\n";
 Box b;for(auto &x:b)x={0,AMAX};bool ok=visit(b,0);out.close();
 std::cout<<"ok "<<ok<<" nodes "<<nodes<<" leaves "<<leaves<<" empty "<<empty<<" maxdepth "<<maxdepth<<"\n";
 return ok?0:1;
}
