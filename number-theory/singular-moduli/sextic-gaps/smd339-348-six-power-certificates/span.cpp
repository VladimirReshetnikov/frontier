#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using I=long long;
using V=std::array<I,6>;
constexpr int N=256, P=1000003, Q=1000033;
const std::array<std::array<std::string,6>,2> H={{
 {"419198194184232019280311537075670994855640493457408","114053138969457254141239955759498317338331054080","33494559320437814886965525300815718579699712","-527926973475401681480399895797881110528","3119834163056249586908843992940544","13207870721923966705729536"},
 {"692471208858544440424465339478399814605712890625","-557628723010969157792086142065436920166015625","175290702692535339653340200368891845703125","-29003873161616986468921515894234375000","8632839017824414061478365881968750","-28321147554737698717243875"}
}};
template<int p> I mod(I a){a%=p;return a<0?a+p:a;}
template<int p> auto powers(int index){
 V c{};for(int i=0;i<6;i++){const auto&s=H[index][i];for(char x:s)if(x!='-')c[i]=mod<p>(10*c[i]+x-'0');if(s[0]=='-')c[i]=mod<p>(-c[i]);}
 std::array<V,N+1> out{};out[0][0]=1;
 for(int n=1;n<=N;n++)for(int i=0;i<6;i++)out[n][i]=mod<p>((i?out[n-1][i-1]:0)-out[n-1][5]*c[i]);
 return out;
}
template<int p> auto invs(){
 std::vector<I> v(p); v[1]=1;for(int i=2;i<p;i++)v[i]=p-(p/i)*v[p%i]%p;return v;
}
template<int p> bool insert(V& x,std::array<V,6>& b,const std::vector<I>& inv){
 for(int i=0;i<6;i++)if(x[i]){
  if(!b[i][i]){I c=inv[x[i]];for(int k=i;k<6;k++)x[k]=mod<p>(x[k]*c);b[i]=x;return true;}
  I c=x[i];for(int k=i;k<6;k++)x[k]=mod<p>(x[k]-c*b[i][k]);
 }
 return false;
}
int main(){
 const auto inv=invs<P>(),ivq=invs<Q>();
 std::vector<int> stamp(P+1),head(P+1);int id=0;
 std::array<int,N+1> next{};
 for(int d=0;d<2;d++){
  const auto pow=powers<P>(d),pos=powers<Q>(d);
  I shapes=0,projected=0,failed=0,zeros=0,lowrank=0,patterns=0;
  for(int a=1;a<=N-4;a++)for(int b=a+1;b<=N-3;b++)for(int c=b+1;c<=N-2;c++){
   ++shapes;++id; patterns+=I(N-c)*(N-c-1)/2;
   std::array<V,6> B{};
   bool full=true;for(int n:{0,a,b,c}){auto x=pow[n];if(!insert<P>(x,B,inv))full=false;}
   const auto check=[&](int e,int f){
    std::array<V,6> F{};for(int n:{0,a,b,c,e,f}){auto x=pos[n];if(!insert<Q>(x,F,ivq)){
     std::cerr<<"inconclusive "<<d<<' '<<a<<' '<<b<<' '<<c<<' '<<e<<' '<<f<<'\n';std::exit(1);
    }}
    ++failed;std::cout<<d<<' '<<a<<' '<<b<<' '<<c<<' '<<e<<' '<<f<<'\n';
   };
   if(!full){++lowrank;for(int e=c+1;e<N;e++)for(int f=e+1;f<=N;f++)check(e,f);continue;}
   std::array<int,2> free{};int z=0;for(int i=0;i<6;i++)if(!B[i][i])free[z++]=i;assert(z==2);
   std::vector<int> null;
   for(int f=c+1;f<=N;f++){
    ++projected;auto x=pow[f];
    for(int i=0;i<6;i++)if(B[i][i]&&x[i]){I w=x[i];for(int k=i;k<6;k++)x[k]=mod<P>(x[k]-w*B[i][k]);}
    I u=x[free[0]],v=x[free[1]];
    if(!u&&!v){++zeros;null.push_back(f);continue;}
    int key=u?mod<P>(v*inv[u]):P;
    const bool exists=stamp[key]==id;for(int j=exists?head[key]:0;j;j=next[j])check(j,f);
    next[f]=exists?head[key]:0;stamp[key]=id;head[key]=f;
   }
   for(int f:null)for(int e=c+1;e<=N;e++)if(e!=f){
    // At most one representative for each pair of zero projections.
    if(e>f){bool other=false;for(int g:null)if(g==e)other=true;if(other)continue;}
    check(std::min(e,f),std::max(e,f));
   }
  }
  std::cerr<<"discriminant "<<(d?-348:-339)<<" shapes "<<shapes<<" supports "<<patterns
    <<" projections "<<projected<<" lowrank "<<lowrank<<" zero "<<zeros<<" rechecked "<<failed<<'\n';
 }
}
