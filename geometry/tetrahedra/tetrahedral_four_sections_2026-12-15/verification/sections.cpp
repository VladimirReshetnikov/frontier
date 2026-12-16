// Four section positions. C++17, integer proof. Compile with assertions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cassert>
#include <cmath>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using I=int64_t; using W=__int128_t;
constexpr I D=65536,L=10000,unit=L*D*D;
constexpr I R=54010; // numerator, in ten-thousandths
I leftEnd,rightEnd;
using Vec=array<I,4>;
I root(W a){
  I b=sqrt((long double)a);
  assert(b>=0&&b<1000000000000000LL);
  while(W(b)*b>a)--b;
  while(W(b+1)*(b+1)<=a)++b;
  return b;
}
// Upper error in units of 1/(L*D^2). The caller takes the maximum
// with zero and with the result after interchanging the coordinates.
I cost(I l,I m,I s,I t){
  I u=L-l, v=m*(D-t), a=max(I(0),D-t-s);
  W r=W(s)*v;
  if(r<=W(u)*(s+a)*(s+a))return (l+m-L)*a*D;
  if(r>=W(u)*D*D)return (D-s)*(v-u*D);
  return (v+u*s)*D-2*root(r*u*D*D);
}
struct Test{ Vec l; I sum=0;
 Test(Vec w):l(w){
  for(I x:w){
    assert(0<x&&x<=L);
    I k=cbrt((long double)x*x*1e16L);
    assert(0<=k&&k<=100000001);
    W v=W(x)*x*10000000000000000LL;
    while(W(k)*k*k>v)--k;
    while(W(k+1)*(k+1)*(k+1)<=v)++k;
    sum+=k;
  }
 }
 bool check(Vec lo,Vec hi)const{
  I M=0;
  for(int i=0;i<4;++i)M+=lo[i]+hi[i];

  I loss[4][4][4]{};
  for(int i=0;i<4;++i)for(int j=0;j<i;++j)for(int k=0;k<4;++k){
    I s=k&1?hi[i]:lo[i],t=k&2?hi[j]:lo[j];
    loss[i][j][k]=max({I(0),cost(l[i],l[j],s,t),cost(l[j],l[i],t,s)});
  }
  // Here h=100*nu. M=2D*S0. A rounds the value (before applying
  // the linear factor in the tangent) down in units of 1/10^7.
  for(I h:{rightEnd,leftEnd}){
   I B=6*(100+h)*D-100*M;
   I A=root(W(8)*sum*sum*sum*D*h*h*h/(W(B)*100000000000000LL));
   I allowance=min(420*(100-h),4200+75*(90-h));
   if(leftEnd<74)allowance+=10;
   I target=R*h*h+10000*(allowance-30000);
   for(int mask=0;mask<16;mask++){
    I S=0,v=0;
    for(int i=0;i<4;i++){
      int b=(mask>>i)&1;
      I s=b?hi[i]:lo[i];S+=s;
      v+=2*s*l[i]*D;
      for(int j=0;j<i;j++)v+=loss[i][j][b+2*((mask>>j)&1)];
    }
    if(W(A)*(2*B+100*(2*S-M))*unit*10<(W(v)*100000000+W(target)*unit)*2*B)return false;
   }
  }
  return true;
 }
};
vector<Test> tests;
I nodes=0,leaves=0; int depth=0;
void go(Vec lo,Vec hi,int dep){
 ++nodes;depth=max(dep,depth);
 for(int i=1;i<4;i++)lo[i]=max(lo[i-1],lo[i]);
 for(int i=2;i>=0;i--)hi[i]=min(hi[i+1],hi[i]);
 int j=0;
 for(int i=0;i<4;i++){
   if(lo[i]>hi[i]){
#ifdef TRACE
     cerr<<"empty\n";
#endif
     return;
   }
   if(hi[i]-lo[i]>hi[j]-lo[j])j=i;
 }
 for(auto &a:tests) if(a.check(lo,hi)){
#ifdef TRACE
   for(auto k:a.l)cerr<<k<<" ";
   cerr<<"\n";
#endif
   leaves++;return;
 }
 if(hi[j]<=lo[j]+1){
   cerr<<"Unresolved ";
   for(auto a:lo)cerr<<a<<" ";
   cerr<<"after "<<nodes<<" nodes\n";exit(1);
 }
#ifdef TRACE
 cerr<<"split "<<j<<"\n";
#endif
 I mid=(lo[j]+hi[j])/2;Vec x=hi;x[j]=mid;go(lo,x,dep+1);
 lo[j]=mid;go(lo,hi,dep+1);
}
int main(){
 for(int l:{5000,10000,6800,6400,7500,5750,8500,7000,6200,6000,5500,7250,8000,9000})tests.emplace_back(Vec{l,l,l,l});
 for(Vec l:vector<Vec>{{9000,9000,9000,6500},{9000,9000,9000,4500},{9000,9000,5500,5500},{9000,7000,6000,6000},{10000,8000,6500,6500},{8500,8500,8500,5500},{7500,7500,7500,5000},{6000,6000,6000,4000},{5000,5000,5000,3500},{7500,7500,5500,5500},{6150,6150,6150,4460},{6250,6250,6250,4500}})tests.emplace_back(l);
 for(I a:{5500,6000,6150,6500,7000,7500,8000,8500,9000,9500,10000})for(I b:{3500,4000,4400,4500,4600,5000,5500,6000,6500,7000})tests.emplace_back(Vec{a,a,a,b});
 for(I h=100;h>66;h-=2){
  leftEnd=h-2;rightEnd=h;
  nodes=leaves=depth=0;
  go({0,0,0,0},{D,D,D,D},0);
  cout<<"PASS "<<h-2<<"-"<<h<<" Nodes "<<nodes<<" leaves "<<leaves<<" depth "<<depth<<" tests "<<tests.size()<<endl;
 }
}
