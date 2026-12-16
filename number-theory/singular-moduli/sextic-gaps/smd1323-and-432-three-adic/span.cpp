#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cassert>
using Vec=std::array<int,6>;
using Pair=std::array<Vec,2>;
template<int P> struct Field {
    std::vector<int> iv;
    std::vector<Vec> X;
    static int mod(int64_t n){n%=P;return n<0?n+P:n;}
    explicit Field(int cap):iv(P), X(cap+1){
      const char* H[]={"-72439556854674001987775810026867243692368764040380416000000000000000000",
      "160646066542491131624777841902946733373266611306233856000000000000000",
      "24790720034570729021150166040824934325726349537312768000000000000000",
      "4449399299679990355983977223021057142086975948324864000000000000",
      "-13649922805621928254271947049916308437038520074240000000",
      "42320664238412524773562978234934635103614353408000"};
      iv[1]=1;for(int i=2;i<P;++i)iv[i]=mod(-int64_t(P/i)*iv[P%i]);
      Vec h{};
      for(int i=0;i<6;++i){
        const char *p=H[i];bool neg=*p=='-'; if(neg)++p;
        while(*p){h[i]=mod(10*h[i]+(*p-'0'));++p;}
        for(int j=i;j<6;++j)h[i]=mod(int64_t(h[i])*iv[3]);
        if(neg)h[i]=mod(-h[i]);
      }
      X[0][0]=1;
      for(int j=1;j<=cap;++j)for(int k=0;k<6;++k)
       X[j][k]=mod((k?X[j-1][k-1]:0)-int64_t(X[j-1][5])*h[k]);
    }
    Pair kernel(const std::array<int,4>&E)const{
      std::array<Vec,4>A;
      for(int i=0;i<4;++i)A[i]=X[E[i]];
      std::array<int,4> piv{};std::vector<int> rest;
      int R=0;
      for(int j=0;j<6;++j){
       int i=R;while(i<4&&!A[i][j])++i;
       if(i==4){rest.push_back(j);continue;}
       std::swap(A[i],A[R]);piv[R]=j;
       for(int i=R+1;i<4;++i)if(A[i][j]){
        auto f=mod(int64_t(A[i][j])*iv[A[R][j]]);
        for(int k=j;k<6;++k)A[i][k]=mod(A[i][k]-int64_t(f)*A[R][k]);
       }
       ++R;
      }
      Pair out{};
      if(R<4)return out;
      assert(rest.size()==2);
      for(int t=0;t<2;++t){
       auto&v=out[t];v[rest[t]]=1;
       for(int i=3;i>=0;--i){
        int j=piv[i];int64_t s=0;
        for(int k=j+1;k<6;++k)s+=int64_t(v[k])*A[i][k];
        v[j]=mod(-int64_t(mod(s))*iv[A[i][j]]);
       }
      }
      return out;
    }
    std::array<int,2> project(const Pair& L,int n)const{
      int64_t u=0,v=0;
      for(int j=0;j<6;++j){u+=int64_t(L[0][j])*X[n][j];v+=int64_t(L[1][j])*X[n][j];}
      return {mod(u),mod(v)};
    }
    int key(const Pair&L,int n)const{
      auto [u,v]=project(L,n);
      return u?mod(int64_t(v)*iv[u]):v?P:-1;
    }
    bool separate(const Pair&L,int n,int m)const{
      auto [u,v]=project(L,n);auto [s,t]=project(L,m);
      return mod(int64_t(u)*t-int64_t(v)*s)!=0;
    }
};
int main(int argc,char**argv){
    const int W=argc>1?std::stoi(argv[1]):768;
    if(W<9||W%3||W>1500)return 2;
    constexpr int P=1000003,Q=1000033;
    Field<P>A(2*W);Field<Q>B(2*W);
    std::vector<int> stamp(P+1),head(P+1),next(2*W+1);
    std::vector<int> zero;
    uint64_t shapes=0,projections=0,fallback=0,zeroCount=0;
    int epoch=0;
    for(int d=3;d<=W/3;++d)for(int v=2;v<d;++v)for(int u=1;u<v;++u){
      ++shapes;
      const std::array<int,4>E={W,W+3*u,W+3*v,W+3*d};
      const Pair L=A.kernel(E);Pair L2{};bool made=false;
      for(int r=1;r<=2;++r){
        ++epoch;zero.clear();
        const int lo=3*d-W+r;
        auto check=[&](int m,int n){
          if(n-m>W||((u+v+d+(n-r)/3+(m-r)/3)%3+3)%3!=1)return;
          ++fallback;
          if(!made){L2=B.kernel(E);made=true;}
          std::cerr<<u<<" "<<v<<" "<<d<<" "<<m<<" "<<n<<"\n";
          if(!B.separate(L2,m+W,n+W)){
            std::cout<<"UNRESOLVED "<<u<<" "<<v<<" "<<d<<" "<<m<<" "<<n<<"\n";
            std::exit(1);
          }
        };
        for(int n=lo;n<=W;n+=3){
          const int k=A.key(L,n+W);++projections;
          if(k<0){
            ++zeroCount;
            for(int m=lo;m<n;m+=3)check(m,n);
            zero.push_back(n);continue;
          }
          for(int m:zero)check(m,n);
          if(stamp[k]!=epoch){stamp[k]=epoch;head[k]=-1;}
          for(int m=head[k];m!=-1;m=next[m])check(m-W,n);
          next[n+W]=head[k];head[k]=n+W;
        }
      }
    }
    std::cout<<W<<" "<<shapes<<" "<<projections<<" "<<zeroCount<<" "<<fallback<<"\n";
}
