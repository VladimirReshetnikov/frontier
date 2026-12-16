#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using V=std::array<int,6>;
template <int P> class Calc {
    std::vector<int> iv;
    std::vector<V> powers;
    static int mod(int64_t x) { x%=P; return x<0 ? x+P:x; }
public:
    Calc(int n) : iv(P), powers(n+1) {
        // H_-432(Y*4)/4^6, low degree first. Stream the decimal numerators.
        const char* h[6]={"42889619864187195342544128412237640625000000000000",
          "3869372376492639837782614434923625000000000000",
          "34904627315764077727184412247908187500000000",
          "1007059405271040783775694468925000000000",
          "280179539493990596285512318134750000","22804995243537595825782822000"};
        V a{};
        iv[1]=1;
        for(int i=2;i<P;++i) iv[i]=mod(-int64_t(P/i)*iv[P%i]);
        for(int i=0;i<6;++i) {
            for(const char* s=h[i];*s;++s) a[i]=mod(10*a[i]+(*s-'0'));
            for(int k=i;k<6;++k) a[i]=mod(int64_t(a[i])*iv[4]);
            if(i==5) a[i]=mod(-a[i]);
        }
        powers[0][0]=1;
        for(int j=1;j<=n;++j)for(int k=0;k<6;++k)
            powers[j][k]=mod((k?powers[j-1][k-1]:0)-int64_t(powers[j-1][5])*a[k]);
    }
    V kernel(std::array<int,5> e) const {
        std::array<V,5> A;
        for(int i=0;i<5;++i) A[i]=powers[e[i]];
        std::array<int,5> pivot{};
        int rank=0, free=-1;
        for(int j=0;j<6;++j){
            int i=rank;
            while(i<5&&!A[i][j])++i;
            if(i==5){free=j;continue;}
            std::swap(A[rank],A[i]); pivot[rank]=j;
            int inv=iv[A[rank][j]];
            for(int l=rank+1;l<5;++l)if(A[l][j]){
                int f=mod(int64_t(A[l][j])*inv);
                // Update all columns to the right of the first skipped pivot,
                // plus the pivot itself; older pivot entries already vanish.
                for(int k=(free<0?j:free);k<6;++k)
                    A[l][k]=mod(A[l][k]-int64_t(f)*A[rank][k]);
            }
            ++rank;
            if(rank==5){if(free<0)free=5;break;}
        }
        V x{};
        if(rank<5)return x;
        x[free]=1;
        for(int i=4;i>=0;--i){
            auto j=pivot[i];
            int64_t sum=0;
            for(int k=0;k<6;++k)sum+=int64_t(x[k])*A[i][k];
            x[j]=mod(-int64_t(mod(sum))*iv[A[i][j]]);
            assert(x[j]>=0);
        }
        return x;
    }
    bool nonzero(const V& x,int e)const{
        int64_t s=0;
        for(int i=0;i<6;++i)s+=int64_t(x[i])*powers[e][i];
        return s%P!=0;
    }
};
int main(int argc,char**argv){
    int W=argc>1?std::stoi(argv[1]):256;
    if(W<10||W>512||W%2)return 2;
    Calc<1000003> a(2*W);
    Calc<1000033> b(2*W);
    uint64_t scanned=0, fallback=0, shapes=0;
    for(int d=4;d<=W/2;++d) for(int c=3;c<d;++c)
      for(int v=2;v<c;++v)for(int u=1;u<v;++u){
        ++shapes;
        int r=1+2*((1+u+v+c+d)&1);
        int lo=2*d-W;
        int n=lo+((r-lo)%4+4)%4;
        std::array<int,5> e={W,W+2*u,W+2*v,W+2*c,W+2*d};
        auto K=a.kernel(e);
        bool second=false; V K2{};
        for(;n<=W;n+=4){
            ++scanned;
            if(a.nonzero(K,n+W))continue;
            ++fallback;
            std::cerr << u << " " << v << " " << c << " " << d << " " << n << "\n";
            if(!second){K2=b.kernel(e);second=true;}
            if(!b.nonzero(K2,n+W)){
              std::cout<<"Unresolved "<<u<<" "<<v<<" "<<c<<" "<<d<<" "<<n<<"\n";
              return 1;
            }
        }
    }
    std::cout<<"span "<<W<<", majority supports "<<shapes<<", candidates "<<scanned
             <<", second-prime checks "<<fallback<<"\n";
}
