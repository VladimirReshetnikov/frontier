#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>
using i64 = std::int64_t;
using Blocks = std::vector<std::vector<int>>;

int main() {
    int r, cyclic, k; i64 scale;
    if (!(std::cin >> r >> cyclic >> scale >> k)) return 2;
    if (r < 3 || k < 1 || scale < 1) return 3;
    std::vector<std::vector<i64>> coefficients(k,std::vector<i64>(3));
    i64 largest=0;
    for(auto &c:coefficients) for(auto &x:c) {
        std::cin >> x; if(x<0) return 4; largest=std::max(largest,x);
    }
    Blocks seed(3);
    std::vector<int> seen(r);
    for(auto &b:seed) {
        int size; std::cin >> size; if(size<1) return 5;
        b.resize(size); for(auto &v:b){ std::cin >> v;
            if(v<0 || v>=r || seen[v]++) return 6;
        }
    }
    if(std::accumulate(seen.begin(),seen.end(),0)!=r) return 7;
    std::vector<Blocks> operations;
    std::function<void(std::vector<int>)> build=[&](std::vector<int> b){
        if(b.size()<2) return;
        auto mid=b.begin()+b.size()/2;
        std::vector<int> a(b.begin(),mid),c(mid,b.end()),o;
        build(a);build(c);
        for(int v=0;v<r;v++) if(std::find(b.begin(),b.end(),v)==b.end())o.push_back(v);
        operations.push_back({a,c,o});
    };
    for(auto b:seed)build(b);operations.push_back(seed);
    if(int(operations.size())!=r-2) return 8;
    std::vector<std::pair<int,int>> edges;
    std::vector<std::vector<int>> index(r,std::vector<int>(r,-1));
    for(int a=0;a<r;a++)for(int b=a+1;b<r;b++){
        index[a][b]=index[b][a]=int(edges.size());edges.push_back({a,b});
    }
    const int e=edges.size(),s=(r-2)*k;
    __int128 bound=(__int128)2*r*e*largest*largest;
    if(bound>std::numeric_limits<i64>::max())return 9;
    std::vector<std::vector<i64>> vectors;
    std::vector<i64> norms;
    for(auto op:operations){
        std::vector<int> group(r);
        for(int i=0;i<3;i++)for(int v:op[i])group[v]=i;
        for(auto c:coefficients){
            std::vector<i64> v; i64 norm=0;
            for(auto edge:edges){
                int a=group[edge.first],b=group[edge.second];
                if(a>b)std::swap(a,b);
                i64 x=a==b?0:c[a==0?(b==1?0:1):2];
                v.push_back(x);norm+=x*x;
            }
            vectors.push_back(v);norms.push_back(norm);
        }
    }
    std::cout << "{\"r\":"<<r<<",\"support_count\":"<<s
              <<",\"edge_count\":"<<e<<",\"max_coordinate\":"<<largest
              <<",\"maximum_squared_norm\":"<<*std::max_element(norms.begin(),norms.end())
              <<",\"cyclic\":"<<(cyclic?"true":"false")<<",\"pairs\":[";
    if(cyclic) for(int shift=1;shift<=r/2;shift++){
        std::vector<std::vector<i64>> rotated(s,std::vector<i64>(e));
        for(int j=0;j<s;j++)for(int t=0;t<e;t++){
            auto [a,b]=edges[t];
            int u=(a-shift+r)%r,v=(b-shift+r)%r;
            rotated[j][t]=vectors[j][index[u][v]];
        }
        i64 best=-1;int wi=-1,wj=-1;
        for(int i=0;i<s;i++)for(int j=0;j<s;j++){
            i64 dot=0;
            for(int t=0;t<e;t++)dot+=vectors[i][t]*rotated[j][t];
            i64 value=norms[i]+norms[j]+2*(r-1)*dot;
            if(value>best){best=value;wi=i;wj=j;}
        }
        if(shift>1)std::cout<<",";
        std::cout<<"{\"shift\":"<<shift<<",\"maximum\":"<<best
                 <<",\"left\":"<<wi<<",\"right\":"<<wj<<"}";
    }
    std::cout<<"]}\n";
}
