// Independent enumeration of length-distinct trees on 0,...,n-1.
// A rollback forest tests acyclicity.  No symmetry reduction.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
using namespace std;
constexpr int cap = 15;
int n;
array<int, cap> parent_id, size_of, degree_of;
unsigned long long counts[cap+1][cap+1];
int find_root(int i) {
    while(parent_id[i] != i) i = parent_id[i];
    return i;
}
void extend(int d) {
    if (!d) {
        int leaves=0, maximum=0;
        for(int i=0;i<n;i++) {
            leaves += degree_of[i]==1;
            maximum=max(maximum,degree_of[i]);
        }
        ++counts[leaves][maximum];
        return;
    }
    for(int i=0;i+d<n;i++) {
        int j=i+d, u=find_root(i), v=find_root(j);
        if(u==v) continue;
        if(size_of[u]<size_of[v]) swap(u,v);
        parent_id[v]=u; size_of[u]+=size_of[v];
        ++degree_of[i]; ++degree_of[j];
        extend(d-1);
        --degree_of[i]; --degree_of[j];
        parent_id[v]=v; size_of[u]-=size_of[v];
    }
}
int main(int argc,char**argv) {
    int limit=argc<2 ? 11 : atoi(argv[1]);
    if(limit<1 || limit>cap) return 2;
    cout<<"n,leaves,maximum_degree,trees\n";
    for(n=1;n<=limit;n++) {
        for(auto& row:counts) fill(begin(row),end(row),0);
        for(int j=0;j<n;j++) { parent_id[j]=j; size_of[j]=1; }
        extend(n-1);
        for(int i=0;i<=n;i++) for(int j=0;j<=n;j++) if(counts[i][j])
            cout<<n<<','<<i<<','<<j<<','<<counts[i][j]<<'\n';
        cout.flush();
    }
}
