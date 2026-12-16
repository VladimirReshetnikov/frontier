// A margin check for all 65 partitions of the six normals.
// C++17. Use -fsanitize=signed-integer-overflow -fno-sanitize-recover=all.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

using namespace std;
using I = long long;
using V = array<I,6>;
constexpr I M = 1024, L = M*M*M;

// Variables in order: 1, d=1-u, v, x, y, |z|.  The sign of z is fixed.
// Expand the relative determinant of the first three sums of normals.
// Each normal is doubled, so the stored polynomial is 8 times the determinant.
struct Cubic { I c[6][6][6]{}; };
const int sg[4][3] = {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
vector<Cubic> polys;

void generate(int sign) {
    polys.clear();
    for (int mask=0; mask<4096; ++mask) {
        int top=-1, edge=0;
        I a[3][4][6]{};
        for (int r=0; r<4; ++r) for (int s=r+1; s<4; ++s) {
            // Label the groups in order of their first appearance.
            int j=(mask >> (2*edge++)) & 3;
            if (j>top+1) top=4;
            top=max(top,j);
            if (j==3) continue;
            for (int i=0; i<3; ++i) if (sg[r][i]!=sg[s][i]) {
                // Add 2 p_rs to the coefficient of n_r, and 2 p_sr to n_s.
                for (int k=0; k<3; ++k) {
                    auto add = [&](int m, int n) {
                        if (i==k) {
                            const int v[3]={-1,1,0};
                            a[j][m][0]+=1;
                            a[j][m][1]+=(i==2 ? 2 : -1);
                            a[j][m][2]+=v[i];
                        } else {
                            int t=6-i-k;
                            a[j][m][t]+=sg[n][i]*sg[n][k]*(t==5 ? sign : 1);
                        }
                    };
                    add(r,s);
                    add(s,r);
                }
            }
        }
        if (top!=3) continue;
        I w[3][3][6]{};
        for (int j=0; j<3; ++j) for (int k=0; k<3; ++k)
            for (int t=0; t<6; ++t) w[j][k][t]=a[j][k+1][t]-a[j][0][t];
        Cubic p;
        for (int i=0; i<6; ++i) for (int j=0; j<6; ++j) for (int k=0; k<6; ++k) {
            array<int,3> d={i,j,k};
            sort(d.begin(),d.end());
            for (int h=0; h<3; ++h) {
                int q=(h+1)%3,r=(h+2)%3;
                p.c[d[0]][d[1]][d[2]]+=w[0][h][i]*(w[1][q][j]*w[2][r][k]-w[1][r][j]*w[2][q][k]);
            }
        }
        polys.push_back(p);
    }
    assert(polys.size()==65);
}

I nodes=0, depth=0;
void cover(V a, V b, int sign, I dep) {
    ++nodes;
    depth=max(depth,dep);
    if (a[1]+a[2]>=M || 3*b[1]<a[2]) return;
    I A=M-a[1]-a[2], B=M-a[1]+b[2], C=M+2*b[1];
    if (a[3]*a[3]>=B*C || a[4]*a[4]>=A*C || a[5]*a[5]>=A*B) return;
    // The diagonal product 1-3d^2+2d^3-(1+2d)v^2 decreases in d and v.
    // Each determinant and cubic is scaled by M^3.
    auto det = [&](bool upper) {
        const auto& x = upper ? a : b;
        const auto& y = (upper==(sign>0)) ? b : a;
        I d=L-3*M*x[1]*x[1]+2*x[1]*x[1]*x[1]-(M+2*x[1])*x[2]*x[2];
        d+=sign*2*y[3]*y[4]*y[5];
        d-=x[3]*x[3]*(upper ? max(0LL,M-b[1]-b[2]) : A);
        d-=x[4]*x[4]*(upper ? max(0LL,M-b[1]+a[2]) : B);
        d-=x[5]*x[5]*(upper ? M+2*a[1] : C);
        return d;
    };
    I base=(73*M + 9*(2*a[1]+a[3]+a[4]+3*a[5]))*M*M;
    if (102*det(true)<=base) return;
    // It remains to consider 102 det(M_shape) > base.
    I target=40*max(det(false),base/102);
    I X[6][6][6], Y[6][6][6];
    for (int i=0; i<6; ++i) for (int j=i; j<6; ++j) for (int k=j; k<6; ++k) {
        X[i][j][k]=a[i]*a[j]*a[k];
        Y[i][j][k]=b[i]*b[j]*b[k];
    }
    for (const auto& p:polys) {
        I lo=0, hi=0;
        for (int i=0; i<6; ++i) for (int j=i; j<6; ++j) for (int k=j; k<6; ++k) {
            I c=p.c[i][j][k];
            lo+=c*(c>0 ? X[i][j][k] : Y[i][j][k]);
            hi+=c*(c>0 ? Y[i][j][k] : X[i][j][k]);
        }
        if (max(hi,-lo)<target) continue;
        int idx=1;
        for (int i=2; i<6; ++i) if (b[i]-a[i]>b[idx]-a[idx]) idx=i;
        assert(b[idx]-a[idx]>1);
        V c=a,d=b;
        d[idx]=c[idx]=(a[idx]+b[idx])/2;
        cover(a,d,sign,dep+1);
        cover(c,b,sign,dep+1);
        return;
    }
}
int main() {
    for (int sign:{1,-1}) {
        generate(sign);
        nodes=depth=0;
        cover({M,0,0,0,0,0},{M,M,M,2*M,2*M,2*M},sign,0);
        cout<<"Sign "<<sign<<", nodes "<<nodes<<", leaves "<<(nodes+1)/2<<", depth "<<depth<<"\n";
    }
    cout<<"PASS\n";
}
