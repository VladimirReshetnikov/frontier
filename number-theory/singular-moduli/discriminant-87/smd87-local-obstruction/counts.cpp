#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
using U=std::uint64_t;
using Col=std::array<U,6>;
using Mat=std::array<Col,6>;
constexpr int N=6, P=56;
constexpr U mask(int k){return (U(1)<<k)-1;}
int val(U x,int P0=P){return x?std::min(P0,__builtin_ctzll(x)):P0;}
U inv(U a){assert(a&1); U b=1; for(int i=0;i<6;i++) b*=2-a*b;return b;}
U decimal(const char*s){U u=0;while(*s)u=10*u+(*s++-'0');return u;}
Col mul(Col a,Col b){
 static const Col H={decimal("549806430204864490157810211181640625"),
 decimal("432181202257616392838287353515625"),decimal("497577733884372638735595703125"),
 decimal("28321090578679361484375000"),decimal("85585228375218750"),decimal("5321761711875")};
 std::array<U,11> c{};
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)c[i+j]+=a[i]*b[j];
 for(int i=10;i>=6;i--)for(int j=0;j<6;j++)c[i-6+j]-=c[i]*H[j];
 std::copy_n(c.begin(),6,a.begin());return a;
}
struct Piv {int max=0,sum=0;};
Piv piv(Mat m,int p){
 U z=mask(p); Piv r;
 for(auto& c:m)for(auto& a:c)a&=z;
 for(int k=0;k<6;k++){
   int u=k,v=k,s=p;
   for(int i=k;i<6&&s;i++)for(int j=k;j<6&&s;j++){
     int q=val(m[i][j],p);
     if(q<s){s=q;u=i;v=j;}
   }
   if(s==p){r.max=p;r.sum=p;return r;}
   std::swap(m[k],m[u]);
   for(auto& c:m)std::swap(c[k],c[v]);
   r.max=std::max(r.max,s);r.sum+=s;
   U a=inv(m[k][k]>>s);
   for(int i=k+1;i<6;i++){
     U f=(m[i][k]>>s)*a;
     for(int j=k+1;j<6;j++)m[i][j]=(m[i][j]-f*m[k][j])&z;
   }
 }
 return r;
}
Col one{1,0,0,0,0,0},x{0,1,0,0,0,0},D;
Col V[63][130];
int parity(Col c){int u=0;for(int i=0;i<6;i++)u|=(c[i]&1)<<i;return u;}
int norm[63],direction[63];
long long old[7]{},block[7]{},more[7]{},total[7]{};
long long rank5=0, multiple16=0, simple=0;
constexpr int oldS[]={4,3,4,2,4,3};
constexpr int newS[7][6]={ {},{4},{7,3},{11,7,4},{13,9,6,2},{17,13,10,6,4},{20,16,13,9,7,3}};
int bits(int z){return __builtin_popcount(unsigned(z));}
int B(int h,int j){return 3*(h-j)+bits(h)-bits(j);}
bool dir(const Mat& M,const int* a,const int* j,const int* n){
 int v=piv(M,P).sum;
 if(v>=P)return false;
 int lower[6][6];
 for(int c=0;c<6;c++){
   for(int i=0;i<6;i++){
     int u=5*v+2; Mat Q=M;
     for(int h=n[c];3*(h-j[c])-1<=6*v+2;h++){
       assert(h<130);
       Q[i]=V[a[c]][h];
       int w=std::min(P,piv(Q,P).sum);
       u=std::min(u,B(h,j[c])+w-v);
     }
     lower[i][c]=u;
   }
 }
 for(int k=0;k<6;k++)for(int i=0;i<6;i++)for(int j0=0;j0<6;j0++)
    lower[i][j0]=std::min(lower[i][j0],lower[i][k]+lower[k][j0]);
 for(int i=0;i<6;i++) if(lower[i][i]<=0)return false;
 return true;
}
void distinct(const int* a,const Mat& M){
 int basis[6]{},rels[6]{},dep=0,r=0;
 auto solve=[&](int v){for(int i=5;i>=0;i--)if((v>>i&1)&&basis[i])v^=basis[i];return v;};
 for(int j=0;j<6;j++){
   int u=norm[a[j]],z=1<<j;
   for(int i=5;i>=0;i--)if(u>>i&1){
     if(basis[i]){u^=basis[i];z^=rels[i];}
     else {basis[i]=u;rels[i]=z;r++;break;}
   }
   if(!u)dep=z;
 }
 if(r==6){old[6]++;block[6]++;return;}
 // For distinct residues the complete-pivoting certifier still catches some
 // even determinants having valuation >=4, but no individual pivot >=4.
 bool ok=piv(M,4).max<4;
 old[6]+=ok;block[6]+=ok;
 if(r!=5)return;
 rank5++;
 if(ok)return; // rank five has exactly one nonunit pivot.
 multiple16++;
 for(int i=1;i<6;i++)if((dep>>i&1)&&solve(direction[a[i]])){simple++;break;}
}
void visit(const int* a){
 int j[6],n[6],c=0,S=0;
 for(int i=0,k;i<6;i=k){
   for(k=i+1;k<6&&a[k]==a[i];k++){}
   c++;
   for(int l=i;l<k;l++){j[l]=l-i;n[l]=k-i;S=std::max(S,newS[n[l]][j[l]]);}
 }
 total[c]++;
 Mat M{};
 for(int i=0;i<6;i++)M[i]=V[a[i]][j[i]];
 if(c==6){distinct(a,M);return;}
 Mat A=M,B0=M;
 for(int i=0;i<6;i++)for(int k=0;k<6;k++){
   A[i][k]<<=4-oldS[j[i]];
   B0[i][k]<<=S-newS[n[i]][j[i]];
 }
 bool b=piv(B0,S).max<S, o=piv(A,4).max<4;
 assert(!o||b);old[c]+=o;block[c]+=b;
 if(!b&&(c==2||c==3))more[c]+=dir(M,a,j,n);
}
void run(int* a,int k){
 if(k==6){visit(a);return;}
 for(a[k]=a[k-1];a[k]<63;a[k]++)run(a,k+1);
}
int main(){
 Col z=one;
 for(int i=0;i<63;i++)z=mul(z,x);
 z[0]--;
 for(int i=0;i<6;i++){assert(z[i]%16==0);D[i]=z[i]>>4;}
 z=one;
 for(int a=0;a<63;a++){
   V[a][0]=z;
   for(int h=1;h<130;h++)V[a][h]=mul(V[a][h-1],D);
   norm[a]=parity(z);direction[a]=parity(V[a][1]);
   z=mul(z,x);
 }
 int a[6]{};run(a,1);
 for(int c=1;c<=6;c++)std::cout<<c<<" "<<total[c]<<" "<<old[c]<<" "<<block[c]<<" "<<more[c]<<"\n";
 std::cout<<"rank five, determinant 0 mod 16, simple obstruction: "<<rank5<<" "<<multiple16<<" "<<simple<<"\n";
 assert(rank5==3499776&&multiple16==534996&&simple==467052);
 const long long O[]={0,1,234,14880,313800,2379690,5866242};
 const long long B0[]={0,1,258,15144,320984,2379690,5866242};
 for(int c=1;c<=6;c++)assert(old[c]==O[c]&&block[c]==B0[c]);
 assert(more[2]==26&&more[3]==1161);
}
