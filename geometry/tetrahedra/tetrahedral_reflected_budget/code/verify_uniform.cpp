#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using I=long long; using W=__int128_t;
constexpr I Q=1LL<<20, den=10000;
constexpr I theta=15850, target=15149;
constexpr I kd=12447, kn=12000, en=149;
constexpr int nc=9;
constexpr I caps[nc][2]={{5850,4453},{4453,5850},{5683,4765},{4765,5683},{5515,4994},{4994,5515},{5348,5179},{5179,5348},{5180,5180}};
struct Int{I l,h;}; using Box=std::array<Int,4>; using Row=std::array<I,4>;
I floorD(W n,W d){return n>=0?n/d:-((-n+d-1)/d);} I ceilD(W n,W d){return -floorD(-n,d);}
int pat; long long nodes,proof,empty; int md;
I cap(int i,int j){if(i>j)std::swap(i,j);int k=i==0?j-1:i==1?4-j:0;return caps[(pat/(k==0?1:k==1?nc:nc*nc))%nc][i==0?0:1];}
bool contract(Box& a){for(int k=0;k<5;k++){for(int i=0;i<3;i++){a[i].l=std::max(a[i].l,a[i+1].l);a[i+1].h=std::min(a[i+1].h,a[i].h);}for(int i=0;i<4;i++){I sl=0,sh=0;for(int j=0;j<4;j++)if(i!=j){sl+=a[j].l;sh+=a[j].h;}a[i].l=std::max(a[i].l,2*Q-sh);a[i].h=std::min(a[i].h,2*Q-sl);if(a[i].l>a[i].h)return false;}for(auto t:a)if(t.l>t.h||den*W(Q+t.l)*(kd*(Q+t.l)+6*en*Q)>3*theta*W(kd)*Q*Q)return false;}return true;}
std::vector<Row> rows(Box const&a,int i){Row l{},h{};I beta=std::min(Q,ceilD(W(theta)*Q*Q,den*(Q+a[i].l)));int ix[3],n=0;for(int j=0;j<4;j++)if(j!=i){ix[n++]=j;l[j]=std::max(floorD(en*Q,kd),a[i].l+a[j].l+floorD(W(en*den-kn*cap(i,j))*Q,kd*den));h[j]=a[j].h+beta-floorD(2*en*Q,kd);if(l[j]>h[j])return {};}
std::vector<Row> out;for(int j=0;j<3;j++)for(int k=j+1;k<3;k++){int x=ix[j],y=ix[k],z=ix[3-j-k];for(int s=0;s<4;s++){Row r{};r[x]=(s&1)?h[x]:l[x];r[y]=(s&2)?h[y]:l[y];r[z]=3*Q-r[x]-r[y];if(r[z]>=l[z]&&r[z]<=h[z])out.push_back(r);}}std::sort(out.begin(),out.end());out.erase(std::unique(out.begin(),out.end()),out.end());return out;}
W cyc(Row const&x,Row const&y,Row const&z,int i,int j,int k){return W(x[j])*y[k]*z[i]+W(x[k])*y[i]*z[j];}
bool prove(Box const&a){std::array<std::vector<Row>,4> R;for(int i=0;i<4;i++){R[i]=rows(a,i);if(R[i].empty())return true;} I weight[13][4];W tar[13];int alive=8191;
for(int c=0;c<13;c++){I sum=0;for(int i=0;i<4;i++){int k=!c?1:((c-1)/3==i? (c-1)%3==0?0:(c-1)%3==1?1:3:2);weight[c][i]=k*(2*Q-(a[i].l+a[i].h)/2);sum+=weight[c][i];}tar[c]=W(target)*sum*Q*Q*Q;}
for(auto &x:R[0])for(auto &y:R[1])for(auto &z:R[2]){W t3=cyc(x,y,z,0,1,2);for(auto &v:R[3]){W C[4]={cyc(y,z,v,1,2,3),cyc(x,z,v,0,2,3),cyc(x,y,v,0,1,3),t3};int bits=alive;while(bits){int c=__builtin_ctz(bits);bits&=bits-1;W val=0;for(int i=0;i<4;i++)val+=weight[c][i]*C[i];if(den*val<tar[c]){alive&=~(1<<c);if(!alive)return false;}}}}return true;}
bool visit(Box a,int d){nodes++;md=std::max(md,d);if(!contract(a)){empty++;return true;}if(prove(a)){proof++;return true;}int k=0;for(int i=1;i<3;i++)if(a[i].h-a[i].l>a[k].h-a[k].l)k=i;I m=(a[k].l+a[k].h)/2;if(d>=45||m==a[k].l||m==a[k].h){fprintf(stderr,"FAIL pat %d depth %d nodes %lld: ",pat,d,nodes);for(auto t:a)fprintf(stderr,"[%f,%f] ",double(t.l)/Q,double(t.h)/Q);fprintf(stderr,"\n");return false;}Box b=a;a[k].h=m;b[k].l=m;return visit(a,d+1)&&visit(b,d+1);}
int main(int argc,char**argv){int start=argc>1?atoi(argv[1]):0,end=argc>2?atoi(argv[2]):nc*nc*nc;for(pat=start;pat<end;pat++){nodes=proof=empty=0;md=0;Box a;for(auto &t:a)t={0,2*Q};if(!visit(a,0))return 1;if(nodes!=2*(proof+empty)-1)return 2;printf("%d %lld %lld %lld %d\n",pat,nodes,proof,empty,md);fflush(stdout);}}
