// Exact branch-and-bound on integer enclosing intervals (not a grid search).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using I=int64_t; using W=__int128_t; using namespace std;
constexpr I S=1LL<<24;
I RN,RD; W TN,TD; I capsum; long long nodes=0,leaves=0; int maxdep=0; FILE* out; long long limit=0;
struct Box { I l[9],h[9]; };
struct Ext { I l[3][4],h[3][4]; };
int fidx(int i,int j){return 3+2*i+j-(j>i);}
I ceildiv(W p,W q){assert(p>=0 && q>0);return I((p+q-1)/q);}
// From T >= (1+a_i) z_j for z_j>0, upper on all three off-diagonal entries.
I bound_x(I a){return min(S,ceildiv(TN*S*S, TD*(S+a)));}
bool contract(Box& b, Ext& e){
 for(int pass=0;pass<4;pass++){
  for(int i=0;i<9;i++) if(b.l[i]>b.h[i])return false;
  for(int i=0;i<3;i++)b.l[i]=max(b.l[i],I(0));
  for(int i=1;i<3;i++)b.h[i]=min(b.h[i],b.h[i-1]);
  for(int i=1;i>=0;i--)b.l[i]=max(b.l[i],b.l[i+1]);
  I sl=b.l[0]+b.l[1]+b.l[2],sh=b.h[0]+b.h[1]+b.h[2];
  if(sl>capsum || sh<3*S/2 || sh+b.h[2]<2*S)return false;
  for(int i=0;i<3;i++){I w=(i==2?2:1); I need=2*S-(sh+b.h[2]-w*b.h[i]); if(need>0)b.l[i]=max(b.l[i],I(need/w));}
  for(int i=0;i<3;i++){b.h[i]=min(b.h[i],capsum-sl+b.l[i]);b.l[i]=max(b.l[i],3*S/2-sh+b.h[i]);}
  // NOTE sh was computed before updating h; using new h in lower formula would be weaker, still sound.
  for(int i=0;i<3;i++){
   if(b.l[i]>b.h[i])return false;
   I up=bound_x(b.l[i]);
   // row sum 1+a_i <= 3 up; a fourth depth is not needed.
   b.h[i]=min(b.h[i],3*up-S);
   for(int j=0;j<3;j++)if(j!=i){int v=fidx(i,j);b.h[v]=min(b.h[v],up);b.l[v]=max({b.l[v],-b.h[j],S+b.l[i]-2*up});}
   int v=3+2*i,w=v+1;
   I x3lo=max({-b.h[2],sl-capsum,S+b.l[i]-2*up});
   I rowslo=S+b.l[i]-up, rowshi=S+b.h[i]-x3lo;
   b.l[v]=max(b.l[v],rowslo-b.h[w]); b.l[w]=max(b.l[w],rowslo-b.h[v]);
   b.h[v]=min(b.h[v],rowshi-b.l[w]); b.h[w]=min(b.h[w],rowshi-b.l[v]);
   b.h[i]=min(b.h[i],b.h[v]+b.h[w]+up-S);
   b.l[i]=max(b.l[i],b.l[v]+b.l[w]+x3lo-S);
  }
 }
 for(int i=0;i<9;i++)if(b.l[i]>b.h[i])return false;
 I sl=b.l[0]+b.l[1]+b.l[2];
 if(sl>capsum)return false;
 for(int i=0;i<3;i++){
  I up=bound_x(b.l[i]);int v=3+2*i,w=v+1;
  for(int j=0;j<3;j++) if(i!=j){e.l[i][j]=b.l[fidx(i,j)];e.h[i][j]=b.h[fidx(i,j)];}
  e.l[i][3]=max({-b.h[2],sl-capsum,S+b.l[i]-b.h[v]-b.h[w]});
  e.h[i][3]=min(up,S+b.h[i]-b.l[v]-b.l[w]);
  if(e.l[i][3]>e.h[i][3])return false;
  e.l[i][i]=-b.h[i];e.h[i][i]=-b.l[i];
 }
 return true;
}
// Skeleton deficit: r >= L + sum max(0, support deficit on each of 3 arcs).
// all numbers here scaled by S; return true if the box violates r<R.
bool gap(const Box&b,const Ext&e){
 W total=0;
 for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
  I gl=max(I(0),e.l[i][j]+b.l[j]),gh=e.h[i][j]+b.h[j];
  I hl=max(I(0),e.l[j][i]+b.l[i]),hh=e.h[j][i]+b.h[i];
  if(gh<gl||hh<hl)return true;
  W v=0;
  // q_i and q_j give a_i a_j - xi_ij xi_ji (more accurate than interval evaluation)
  I x=e.l[i][j],X=e.h[i][j],y=e.l[j][i],Y=e.h[j][i];
  v=max(v,W(b.l[i])*b.l[j]-max({W(x)*y,W(x)*Y,W(X)*y,W(X)*Y}));
  for(int k=0;k<3;k++){
   I u=e.h[k][i],w=e.h[k][j];
   W d=-W(u)*(u>=0?gh:gl)-W(w)*(w>=0?hh:hl);
   v=max(v,d);
  }
  total+=v;
 }
 I Llo=max(3*S,S+b.l[0]+b.l[1]+b.l[2]);
 return (W(Llo)*S+total)*RD>=W(RN)*S*S;
}
int oth(int i,int k){return k<i?k:k+1;}
// Eight times the coordinates, for vertices, contacts, and interpolants.
struct Points{I l[4][16][4],h[4][16][4];};
Points points(const Ext&e){Points p{};for(int i=0;i<4;i++)for(int o=0;o<16;o++)for(int j=0;j<4;j++){
 if(o>=1&&o<=3)p.l[i][o][j]=p.h[i][o][j]=(oth(i,o-1)==j?8*S:0);
 else if(i<3){int q=(o-4)/3; I vw=(o==0?0:(q==0?4:(q==1?1:(q==2?2:6)))); I z=(o>=4 && oth(i,(o-4)%3)==j)?vw*S:0; I mul=8-vw;p.l[i][o][j]=mul*e.l[i][j]+z;p.h[i][o][j]=mul*e.h[i][j]+z;}
 }return p;}
struct Strat{int i,j,k,x,y,z;};vector<Strat> st;
W eval(const Points&p,const Strat&t){int i=t.i,j=t.j,k=t.k,x=t.x,y=t.y,z=t.z;
 I a=p.l[i][x][j]-p.h[j][y][j],b=p.l[j][y][k]-p.h[k][z][k],c=p.l[k][z][i]-p.h[i][x][i];
 I d=p.l[i][x][k]-p.h[k][z][k],e=p.l[k][z][j]-p.h[j][y][j],f=p.l[j][y][i]-p.h[i][x][i];
 if(min({a,b,c,d,e,f})<0)return -1;return W(a)*b*c+W(d)*e*f;}
W threshold;
struct Top {int id[8]; W val[8]; int n=0;void add(int i,W v){if(v<=0)return;if(n<8){id[n]=i;val[n++]=v;}else{int w=0;for(int k=1;k<n;k++)if(val[k]<val[w])w=k;if(v>val[w]){id[w]=i;val[w]=v;}}}};
void token(uint16_t t){if(out)fwrite(&t,2,1,out);}
void rec(Box b,int dep,const Top* prev){
 nodes++;if(limit&&nodes>limit){fprintf(stderr,"LIMIT %lld\n",nodes);exit(3);}maxdep=max(maxdep,dep);if(nodes%1000000==0)fprintf(stderr,"nodes %lld leaves %lld maxdep %d\n",nodes,leaves,maxdep);
 Ext e; if(!contract(b,e)){token(60000);leaves++;return;} if(gap(b,e)){token(60001);leaves++;return;}
 Points p=points(e);
 if(prev)for(int j=0;j<prev->n;j++)if(eval(p,st[prev->id[j]])>=threshold){token(1000+prev->id[j]);leaves++;return;}
 Top top;
 for(int id=0;id<(int)st.size();id++){W v=eval(p,st[id]);if(v>=threshold){token(1000+id);leaves++;return;}top.add(id,v);}
 int bv=-1;I mw=0,bw=-1;W best=-2;
 for(int v=0;v<9;v++)mw=max(mw,b.h[v]-b.l[v]);
 if(mw<=1 || dep>140){fprintf(stderr,"UNRESOLVED at depth %d width %lld\n",dep,(long long)mw);for(int i=0;i<9;i++)fprintf(stderr," %g",(double)(b.l[i]+b.h[i])/2/S);fprintf(stderr,"\n");exit(4);}
 for(int v=0;v<9;v++){
  I w=b.h[v]-b.l[v];if(w*4<mw || w<=1)continue;
  I m=b.l[v]+w/2;W sc=threshold;
  for(int s=0;s<2;s++){Box bb=b;if(s)bb.l[v]=m;else bb.h[v]=m;Ext ee;if(!contract(bb,ee)||gap(bb,ee))continue;Points pp=points(ee);W score=0;for(int t=0;t<top.n;t++)score=max(score,eval(pp,st[top.id[t]]));sc=min(sc,score);}
  if(sc>best || (sc==best&&w>bw)){bv=v;bw=w;best=sc;}
 }
 if(bv<0)abort();token(bv);I m=b.l[bv]+(b.h[bv]-b.l[bv])/2;Box b2=b;b.h[bv]=m;b2.l[bv]=m;rec(b,dep+1,&top);rec(b2,dep+1,&top);
}
int main(int argc,char**argv){assert(argc>=4);RN=atoll(argv[1]);RD=atoll(argv[2]);assert(RN>3*RD&&RN<4*RD);TN=W(RN)*RN*RN;TD=W(27)*RD*RD*RD;assert(TN*3<4*TD);capsum=ceildiv(W(RN-RD)*S,RD);threshold=0; // compute in W below
 threshold=(TN*512*S*S*S+TD-1)/TD;
 // deterministic strategy order (all contacts first, then vertices, then midpoints)
 for(int nov=0;nov<=1;nov++)for(int m=3;m>=0;m--){int t[3],n=0;for(int i=0;i<4;i++)if(i!=m)t[n++]=i;for(int x=0;x<16;x++)for(int y=0;y<16;y++)for(int z=0;z<16;z++){int o[3]={x,y,z};bool ok=((x>=7)+(y>=7)+(z>=7)==nov);for(int i=0;i<3;i++)if(t[i]==3 && !(o[i]>=1&&o[i]<=3))ok=false;if(ok)st.push_back({t[0],t[1],t[2],x,y,z});}}
 if(argc>4)limit=atoll(argv[4]);out=fopen(argv[3],"wb");assert(out);fwrite("TETCERT3",1,8,out);fwrite(&RN,8,1,out);fwrite(&RD,8,1,out);Box b;for(int i=0;i<9;i++){b.l[i]=(i<3?0:-S);b.h[i]=S;}rec(b,0,nullptr);fclose(out);fprintf(stderr,"PASS nodes %lld leaves %lld maxdepth %d strategies %zu\n",nodes,leaves,maxdep,st.size());}
