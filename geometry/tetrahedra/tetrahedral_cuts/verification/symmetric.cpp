// Derived from symmetric.cpp in Cycles of supporting planes.
// New tests 9 (cuts) and 10 (two incoming arrows) are described
// in the accompanying paper. All numeric exclusions use integer arithmetic.
#include <vector>
// Row constraints with interval bounds on the exposed coordinates
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <array>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled
#endif
static_assert(((-3LL)>>1)==-2 && ((__int128_t(-3))>>1)==-2);
using I=long long;
using W=__int128_t;
#ifdef SECOND_GRID
const int K=32;
#else
const int K=34;
#endif
const I Q=I(1)<<K;
const I goal=(24985*Q+9999)/10000;
I checked(W a){assert(a>-(W(1)<<61) && a<(W(1)<<61));return I(a);}
I down(I a,I b){return checked((W(a)*b)>>K); }
I divi(I a,I b){assert(b>0);return checked(W(a)*Q/b);}
I root(I x){
 assert(x>0 && x<=1500*Q); I t=cbrt(double(x)/Q)*Q;
 assert(t>=0 && t<12*Q);
 W v=W(x)*Q*Q;
 while(W(t)*t*t>v)--t;
 while(W(t+1)*(t+1)*(t+1)<=v)++t;
 assert(W(t)*t*t<=v && W(t+1)*(t+1)*(t+1)>v);return t;
}
// affine functions on [-1,1]^6
struct A{
 I b=0,g[6]{};
 I rad()const{I s=0;for(auto t:g)s+=abs(t);return s;}
 I lo()const{return b-rad();} I hi()const{return b+rad();}
};
A operator+(A a,A y){a.b+=y.b; for(int i=0;i<6;i++)a.g[i]+=y.g[i];return a;}
A operator-(A a,A y){a.b-=y.b;for(int i=0;i<6;i++)a.g[i]-=y.g[i];return a;}
A times(A a,I k){a.b*=k;for(auto &v:a.g)v*=k;return a;}
A scale(A a,I k){a.b=down(a.b,k);for(auto&v:a.g)v=down(v,k);return a;}
A square(A a){A t=scale(times(a,2),a.b);t.b-=down(a.b,a.b)+9;return t;}
A prodHi(A a,A b){
 A t=scale(a,b.b)+scale(b,a.b);t.b+=down(a.rad(),b.rad())-down(a.b,b.b)+20;return t;
}
I c(I t){return 3*root(2*Q-t)-3*Q+(t>>1);}
A negc(A t,I err){
 I a=t.lo()-err,b=t.hi()+err;assert(b<2*Q && b-a>0);
 I k=divi(c(b)-c(a),b-a);
 return A{-c(a)+60+6*err}-scale(t-A{a},k);
}
const int edges[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
int p[6]={0,0,0,1,1,2},q[6]={1,2,3,2,3,3};
struct Box{I a[6],w[6];};
struct Row{
 A R;
 I k;
};
// upper bound on r_D(T)/k for T = k*(u - h*w).
A rhs(A x,A D,A u,I k,A w={},I h=0){
 A T=scale(u-scale(w,h),k);
 I er=110;
 if(T.hi()+er>=Q*19/10)return A{9*Q};
 A r=x+negc(T,er)+prodHi(T-A{Q},D)+A{er*3};
 assert(abs(r.b)+r.rad()<60*Q);
 return scale(r,divi(Q,k))+A{70};
}
struct Twist {I u,r3,r4;};
Twist tw[34];
void init(){
 int i=0;
 for(I t:{12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,38,40,42,44,48,52,56,64,80}){
  I u=t*Q/8, v=Q+u;
  I z=down(down(v,v),v);
  tw[i++]={u,3*(root(z+Q)-v),3*root(down(u,down(v,v)+Q))-3*u-2*Q};
 }
}
I minRatio(A a,A w){
 if(a.lo()<=0 || w.lo()<=0)return 0;
 if(a.lo()>=w.hi())return Q;
 I z=divi(a.lo(),w.hi());
 // improve the ratio by a fixed number of safe updates
 for(int t=0;t<4 && z<Q;t++){
  I h=(a-scale(w,z)).lo()-8;
  if(h<=0)break;
  if(h>=w.hi())return Q;
  z+=divi(h,w.hi());
 }
 return min(Q,z);
}
int test(Box box){
 A v[6];
 for(int i=0;i<6;i++)v[i].b=box.a[i],v[i].g[i]=box.w[i];
 A x=v[0],D[4]={times(v[1],-1),v[2],v[3],v[1]-v[2]-v[3]};
 for(int i=0;i<3;i++)if((D[i+1]-D[i]).hi()<0)return 1;
 A w[6],f[3]={v[4],v[5],times(v[4]+v[5],-1)};
 A x3=scale(x,Q/3);
 I Wlo[6],Whi[6];
 A sumsq{};
 for(int e=0;e<6;e++){
  w[e]=x3+scale(D[p[e]]+D[q[e]],Q/2)+f[min(e,5-e)];
  Wlo[e]=max(I(0),w[e].lo()-16);Whi[e]=min(Q,w[e].hi()+16);
  if(Wlo[e]>Whi[e])return 1;
  sumsq=sumsq+square(w[e])-A{200};
 }
 A base=times(x,4)+sumsq-A{goal};
 A u[4];Row row[4];I B[4][4],d[4][4]{};
 for(int i=0;i<4;i++){
  u[i]=x+D[i];
  for(int j=0;j<4;j++)B[i][j]=Q;
  row[i]={A{9*Q},Q};
 }
 I G=goal-2*x.lo(); if(G<=0)return 1;
 A tri=times(x,2)-A{goal};
 for(int i=1;i<4;i++){
  int e=edges[0][i];
  tri=tri+w[5-e]+square(w[5-e])-A{220}-rhs(x,D[i],u[i],Q,w[e],Q);
 }
 if(tri.lo()>=0)return 8;

 Row pairrow[4]; double targets[4]{};
 for(int i=0;i<4;i++)pairrow[i]={A{9*Q},Q};
 I cut=0;
 I small=*min_element(Wlo,Wlo+6);
 I largest=*max_element(Whi,Whi+6);
 auto price=[&](I r, int k){
   if(k*largest<=r)return r;
   return divi(r,Q-divi(r,k*largest));
 };
 if(small>=Q/10)for(auto [t,r3,r4]:tw)if(down(price(r4,4),divi(small,t))>=G)cut=t;
 I cut2=0;
 if(small>=Q/10)for(auto [t,r3,r4]:tw)if(2*down(min(price(r3,3),price(r4,4)),divi(small,t))>=G)cut2=t;
 A smallCap[6],full[6],rev[6];
 // Rule out two short displacements on one edge before using a cut.
 if(cut)for(int e=0;e<6;e++){
  A upper=prodHi(w[e],w[e])+A{180};
  smallCap[e]=scale(upper,Q+divi(Q,cut)+1)+A{12};
  full[e]=w[e]+upper+A{16};
  rev[e]=w[e]-scale(upper,divi(Q,cut)+1)-A{32};
  if((rev[e]-smallCap[e]).lo()<G){cut=0;break;}
 }
 for(int it=0;it<9;it++){
  A slack=base;
  for(int i=0;i<4;i++){
   I b=0;for(int j=0;j<4;j++)if(i!=j)b=max(b,B[i][j]);
   I limit=divi(Q,max(b,Q/2));
   // approximate minimizing k, then validate the inequality
   double s=double(u[i].b)/Q;
   double T;
   // stationary equation r' T = r
   T=1.2-1.1*double(D[i].b)/Q+0.55*(double(x.b)/Q-1.2);
   T=clamp(T,0.5,1.65);
   for(int j=0;j<3;j++){
     double y=cbrt(2.-T);
     double val=(2./(y*y)+2*y)-(double(x.b-D[i].b)/Q+3);
     T=clamp(T-val*(1.5*pow(y,5))/T,0.42,1.68);
   }
   targets[i]=T;
   I k=clamp(I(T/max(.3,s)*Q),Q/4,limit);
   for(I t:{k,limit,Q}){
     
     A r=rhs(x,D[i],u[i],t);
     if(r.b<row[i].R.b)row[i]={r,t};
   }
   A caps{};
   for(int j=0;j<4;j++)if(i!=j)caps=caps+scale(w[edges[i][j]],B[i][j])+A{32};
   if(caps.b<row[i].R.b)row[i].R=caps;
   slack=slack-row[i].R;
  }
  if(slack.lo()>=0)return it?3:2;
  if(slack.lo()<-Q/4 || (it>=2 && box.w[4]>Q/32))return 0;
  bool change=false;
  // All 14 proper directed cuts must be excluded.
  if(cut && (it==0 || it==2 || it==6 || it==8)){
   bool win=true;
   for(int mask=1;mask<15;mask++){
    A forwards{},backwards{-G},need=slack,reverse{},inner{};
    bool impossible=false;
    for(int i=0;i<4;i++)if(mask>>i&1){
     need=need+row[i].R;
     for(int j=0;j<4;j++)if(i!=j && !(mask>>j&1)){
      int e=edges[i][j];
      if(down(d[i][j],cut)>=Whi[e])impossible=true;
      forwards=forwards+smallCap[e];
      backwards=backwards+rev[e];
     }
    }else reverse=reverse+row[i].R;
    if(impossible)continue;
    for(int e=0;e<6;e++){
     if((mask>>p[e]&1)&&(mask>>q[e]&1))forwards=forwards+full[e];
     if(!(mask>>p[e]&1)&&!(mask>>q[e]&1))inner=inner+w[e]+square(w[e])-A{220};
    }
    if((need-forwards).lo()>=0 || (backwards+inner-reverse).lo()>0)continue;
    win=false;break;
   }
   if(win)return 9;
  }
  // If no pair of incoming arrows is short, two arc-disjoint cycles exist.
  if(cut2 && (it==0 || it==3 || it==6 || it==8)){
   bool win=true;
   for(int i=0;i<4 && win;i++)for(int j=0;j<4;j++)if(i!=j){
    int e=edges[i][j],a=-1,b=-1;bool impossible=false;I cap=Q/2;
    for(int z=0;z<4;z++)if(z!=i && z!=j){
     int f=edges[i][z];
     if(down(d[z][i],cut2)>=Whi[f])impossible=true;
     cap=max(cap,B[i][z]);
     if(a<0)a=f;else b=f;
    }
    if(impossible)continue;
    A lb=w[a]+w[b]-scale(prodHi(w[a],w[a])+prodHi(w[b],w[b])+A{360},divi(Q,cut2)+1)-A{G+64};
    A need=slack+row[i].R;
    I k=divi(Q,cap);
    for(I h:{Q/4,Q/2,3*Q/4,Q,3*Q/8,5*Q/8,7*Q/8}){
     if(W(k)*(Q-h)>W(Q)*divi(Q,B[i][j]))continue;
     A v=rhs(x,D[i],u[i],k,w[e],h);
     if((scale(need,Q-h)+scale(lb,h)-v).lo()>=20 || (lb-v).lo()>=0){impossible=true;break;}
    }
    if(!impossible){win=false;break;}
   }
   if(win)return 10;
  }
  if(D[0].lo()<-Q/5){
    A rem=times(x,2)-A{goal}, pu[4];
    for(int i=1;i<4;i++){
      int e=edges[0][i];
      pu[i]=u[i]-w[e];
      I b=Q/2;for(int j=1;j<4;j++)if(i!=j)b=max(b,B[i][j]);
      I lim=divi(Q,b);
      I k=clamp(I(targets[i]/max(.30,double(pu[i].b)/Q)*Q),Q/4,lim);
      for(I t:{k,lim,Q}){
       A v=rhs(x,D[i],u[i],t,w[e],Q);
       if(v.b<pairrow[i].R.b)pairrow[i]={v,t};
      }
      rem=rem+w[5-e]+square(w[5-e])-A{220}-pairrow[i].R;
    }
    if(rem.lo()>=0)return 8;
    if(rem.lo()>-Q/5)for(int i=1;i<4;i++){
     for(int j=1;j<4;j++)if(i!=j){
      int l=6-i-j; int e=edges[i][j];
      I r=d[i][j], lim=divi(Q,max(Q/2,B[i][l]));
      for(I t:{pairrow[i].k,lim}){
       for(I h:{Q/4,Q/2,3*Q/4,Q}){
        if(W(t)*(Q-h)>W(Q)*divi(Q,B[i][j]))continue;
        A other=rem+pairrow[i].R-rhs(x,D[i],pu[i],t,w[e],h);
        if(other.lo()<=0)continue;
        assert(other.hi()<50*Q);
        A z=scale(other,divi(Q,h))-A{100};
        A upper=prodHi(w[e],w[e])+A{180};
        r=max(r,minRatio(z-upper,w[e]+A{16}));
       }
       if(t==lim)break;
      }
      if(r>d[i][j]){
       if(r>=Q)return 4;
       d[i][j]=r; B[j][i]=Q-r;change=true;
      }
     }
    }
  }
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j){
   int e=edges[i][j];
   I b=0;for(int l=0;l<4;l++)if(l!=i && l!=j)b=max(b,B[i][l]);
   I lim=divi(Q,max(b,Q/2)), k=row[i].k;
   I r=d[i][j];
   for(I t:{k,lim}){
    for(I h:{Q/4,Q/2,3*Q/4,Q}){
     if(W(t)*(Q-h)>W(Q)*divi(Q,B[i][j]))continue;
     A other=slack+row[i].R-rhs(x,D[i],u[i],t,w[e],h);
     if(other.lo()<=0)continue;
     assert(other.hi()<50*Q);
     A z=scale(other,divi(Q,h))-A{100};
     // lower bound on J/w
     I jmin=minRatio(z,w[e]+A{16});
     // lower bound on J/w - w
     A upper=prodHi(w[e],w[e])+A{180};
     r=max(r,minRatio(z-upper,w[e]+A{16}));
     r=max(r,jmin-Whi[e]);
    }
    if(k==lim)break;
   }
   // inequality for the two other edges k, and the target k(1-h)
   // used as an upper bound on the whole row by inserting J<=w*B
   if(lim>k && it>0){
    I hi=divi(Q,max(B[i][j],Q/2));
    if(hi<lim){
     I h=Q-divi(hi,lim);
     A R=rhs(x,D[i],u[i],lim,w[e],h)+scale(w[e],down(h,B[i][j])+1)+A{36};
     if(R.b<row[i].R.b){
       slack=slack+row[i].R-R;
       row[i].R=R;change=true;
       if(slack.lo()>=0)return 3;
     }
    }
   }
   if(r>d[i][j]){
    d[i][j]=r;
    if(r>=Q)return 4;
    B[j][i]=Q-r;change=true;
   }
  }
  for(int e=0;e<6;e++)if(d[p[e]][q[e]]+d[q[e]][p[e]]>Q-Wlo[e])return 4;
  if(!change)break;
 }
 // use total G to pay for all tail errors
 for(auto [t,r3,r4]:tw){
  I cost[4][4]{},mult[4][4]{};
  I tot=0,M=0;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j){
   int e=edges[i][j];I l=d[i][j];
   cost[i][j]=max(I(0),Whi[e]-down(t,l));tot+=cost[i][j];
   I a=max(l,down(Wlo[e],divi(Q,t)));
   mult[i][j]=a<=Q/128?129*Q:divi(Q,a)+1;
   M=max(M,mult[i][j]);
  }
  if(tot==0 && small>=Q/10 && down(max(4*price(r3,3),3*price(r4,4)),divi(small,t))>=G)return 5;
  if(M<=128*Q && tot+down(M,G)+1<max(4*r3,3*r4))return 5;
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(b!=a)for(int c=0;c<4;c++)if(c!=a && c!=b){
   int f=6-a-b-c;
   I z=cost[a][b]+cost[b][c],m=max(mult[a][b],mult[b][c]);
   auto win=[&](I n,I s,I r){return n<=128*Q && s+down(n,G)+1<r;};
   if(a<b && a<c && win(max(m,mult[c][a]),z+cost[c][a],r3))return 6;
   if(!a && win(max({m,mult[c][f],mult[f][a]}),z+cost[c][f]+cost[f][a],r4))return 7;
  }
 }
 return 0;
}
constexpr int splitDepth=23;
thread_local long long counts[12];
thread_local int dep;
vector<Box> jobs;
void visit(Box b,int d,bool enqueue=false){
 if(enqueue && d==splitDepth){jobs.push_back(b);return;}
 int t=test(b);counts[t]++;dep=max(dep,d);
 if(t)return;
 if(d>=115){
  for(int j=0;j<6;j++)fprintf(stderr," %.7f",double(b.a[j])/Q);
  fprintf(stderr," nodes %lld depth %d\n",counts[0],d);
  if(d>=115)exit(2);
 }
 int i=0;
 for(int j=1;j<6;j++)if(b.w[j]*(j==0?4:j<4?2:1)>b.w[i]*(i==0?4:i<4?2:1))i=j;
 assert(b.w[i]%2==0);
 b.w[i]/=2;b.a[i]+=b.w[i];visit(b,d+1,enqueue);b.a[i]-=2*b.w[i];visit(b,d+1,enqueue);
}
int main(){
 init();
 Box b={{2112*Q/2048,12*Q/64,-Q/8,0,0,0},{Q*448/2048,12*Q/64,Q/4,3*Q/8,3*Q/4,3*Q/4}};
 visit(b,0,true);
 long long done=0,totals[12]{};
 for(size_t i=0;i<jobs.size();i++){
  size_t j=i+(i*7919+877)%(jobs.size()-i);
  swap(jobs[i],jobs[j]);
 }
 copy(counts,counts+12,totals);
 int depth=dep;
 fprintf(stderr,"queue %zu\n",jobs.size());
#pragma omp parallel
 {
  fill(counts,counts+12,0);dep=0;
#pragma omp for schedule(dynamic,1)
  for(size_t t=0;t<jobs.size();t++){
   visit(jobs[t],splitDepth);
   long long j;
#pragma omp atomic capture
   j=++done;
   if(j%500==0)fprintf(stderr,"%lld / %zu\n",j,jobs.size());
  }
#pragma omp critical
  {
   depth=max(depth,dep);
   for(int i=0;i<11;i++)totals[i]+=counts[i];
  }
 }
 assert(done==(long long)jobs.size());
 for(int i=0;i<11;i++)printf("%d %lld\n",i,totals[i]);
 printf("depth %d\nsubtrees %lld\n",depth,done);
 long long total=0;
 for(int j=1;j<=10;j++)total+=totals[j];
 assert(total==totals[0]+1);
 printf("Leaves %lld, target %lld / 2^%d\nPASS\n",total,goal,K);
}
