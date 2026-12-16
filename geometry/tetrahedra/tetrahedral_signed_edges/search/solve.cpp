// Numerical search for affine witnesses. The exact checkers do not use this file.
// V contains the 16 variables in the paper and one extra epigraph coordinate.
#include <bits/stdc++.h>
using namespace std;
const int D=16, N=D+1, M=120, K=18;
const long long unit=100000000000LL;
using V=array<double,N>;
using Vec=array<double,M>;
using H=array<V,N>;
using Box=array<long long,K>;
using Forms=vector<pair<double,V>>;
struct Row{Forms f; double c; V a; double scale;};
Row r[M];int m0,m; V dirs[K];double coef[K];int ns;
V readv(){V v{};for(int i=0;i<D;i++)cin>>v[i];return v;}
void read(){
 cin>>m0; if(!cin||m0<23||m0+2*K>M)throw runtime_error("model size");
 for(int j=0;j<m0;j++){
  int n;cin>>n>>r[j].c;r[j].a=readv();cin>>r[j].scale;
  for(int i=0;i<n;i++){double d;cin>>d;r[j].f.emplace_back(d,readv());}
 }
 for(int j=0;j<K;j++){cin>>coef[j];dirs[j]=readv();}
}
inline double dot(const V&a,const V&b){double z=0;for(int j=0;j<N;j++)z+=a[j]*b[j];return z;}
inline void add(V&a,const V&b,double d){for(int i=0;i<N;i++)a[i]+=d*b[i];}
inline void mul(V&a,double d){for(double&v:a)v*=d;}
inline void rank1(H&A,const V&v,double d){
 for(int i=0;i<N;i++){double f=v[i]*d;for(int j=0;j<=i;j++)A[i][j]+=f*v[j];}
}
bool cholesky(H&A){
 for(int i=0;i<N;i++){
  for(int j=0;j<i;j++){
   double f=A[i][j];for(int k=0;k<j;k++)f-=A[i][k]*A[j][k];
   A[i][j]=f*A[j][j];
  }
  double d=A[i][i];for(int k=0;k<i;k++)d-=A[i][k]*A[i][k];
  if(d<=0||!isfinite(d)){return false;}
  A[i][i]=1/sqrt(d);
 }
 return true;
}
V back(H&A,V v){
 for(int i=0;i<N;i++){
  double f=v[i];for(int j=0;j<i;j++)f-=A[i][j]*v[j]; v[i]=f*A[i][i];
 }
 for(int i=N-1;i>=0;i--){
  double f=v[i];for(int j=i+1;j<N;j++)f-=A[j][i]*v[j];v[i]=f*A[i][i];
 }
 return v;
}
Vec val,mu,s,scale; V J[M],x;V lin[M]; double off[M];
long long nsol=0,niter=0;
int which(int j){return j<6?0:11+(j-6)/3;}
double slope[K],inter[K];
V target;
// A nonnegative obj requests one of 14 initial signed coordinate bounds.
// Otherwise install the chords and the 36 current box constraints.
void setup(const Box&lo,const Box&hi,int obj){
 m=m0+(obj>=0?0:2*K);
 for(int j=0;j<m0;j++){
  lin[j]=r[j].a;off[j]=r[j].c;scale[j]=r[j].scale;
 }
 if(obj>=0){
  for(int j=11;j<15;j++){lin[j]={};off[j]=-3;}
  // The last one or two rows describe a specific ordered pair.
  // Omit them when finding permutation-invariant bounds on log gaps.
  if(obj>=12){
   for(int j=m-1;j>=0&&r[j].c!=-.49;j--){lin[j]={};off[j]=-1;}
  }
  target=dirs[obj/2];mul(target,obj%2?-1:1);
  lin[0]=target;off[0]=0;scale[0]=1.;
 }else{
  for(int i=0;i<K;i++){
   double l=(double)lo[i]/unit,h=(double)hi[i]/unit;
   slope[i]=(exp(h)-exp(l))/(h-l);
   inter[i]=exp(l)-slope[i]*l;
   int w=which(i);
   add(lin[w],dirs[i],-coef[i]*slope[i]);
   off[w]-=coef[i]*inter[i];
   int j=m0+i;
   lin[j]=dirs[i];off[j]=-h;scale[j]=1;
   lin[j+K]=dirs[i];mul(lin[j+K],-1);off[j+K]=l;scale[j+K]=1;
  }
 }
}
double margin; Vec bestmu; V bestx; int its;
// Infeasible-start primal-dual iterations. The usual objective is row zero.
// A fallback minimizes the maximum of all rows in an epigraph formulation.
// Neither convergence nor optimality is needed once a cut has a positive margin.
bool optimize(int obj, V seed={},bool second=false){
 x=seed; x[D]=0; nsol++;margin=-1e20;
 const bool outer=obj>=0||!second;
 for(int j=0;j<m;j++)mu[j]=1./m;
 for(int it=0;it<120;it++){
  niter++;its=it;
  // Form the Lagrangian Hessian and then add the normal-equation terms.
  H A{};
  V rd{};rd[D]=1;
  double vmax=-1e20;
  for(int j=0;j<m;j++){
   V g=lin[j];double z=off[j]+dot(g,x);
   if(!(obj>=0&&j==0)){
    for(auto&[d,v]:r[j].f){
     double w=d*exp(dot(v,x));z+=w;add(g,v,w);rank1(A,v,w*mu[j]*scale[j]);
    }
   }
   mul(g,scale[j]);z*=scale[j];vmax=max(vmax,z);
   if(!outer){g[D]=-1;z-=x[D];}
   if(outer&&j==0){g[D]=0;rd={};mu[j]=1;}
   J[j]=g;add(rd,g,mu[j]);val[j]=z;
  }
  if(outer)rd[D]=0;
  if(it==0){
   if(!outer)x[D]=vmax+.15;
   for(int j=0;j<m;j++){val[j]-=x[D];s[j]=max(.1,-val[j]);}
  }
  double crit=0;
  if(it>0){
   double sum=0;
   for(int j=0;j<m;j++){
    sum+=mu[j]*(val[j]+(outer?0:x[D]));
   }
   for(int i=0;i<D;i++)sum-=rd[i]*x[i]+(obj>=0?24:4)*abs(rd[i]);
   crit=sum;
   if(crit>margin){margin=crit;bestmu=mu;bestx=x;}
   if(!outer&&crit>0.000004) return true;
  }
  double gap=0;int start=outer?1:0;
  for(int j=start;j<m;j++){
   rank1(A,J[j],mu[j]/s[j]);gap+=mu[j]*s[j];
  }
  if(outer)A[D][D]=1;
  if(obj>=0&&it>2&&val[0]-margin<1e-5&&vmax<100&&gap<1e-5) return true;
  if(obj<0&&it>2&&margin>0.000015){double peak=0;for(int j=0;j<m;j++)peak=max(peak,bestmu[j]*scale[j]); if(margin>0.000002*peak)return true;}
  if(outer&&obj<0&&it>4&&((gap<.0001&&val[0]<-.0001)||(gap<1.e-8&&val[0]<.000005)))break;
  if(gap<1.e-13||(!outer&&it>4&&vmax<-1.e-5))break;
   if(obj<0&&outer&&it>16){double peak=0;for(int j=0;j<m;j++)peak=max(peak,mu[j]*scale[j]);if(peak>10000){its=150;return false;}}
  if(!outer&&it>3&&(vmax<-.000005||(gap<1.e-9&&vmax<.0000005)))break;
  double reg=second?1e-7:1e-10;
  for(int i=0;i<N;i++)A[i][i]+=reg;
  if(!cholesky(A)){break;}
  Vec ds{},dm{};V dx; double alphaP=1,alphaD=1,sigma=0;
  // Predictor followed by a centering and second-order correction.
  for(int rep=0;rep<2;rep++){
   V b=rd;mul(b,-1);
   for(int j=start;j<m;j++){
    dm[j]=(mu[j]*val[j]+sigma-(rep?dm[j]*ds[j]:0))/s[j];add(b,J[j],-dm[j]);
   }
   dx=back(A,b);alphaP=alphaD=1;
   for(int j=start;j<m;j++){
    double t=dot(J[j],dx);ds[j]=-(val[j]+s[j])-t;
    dm[j]+=mu[j]/s[j]*t;
    if(ds[j]<0)alphaP=min(alphaP,-s[j]/ds[j]);
    if(dm[j]<0)alphaD=min(alphaD,-mu[j]/dm[j]);
   }
   if(!rep){
    double step=0;
    for(int j=start;j<m;j++)step+=(s[j]+alphaP*ds[j])*(mu[j]+alphaD*dm[j]);
    sigma=clamp(pow(step/gap,3),.001,.5)*gap/(m-start);
   }
  }
  double alpha=(second?.85:.985)*min(alphaP,alphaD);
  if(alpha<1.e-12||!isfinite(alpha)){break;}
  double norm=0;for(int i=0;i<D;i++) norm=max(norm,abs(dx[i]));
  alpha=min(alpha,(second?.28:.8)/max(.01,norm));
  for(int j=start;j<m;j++){mu[j]+=alpha*dm[j];s[j]+=alpha*ds[j];}
  add(x,dx,alpha);
 }
 if(obj>=0)return margin>-15;
 double peak=0;for(int j=0;j<m;j++)peak=max(peak,bestmu[j]*scale[j]);if(peak>1.e3&&!second)its=151;
 return margin>max(1.e-6,2.e-6*peak);
}
long long ru(double z){return llround(z*unit);}
void emit(){
 for(int i=0;i<D;i++)cout<<ru(bestx[i])<<" ";
 double mx=1; if(m>m0)for(int j=0;j<m;j++)mx=max(mx,bestmu[j]*scale[j]/2);for(int j=0;j<m;j++)cout<<ru(bestmu[j]*scale[j]/mx)<<(j==m-1?'\n':' ');
}
int maxdep,leaves;
long long nsplit[K]{};
void visit(Box lo,Box hi,V seed,int dep){
 setup(lo,hi,-1);
 bool ok=optimize(-1,seed);
 if(!ok&&its>=45)ok=optimize(-1,{},true);
 if(ok){
  emit();leaves++;maxdep=max(maxdep,dep);
  if(leaves%10000==0)cerr<<leaves<<" "<<niter*1./nsol<<" depth "<<maxdep<<" at "<<dep<<endl;
  return;
 }
 // Split by weighted chord error, also accounting for slack in row sums.
 double maxloss=-1;int arg=-1; long long mid=0;
 for(int i=0;i<K;i++){
  double v=dot(x,dirs[i]),l=lo[i]*1./unit,h=hi[i]*1./unit;
  v=clamp(v,l+.02*(h-l),h-.02*(h-l));
  int j=which(i);
  double deficit=0;
  if(i>=6){
   deficit=3+x[12];
   for(int k=(j-11)*3;k<(j-10)*3;k++)deficit-=exp(x[k]);
  }
  double wt=max(1.e-7,mu[j]*scale[j]);
  if(i>=6&&deficit>1.e-5)wt=max(wt, (.015*min(1.,deficit/.08))*max(.001,mu[0]*scale[0]));
  double loss=coef[i]*(slope[i]*v+inter[i]-exp(v))*wt;
  if(loss>maxloss){
   maxloss=loss;arg=i;mid=ru(clamp(v,l+.24*(h-l),h-.24*(h-l)));
  }
 }
 if(leaves>800000||dep>90||arg<0||mid<=lo[arg]||mid>=hi[arg]||maxloss<1e-11){
  cerr<<"failed "<<dep<<" margin "<<margin<<" loss "<<maxloss<<" its "<<its<<" leaves "<<leaves<<endl;
  for(auto z:x)cerr<<z<<" ";cerr<<endl;
  exit(1);
 }
 nsplit[arg]++;cout<<arg<<" "<<mid<<"\n";
 Box L=lo,H2=hi;H2[arg]=L[arg]=mid;
 V now=x;visit(lo,H2,now,dep+1);visit(L,hi,now,dep+1);
}
#ifndef ROUNDING_ONLY
int main(){
 ios::sync_with_stdio(false);cin.tie(0);
 read();
 Box lo{},hi{};
 for(int obj=0;obj<14;obj++){
  setup(lo,hi,obj); if(!optimize(obj)){cerr<<"root fail "<<obj<<" "<<margin<<endl;return 1;}
  long long b=ru(margin-.00001);
  if(obj%2==0)lo[obj/2]=b;else hi[obj/2]=-b;
  cerr<<obj<<" "<<margin<<" "<<its<<endl;
  cout<<b<<" ";emit();
 }
 for(int i=7;i<K;i++){lo[i]=lo[6];hi[i]=hi[6];}
 visit(lo,hi,{},0);
 cerr<<"done "<<leaves<<" maxdepth "<<maxdep<<" iters "<<niter*1./nsol<<" sec "<<clock()*1./CLOCKS_PER_SEC<<endl;
 for(auto k:nsplit)cerr<<k<<" ";cerr<<endl;
}

#endif
