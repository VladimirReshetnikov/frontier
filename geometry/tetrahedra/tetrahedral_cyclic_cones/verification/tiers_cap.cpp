// Signed common sections on a neighborhood of the identity.
// g++ -O3 -std=c++17 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all tiers.cpp -o tiers
// Invocation: ./tiers <radius in units of 2^-20> <target in hundredths>
// Example: ./tiers 16384 530
// Requires the prior support bound F >= (9/2) det(M)^(1/3).
// All proof comparisons use integers. The rate search is heuristic.
#include<cassert>
#include<cstdio>
#include<cstdlib>
#include<cmath>
#include<array>
#include<algorithm>
#include<cstdint>
#include<iostream>
#include<vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using I=int64_t; using W=__int128_t;
constexpr I Q=1<<20, QQ=Q*Q;
using V=array<I,4>;
using U=array<I,5>;
I R;
I B;
I CAP_NUM=1, CAP_DEN=1;
long long nodes,tries,totalShapes;
int maxdep;
constexpr I R0=9*Q/2;
constexpr int edges[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
I cubert(W x){
 assert(x>0);
 I r=cbrtl((long double)x);
 assert(0<=r&&r<10*Q);
 while(W(r)*r*r>x)--r;
 while(W(r+1)*(r+1)*(r+1)<=x)++r;
 return r;
}
I sqrtn(W x){
 assert(x>=0);
 I r=sqrtl((long double)x);
 assert(0<=r&&r<50*QQ);
 while(W(r)*r>x)--r;
 while(W(r+1)*(r+1)<=x)++r;
 return r;
}
I ceil_div(W x,W y){assert(y>0);return x>0?(x+y-1)/y:x/y;}
struct A{
 I c=0;U g={};
 I w() const {I r=0;for(I a:g)r+=abs(a);return r;}
 I lo()const{return c-w();}
 I hi()const{return c+w();}
 A& operator+=(const A& a){c+=a.c;for(int k=0;k<5;k++)g[k]+=a.g[k];return *this;}
};
struct Box{U c,w;};
struct Section{V lo,hi;};
// Upper cost at one (p,q) vertex, scaled by Q^2.
I endpoints(I p,I q,I s,I t,I l,I m){
 assert(p>0&&q>0&&l>=0&&m>=0&&l<=q&&m<=p);
 I z=p*q+ceil_div(W(l)*p*s,q)+ceil_div(W(m)*q*t,p);
 if(l*p+m*q<=p*q)return z;
 I h=l*p+m*q+(p-m)*s+(q-l)*t;
 I r=max(z,h);
 for(int b=0;b<2;b++){
  if(s>=0&&t<p&&m*s>(q-l)*(p-t)&&W(m)*(p-t)*q*q>W(q-l)*p*p*s)
    r=max(r,p*q+m*q+p*s-2*sqrtn(W(q-l)*s*m*(p-t)));
  swap(p,q);swap(l,m);swap(s,t);
 }
 return r;
}
// Affine upper bound on the five shape coordinates via bilinear
// interpolation plus corrections for negative section positions.
A secant(A p,A q,I s,I t,I l,I m){
 I wp=p.w(),wq=q.w();
 I a=endpoints(p.lo(),q.lo(),s,t,l,m);
 I b=endpoints(p.hi(),q.lo(),s,t,l,m);
 I c=endpoints(p.lo(),q.hi(),s,t,l,m);
 I d=endpoints(p.hi(),q.hi(),s,t,l,m);
 I x=b+d-a-c,y=c+d-a-b;
 A out;
 out.c=ceil_div(a+b+c+d+abs(a+d-b-c),4)+10;
 for(int k=0;k<5;k++)
  out.g[k]=(wp?W(x)*p.g[k]/(4*wp):0)+(wq?W(y)*q.g[k]/(4*wq):0);
 if(s<0)out.c+=ceil_div(W(-s)*l*p.hi()*wq*wq,W(q.lo())*q.lo()*q.hi());
 if(t<0)out.c+=ceil_div(W(-t)*m*q.hi()*wp*wp,W(p.lo())*p.lo()*p.hi());
 return out;
}
struct Rate{V l{}; I b=0; V bi{};};
struct Hybrid{
 A p[4][4];
 I amin,amax;
 V lm,hm;
 Box bx;
 // Build affine p_ij and outward bounds on alpha over this shape box.
 bool init(Box box){
  bx=box;
  for(int i=0;i<5;i++)if(box.w[i]<0||abs(box.c[i])+box.w[i]>2*Q)return false;
  int e[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
  for(int i=0;i<4;i++){
   hm[i]=0;
   for(int j=0;j<4;j++)if(i!=j){
    I co[5]={0,0,0,0,0},cn=0;
    for(int u=0;u<3;u++)if(e[i][u]!=e[j][u]){
     if(u==2)cn+=3;
     co[0]+=u==2?-2:1;co[1]+=(u==0?-1:(u==1?1:0));
     for(int v=0;v<3;v++)if(v!=u)co[5-u-v]+=e[j][u]*e[j][v];
    }
    A& f=p[i][j];f.c=cn*Q;
    for(int k=0;k<5;k++){f.c+=box.c[k]*co[k];if((box.w[k]*co[k])%2)return false;f.g[k]=box.w[k]*co[k]/2;}
    if(f.c%2)return false;
    f.c/=2;
    if(f.lo()<Q/3||f.hi()>2*Q)return false;
   }
  }
  for(int i=0;i<4;i++){
   lm[i]=3*Q;
   for(int j=0;j<4;j++)if(j!=i)lm[i]=min(lm[i],p[j][i].lo()),hm[i]=max(hm[i],p[j][i].lo());
  }
  U d=box.c;d[0]-=Q;
  I normHi=0,normLo=0;
  for(int k=0;k<5;k++){
   I a=abs(d[k])+box.w[k],b=max(I(0),abs(d[k])-box.w[k]);
   normHi+=a*a*(k?1:3);normLo+=b*b*(k?1:3);
  }
  I norm=sqrtn(2*normHi)+1;
  if(norm>Q*4/5)return false;
  I detlo=QQ*Q-(Q+(2*norm+2)/3)*normHi;
  I dethi=QQ*Q-(Q-(2*norm+2)/3)*normLo;
  if(detlo<=0)return false;
  amin=cubert(detlo)*R0/R;
  amax=min(Q, I((W(cubert(dethi)+1)*CAP_NUM + CAP_DEN - 1)/CAP_DEN));
  if(amin>amax)return false;
  return true;
 }
 // Certifying step. One set of fixed rates must pass all 16 corners
 // and both scale endpoints throughout the same shape box.
 bool check(const Section& h,const Rate& w){
  ++tries;
  A e[6][4];
  I A0=0,B0=9*QQ-3*Q*w.b;
  I elt[4][2];
  for(int i=0;i<4;i++){
   I l=w.l[i],b=w.bi[i];
   assert(0<l&&l<=lm[i]&&0<b&&b<=w.b&&w.b<=5*Q);
   A0+=3*cubert(W(l)*l*b);
   B0+=(w.b-b)*hm[i];
   elt[i][0]=(l+b)*h.lo[i];elt[i][1]=(l+b)*h.hi[i];
  }
  A0-=3*w.b;
  I total=B0+min(amin*A0-ceil_div(W(R)*amin*amin,Q),amax*A0-ceil_div(W(R)*amax*amax,Q));
  for(int r=0;r<6;r++){
   auto [i,j]=edges[r];
   for(int b=0;b<4;b++)e[r][b]=secant(p[i][j],p[j][i],b&1?h.hi[i]:h.lo[i],b&2?h.hi[j]:h.lo[j],w.l[i],w.l[j]);
  }
  for(int mask=0;mask<16;mask++){
   A E;
   for(int i=0;i<4;i++)E.c-=elt[i][mask>>i&1];
   for(int r=0;r<6;r++){
    auto [i,j]=edges[r];
    E+=e[r][(mask>>i&1)+2*(mask>>j&1)];
   }
   if(E.hi()>total)return false;
  }
  return true;
 }
 // Candidate generation only. Neither search routine certifies a box.
 Rate rates(const Section& h,I l,I m=0,int k=-1){
  Rate w;
  double L=0,D=3+3*double(amax)/Q;
  for(int i=0;i<4;i++){
   w.l[i]=min(lm[i],Q*(i==k?m:l)/1000);
   D-=double(h.lo[i]+h.hi[i])/(2*Q);
   L+=pow(double(w.l[i])/Q,2./3);
  }
  double b=pow(L/max(D,.2),1.5)*amax;
  w.b=clamp((I)b,Q/20,5*Q);
  for(int i=0;i<4;i++)w.bi[i]=w.b;
  return w;
 }

 Rate optimize(Section h){
  double L[4],pr[4][4],s[4],u[4],alpha=double(amax)/Q;
  for(int i=0;i<4;i++){
   s[i]=double(h.hi[i]+h.lo[i])/(2*Q);
   u[i]=double(lm[i])/Q;
   L[i]=min(.60,u[i]);
   for(int j=0;j<4;j++)pr[i][j]=double(p[i][j].c)/Q;
  }
  auto score=[&](Rate *out=nullptr){
   double D=3+3*alpha,sum=0,ans=0;
   for(int i=0;i<4;i++){
    D-=s[i]; sum+=cbrt(L[i]*L[i]); ans+=L[i]*s[i];
   }
   double b=clamp(alpha*pow(sum/max(.1,D),1.5),.015,5.);
   if(out)out->b=llround(b*Q);
   ans-=b*D;
   for(int i=0;i<4;i++){
    double bi=b,a=double(hm[i])/Q;
    if(a-s[i]>.05)bi=min(b,L[i]*pow(alpha/(a-s[i]),1.5));
    ans+=3*alpha*cbrt(L[i]*L[i]*bi)+(b-bi)*(a-s[i]);
    if(out)out->l[i]=llround(L[i]*Q),out->bi[i]=llround(bi*Q);
   }
   for(auto [i,j]:edges){
    double P=pr[i][j],Qj=pr[j][i],a=s[i],d=s[j],l=L[i],m=L[j];
    double E=P*Qj+l*P*a/Qj+m*Qj*d/P;
    if(l*P+m*Qj>P*Qj){
     E=max(E,l*P+m*Qj+(P-m)*a+(Qj-l)*d);
     for(int z=0;z<2;z++){
      if(a>=0&&d<P&&m*a>(Qj-l)*(P-d)&&m*(P-d)*Qj*Qj>(Qj-l)*P*P*a)
       E=max(E,P*Qj+m*Qj+P*a-2*sqrt((Qj-l)*a*m*(P-d)));
      swap(a,d);swap(l,m);swap(P,Qj);
     }
    }
    ans-=E;
   }
   return ans;
  };
  double best=score();
  for(double step:{.3,.15,.075,.05,.025,.0125}){
   for(int k=0;k<6;k++){
    int win=-1;double val=0;
    for(int i=0;i<4;i++){
     double old=L[i];
     for(int sign:{-1,1}){
      L[i]=clamp(old+sign*step,.005,u[i]); double z=score();
      if(z>best+1e-8)best=z,win=i,val=L[i];
     }
     L[i]=old;
    }
    if(win<0)break;
    L[win]=val;
   }
  }
  Rate out;score(&out);return out;
 }
 // Recursion covers both halves of each bisection. By permutation
 // symmetry of the entire domain the d_i may be ordered once.
 bool go(Section h,int dep=0){
  nodes++;maxdep=max(maxdep,dep);
  for(int i=1;i<4;i++)h.lo[i]=max(h.lo[i],h.lo[i-1]);
  for(int i=2;i>=0;i--)h.hi[i]=min(h.hi[i],h.hi[i+1]);
  for(int i=0;i<4;i++)if(h.lo[i]>h.hi[i])return true;


  int k=0,j=0;
  for(int i=1;i<4;i++){
   if(h.hi[i]+h.lo[i]>h.hi[k]+h.lo[k])k=i;
   if(h.hi[i]-h.lo[i]>h.hi[j]-h.lo[j])j=i;
  }
  
  int u=0;
  for(int i=1;i<4;i++)if(h.hi[i]+h.lo[i]<h.hi[u]+h.lo[u])u=i;
  if(h.lo[u]<Q/10){
   if(check(h,rates(h,180,820,u)))return true;
  }

  for(I l:{500,650,1000})if(check(h,rates(h,l)))return true;
  if(h.hi[k]+h.lo[k]>=Q){
   for(auto [l,m]:vector<pair<I,I>>{{550,350},{750,400},{900,350}})if(check(h,rates(h,l,m,k)))return true;
  }
  I width=h.hi[j]-h.lo[j];
  if(width<=Q/2 && check(h,optimize(h)))return true;
  int axis=max_element(bx.w.begin(),bx.w.end())-bx.w.begin();
  if(bx.w[axis]>=Q/1024 && width<4*bx.w[axis]){
    totalShapes++;
    for(int sign:{-1,1}){
      Box y=bx;
      assert(y.w[axis]%2==0);
      y.w[axis]/=2;y.c[axis]+=sign*y.w[axis];
      if(abs(y.c[0]-Q)-y.w[0]+abs(y.c[1])-y.w[1]>2*B)continue;
      Hybrid next;
      if(!next.init(y))return false;
      Section hh=h;
      for(int i=0;i<4;i++)hh.lo[i]=max(hh.lo[i],next.hm[i]-3*Q);
      if(!next.go(hh,dep+1))return false;
    }
    return true;
  }

  if(h.hi[j]-h.lo[j]<Q/256){
   cerr<<"shape";for(I x:bx.c)cerr<<" "<<double(x)/Q;cerr<<" unresolved";for(int i=0;i<4;i++)cerr<<" "<<double(h.lo[i])/Q;cerr<<"\n";return false;}
  Section a=h,b=h;
  a.hi[j]=b.lo[j]=(h.hi[j]+h.lo[j])/2;
  return go(a,dep+1)&&go(b,dep+1);
 }
 bool run(){
  Section h{};for(int i=0;i<4;i++){h.lo[i]=hm[i]-3*Q;h.hi[i]=3*Q;}
  return go(h);
 }
};

int main(int argc,char**argv){
 assert(argc==3 || argc==5);
 if(argc==5){CAP_NUM=atoll(argv[3]);CAP_DEN=atoll(argv[4]);assert(0<CAP_NUM&&CAP_NUM<=CAP_DEN&&CAP_DEN<=10000);}
 B=atoll(argv[1]);
 I T=atoll(argv[2]);
 assert(0<=B && B<=Q/8 && 500<=T && T<=550);
 R=(T*Q+99)/100;
 Box b={{Q,0,0,0,0},{B,2*B,B,B,B}};
 Hybrid s;
 if(!s.init(b)){cerr<<"init fail\n";return 1;}
 bool a=s.run();
 cout<<(a?"PASS":"FAIL")<<" target "<<R<<"/"<<Q<<" b "<<B<<" cap "<<CAP_NUM<<"/"<<CAP_DEN<<" nodes "<<nodes<<" shapes "<<totalShapes<<" tests "<<tries<<" depth "<<maxdep<<"\n";
 return a?0:1;
}
