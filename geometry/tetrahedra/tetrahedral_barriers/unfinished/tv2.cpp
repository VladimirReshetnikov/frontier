// tv.cpp -- branch-and-bound verifier for the gap-matrix inequality system.
//
// Proves:  there is no pair (Pi, S) with
//   Pi a 4x4 matrix, zero diagonal, positive off-diagonal entries, every row sum 1,
//   3 <= S < R,
//   tree(Pi) <= 64 S^3                (tree inequality)
//   sum_j max_i Pi_ij <= 1 + 3/S      (column-maximum inequality)
// for which the linear system in the six nonnegative slacks s_e
//   H = S^2 f(Pi) + sum_e s_e,   H >= D_c + sum_e sigma_{c,e} s_e   (all members c)
// admits a solution with H < R.   (See the paper for the definitions of the members.)
//
// Every decision is made with rigorous one-sided bounds: either outward-rounded interval
// arithmetic (struct I) or double evaluation with an explicit forward error bound.
// Floating-point heuristics (Frank-Wolfe, the small LP) only propose certificates.
//
// Build:  g++ -O2 -ffp-contract=off -o tv tv.cpp
// Usage:  tv R_num R_den [parts part]      e.g.  tv 43 10 2 0
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <x86intrin.h>
using namespace std;
typedef array<array<double,4>,4> Mat;
static const int OTH[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
static const int EI[6]={0,0,0,1,1,2}, EJ[6]={1,2,3,2,3,3};
static int eidx(int i,int j){ if(i>j) swap(i,j); if(i==0) return j-1; if(i==1) return j+1; return 5; }
static double R=4.3;          // target (an upper bound of the exact rational target; see main)
static double SW=0.12; static double LPSIZE=0.16; static int SKIPN=0; static double HRATIO=0.3; static bool lastLPfail=false; static int splitRow=-1; static int HINT=0; static int XTRA=1; static int PTC=1; static unsigned long long nGroupLeaf=0; static int NGRP=1;        // weight of the S-width in the choice of the split
static int NW=1;              // number of weighted-star variants per vertex
static const double INF=1e300;

// ---------------- outward rounded intervals ----------------
// one-sided rounding: round-to-nearest errs by at most 2^-53 |x| for normal results; 1e-300 covers underflow
static inline double dn(double x){ return x-fabs(x)*1.2e-16-1e-300; }
static inline double up(double x){ return x+fabs(x)*1.2e-16+1e-300; }
struct I{ double lo,hi; };
static inline I mk(double x){ return I{x,x}; }
static inline I operator+(I a,I b){ return I{dn(a.lo+b.lo),up(a.hi+b.hi)}; }
static inline I operator-(I a,I b){ return I{dn(a.lo-b.hi),up(a.hi-b.lo)}; }
static inline I operator*(I a,I b){ double p1=a.lo*b.lo,p2=a.lo*b.hi,p3=a.hi*b.lo,p4=a.hi*b.hi; return I{dn(min(min(p1,p2),min(p3,p4))),up(max(max(p1,p2),max(p3,p4)))}; }
static inline I inv(I a){ if(!(a.lo>0)) return I{-INF,INF}; return I{dn(1/a.hi),up(1/a.lo)}; }
static inline I operator/(I a,I b){ return a*inv(b); }
static inline double mag(I a){ return max(fabs(a.lo),fabs(a.hi)); }
static inline bool finite_iv(I a){ return a.lo>-1e200 && a.hi<1e200; }
// rigorous lower bound of the cube root of x >= 0
// rigorous lower bound of the cube root of x >= 0 (the library value is only used as a guess:
// c*c*c is computed with relative error below 4e-16, so c^3 <= (c*c*c)(1+1e-15) <= x)
static inline double cbrt_lo(double x){ if(!(x>1e-290)) return 0; double c=cbrt(x)*(1-3e-15); while(c*c*c*(1+1e-15)>x) c*=(1-1e-15); return c; }

// ---------------- trees ----------------
static int TREE[64][3][2]; static int NT=0;
static void build_trees(){
  for(int root=0;root<4;root++){
    int oth[3]; int n=0; for(int j=0;j<4;j++) if(j!=root) oth[n++]=j;
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){
      int par[4]; par[root]=-1; int pp[3]={a,b,c}; bool ok=true;
      for(int t=0;t<3;t++){ if(pp[t]==oth[t]) ok=false; par[oth[t]]=pp[t]; }
      if(!ok) continue;
      for(int t=0;t<3&&ok;t++){ int v=oth[t]; int steps=0; while(v!=root&&steps<5){ v=par[v]; steps++; } if(v!=root) ok=false; }
      if(!ok) continue;
      for(int t=0;t<3;t++){ TREE[NT][t][0]=par[oth[t]]; TREE[NT][t][1]=oth[t]; }
      NT++;
    }
  }
}
// double evaluation; every term is positive, so the relative error of the value and of each
// gradient entry is below 1e-13 (at most 70 additions and 6 multiplications/divisions per path).
static double tree_val(const Mat&P, Mat*grad){
  double q[4][4]; for(int i=0;i<4;i++)for(int j=0;j<4;j++) q[i][j]=(i!=j)?1/P[i][j]:0;
  double v=0; if(grad) for(auto&r:*grad) r.fill(0);
  for(int t=0;t<64;t++){
    const int(*tr)[2]=TREE[t];
    double a=q[tr[0][0]][tr[0][1]], b=q[tr[1][0]][tr[1][1]], c=q[tr[2][0]][tr[2][1]];
    double term=a*b*c; v+=term;
    if(grad){ (*grad)[tr[0][0]][tr[0][1]]-=term*a; (*grad)[tr[1][0]][tr[1][1]]-=term*b; (*grad)[tr[2][0]][tr[2][1]]-=term*c; }
  }
  return v;
}
// ---------------- groupings ----------------
struct Theta{ double th[6][4]; };
static vector<array<int,6>> P65;
static void build_partitions(){
  array<int,6> lab{};
  for(int code=0;code<4096;code++){
    int c=code; int used=0; bool ok=true;
    for(int e=0;e<6;e++){ int g=c&3; c>>=2; if(g>used){ok=false;break;} if(g==used) used++; lab[e]=g; }
    if(ok&&used==4) P65.push_back(lab);
  }
}
// Signed determinant of the first three groups.  For Theta with entries in [0,1] and rows of Pi
// on the unit simplex every w[g][i] lies in [0,1]; the forward error of the double evaluation
// is below 1e-13 in absolute value (|a| <= 1, six products of three factors, about 40 operations).
static const double TERR=1e-12;
static inline double Tsigned(const Mat&P,const Theta&T){
  double w[3][4]; memset(w,0,sizeof w);
  for(int e=0;e<6;e++){ int s=EI[e], t=EJ[e]; for(int g=0;g<3;g++){ double c=T.th[e][g]; if(c!=0){ w[g][s]+=c*P[s][t]; w[g][t]+=c*P[t][s]; } } }
  double a[3][3]; for(int g=0;g<3;g++) for(int k=0;k<3;k++) a[g][k]=w[g][k+1]-w[g][0];
  return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
}
struct Tri{ double v[3][3]; };
struct Node{ double Sa,Sb; Tri t[4]; int depth; int skip; };
// T at the 81 vertex tuples (same quantity as Tsigned; |cv| <= 1, forward error below 1e-13)
static void T81(const Node&N,const Theta&T,double out[81]){
  double cv[4][3][3];
  for(int i=0;i<4;i++) for(int k=0;k<3;k++) for(int g=0;g<3;g++){ double x=0; for(int a=0;a<3;a++){ double c=T.th[eidx(i,OTH[i][a])][g]; if(c!=0) x+=c*N.t[i].v[k][a]; } cv[i][k][g]=x; }
  for(int v=0;v<81;v++){ int k0=v%3,k1=(v/3)%3,k2=(v/9)%3,k3=v/27; double a[3][3];
    for(int g=0;g<3;g++){ double w0=cv[0][k0][g]; a[g][0]=cv[1][k1][g]-w0; a[g][1]=cv[2][k2][g]-w0; a[g][2]=cv[3][k3][g]-w0; }
    out[v]=a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]); }
}
static Theta theta_group(int p){ Theta T; memset(&T,0,sizeof T); for(int e=0;e<6;e++) T.th[e][P65[p][e]]=1; return T; }
// weighted star at m: groups 0,1,2 = triangle arcs (kl),(jl),(jk) plus remainders; group 3 = sum rho_t W_mt
static Theta theta_star(int m,const double rho[3],const int pat[3]){
  Theta T; memset(&T,0,sizeof T); int j=OTH[m][0],k=OTH[m][1],l=OTH[m][2];
  T.th[eidx(k,l)][0]=1; T.th[eidx(j,l)][1]=1; T.th[eidx(j,k)][2]=1;
  for(int a=0;a<3;a++){ int t=OTH[m][a]; int e=eidx(m,t); T.th[e][3]+=rho[a]; T.th[e][pat[a]]+=1-rho[a]; }
  return T;
}
// f = 1 - sum of the six pair products; forward error below 1e-14
static const double FERR=1e-13;
static inline double fval(const Mat&P){ double s=0; for(int e=0;e<6;e++) s+=P[EI[e]][EJ[e]]*P[EJ[e]][EI[e]]; return 1-s; }

// ---------------- small LP:  max g.p  s.t.  A p <= 1 (m rows), p >= 0; returns duals of the rows ----------------
static const int LPM=30, LPN=300;
static double LT[LPM+1][LPN+LPM+1];
// columns are given as col[c][0..m-1]
static bool solve_lp(int m,int n,double col[][LPM],double*dual,double&obj){
  int W=n+m+1;
  for(int r=0;r<=m;r++) for(int c=0;c<W;c++) LT[r][c]=0;
  for(int r=0;r<m;r++){ for(int c=0;c<n;c++) LT[r][c]=col[c][r]; LT[r][n+r]=1; LT[r][n+m]=1; }
  for(int c=0;c<n;c++) LT[m][c]=-1;
  for(int it=0;it<500;it++){
    int pc=-1; double best=-1e-10; for(int c=0;c<n+m;c++) if(LT[m][c]<best){ best=LT[m][c]; pc=c; }
    if(pc<0) break;
    int pr=-1; double br=1e300; for(int r=0;r<m;r++) if(LT[r][pc]>1e-11){ double ratio=LT[r][n+m]/LT[r][pc]; if(ratio<br-1e-14){ br=ratio; pr=r; } }
    if(pr<0) return false;
    double pv=1/LT[pr][pc]; for(int c=0;c<W;c++) LT[pr][c]*=pv;
    for(int r=0;r<=m;r++) if(r!=pr){ double f=LT[r][pc]; if(f!=0){ for(int c=0;c<W;c++) LT[r][c]-=f*LT[pr][c]; } }
  }
  for(int r=0;r<m;r++) dual[r]=LT[m][n+r];
  obj=LT[m][n+m];
  return true;
}

// ---------------- nodes ----------------
static unsigned long long nNodes=0,nSym=0,nCol=0,nTree=0,nF=0,nCorner=0,nDual=0,nSplit=0,nLP=0,nLPfail=0,nVerFail=0; static int maxDepth=0;
static double massDone=0;
static int DBG=0; static FILE* LOGF=nullptr; static int LOGEVERY=100; static Mat XFW; static unsigned long long TS[8]; static unsigned long long tsc0;
#define TIC tsc0=__rdtsc();
#define TOC(k) { unsigned long long t1=__rdtsc(); TS[k]+=t1-tsc0; tsc0=t1; }
struct Member{ int kind; int m; double rho[3]; Theta th; double a[3]; };

static bool try_node(Node&N){
  TIC
  static Mat PV[81];
  for(int v=0;v<81;v++){ int c=v; for(int i=0;i<4;i++){ int k=c%3; c/=3; PV[v][i][i]=0; for(int a=0;a<3;a++) PV[v][i][OTH[i][a]]=N.t[i].v[k][a]; } }
  Mat lo,hi,cen; for(int i=0;i<4;i++){ lo[i][i]=hi[i][i]=cen[i][i]=0; for(int a=0;a<3;a++){ int j=OTH[i][a]; double l=1e300,h=-1e300,s=0; for(int k=0;k<3;k++){ double x=N.t[i].v[k][a]; l=min(l,x); h=max(h,x); s+=x; } lo[i][j]=l; hi[i][j]=h; double c=s/3; if(c<l) c=l; if(c>h) c=h; cen[i][j]=c; } }
  // --- symmetry: a canonical representative has Pi_01 >= every entry and Pi_02 >= Pi_03
  { double mx=0; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j) mx=max(mx,lo[i][j]);
    if(hi[0][1]<mx || hi[0][2]<lo[0][3]){ nSym++; return true; } }
  // --- an entry identically zero is impossible
  for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j && hi[i][j]<=0){ nTree++; return true; }
  // --- column maximum:  sum_j max_i Pi_ij <= 1 + 3/S
  { double cs=0; for(int j=0;j<4;j++){ double m2=0; for(int i=0;i<4;i++) if(i!=j) m2=max(m2,lo[i][j]); cs+=m2; }
    cs=cs*(1-1e-15)-1; if(cs>0){ double sh=up(3/cs)*(1+1e-15); if(sh<N.Sb) N.Sb=sh; }
    if(N.Sa>N.Sb){ nCol++; return true; } }
  // --- monomial lower bound of the tree sum
  { double tl=0; for(int t=0;t<64;t++){ double term=1; for(int k=0;k<3;k++) term/=hi[TREE[t][k][0]][TREE[t][k][1]]; tl+=term; }
    double sl=cbrt_lo(tl*(1-1e-13)/64); if(sl>N.Sa) N.Sa=sl; if(N.Sa>N.Sb){ nTree++; return true; } }
  // --- tangent minorant of the (convex) tree sum at a point x proposed by Frank-Wolfe
  bool cenpos=true; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j&&!(cen[i][j]>0)) cenpos=false;
  static double lin[81]; bool havelin=false;
  if(cenpos){
    Mat x=cen; Mat gx; double tx=tree_val(x,&gx);
    for(int it=0;it<5;it++){
      Mat d; double gap=0;
      for(int i=0;i<4;i++){ double bestv=1e300; int bk=0; for(int k=0;k<3;k++){ double s=0; for(int a=0;a<3;a++) s+=gx[i][OTH[i][a]]*N.t[i].v[k][a]; if(s<bestv){ bestv=s; bk=k; } }
        d[i][i]=0; for(int a=0;a<3;a++){ int j=OTH[i][a]; d[i][j]=N.t[i].v[bk][a]-x[i][j]; gap-=gx[i][j]*d[i][j]; } }
      if(gap<1e-7*tx) break;
      double lo2=0, hi2=0.98;
      for(int b=0;b<9;b++){ double mid=(lo2+hi2)/2; Mat y=x; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j) y[i][j]+=mid*d[i][j]; Mat gy; tree_val(y,&gy); double dd=0; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j) dd+=gy[i][j]*d[i][j]; if(dd<0) lo2=mid; else hi2=mid; }
      double st=lo2; if(st<=0) break;
      for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) x[i][j]+=st*d[i][j];
      tx=tree_val(x,&gx);
    }
    bool xpos=true; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j&&!(x[i][j]>1e-9)) xpos=false;
    if(xpos){
      XFW=x;
      Mat g0; double t0=tree_val(x,&g0);
      // affine minorant t0 + sum g0_ij (Pi_ij - x_ij); rigorous lower bounds at the 81 vertex tuples
      double rp[4][3], rpa[4][3];
      for(int i=0;i<4;i++)for(int k=0;k<3;k++){ double s=0,sa=0; for(int a=0;a<3;a++){ int j=OTH[i][a]; double p=g0[i][j]*(N.t[i].v[k][a]-x[i][j]); s+=p; sa+=fabs(p); } rp[i][k]=s; rpa[i][k]=sa; }
      double mn=1e300;
      for(int v=0;v<81;v++){ int c=v; double s=t0, sa=t0; for(int i=0;i<4;i++){ int k=c%3; c/=3; s+=rp[i][k]; sa+=rpa[i][k]; } lin[v]=s-1e-12*sa; mn=min(mn,lin[v]); }
      havelin=true;
      if(mn>0){ double sl=cbrt_lo(mn/64*(1-1e-15)); if(sl>N.Sa) N.Sa=sl; if(N.Sa>N.Sb){ nTree++; return true; } }
    }
  }
  // --- F >= R when S^2 f >= R
  static double fV[81]; double fmin=1e300,fmax=-1e300; for(int v=0;v<81;v++){ fV[v]=fval(PV[v]); fmin=min(fmin,fV[v]); fmax=max(fmax,fV[v]); }
  fmin-=FERR; fmax+=FERR;
  if(fmin>0){ double sh=up(sqrt(up(R/fmin)))*(1+1e-15); if(sh<N.Sb) N.Sb=sh; if(N.Sa>N.Sb){ nF++; return true; } }
  // --- plain corners:  H >= 3 S T_m^{1/3}
  static double Dl[24][81]; static double Tv[81]; vector<Member> mem; int plainIdx[4]={-1,-1,-1,-1};
  { double dm=0;
    for(int m=0;m<4;m++){ Member A; A.kind=1; A.m=m; int pat[3]={0,0,0}; for(int t=0;t<3;t++) A.rho[t]=1; A.th=theta_star(m,A.rho,pat);
      double sgn=Tsigned(cen,A.th)>=0?1:-1; double mnT=1e300; int c=mem.size(); T81(N,A.th,Tv);
      for(int v=0;v<81;v++){ double d=sgn*Tv[v]-TERR; mnT=min(mnT,d); Dl[c][v]=d>0?3*cbrt_lo(d)*(1-1e-15):0; }
      if(mnT>0){ dm=max(dm,3*cbrt_lo(mnT)*(1-1e-15)); plainIdx[m]=c; mem.push_back(A); } }
    if(dm>0){ double sh=up(R/dm)*(1+1e-15); if(sh<N.Sb) N.Sb=sh; if(N.Sa>N.Sb){ nCorner++; return true; } } }
  // --- one member plus the tree inequality:  S D_c - R + lambda (lin - 64 S^3) > 0 at all vertex tuples and both ends of S.
  //     Any fractional grouping Theta gives a valid member without savings (subadditivity only).
  if(havelin){
    double S3a=up(64*up(up(N.Sa*N.Sa)*N.Sa)), S3b=up(64*up(up(N.Sb*N.Sb)*N.Sb));
    auto single=[&](const double*D)->bool{
      double lmin=0,lmax=1e300;
      for(int v=0;v<81;v++) for(int e2=0;e2<2;e2++){ double S=e2?N.Sb:N.Sa; double a=dn(S*D[v])-R; double b=dn(lin[v]-(e2?S3b:S3a));
        if(b>0){ if(a<=0) lmin=max(lmin,-a/b); } else if(b<0){ if(a<=0) return false; lmax=min(lmax,a/(-b)); } else if(a<=0) return false; }
      if(!(lmin*(1+1e-6)+1e-12<lmax*(1-1e-6))) return false;
      double lamc=(lmax>1e200)?lmin*(1+1e-3)+1e-9:0.5*(lmin+lmax);
      for(int v=0;v<81;v++) for(int e2=0;e2<2;e2++){ double S=e2?N.Sb:N.Sa; double p1=S*D[v], p2=lamc*lin[v], p3=lamc*(e2?S3b:S3a); double a=p1-R+p2-p3; double aa=p1+R+fabs(p2)+p3; if(!(a-1e-9*aa>0)) return false; }
      return true; };
    for(size_t c=0;c<mem.size();c++) if(single(Dl[c])){ nCorner++; return true; }
    if(XTRA && cenpos){
      double Sc=cbrt(tree_val(cen,nullptr)/64); if(Sc<N.Sa) Sc=N.Sa; if(Sc>N.Sb) Sc=N.Sb;
      static double Dx[81];
      auto tryTheta=[&](const Theta&T)->bool{ double tc=Tsigned(cen,T); if(!(Sc*3*cbrt(fabs(tc))>R*1.001)) return false; double sgn=tc>=0?1:-1; T81(N,T,Tv);
        for(int v=0;v<81;v++){ double d=sgn*Tv[v]-TERR; if(d<=0) return false; Dx[v]=3*cbrt_lo(d)*(1-1e-15); }
        return single(Dx); };
      // groupings
      { double b1=-1,b2=-1; int p1=-1,p2=-1; for(int p=0;p<(int)P65.size();p++){ Theta T=theta_group(p); double d=fabs(Tsigned(cen,T)); if(d>b1){ b2=b1; p2=p1; b1=d; p1=p; } else if(d>b2){ b2=d; p2=p; } }
        if(p1>=0 && tryTheta(theta_group(p1))){ nGroupLeaf++; return true; }
        if(p2>=0 && tryTheta(theta_group(p2))){ nGroupLeaf++; return true; } }
      // weighted stars as fractional groupings (weights from the centre)
      for(int m=0;m<4;m++){ double b=0,J=-1,L[3]; for(int a=0;a<3;a++){ int k=OTH[m][a]; b+=1/cen[k][m]; J+=cen[m][k]/cen[k][m]; }
        if(!(J>1e-9)) continue; double beta=2*b/J; double Mx=0; for(int a=0;a<3;a++){ int t=OTH[m][a]; L[a]=(beta-1/cen[m][t])/cen[t][m]; Mx=max(Mx,L[a]); }
        if(!(Mx>0)) continue; double rho[3]; bool all1=true; for(int a=0;a<3;a++){ rho[a]=min(1.0,max(0.0,L[a]/Mx)); if(rho[a]<1) all1=false; } if(all1) continue;
        double best=-1; int bp[3]={0,0,0}; for(int pc=0;pc<27;pc++){ int pat[3]={pc%3,(pc/3)%3,pc/9}; Theta T=theta_star(m,rho,pat); double d=fabs(Tsigned(cen,T)); if(d>best){ best=d; memcpy(bp,pat,sizeof bp); } }
        if(tryTheta(theta_star(m,rho,bp))){ nGroupLeaf++; return true; } }
    }
  }
  double lomin=1e300; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(i!=j) lomin=min(lomin,lo[i][j]);
  if(!(lomin>1e-6) || !havelin) return false;
  { double mxe=0; for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) mxe=max(mxe,hi[i][j]-lo[i][j]); if(mxe>LPSIZE) return false; }
  if(N.skip>0) return false;
  // ---------------- dual certificate ----------------
  if(!(fmin>0)) return false;
  TOC(0)
  // second tangent plane of the tree sum, at the centre
  static double lin2[81];
  { Mat g0; double t0=tree_val(cen,&g0); double rp[4][3], rpa[4][3];
    for(int i=0;i<4;i++)for(int k=0;k<3;k++){ double x=0,xa=0; for(int a=0;a<3;a++){ int j=OTH[i][a]; double p=g0[i][j]*(N.t[i].v[k][a]-cen[i][j]); x+=p; xa+=fabs(p); } rp[i][k]=x; rpa[i][k]=xa; }
    for(int v=0;v<81;v++){ int c=v; double x=t0, xa=t0; for(int i=0;i<4;i++){ int k=c%3; c/=3; x+=rp[i][k]; xa+=rpa[i][k]; } lin2[v]=x-1e-12*xa; } }
  // savings ratios q_tu = ell_t/ell_u = (c_u r_u N_t)/(c_t r_t N_u) for each star m, with concave minorants
  //   q_tu(Pi) >= q0 (1 + g.d - rem(d)),  d = Pi - Pi0,
  // g = gradient of log q at the centre, rem = convex quadratic bound of the Taylor remainder of log q.
  static double qv[4][3][3][81]; bool rat[4]; double q0c[4][3][3];
  for(int m=0;m<4;m++){
    rat[m]=false; if(plainIdx[m]<0) continue;
    I r[3],c[3],r0[3],c0[3];
    for(int a=0;a<3;a++){ int t=OTH[m][a]; r[a]=I{lo[m][t],hi[m][t]}; c[a]=I{lo[t][m],hi[t][m]}; r0[a]=mk(cen[m][t]); c0[a]=mk(cen[t][m]); }
    I Nb[3],N0[3]; I coefb[3][3]; bool ok=true;
    I gN0[3][6];              // gradient of N_t at the centre: indices 0..2 = r_a, 3..5 = c_a
    double GN[3][6];          // bounds of |dN_t/d.| over the box
    double kn[3][6],kp[3][6]; // coefficients of d_k^2 in the bounds of -(d' Hess N_t d) and +(d' Hess N_t d)
    double ic2[3],ic3[3]; for(int a=0;a<3;a++){ ic2[a]=inv(c[a]*c[a]).hi; ic3[a]=inv(c[a]*c[a]*c[a]).hi; }
    for(int t=0;t<3;t++){
      I x=mk(1), x0=mk(1);
      for(int k=0;k<6;k++){ kn[t][k]=0; kp[t][k]=0; }
      for(int a=0;a<3;a++){ I cf=(a==t)?r[t]:(r[t]+r[t]-r[a]); I cf0=(a==t)?r0[t]:(r0[t]+r0[t]-r0[a]); coefb[t][a]=cf; x=x+cf/c[a]; x0=x0+cf0/c0[a];
        gN0[t][3+a]=mk(0)-cf0/(c0[a]*c0[a]); GN[t][3+a]=mag(cf/(c[a]*c[a]));
        kn[t][3+a]+=up(2*max(-cf.lo,0.0)*ic3[a]); kp[t][3+a]+=up(2*max(cf.hi,0.0)*ic3[a]);
        if(a==t){ kn[t][t]+=ic2[a]; kn[t][3+a]+=ic2[a]; kp[t][t]+=ic2[a]; kp[t][3+a]+=ic2[a]; }
        else { kn[t][t]+=2*ic2[a]; kn[t][3+a]+=3*ic2[a]; kn[t][a]+=ic2[a]; kp[t][t]+=2*ic2[a]; kp[t][3+a]+=3*ic2[a]; kp[t][a]+=ic2[a]; } }
      Nb[t]=x; N0[t]=x0; if(!(x.lo>1e-9)||!finite_iv(x)) ok=false;
      I dt=mk(0),dt0=mk(0);
      for(int a=0;a<3;a++){ if(a==t){ dt=dt+inv(c[a]); dt0=dt0+inv(c0[a]); } else { dt=dt+mk(2)/c[a]; dt0=dt0+mk(2)/c0[a]; gN0[t][a]=mk(0)-inv(c0[a]); GN[t][a]=mag(inv(c[a])); } }
      gN0[t][t]=dt0; GN[t][t]=mag(dt);
      for(int k=0;k<6;k++){ kn[t][k]*=(1+1e-14); kp[t][k]*=(1+1e-14); }
    }
    if(!ok) continue;
    rat[m]=true;
    // |d| at the vertices: row m (three coordinates per vertex), column entries (one per vertex of the other rows)
    double dR[3][3], dC[3][3]; I dRi[3][3], dCi[3][3];
    for(int k=0;k<3;k++) for(int a=0;a<3;a++){ dRi[k][a]=mk(N.t[m].v[k][a])-r0[a]; dR[k][a]=mag(dRi[k][a]); }
    for(int a=0;a<3;a++){ int row=OTH[m][a]; int pos=0; for(int b=0;b<3;b++) if(OTH[row][b]==m) pos=b;
      for(int k=0;k<3;k++){ dCi[a][k]=mk(N.t[row].v[k][pos])-c0[a]; dC[a][k]=mag(dCi[a][k]); } }
    for(int t=0;t<3;t++)for(int u=0;u<3;u++) if(t!=u){
      I q0=(c0[u]*r0[u]*N0[t])/(c0[t]*r0[t]*N0[u]);
      q0c[m][t][u]=q0.lo;
      I g[6];
      for(int a=0;a<3;a++){
        I gr=gN0[t][a]/N0[t]-gN0[u][a]/N0[u]; if(a==u) gr=gr+inv(r0[u]); if(a==t) gr=gr-inv(r0[t]); g[a]=gr;
        I gc=gN0[t][3+a]/N0[t]-gN0[u][3+a]/N0[u]; if(a==u) gc=gc+inv(c0[u]); if(a==t) gc=gc-inv(c0[t]); g[3+a]=gc; }
      double kap[6]; double iNt=up(1/Nb[t].lo), iNu=up(1/Nb[u].lo);
      for(int k=0;k<6;k++) kap[k]=up(kn[t][k]*iNt)+up(kp[u][k]*iNu);
      kap[3+u]+=up(1/dn(c[u].lo*c[u].lo)); kap[u]+=up(1/dn(r[u].lo*r[u].lo));
      double iN2=up(iNt*iNt);
      double linR[3],sqR[3],gaR[3],linC[3][3],sqC[3][3],gaC[3][3];
      for(int k=0;k<3;k++){ I x=mk(0); double q=0,ga=0; for(int a=0;a<3;a++){ x=x+g[a]*dRi[k][a]; q+=kap[a]*dR[k][a]*dR[k][a]; ga+=GN[t][a]*dR[k][a]; } linR[k]=x.lo; sqR[k]=q; gaR[k]=ga; }
      for(int a=0;a<3;a++) for(int k=0;k<3;k++){ linC[a][k]=(g[3+a]*dCi[a][k]).lo; sqC[a][k]=kap[3+a]*dC[a][k]*dC[a][k]; gaC[a][k]=GN[t][3+a]*dC[a][k]; }
      for(int v=0;v<81;v++){ int kk[4]; int cc=v; for(int i=0;i<4;i++){ kk[i]=cc%3; cc/=3; }
        double li=linR[kk[m]], sq=sqR[kk[m]], ga=gaR[kk[m]];
        for(int a=0;a<3;a++){ int k=kk[OTH[m][a]]; li+=linC[a][k]; sq+=sqC[a][k]; ga+=gaC[a][k]; }
        double rem=0.5*(sq+ga*ga*iN2)*(1+1e-12);
        double br=1+li-rem; br-=1e-13*(1+fabs(li)+rem);
        qv[m][t][u][v]=(br>=0)?q0.lo*br*(1-1e-15):q0.hi*br*(1+1e-15); }
    }
  }
  TOC(1)
  // members: weighted stars and groupings
  static double sv[24][3][81];   // savings minorant of member c on its t-th star arc at vertex v
  static double Gl[24][81]; static bool hasG[24]; for(int c=0;c<24;c++) hasG[c]=false;
  for(int m=0;m<4;m++) if(rat[m]){
    int c=plainIdx[m];
    for(int v=0;v<81;v++) for(int t=0;t<3;t++){ double x=1; for(int u=0;u<3;u++) if(u!=t) x=min(x,qv[m][t][u][v]); sv[c][t][v]=x; }
    int M=0; { double best=-1; for(int t=0;t<3;t++){ double x=1; for(int u=0;u<3;u++) if(u!=t) x=min(x,q0c[m][t][u]); if(x>best){ best=x; M=t; } } }
    for(int ver=0;ver<NW;ver++){
      Member A; A.kind=2; A.m=m; bool all1=true;
      static const double FAC[4]={1.0,1.12,0.9,1.25};
      for(int t=0;t<3;t++){ double rr=(t==M)?1.0:min(1.0,q0c[m][t][M]*FAC[ver&3]); if(!(rr>0)) rr=0; A.rho[t]=rr; if(rr<1) all1=false; }
      if(all1) continue;
      double best=-1; int bp[3]={0,0,0};
      for(int pc=0;pc<27;pc++){ int pat[3]={pc%3,(pc/3)%3,pc/9}; Theta T=theta_star(m,A.rho,pat); double d=fabs(Tsigned(cen,T)); if(d>best){ best=d; memcpy(bp,pat,sizeof bp); } }
      A.th=theta_star(m,A.rho,bp);
      int cidx=mem.size(); if(cidx>=20) break;
      double sgn=Tsigned(cen,A.th)>=0?1:-1; bool pos=true; T81(N,A.th,Tv);
      for(int v=0;v<81;v++){ double d=sgn*Tv[v]-TERR; if(d<0){ pos=false; break; } Dl[cidx][v]=3*cbrt_lo(d)*(1-1e-15); }
      if(!pos) continue;
      for(int v=0;v<81;v++) for(int t=0;t<3;t++){ double x=A.rho[t]; for(int u=0;u<3;u++) if(u!=t){ double q=qv[m][t][u][v]; double p=A.rho[u]*q; p=(p>=0)?p*(1-1e-15):p*(1+1e-15); x=min(x,p); } sv[cidx][t][v]=x; }
      mem.push_back(A);
    }
    // relation-weighted corners: weights a_t on the triangle arcs, fourth normal = -(sum a_t W_e(t)) = sum_u x_u(G) W_mu
    for(int ver=0;ver<PTC;ver++){
      int j=OTH[m][0],k=OTH[m][1],l=OTH[m][2];
      double bm=1/cen[j][m]+1/cen[k][m]+1/cen[l][m];
      double rh[3]={bm+1/cen[m][j],bm+1/cen[m][k],bm+1/cen[m][l]};
      double Mx[3][3]={{0,cen[j][l],cen[j][k]},{cen[k][l],0,cen[k][j]},{cen[l][k],cen[l][j],0}};
      auto det3m=[&](double A3[3][3]){ return A3[0][0]*(A3[1][1]*A3[2][2]-A3[1][2]*A3[2][1])-A3[0][1]*(A3[1][0]*A3[2][2]-A3[1][2]*A3[2][0])+A3[0][2]*(A3[1][0]*A3[2][1]-A3[1][1]*A3[2][0]); };
      double dM=det3m(Mx); if(!(fabs(dM)>1e-9)) break;
      double aa[3]; bool okp=true;
      for(int q=0;q<3;q++){ double B3[3][3]; for(int i2=0;i2<3;i2++) for(int j2=0;j2<3;j2++) B3[i2][j2]=(j2==q)?rh[i2]:Mx[i2][j2]; aa[q]=det3m(B3)/dM; if(!(aa[q]>1e-3)) okp=false; }
      if(!okp) break;
      double am=max(aa[0],max(aa[1],aa[2]));
      Member A; A.kind=4; A.m=m; for(int t=0;t<3;t++){ A.rho[t]=1; double w=aa[t]/am; if(ver==1) w=0.5*(1+w); if(ver==2) w=0.25+0.75*w; w=floor(w*1048576.0)/1048576.0; if(w>1) w=1; A.a[t]=w; }
      if(A.a[0]>=1&&A.a[1]>=1&&A.a[2]>=1) continue;
      memset(&A.th,0,sizeof A.th); A.th.th[eidx(k,l)][0]=A.a[0]; A.th.th[eidx(j,l)][1]=A.a[1]; A.th.th[eidx(j,k)][2]=A.a[2];
      // enclosures of the star weights x_t = 1 + (lambda~ - kappa~_t)/c_t on the cell
      I r[3],c[3]; for(int a2=0;a2<3;a2++){ int t=OTH[m][a2]; r[a2]=I{lo[m][t],hi[m][t]}; c[a2]=I{lo[t][m],hi[t][m]}; }
      I al[3]; for(int q=0;q<3;q++) al[q]=mk(A.a[q])-mk(1);
      I kt[3]; for(int t=0;t<3;t++){ kt[t]=mk(0); for(int q=0;q<3;q++) if(q!=t){ int o=3-t-q; int rt=OTH[m][t], ct=OTH[m][o]; kt[t]=kt[t]+al[q]*I{lo[rt][ct],hi[rt][ct]}; } }
      // ambient function X_t(r,c,p) = 1 + (lam - kap_t)/c_t, lam = (sum_u r_u kap_u/c_u)/(sum_u r_u/c_u - 1); equals x_t on the cell
      I Qa=mk(-1), num=mk(0); for(int u=0;u<3;u++){ Qa=Qa+r[u]/c[u]; num=num+(r[u]/c[u])*kt[u]; }
      if(!(Qa.lo>1e-9)) continue;
      I lt=num/Qa; I Xb[3]; bool okx=true;
      for(int t=0;t<3;t++){ Xb[t]=mk(1)+(lt-kt[t])/c[t]; if(!finite_iv(Xb[t])) okx=false; }
      if(!okx) continue;
      // centre values
      I r0[3],c0[3]; for(int a2=0;a2<3;a2++){ int t=OTH[m][a2]; r0[a2]=mk(cen[m][t]); c0[a2]=mk(cen[t][m]); }
      I kt0[3]; for(int t=0;t<3;t++){ kt0[t]=mk(0); for(int q=0;q<3;q++) if(q!=t){ int o=3-t-q; kt0[t]=kt0[t]+al[q]*mk(cen[OTH[m][t]][OTH[m][o]]); } }
      I Q0=mk(-1), num0=mk(0); for(int u=0;u<3;u++){ Q0=Q0+r0[u]/c0[u]; num0=num0+(r0[u]/c0[u])*kt0[u]; }
      if(!(Q0.lo>1e-9)) continue;
      I lt0=num0/Q0; I X0[3]; for(int t=0;t<3;t++) X0[t]=mk(1)+(lt0-kt0[t])/c0[t];
      // gradient enclosures on the box; variables: r_u (row m), c_u and the two triangle entries of row tau_u
      // piecewise linear bounds  X0 + sum_k min/max(g_lo d_k, g_hi d_k), tabulated per row and vertex
      static double xup[3][4][3], xdn[3][4][3];   // [t][row slot: 0=row m, 1..3 = row tau_u][vertex]
      for(int t=0;t<3;t++){
        for(int sl=0;sl<4;sl++) for(int kk=0;kk<3;kk++){ xup[t][sl][kk]=0; xdn[t][sl][kk]=0; }
        auto addvar=[&](int slot,int row,int col,I g){ int pos=0; for(int b2=0;b2<3;b2++) if(OTH[row][b2]==col) pos=b2;
          for(int kk=0;kk<3;kk++){ I d=mk(N.t[row].v[kk][pos])-mk(cen[row][col]); I p=g*d; xup[t][slot][kk]=up(xup[t][slot][kk]+p.hi); xdn[t][slot][kk]=dn(xdn[t][slot][kk]+p.lo); } };
        for(int u=0;u<3;u++){
          I dlr=(kt[u]-lt)/(c[u]*Qa);                       // d lam / d r_u
          I dlc=r[u]*(lt-kt[u])/(c[u]*c[u]*Qa);              // d lam / d c_u
          addvar(0,m,OTH[m][u],dlr/c[t]);
          I gc=dlc/c[t]; if(u==t) gc=gc-(lt-kt[t])/(c[t]*c[t]);
          addvar(1+u,OTH[m][u],m,gc);
          for(int q=0;q<3;q++) if(q!=u){ int o=3-u-q; I gp=(r[u]/c[u])*al[q]/Qa; if(u==t) gp=gp-al[q]; addvar(1+u,OTH[m][u],OTH[m][o],gp/c[t]); }
        }
      }
      static double xP[3][81], xM[3][81]; double xlo[3],xhi[3];
      for(int t=0;t<3;t++){ xlo[t]=1e300; xhi[t]=-1e300;
        for(int v=0;v<81;v++){ int kk[4]; int cc=v; for(int i2=0;i2<4;i2++){ kk[i2]=cc%3; cc/=3; }
          double a1=X0[t].hi+xup[t][0][kk[m]], a2=X0[t].lo+xdn[t][0][kk[m]];
          for(int u=0;u<3;u++){ a1+=xup[t][1+u][kk[OTH[m][u]]]; a2+=xdn[t][1+u][kk[OTH[m][u]]]; }
          a1=up(a1)+1e-14; a2=dn(a2)-1e-14; xP[t][v]=a1; xM[t][v]=a2; xlo[t]=min(xlo[t],a2); xhi[t]=max(xhi[t],a1); }
        if(!(xlo[t]>=0)) okx=false; }
      if(!okx) continue;
      int cidx=mem.size(); if(cidx>=20) break;
      double sgn=Tsigned(cen,A.th)>=0?1:-1; bool pos=true; T81(N,A.th,Tv);
      for(int v=0;v<81;v++){ double d=sgn*Tv[v]-TERR; if(d<0){ pos=false; break; } Dl[cidx][v]=3*cbrt_lo(d)*(1-1e-15); }
      if(!pos) continue;
      // g = f - C_m(Pi;a), multi-affine; forward error below 1e-14
      for(int v=0;v<81;v++){ const Mat&P=PV[v]; double C=0; for(int q=0;q<3;q++){ int u=OTH[m][(q+1)%3], w=OTH[m][(q+2)%3]; C+=A.a[q]*(P[u][w]*P[m][u]+P[w][u]*P[m][w]-P[u][w]*P[w][u]); } Gl[cidx][v]=fV[v]-C-1e-13; }
      hasG[cidx]=true;
      if(DBG>1){ fprintf(stderr,"   PTC m=%d a=(%.3f %.3f %.3f) x in [%.3f,%.3f] [%.3f,%.3f] [%.3f,%.3f]",m,A.a[0],A.a[1],A.a[2],xlo[0],xhi[0],xlo[1],xhi[1],xlo[2],xhi[2]);
        double gmn=1e9,gmx=-1e9; for(int v=0;v<81;v++){ gmn=min(gmn,Gl[cidx][v]); gmx=max(gmx,Gl[cidx][v]); } fprintf(stderr," g in [%.3f,%.3f]",gmn,gmx);
        for(int u=0;u<3;u++){ double mn=1e9,av=0; for(int v=0;v<81;v++){ double x=1; for(int w=0;w<3;w++) if(w!=u){ double p=xlo[w]*qv[m][u][w][v]; x=min(x,1-xhi[u]+p); } mn=min(mn,x); av+=x/81; } fprintf(stderr," star%d: min %.3f avg %.3f |",u,mn,av); } fprintf(stderr,"\n"); }
      { double qlo[3][3]; for(int u=0;u<3;u++) for(int w=0;w<3;w++) if(w!=u){ double q=1e300; for(int v=0;v<81;v++) q=min(q,qv[m][u][w][v]); qlo[u][w]=q>0?q:0.0; }
        for(int v=0;v<81;v++) for(int u=0;u<3;u++){ double x=1; for(int w=0;w<3;w++) if(w!=u){ double p=xlo[w]*qv[m][u][w][v]; p=(p>=0)?p*(1-1e-15):p*(1+1e-15);
            double p2=qlo[u][w]*dn(xM[w][v]-xlo[w]); if(p2<0) p2=0; else p2*=(1-1e-15);
            double val=dn(dn(dn(1-xP[u][v])+p)+p2); x=min(x,val); } sv[cidx][u][v]=x; } }
      mem.push_back(A);
    }
  } else if(plainIdx[m]>=0){ int c=plainIdx[m]; for(int v=0;v<81;v++) for(int t=0;t<3;t++) sv[c][t][v]=0; mem[c].kind=3; }
  { vector<pair<double,int>> tv; for(int p=0;p<(int)P65.size();p++){ Theta T=theta_group(p); tv.push_back({fabs(Tsigned(cen,T)),p}); }
    sort(tv.begin(),tv.end(),[](const pair<double,int>&a,const pair<double,int>&b){return a.first>b.first;});
    for(int k=0;k<NGRP;k++){ Member A; A.kind=0; A.m=-1; A.th=theta_group(tv[k].second); int cidx=mem.size(); if(cidx>=23) break;
      double sgn=Tsigned(cen,A.th)>=0?1:-1; bool pos=true; T81(N,A.th,Tv);
      for(int v=0;v<81;v++){ double d=sgn*Tv[v]-TERR; if(d<0){ pos=false; break; } Dl[cidx][v]=3*cbrt_lo(d)*(1-1e-15); }
      if(pos) mem.push_back(A); } }
  TOC(2)
  int n=mem.size(); if(n==0) return false;
  static double sE[24][6][81];
  for(int c=0;c<n;c++){ for(int e=0;e<6;e++) for(int v=0;v<81;v++) sE[c][e][v]=0;
    if(mem[c].kind==1||mem[c].kind==2||mem[c].kind==4){ int m=mem[c].m; for(int t=0;t<3;t++){ int e=eidx(m,OTH[m][t]); for(int v=0;v<81;v++) sE[c][e][v]=sv[c][t][v]; } }
    if(mem[c].kind==4){ int m=mem[c].m; int j=OTH[m][0],k=OTH[m][1],l=OTH[m][2]; int ee[3]={eidx(k,l),eidx(j,l),eidx(j,k)}; for(int t=0;t<3;t++){ double z=dn(1-mem[c].a[t]); if(z<0) z=0; for(int v=0;v<81;v++) sE[c][ee[t]][v]=z; } } }
  // S-pieces: on [Sa,S*] the factor R - F is bounded below by aS = R - S^2 fmax >= 0, on [S*,Sb] by 0
  double Sx[4], aS[4], S3[4], linSp[4]; int NP=0;
  { double ss=dn(sqrt(dn(R/fmax)))*(1-1e-14);
    auto aA=[&](double S){ double a=dn(R-up(up(S*S)*fmax)); return a>0?a:0.0; };
    if(ss>=N.Sb){ Sx[0]=N.Sa; aS[0]=aA(N.Sa); Sx[1]=N.Sb; aS[1]=aA(N.Sb); NP=2; }
    else if(ss<=N.Sa){ Sx[0]=N.Sa; aS[0]=0; Sx[1]=N.Sb; aS[1]=0; NP=2; }
    else { Sx[0]=N.Sa; aS[0]=aA(N.Sa); Sx[1]=ss; aS[1]=aA(ss); Sx[2]=ss; aS[2]=0; Sx[3]=N.Sb; aS[3]=0; NP=4; }
    for(int p=0;p<NP;p++) S3[p]=up(64*up(up(Sx[p]*Sx[p])*Sx[p])); }
  // D-tables: S d_c + (S^2 part); a positive S^2 coefficient is replaced by its tangent line at the midpoint of the piece
  static double Dt[24][4][81];
  for(int p=0;p<NP;p++){ int p0=(NP==4&&p>=2)?2:0; double S0=0.5*(Sx[p0]+Sx[p0+1]); double linS=dn(dn(2*S0*Sx[p])-up(S0*S0)); double sqS=up(Sx[p]*Sx[p]); linSp[p]=linS;
    for(int c=0;c<n;c++) for(int v=0;v<81;v++){ double d=Sx[p]*Dl[c][v]*(1-1e-15); if(hasG[c]){ double g=Gl[c][v]; d+=(g>=0)?g*linS*(1-1e-15):g*sqS*(1+1e-15); d-=1e-15*fabs(d); } Dt[c][p][v]=d; } }
  static double beta[4][81]; for(int p=0;p<NP;p++) for(int v=0;v<81;v++){ double fu=fV[v]+FERR; beta[p][v]=dn(dn(R-up(up(Sx[p]*Sx[p])*fu))-aS[p]); }
  // for a negative b_e:  b_e (R - S^2 f) >= b_e (R - lin(S) f), lin = tangent line of S^2 at the midpoint of the piece (0 < lin <= S^2, f > 0)
  static double betaN[4][81]; for(int p=0;p<NP;p++) for(int v=0;v<81;v++){ double fl=fV[v]-FERR; double pr=(linSp[p]>0&&fl>0)?dn(linSp[p]*fl):0.0; betaN[p][v]=up(up(R-pr)-aS[p]); }
  // ---- matrix game: columns y_c (n), two tree multipliers, b_e (6); rows: certificate rows (e,v,p) and b-rows (e,v)
  const double LSC=1e-3, KB=4; int ncol=n+8;
  auto rowvec=[&](int kind,int e,int v,int p,double*rw){ for(int j=0;j<ncol;j++) rw[j]=0;
    if(kind==0){ for(int c=0;c<n;c++){ double a=Dt[c][p][v]-R+aS[p]*sE[c][e][v]; rw[c]=a; } rw[n]=LSC*(lin[v]-S3[p]); rw[n+1]=LSC*(lin2[v]-S3[p]); rw[n+2+e]=beta[p][v]; }
    else { for(int c=0;c<n;c++){ rw[c]=KB*sE[c][e][v]; } rw[n+2+e]=-KB; } };
  auto rowval=[&](int kind,int e,int v,int p,const double*x)->double{ double a=0;
    if(kind==0){ for(int c=0;c<n;c++){ double q=Dt[c][p][v]-R+aS[p]*sE[c][e][v]; a+=x[c]*q; } a+=x[n]*LSC*(lin[v]-S3[p])+x[n+1]*LSC*(lin2[v]-S3[p]); a+=x[n+2+e]*beta[p][v]; }
    else { for(int c=0;c<n;c++){ a+=x[c]*KB*sE[c][e][v]; } a-=KB*x[n+2+e]; } return a; };
  nLP++;
  static double rows[LPN][LPM]; static double colm[LPN][LPM]; int nr=0;
  static unsigned char inK[2][6][81][4]; memset(inK,0,sizeof inK);
  auto addrow=[&](int kind,int e,int v,int p){ if(inK[kind][e][v][p]||nr>=LPN-1) return; inK[kind][e][v][p]=1; rowvec(kind,e,v,p,rows[nr]); nr++; };
  for(int e=0;e<6;e++){ for(int p=0;p<NP;p++) addrow(0,e,40,p); addrow(1,e,40,0); }
  double x[LPM]; for(int j=0;j<ncol;j++) x[j]=0; bool found=false;
  for(int it=0;it<40;it++){
    double C=1; for(int k=0;k<nr;k++) for(int j=0;j<ncol;j++) C=max(C,fabs(rows[k][j])+1);
    for(int k=0;k<nr;k++) for(int j=0;j<ncol;j++) colm[k][j]=rows[k][j]+C;
    double dual[LPM]; double obj; if(!solve_lp(ncol,nr,colm,dual,obj)) break;
    double sd=0; for(int j=0;j<ncol;j++) sd+=dual[j]; if(!(sd>0)) break;
    double val=1/sd-C; for(int j=0;j<ncol;j++) x[j]=max(0.0,dual[j]/sd);
    if(val<=1e-7) break;
    double worst=1e300; int added=0;
    for(int p=0;p<NP;p++) for(int e=0;e<6;e++){ double w=1e300; int wv=-1; for(int v=0;v<81;v++){ double a=rowval(0,e,v,p,x); if(a<w){ w=a; wv=v; } } worst=min(worst,w); if(w<val-1e-9*(1+fabs(val)) && !inK[0][e][wv][p]){ addrow(0,e,wv,p); added++; } }
    for(int e=0;e<6;e++){ double w=1e300; int wv=-1; for(int v=0;v<81;v++){ double a=rowval(1,e,v,0,x); if(a<w){ w=a; wv=v; } } if(w<min(val,0.0)-1e-9 && !inK[1][e][wv][0]){ addrow(1,e,wv,0); added++; } if(w<0) worst=min(worst,w); }
    if(worst>0.25*val || (added==0 && worst>1e-7)){ found=true; break; }
    if(added==0) break;
    if(nr>LPN-40) break;
  }
  TOC(3)
  if(!found){ nLPfail++; lastLPfail=true;
    if(HINT){ double w=1e300; int we=0,wv=0,wp=0; for(int p=0;p<NP;p++) for(int e=0;e<6;e++) for(int v=0;v<81;v++){ double a=rowval(0,e,v,p,x); if(a<w){ w=a; we=e; wv=v; wp=p; } }
      static const int P3[4]={1,3,9,27}; double bs=-1; int bi=-1;
      for(int i=0;i<4;i++){ int ki=(wv/P3[i])%3; double sp=0; for(int k=0;k<3;k++) if(k!=ki){ int v2=wv+(k-ki)*P3[i]; sp=max(sp,rowval(0,we,v2,wp,x)-w); }
        double ed=0; for(int a=0;a<3;a++) for(int k=0;k<3;k++) ed=max(ed,fabs(N.t[i].v[k][a]-N.t[i].v[(k+1)%3][a]));
        if(sp>bs){ bs=sp; bi=i; } (void)ed; }
      splitRow=bi; }
    return false; }
  // ---- rigorous verification of the certificate (y, lambda_1, lambda_2, b)
  double lam1=LSC*x[n], lam2=LSC*x[n+1]; double be[6];
  static double bt[6][81];
  for(int e=0;e<6;e++){ double mn=1e300; for(int v=0;v<81;v++){ double a=0,aa=0; for(int c=0;c<n;c++){ if(x[c]>0){ double p=x[c]*sE[c][e][v]; a+=p; aa+=fabs(p); } } a-=1e-13*aa; bt[e][v]=a; mn=min(mn,a); }
    be[e]=min(x[n+2+e],mn); }
  for(int p=0;p<NP;p++) for(int e=0;e<6;e++) for(int v=0;v<81;v++){
    double a=0,aa=0;
    for(int c=0;c<n;c++) if(x[c]>0){ double p1=x[c]*Dt[c][p][v], p2=x[c]*R; a+=p1-p2; aa+=fabs(p1)+p2; }
    { double q=aS[p]*bt[e][v]; a+=q; aa+=fabs(q); }
    { double q=(be[e]>=0)?be[e]*beta[p][v]:be[e]*betaN[p][v]; a+=q; aa+=fabs(q); }
    { double p1=lam1*lin[v]+lam2*lin2[v], p2=(lam1+lam2)*S3[p]; a+=p1-p2; aa+=fabs(lam1*lin[v])+fabs(lam2*lin2[v])+p2; }
    if(!(a-1e-9*aa>0)){ nVerFail++; lastLPfail=true; return false; }
  }
  TOC(4)
  nDual++;
  if(LOGF && nDual%LOGEVERY==0){
    fprintf(LOGF,"CERT %a %a %a\n",R,N.Sa,N.Sb);
    for(int i=0;i<4;i++){ for(int k=0;k<3;k++) for(int a=0;a<3;a++) fprintf(LOGF,"%a ",N.t[i].v[k][a]); fprintf(LOGF,"\n"); }
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) fprintf(LOGF,"%a ",cen[i][j]); fprintf(LOGF,"\n");
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) fprintf(LOGF,"%a ",XFW[i][j]); fprintf(LOGF,"\n");
    fprintf(LOGF,"%a %a\n",lam1,lam2);
    for(int e=0;e<6;e++) fprintf(LOGF,"%a ",be[e]); fprintf(LOGF,"\n");
    fprintf(LOGF,"%d\n",NP);
    int used=0; for(int c=0;c<n;c++) if(x[c]>0) used++;
    fprintf(LOGF,"%d\n",used);
    for(int c=0;c<n;c++) if(x[c]>0){ const double*w3=(mem[c].kind==4)?mem[c].a:mem[c].rho; fprintf(LOGF,"%d %d %a %a %a %a\n",mem[c].kind,mem[c].m,x[c],mem[c].kind==0?0.0:w3[0],mem[c].kind==0?0.0:w3[1],mem[c].kind==0?0.0:w3[2]);
      for(int e=0;e<6;e++){ for(int g=0;g<4;g++) fprintf(LOGF,"%a ",mem[c].th.th[e][g]); } fprintf(LOGF,"\n"); }
  }
  return true;
}
static int PARTS=1, PART=0; static unsigned long long partCounter=0; static int PARTDEPTH=24;
static void split_node(const Node&N,Node&A,Node&B,int hint=-1){
  static const int EA[3]={0,1,0},EB[3]={1,2,2};
  if(hint>=0){ double mx=0,mh=0; for(int i=0;i<4;i++)for(int e=0;e<3;e++) for(int a=0;a<3;a++){ double d=fabs(N.t[i].v[EA[e]][a]-N.t[i].v[EB[e]][a]); mx=max(mx,d); if(i==hint) mh=max(mh,d); } if(mh<HRATIO*mx) hint=-1; }
  double best=(hint>=0)?0.0:(N.Sb-N.Sa)*SW; int bi=-1,be=0;
  double mxall=0; for(int i=0;i<4;i++)for(int e=0;e<3;e++) for(int a=0;a<3;a++) mxall=max(mxall,fabs(N.t[i].v[EA[e]][a]-N.t[i].v[EB[e]][a]));
  for(int i=0;i<4;i++)for(int e=0;e<3;e++){ if(hint>=0 && i!=hint) continue; double d=0; for(int a=0;a<3;a++) d=max(d,fabs(N.t[i].v[EA[e]][a]-N.t[i].v[EB[e]][a])); if(d>best*(1+1e-12)){ best=d; bi=i; be=e; } }
  A=N; B=N; A.depth=B.depth=N.depth+1;
  if(bi<0){ double mid=(N.Sa+N.Sb)/2; A.Sb=mid; B.Sa=mid; }
  else { int a=EA[be],b=EB[be]; double mid[3]; for(int k=0;k<3;k++) mid[k]=(N.t[bi].v[a][k]+N.t[bi].v[b][k])/2;
    // the midpoint of two vertices with coordinates that are multiples of 2^-45 is exact
    for(int k=0;k<3;k++){ A.t[bi].v[b][k]=mid[k]; B.t[bi].v[a][k]=mid[k]; } }
}
static void visit(Node N){
  if(N.depth==PARTDEPTH){ unsigned long long id=partCounter++; if((int)(id%PARTS)!=PART) return; }
  nNodes++; if(N.depth>maxDepth) maxDepth=N.depth;
  if(nNodes%100000==0){ fprintf(stderr,"nodes %llu dual %llu tree %llu col %llu F %llu corner %llu sym %llu | LP %llu fail %llu verfail %llu | depth %d mass %.6f\n",nNodes,nDual,nTree,nCol,nF,nCorner,nSym,nLP,nLPfail,nVerFail,maxDepth,massDone); fflush(stderr);  if(getenv("TRACE")){ fprintf(stderr,"  cur depth %d S[%.4f,%.4f]",N.depth,N.Sa,N.Sb); for(int i=0;i<4;i++){ double sz=0; fprintf(stderr," |"); for(int a=0;a<3;a++){ fprintf(stderr," %.4f",(N.t[i].v[0][a]+N.t[i].v[1][a]+N.t[i].v[2][a])/3); sz=max(sz,fabs(N.t[i].v[0][a]-N.t[i].v[1][a])); } fprintf(stderr," (%.0e)",sz); } fprintf(stderr,"\n"); } }
  lastLPfail=false; splitRow=-1;
  if(try_node(N)){ massDone+=ldexp(1.0,-N.depth); return; }
  int childskip=lastLPfail?SKIPN:(N.skip>0?N.skip-1:0);
  if(N.depth>=120){ printf("FAIL: depth limit reached, S in [%.6f,%.6f]\n",N.Sa,N.Sb); exit(2); }
  for(int i=0;i<4;i++)for(int e=0;e<3;e++) for(int a=0;a<3;a++){ double d=N.t[i].v[e][a]*35184372088832.0; if(d!=floor(d)){ printf("FAIL: resolution limit\n"); exit(2); } }
  nSplit++;
  Node A,B; split_node(N,A,B,lastLPfail?splitRow:-1); A.skip=B.skip=childskip;
  visit(A); visit(B);
}
static unsigned long long rng_state=88172645463325252ULL;
static inline unsigned long long rnd(){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static void estimate(Node N,int K){
  double tot=0,totD=0; double hz[12]; memset(hz,0,sizeof hz);
  for(int k=0;k<K;k++){
    Node M=N; double w=1;
    while(true){
      unsigned long long d0=nDual; lastLPfail=false;
      if(try_node(M)){ tot+=w; if(nDual>d0){ totD+=w; double sz=0; for(int i=0;i<4;i++) for(int a=0;a<3;a++) sz=max(sz,fabs(M.t[i].v[0][a]-M.t[i].v[1][a])); int bz=0; while(sz<0.6&&bz<11){ sz*=2; bz++; } hz[bz]+=w; } break; }
      if(M.depth>=120){ fprintf(stderr,"depth fail in estimate\n"); break; }
      int cs=lastLPfail?SKIPN:(M.skip>0?M.skip-1:0); Node A,B; split_node(M,A,B); A.skip=B.skip=cs; w*=2; M=(rnd()&1)?A:B;
    }
    if((k+1)%(K/10)==0){ fprintf(stderr,"descents %d: est leaves %.3g (dual %.3g)  LP %llu fail %llu verfail %llu | dual by size 2^-k:",k+1,tot/(k+1),totD/(k+1),nLP,nLPfail,nVerFail); for(int i=0;i<12;i++) fprintf(stderr," %.2g",hz[i]/(k+1)); fprintf(stderr,"\n"); }
  }
}
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: tv R_num R_den [parts part]\n"); return 1; }
  long rn=atol(argv[1]), rd=atol(argv[2]);
  R=up((double)rn/(double)rd);           // R >= rn/rd: proving H >= R proves H >= rn/rd
  if(argc>4){ PARTS=atoi(argv[3]); PART=atoi(argv[4]); }
  if(getenv("SW")) SW=atof(getenv("SW"));
  if(getenv("NW")) NW=atoi(getenv("NW"));
  if(getenv("LPSIZE")) LPSIZE=atof(getenv("LPSIZE"));
  if(getenv("SKIPN")) SKIPN=atoi(getenv("SKIPN"));
  if(getenv("HINT")) HINT=atoi(getenv("HINT"));
  if(getenv("XTRA")) XTRA=atoi(getenv("XTRA"));
  if(getenv("CERTLOG")){ LOGF=fopen(getenv("CERTLOG"),"w"); if(getenv("LOGEVERY")) LOGEVERY=atoi(getenv("LOGEVERY")); }
  if(getenv("PTC")) PTC=atoi(getenv("PTC"));
  if(getenv("HRATIO")) HRATIO=atof(getenv("HRATIO"));
  if(getenv("PARTDEPTH")) PARTDEPTH=atoi(getenv("PARTDEPTH"));
  if(getenv("NGRP")) NGRP=atoi(getenv("NGRP"));
  build_trees(); build_partitions();
  if(NT!=64||P65.size()!=65){ fprintf(stderr,"setup error %d %zu\n",NT,P65.size()); return 1; }
  Node N; N.Sa=3; N.Sb=R; N.depth=0; N.skip=0;
  for(int i=0;i<4;i++) for(int k=0;k<3;k++) for(int a=0;a<3;a++) N.t[i].v[k][a]=(k==a)?1:0;
  if(getenv("DBG")){ DBG=1; if(getenv("DBG2")) DBG=2; double c[4][3]; FILE*f=fopen(getenv("DBG"),"r"); for(int i=0;i<4;i++)for(int a=0;a<3;a++) if(fscanf(f,"%lf",&c[i][a])!=1) return 1; double sa,sb; if(fscanf(f,"%lf %lf",&sa,&sb)!=2) return 1;
    for(double h=0.125;h>0.003;h/=2){ Node M; M.Sa=sa; M.Sb=sb; M.depth=0; M.skip=0; for(int i=0;i<4;i++){ double sm=c[i][0]+c[i][1]+c[i][2]; for(int k=0;k<3;k++)for(int a=0;a<3;a++) M.t[i].v[k][a]=c[i][a]/sm+h*((k==a?1.0:0.0)-1.0/3); }
      unsigned long long l0=nLPfail,v0=nVerFail; bool ok=try_node(M); fprintf(stderr,"h=%.4f -> %s   S now [%.4f,%.4f]  lpfail %d verfail %d\n",h,ok?"CLOSED":"open",M.Sa,M.Sb,(int)(nLPfail-l0),(int)(nVerFail-v0)); }
    return 0; }
  if(getenv("EST")){ estimate(N,atoi(getenv("EST"))); return 0; }
  visit(N);
  printf("R = %ld/%ld  part %d of %d\n",rn,rd,PART,PARTS);
  printf("nodes %llu  splits %llu  max depth %d\n",nNodes,nSplit,maxDepth);
  printf("leaves: dual %llu  tree %llu  column %llu  F %llu  corner %llu  grouping %llu  symmetry %llu\n",nDual,nTree,nCol,nF,nCorner,nGroupLeaf,nSym);
  printf("LP calls %llu  (no certificate %llu, rejected by the rigorous check %llu)\n",nLP,nLPfail,nVerFail);
  if(getenv("PROF")) fprintf(stderr,"cycles (1e9): cheap %.2f ratios %.2f members %.2f LP %.2f verify %.2f\n",TS[0]/1e9,TS[1]/1e9,TS[2]/1e9,TS[3]/1e9,TS[4]/1e9);
  if(LOGF) fclose(LOGF);
  printf("PASS\n");
  return 0;
}
