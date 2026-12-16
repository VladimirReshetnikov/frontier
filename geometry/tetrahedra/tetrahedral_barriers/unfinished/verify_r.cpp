// Enclosing tetrahedra. Direct contact planes and groupings, R=567/128.
// Based on verify.cpp from the supplied Enclosing tetrahedra, cube stability
// and cyclic symmetry. The direct contact tests and the signed correction
// are added here. There is no search cutoff that accepts an unfinished cell.
// Adapted from the supplied Tangent-weighted stars verifier (tv.cpp).
// Run with binary64 round-to-nearest, no fast math, no contraction.
// See the paper for the mathematical interpretation of each bound.
#ifdef __FAST_MATH__
#error Compile without fast math
#endif
#include <cfenv>
#include <limits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>

using namespace std;
typedef array<array<double,4>,4> Mat;
static const int OTH[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
static const int EI[6]={0,0,0,1,1,2}, EJ[6]={1,2,3,2,3,3};
static int eidx(int i,int j) {
  if (i>j) swap(i,j);
  if (i==0) return j-1;
  if (i==1) return j+1;
  return 5;
}
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
static void require(bool b) {
  if (!b) {
    fputs("FAIL: check or resource limit\n",stderr);
    abort();
  }
}
#ifndef TARGET_R
#define TARGET_R 4.4296875
#endif
static constexpr double R=TARGET_R;   // must be a dyadic rational (exact double)
static long long PARTS=1, PART=0;
static constexpr double LPSIZE=.16;
static FILE *samples=nullptr;

// A fast initial guess and Newton iteration. Only the final inequality is trusted.
static inline double cbrt_lo(double x) {
  require(x>1e-30 && x<1e40);
  uint64_t bits;
  memcpy(&bits,&x,8);
  bits=bits/3+0x2a9f789300000000ULL;
  double c;
  memcpy(&c,&bits,8);
  for (int k=0; k<3; k++)c=(2*c+x/(c*c))/3;
  c*=1-1e-13;
  if (!(c>0 && c*c*c*(1+1e-14)<x))c=cbrt(x)*(1-1e-12);
  require(c>1e-12 && c<1e15 && c*c*c*(1+1e-14)<x);
  return c;
}

// ---------------- trees ----------------
static int TREE[64][3][2];
static int NT=0;
static void build_trees() {
  for (int root=0; root<4; root++) {
    int oth[3];
    int n=0;
    for (int j=0; j<4; j++) if (j!=root) oth[n++]=j;
    for (int a=0; a<4; a++)for (int b=0; b<4; b++)for (int c=0; c<4; c++) {
      int par[4];
      par[root]=-1;
      int pp[3]={a,b,c};
      bool ok=true;
      for (int t=0; t<3; t++) {
        if (pp[t]==oth[t]) ok=false;
        par[oth[t]]=pp[t];
      }
      if (!ok) continue;
      for (int t=0; t<3&&ok; t++) {
        int v=oth[t];
        int steps=0;
        while (v!=root&&steps<5) {
          v=par[v];
          steps++;
        }
        if (v!=root) ok=false;
      }
      if (!ok) continue;
      for (int t=0; t<3; t++) {
        TREE[NT][t][0]=par[oth[t]];
        TREE[NT][t][1]=oth[t];
      }
      NT++;
    }
  }
}
// double evaluation; every term is positive, so the relative error of the value and of each
// gradient entry is below 1e-13 (at most 70 additions and 6 multiplications/divisions per path).
static double tree_val(const Mat&P, Mat*grad) {
  double q[4][4];
  for (int i=0; i<4; i++)for (int j=0; j<4; j++) q[i][j]=(i!=j)?1/P[i][j]:0;
  double v=0;
  if (grad) for (auto&r:*grad) r.fill(0);
  for (int t=0; t<64; t++) {
    const int(*tr)[2]=TREE[t];
    double a=q[tr[0][0]][tr[0][1]], b=q[tr[1][0]][tr[1][1]], c=q[tr[2][0]][tr[2][1]];
    double term=a*b*c;
    v+=term;
    if (grad) {
      (*grad)[tr[0][0]][tr[0][1]]-=term*a;
      (*grad)[tr[1][0]][tr[1][1]]-=term*b;
      (*grad)[tr[2][0]][tr[2][1]]-=term*c;
    }
  }
  return v;
}
// ---------------- groupings ----------------
struct Theta {
  double th[6][4];
};
static vector<array<int,6>> P65;
static void build_partitions() {
  array<int,6> lab{};
  for (int code=0; code<4096; code++) {
    int c=code;
    int used=0;
    bool ok=true;
    for (int e=0; e<6; e++) {
      int g=c&3;
      c>>=2;
      if (g>used) {
        ok=false;
        break;
      }
      if (g==used) used++;
      lab[e]=g;
    }
    if (ok&&used==4) P65.push_back(lab);
  }
}
// Signed determinant of the first three groups.  For Theta with entries in [0,1] and rows of Pi
// on the unit simplex every w[g][i] lies in [0,1]; the forward error of the double evaluation
// is below 1e-13 in absolute value (|a| <= 1, six products of three factors, about 40 operations).
static const double TERR=1e-12;
static inline double Tsigned(const Mat&P,const Theta&T) {
  double w[3][4];
  memset(w,0,sizeof w);
  for (int e=0; e<6; e++) {
    int s=EI[e], t=EJ[e];
    for (int g=0; g<3; g++) {
      double c=T.th[e][g];
      if (c!=0) {
        w[g][s]+=c*P[s][t];
        w[g][t]+=c*P[t][s];
      }
    }
  }
  double a[3][3];
  for (int g=0; g<3; g++) for (int k=0; k<3; k++) a[g][k]=w[g][k+1]-w[g][0];
  return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
}
struct Tri {
  double v[3][3];
};
struct Node {
  Tri t[4];
  int depth;
};
// T at the 81 vertex tuples (same quantity as Tsigned; |cv| <= 1, forward error below 1e-13)
static void T81(const Node&N,const Theta&T,double out[81]) {
  double cv[4][3][3];
  for (int i=0; i<4; i++) for (int k=0; k<3; k++) for (int g=0; g<3; g++) {
    double x=0;
    for (int a=0; a<3; a++) {
      double c=T.th[eidx(i,OTH[i][a])][g];
      if (c!=0) x+=c*N.t[i].v[k][a];
    }
    cv[i][k][g]=x;
  }
  for (int v=0; v<81; v++) {
    int k0=v%3,k1=(v/3)%3,k2=(v/9)%3,k3=v/27;
    double a[3][3];
    for (int g=0; g<3; g++) {
      double w0=cv[0][k0][g];
      a[g][0]=cv[1][k1][g]-w0;
      a[g][1]=cv[2][k2][g]-w0;
      a[g][2]=cv[3][k3][g]-w0;
    }
    out[v]=a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
  }
}
static Theta theta_group(int p) {
  Theta T;
  memset(&T,0,sizeof T);
  for (int e=0; e<6; e++) T.th[e][P65[p][e]]=1;
  return T;
}
// weighted star at m: groups 0,1,2 = triangle arcs (kl),(jl),(jk) plus remainders; group 3 = sum rho_t W_mt
static Theta theta_star(int m,const double rho[3],const int pat[3]) {
  Theta T;
  memset(&T,0,sizeof T);
  int j=OTH[m][0],k=OTH[m][1],l=OTH[m][2];
  T.th[eidx(k,l)][0]=1;
  T.th[eidx(j,l)][1]=1;
  T.th[eidx(j,k)][2]=1;
  for (int a=0; a<3; a++) {
    int t=OTH[m][a];
    int e=eidx(m,t);
    T.th[e][3]+=rho[a];
    T.th[e][pat[a]]+=1-rho[a];
  }
  return T;
}
// f = 1 - sum of the six pair products; forward error below 1e-14
static const double FERR=1e-13;
static inline double fval(const Mat&P) {
  double s=0;
  for (int e=0; e<6; e++) s+=P[EI[e]][EJ[e]]*P[EJ[e]][EI[e]];
  return 1-s;
}

// ---------------- small LP:  max g.p  s.t.  A p <= 1 (m rows), p >= 0; returns duals of the rows ----------------
static const int LPM=30, LPN=300;
static thread_local double LT[LPM+1][LPN+LPM+1];
// columns are given as col[c][0..m-1]
static bool solve_lp(int m,int n,double col[][LPM],double*dual,double&obj) {
  int W=n+m+1;
  for (int r=0; r<=m; r++) for (int c=0; c<W; c++) LT[r][c]=0;
  for (int r=0; r<m; r++) {
    for (int c=0; c<n; c++) LT[r][c]=col[c][r];
    LT[r][n+r]=1;
    LT[r][n+m]=1;
  }
  for (int c=0; c<n; c++) LT[m][c]=-1;
  for (int it=0; it<500; it++) {
    int pc=-1;
    double best=-1e-10;
    for (int c=0; c<n+m; c++) if (LT[m][c]<best) {
      best=LT[m][c];
      pc=c;
    }
    if (pc<0) break;
    int pr=-1;
    double br=1e300;
    for (int r=0; r<m; r++) if (LT[r][pc]>1e-11) {
      double ratio=LT[r][n+m]/LT[r][pc];
      if (ratio<br-1e-14) {
        br=ratio;
        pr=r;
      }
    }
    if (pr<0) return false;
    double pv=1/LT[pr][pc];
    for (int c=0; c<W; c++) LT[pr][c]*=pv;
    for (int r=0; r<=m; r++) if (r!=pr) {
      double f=LT[r][pc];
      if (f!=0) {
        for (int c=0; c<W; c++) LT[r][c]-=f*LT[pr][c];
      }
    }
  }
  for (int r=0; r<m; r++) dual[r]=LT[m][n+r];
  obj=LT[m][n+m];
  return true;
}

// ---------------- nodes ----------------
static thread_local unsigned long long nNodes=0,nSym=0,nCol=0,nTree=0,nCorner=0,nGroupLeaf=0,nDual=0,nSplit=0,nLP=0,nVerFail=0,nExtra=0;
static thread_local int maxDepth=0;
struct Member {
  int kind;
  int m;
  double rho[3];
  Theta th;
};

static bool try_node(const Node&N) {
  static thread_local Mat PV[81];
  for (int v=0; v<81; v++) {
    int c=v;
    for (int i=0; i<4; i++) {
      int k=c%3;
      c/=3;
      PV[v][i][i]=0;
      for (int a=0; a<3; a++) PV[v][i][OTH[i][a]]=N.t[i].v[k][a];
    }
  }
  Mat lo,hi,cen;
  for (int i=0; i<4; i++) {
    lo[i][i]=hi[i][i]=cen[i][i]=0;
    for (int a=0; a<3; a++) {
      int j=OTH[i][a];
      double l=1e300,h=-1e300,s=0;
      for (int k=0; k<3; k++) {
        double x=N.t[i].v[k][a];
        l=min(l,x);
        h=max(h,x);
        s+=x;
      }
      lo[i][j]=l;
      hi[i][j]=h;
      double c=s/3;
      if (c<l) c=l;
      if (c>h) c=h;
      cen[i][j]=c;
    }
  }
  // --- symmetry: a canonical representative has Pi_01 >= every entry and Pi_02 >= Pi_03
  {
    double mx=0;
    for (int i=0; i<4; i++)for (int j=0; j<4; j++) if (i!=j) mx=max(mx,lo[i][j]);
    if (hi[0][1]<mx || hi[0][2]<lo[0][3]) {
      nSym++;
      return true;
    }
  }
  // --- an entry identically zero is impossible
  for (int i=0; i<4; i++)for (int j=0; j<4; j++) if (i!=j && hi[i][j]<=0) {
    nTree++;
    return true;
  }
  // The reciprocal tree sum has a linear upper support at the centroids.
  double plane[81];
  double width=0,lomin=1;
  for (int i=0; i<4; i++)for (int j=0; j<4; j++)if (i!=j) {
    width=max(width,hi[i][j]-lo[i][j]);
    lomin=min(lomin,lo[i][j]);
    if (!(cen[i][j]>1e-8))return false;
  }
  double ahigh=0;
  {
    Mat g0;
    double t0=tree_val(cen,&g0);
    double coeff=(R/cbrt_lo(t0/64))/(3*t0);
    double tmp[4][3];
    for (int i=0; i<4; i++)for (int a=0; a<3; a++) {
      double s=0;
      for (int b=0; b<3; b++)s-=N.t[i].v[a][b]*g0[i][OTH[i][b]];
      tmp[i][a]=s*coeff*(1+1e-10);
    }
    for (int v=0; v<81; v++) {
      plane[v]=tmp[0][v%3]+tmp[1][v/3%3]+tmp[2][v/9%3]+tmp[3][v/27];
      ahigh=max(ahigh,plane[v]);
    }
  }
  if (ahigh<1) {
    nTree++;
    return true;
  }
  double cs=0;
  for (int j=0; j<4; j++) {
    double m2=0;
    for (int i=0; i<4; i++)m2=max(m2,lo[i][j]);
    cs+=m2;
  }
  if (cs>1+3*ahigh/R+1e-9) {
    nCol++;
    return true;
  }
  bool small=width<=LPSIZE&&lomin>=.04;
  static thread_local double Dl[24][81];
  double Tv[81];
  vector<Member> mem;
  mem.reserve(10);
  int plainIdx[4]={-1,-1,-1,-1};
  int p1=0;
  double b1=-1;
  for (int p=0; p<65; p++) {
    double d=fabs(Tsigned(cen,theta_group(p)));
    if (d>b1) {
      b1=d;
      p1=p;
    }
  }
  // Either close the whole cell or retain this member for the LP.
  auto insert=[&](Member &A)->int {
    double tc=Tsigned(cen,A.th);
    if (!small && fabs(tc)<.98/27)return 0;
    double sgn=tc>=0?1:-1;
    T81(N,A.th,Tv);
    bool pass=true;
    int c=mem.size();
    for (int v=0; v<81; v++) {
      double d=sgn*Tv[v]-TERR,a=plane[v];
      if (!(d>1e-20))return 0;
      if (27*d<=a*a*a+1e-10) {
        pass=false;
        if (!small)return 0;
      }
      Tv[v]=d;
    }
    if (pass)return 1;
    if (A.kind==1)plainIdx[A.m]=c;
    for (int v=0; v<81; v++)Dl[c][v]=3*cbrt_lo(Tv[v])*(1-1e-13);
    mem.push_back(A);
    return 0;
  };
  Member A={};
  A.kind=0;
  A.m=-1;
  A.th=theta_group(p1);
  if (insert(A)) {
    nGroupLeaf++;
    return true;
  }
  for (int m=0; m<4; m++) {
    Member B={};
    B.kind=1;
    B.m=m;
    int pat[3]={0,0,0};
    for (int t=0; t<3; t++)B.rho[t]=1;
    B.th=theta_star(m,B.rho,pat);
    if (insert(B)) {
      nCorner++;
      return true;
    }
  }
  if (!small)return false;
  static thread_local double fV[81];
  double fmin=1,fmax=-1;
  for (int v=0; v<81; v++) {
    double f=fval(PV[v]);
    fV[v]=f;
    fmin=min(fmin,f);
    fmax=max(fmax,f);
  }
  fmin-=FERR;
  fmax+=FERR;
  if (fmin<.05)return false;
  static thread_local double qv[4][3][3][81];
  bool rat[4];
  double q0c[4][3][3];
  const int power[4]={1,3,9,27};
  for (int m=0; m<4; m++) {
    rat[m]=false;
    if (plainIdx[m]<0) continue;
    // Enclose h=(J-1)/(2B) at 24 combinations.
    // The three incoming variables lie in independent intervals.
    double low=1,high=0,r[3],c[3],h0=-1,b0=0,ys[3];
    for (int a=0; a<3; a++) {
      int k=OTH[m][a];
      r[a]=cen[m][k];
      c[a]=cen[k][m];
      h0+=r[a]/c[a];
      b0+=1/c[a];
    }
    h0/=2*b0;
    for (int j=0; j<8; j++) {
      double q[3],b=0;
      for (int a=0; a<3; a++) {
        int k=OTH[m][a];
        q[a]=1/((j>>a)&1?hi[k][m]:lo[k][m]);
        b+=q[a];
      }
      for (int v=0; v<3; v++) {
        double h=-1;
        for (int a=0; a<3; a++)h+=q[a]*N.t[m].v[v][a];
        h/=2*b;
        low=min(low,h);
        high=max(high,h);
      }
    }
    low=max(0.,low-1e-11);
    high+=1e-11;
    bool ok=true;
    for (int a=0; a<3; a++) {
      if (high>=.99*lo[m][OTH[m][a]])ok=false;
      ys[a]=(1-h0/r[a])/c[a];
    }
    if (!ok)continue;
    rat[m]=true;
    for (int t=0; t<3; t++)for (int u=0; u<3; u++)if (t!=u) {
      int i=OTH[m][t],j=OTH[m][u];
      q0c[m][t][u]=ys[t]/ys[u];
      // Row part of the ratio minorant by completing a square.
      double z[3]={1e90,1e90,1e90};
      for (double h: {
        low,high
      }
      ) {
        double a=sqrt(1-h/r[t])/(1-h/r[u]);
        for (int k=0; k<3; k++) {
          double x=N.t[m].v[k][t],y=N.t[m].v[k][u];
          double yt=1-h/x, yu=1-h/r[u]+h*(y-r[u])/(r[u]*r[u]);
          z[k]=min(z[k],2*a*sqrt(yt)-a*a*yu-1.e-8*(1+a*a*(1+fabs(yu))));
        }
      }
      // Independent incoming rows. Use the tangent to the reciprocal.
      double mid=(lo[i][m]+hi[i][m])*.5;
      for (int v=0; v<81; v++) {
        double w=z[v/power[m]%3];
        double l=PV[v][i][m],d=PV[v][j][m];
        double f=(2*mid-l)/(mid*mid);
        qv[m][t][u][v]=w*d*f-1e-8*(1+fabs(w*d)/mid);
      }
    }
  }
  // members: weighted stars and groupings
  static thread_local double sv[24][3][81];
  // savings minorant of member c on its t-th star arc at vertex v
  for (int m=0; m<4; m++) if (rat[m]) {
    int c=plainIdx[m];
    for (int v=0; v<81; v++) for (int t=0; t<3; t++) {
      double x=1;
      for (int u=0; u<3; u++) if (u!=t) x=min(x,qv[m][t][u][v]);
      sv[c][t][v]=x;
    }
    int M=0;
    {
      double best=-1;
      for (int t=0; t<3; t++) {
        double x=1;
        for (int u=0; u<3; u++) if (u!=t) x=min(x,q0c[m][t][u]);
        if (x>best) {
          best=x;
          M=t;
        }
      }
    }
    do {
      Member A={};
      A.kind=2;
      A.m=m;
      bool all1=true;

      for (int t=0; t<3; t++) {
        double rr=(t==M)?1.0:min(1.0,q0c[m][t][M]);
        if (!(rr>0)) rr=0;
        A.rho[t]=ldexp(floor(ldexp(rr,30)),-30);
        require(A.rho[t]>=0&&A.rho[t]<=1);
        if (rr<1) all1=false;
      }
      if (all1) continue;
      double best=-1;
      int bp[3]={0,0,0};
      for (int pc=0; pc<9; pc++) {
        int pat[3]={};
        pat[(M+1)%3]=pc%3;
        pat[(M+2)%3]=pc/3;
        Theta T=theta_star(m,A.rho,pat);
        double d=fabs(Tsigned(cen,T));
        if (d>best) {
          best=d;
          memcpy(bp,pat,sizeof bp);
        }
      }
      A.th=theta_star(m,A.rho,bp);
      int cidx=mem.size();
      if (insert(A)) {
        nGroupLeaf++;
        return true;
      }
      if ((int)mem.size()==cidx)continue;
      for (int v=0; v<81; v++) for (int t=0; t<3; t++) {
        double x=A.rho[t];
        for (int u=0; u<3; u++) if (u!=t) {
          double q=qv[m][t][u][v];
          double p=A.rho[u]*q;
          p=(p>=0)?p*(1-1e-15):p*(1+1e-15);
          x=min(x,p);
        }
        sv[cidx][t][v]=x;
      }
    }while (false);
  } else if (plainIdx[m]>=0) {
    int c=plainIdx[m];
    for (int v=0; v<81; v++) for (int t=0; t<3; t++) sv[c][t][v]=0;
    mem[c].kind=3;
  }
  // A is an upper support plane for R/S. Construct seven tests (six edges plus 1/2).
  int n=mem.size();
  if (n==0)return false;
  double cv0[81];
  double cl=1000,ch=-1000;
  double f0=(fmin+fmax)*.5;
  {
    for (int v=0; v<81; v++) {
      double a=plane[v];
      if (!(a>.5&&a<5))return false;
      double u=fV[v]+FERR+f0;
      double c=a-R*u*u/(4*f0*a)-1e-10;
      cv0[v]=c;
      cl=min(cl,c);
      ch=max(ch,c);
    }
  }
  // precompute uncorrected margins and then corrections
  static thread_local double dataV[7][24][81];
  for (int k=0; k<n; k++) {
    for (int e=0; e<7; e++)for (int v=0; v<81; v++)dataV[e][k][v]=Dl[k][v]-plane[v]+(e==6?.5*cv0[v]:0.);
    if (mem[k].kind!=1&&mem[k].kind!=2)continue;
    int m=mem[k].m;
    for (int t=0; t<3; t++) {
      int e=eidx(m,OTH[m][t]);
      double l=1,h=0;
      for (int v=0; v<81; v++) {
        l=min(l,sv[k][t][v]);
        h=max(h,sv[k][t][v]);
      }
      if (l<0)continue;
      // The multiplier and translation in the covariance inequality are free.
      double fac=clamp((ch-cl+1e-6)/(h-l+1e-6),.001,100.);
      double shift=(fac*(h+l)+ch+cl)*.5;
      for (int v=0; v<81; v++) {
        double a=sv[k][t][v],b=cv0[v],z=fac*a+b-shift;
        dataV[e][k][v]+=a*b-.25*z*z/fac;
      }
    }
  }
  // Extra tetrahedra using one exact contact plane and three edge planes.
  // Each is a new column for the certificate LP.
  int contact[24]={};
  double factor[24]={},slope[24]={};
  if(width<=.08 && lomin>=.12){
    double maxd=1;
    for(int k=0;k<n;k++)maxd=max(maxd,*min_element(Dl[k],Dl[k]+81));
    const double Smax=R/maxd+1e-10;
    double amin=*min_element(plane,plane+81);
    // Gap from the vertex lower approximations of C.
    double range=(fmax-fmin)*.5+2*f0*(ahigh-amin)/amin+1.e-10;
    double gap=R*range*range/(4*f0*amin)+1.e-8;
    for(int m=0;m<4;m++){
      double low=3,high=3;
      for(int i:OTH[m]){
        low+=1/hi[i][m];high+=1/lo[i][m];
      }
      low=1/low+1e-11;high=1/high-1e-11;
      // Enclose w at both ends of the common reciprocal interval.
      double w[3][3][2][2];
      for(int a=0;a<3;a++){
        int i=OTH[m][a];double mid=(lo[m][i]+hi[m][i])*.5;
        for(int k=0;k<3;k++){
          double r=N.t[m].v[k][a];
          for(int l=0;l<2;l++){
            double d=l?low:high;
            w[k][a][l][0]=1+((2*mid-r)/(mid*mid)-3)*d;
            w[k][a][l][1]=1+(1/r-3)*d;
          }
        }
      }
      // Lower and upper Cramer numerators and the evaluation offsets.
      int V[3];
      double X[3][81],B[3][81],prod[81],Z[81];
      bool ok=true;
      double sum=0;
      for(int v=0;v<81;v++){prod[v]=1;Z[v]=fV[v];}
      for(int a=0;a<3 && ok;a++){
        int i=OTH[m][a],j=OTH[m][(a+1)%3],k=OTH[m][(a+2)%3];
        V[a]=eidx(i,j);
        for(int v=0;v<81;v++){
          const auto &p=PV[v];
          double x=p[m][i]*p[i][j]+p[m][j]*p[j][i]-p[i][j]*p[j][i];
          if(x<1e-10){ok=false;break;}
          X[a][v]=x;
          auto &t=w[v/power[m]%3];
          double A=p[j][k]*p[k][i],D=p[i][k]*p[k][j],F=p[i][k]*p[j][k];
          double b1=10,b2=-10;
          for(int l=0;l<2;l++){
            b1=min(b1,A*t[a][l][0]+D*t[(a+1)%3][l][0]-F*t[(a+2)%3][l][1]);
            b2=max(b2,A*t[a][l][1]+D*t[(a+1)%3][l][1]-F*t[(a+2)%3][l][0]);
          }
          b1-=1e-11;b2+=1e-11;
          if(!(b1>.002&&b2<1)){ok=false;break;}
          B[a][v]=b2;sum+=b2;
          prod[v]*=b1;
          if(!a)prod[v]*=p[i][j]*p[j][k]*p[k][i]+p[i][k]*p[k][j]*p[j][i];
        }
      }
      if(!ok)continue;
      // Upper bound products of expectations by squared residuals.
      double mult=243/sum;
      if(!(mult>=1&&mult<=30))continue;
      for(int a=0;a<3;a++){
        double l=100,h=0,u=100,y=0;
        for(int v=0;v<81;v++){
          double b=B[a][v]*=mult;
          l=min(l,b);h=max(h,b);u=min(u,X[a][v]);y=max(y,X[a][v]);
        }
        double f=clamp((y-u+1e-6)/(h-l+1e-6),.001,100.);
        double shift=(f*(l+h)-u-y)*.5;
        for(int v=0;v<81;v++){
          double b=B[a][v],x=X[a][v],z=f*b-x-shift;
          Z[v]-=x*b+.25*z*z/f;
        }
      }
      // Linearize the 4/3 power of the four-variable geometric mean.
      double root[81],avg=0;
      for(int v=0;v<81;v++){
         root[v]=sqrt(sqrt(prod[v]));
         avg+=root[v];
      }
      double q=cbrt(avg/81);
      if(!(q>.001&&q<2))continue;
      for(int v=0;v<81;v++){
         double d=mult*q*(4*root[v]-q*q*q);
         double z=d-plane[v]+min(3*Z[v],Smax*Z[v])-1.e-7;
         for(int e=0;e<7;e++)dataV[e][n][v]=z+(e==6?.5:1.)*cv0[v];
      }
      // The new savings coefficient 1-b may be negative.
      for(int a=0;a<3;a++){
        int e=V[a];double l=1,h=0;
        for(int v=0;v<81;v++){
          l=min(l,B[a][v]);h=max(h,B[a][v]);
        }
        double f=clamp((ch-cl+1e-6)/(h-l+1e-6),.001,100.);
        double shift=(f*(l+h)-cl-ch)*.5;
        for(int v=0;v<81;v++){
          double b=B[a][v],c=cv0[v],z=f*b-c-shift;
          dataV[e][n][v]-=c*b+.25*z*z/f+max(0.,b-1)*gap;
        }
      }
      contact[n]=m;
      factor[n]=mult;
      slope[n]=q;
      n++;
    }
  }

  // Constraint generation only proposes the weights x.
  nLP++;
  static thread_local double colm[LPN][LPM];
  int nr=0;
  auto addrow=[&](int e,int v) {
    for (int k=0; k<n; k++)colm[nr][k]=dataV[e][k][v]+10.;
    nr++;
  };
  double x[LPM]={};
  for (int k=0; k<n; k++)if (k>=int(mem.size())||mem[k].kind==1||mem[k].kind==2)x[k]=1.;
  bool found=false;
  for (int step=0; step<16; step++) {
    double worst=1e20;
    bool impossible=false;
    for (int e=0; e<7; e++) {
      alignas(64) double a[81]={};
      for (int k=0; k<n; k++)if (x[k]>0)for (int v=0; v<81; v++)a[v]+=x[k]*dataV[e][k][v];
      double w=1e20;
      int v0=0;
      for (int v=0; v<81; v++)if (a[v]<w) {
        w=a[v];
        v0=v;
      }
      worst=min(worst,w);
      if (w<1.e-7||!step) {
        bool possible=false;
        for (int k=0; k<n; k++)if (dataV[e][k][v0]>1.e-8)possible=true;
        if (!possible) {
          impossible=true;
          break;
        }
        addrow(e,v0);
      }
    }
    if (impossible)break;
    if (worst>1e-7) {
      found=true;
      break;
    }
    double dual[LPM],obj;
    if (!solve_lp(n,nr,colm,dual,obj))break;
    double sum=0;
    for (int k=0; k<n; k++)sum+=dual[k];
    if (!(sum>0&&1/sum>10.0000001))break;
    for (int k=0; k<n; k++)x[k]=max(0.,dual[k]/sum);
  }
  if (!found) {
    return false;
  }
  require(n<=13 && nr<=112);
  // Validate weights then check all 7 x 81 inequalities.
  double sum=0;
  for (int k=0; k<n; k++) {
    if (!(x[k]>=0&&x[k]<10))return false;
    sum+=x[k];
  }
  for (int e=0; e<7; e++)for (int v=0; v<81; v++) {
    double z=0;
    for (int k=0; k<n; k++)z+=x[k]*dataV[e][k][v];
    if (!(z>5e-8*sum && sum>0)) {
      nVerFail++;
      return false;
    }
  }
  // Sample format: row vertices, list of members with multipliers,
  // the shape of each grouping and a 3-bit mask for any discarded coefficients.
  // For a contact, marker (4+m) is followed by the normalization and slope.
  if(samples && (nDual%150000)==0) {
#pragma omp critical
    {
      fprintf(samples,"%d %d",N.depth,n);
      for (auto &t:N.t)for (auto &v:t.v)for (double a:v)fprintf(samples," %a",a);
      for (int k=0; k<n; k++) {
        if(k>=int(mem.size())){
          fprintf(samples," %a %d 0 %a %a",x[k],4+contact[k],factor[k],slope[k]);
          continue;
        }
        int m=(mem[k].kind==1||mem[k].kind==2)?mem[k].m:-1,mask=0;
        if (m>=0)for (int t=0; t<3; t++)if (*min_element(sv[k][t],sv[k][t]+81)>=0)mask|=(1<<t);
        fprintf(samples," %a %d %d",x[k],m,mask);
        for (auto &r:mem[k].th.th)for (double a:r)fprintf(samples," %a",a);
      }
      fputs("\n",samples);
    }
  }
  for(int k=mem.size();k<n;k++)if(x[k]>0){nExtra++;break;}
  nDual++;
  return true;
}
// Cells at depth CUT are handed to a parallel work queue once, in traversal order.
static constexpr int CUT=23;
static vector<Node> tasks;
static void visit(const Node& N, bool front) {
  if (front && N.depth==CUT) {
    tasks.push_back(N);
    return;
  }
  nNodes++;
  maxDepth=max(maxDepth,N.depth);
  if (try_node(N)) return;
  if(N.depth>=95){for(auto&t:N.t)fprintf(stderr,"%.9f %.9f %.9f\n",t.v[0][0],t.v[0][1],t.v[0][2]); abort();}
  // Verify that each midpoint is exact before using it.
  for (auto &t:N.t)for (auto &v:t.v)for (double a:v)
  require(ldexp(a,45)==floor(ldexp(a,45)));
  double best=-1;
  int i0=-1,a0=-1,b0=-1;
  for (int i=0; i<4; i++)for (int a=0; a<3; a++)for (int b=a+1; b<3; b++) {
    double d=0;
    for (int k=0; k<3; k++) {
      double u=N.t[i].v[a][k]-N.t[i].v[b][k];
      d+=u*u;
    }
    if (d>best*(1+1e-12)) {
      best=d;
      i0=i;
      a0=a;
      b0=b;
    }
  }
  require(best>0 && i0>=0);
  Node A=N,B=N;
  A.depth=B.depth=N.depth+1;
  for (int k=0; k<3; k++) {
    double mid=(N.t[i0].v[a0][k]+N.t[i0].v[b0][k])/2;
    A.t[i0].v[b0][k]=mid;
    B.t[i0].v[a0][k]=mid;
  }
  nSplit++;
  // A second level of parallelism handles the few very large subtrees.
  if (!front && (N.depth==32 || N.depth==40)) {
#pragma omp task firstprivate(A)
    { visit(A,false); }
    visit(B,false);
  } else {
    visit(A,front);
    visit(B,front);
  }
}
int main(int argc,char **argv) {
  require(argc<=2);
  if(getenv("PARTS")){ PARTS=atoll(getenv("PARTS")); PART=atoll(getenv("PART")); require(PARTS>=1 && PART>=0 && PART<PARTS); }
  if (argc==2) {
    samples=fopen(argv[1],"w");
    require(samples!=nullptr);
  }
  require(fegetround()==FE_TONEAREST);
  build_trees();
  build_partitions();
  require(NT==64 && P65.size()==65);
  Node root{};
  for (int i=0; i<4; i++)for (int a=0; a<3; a++)root.t[i].v[a][a]=1;
  root.t[0]=Tri{{{1,0,0},{.5,.5,0},{.3125,.34375,.34375}}};
  visit(root,true);
  fprintf(stderr,"Queued %zu subtrees\n",tasks.size());
  long long done=0;
  unsigned long long counts[11]={};
  int deepest=0;
#pragma omp parallel
  {
    require(fegetround()==FE_TONEAREST);
#pragma omp for schedule(dynamic,1)
    for (long long i=0; i<(long long)tasks.size(); i++) {
      if(i%PARTS!=PART) continue;
      visit(tasks[i],false);
      long long n;
#pragma omp atomic capture
      n=++done;
      if (n%10000==0)fprintf(stderr,"%lld of %zu subtrees finished\n",n,tasks.size());
    }
#pragma omp critical
    {
      unsigned long long v[]={nNodes,nSplit,nSym,nTree,nCol,nCorner,nGroupLeaf,nDual,nLP,nVerFail,nExtra};
      for (int j=0; j<11; j++)counts[j]+=v[j];
      deepest=max(deepest,maxDepth);
    }
  }
  if (samples)require(fclose(samples)==0);
  long long expect=0; for(long long i=0;i<(long long)tasks.size();i++) if(i%PARTS==PART) expect++;
  require(done==expect);
  unsigned long long leaves=0;
  for (int j=2; j<=7; j++)leaves+=counts[j];
  if(PARTS==1){ require(counts[0]==2*counts[1]+1); require(leaves==counts[1]+1); }
  else { // nodes = bisections + leaves + (queued subtrees not visited in this part)
    require(counts[0]+((long long)tasks.size()-expect)==2*counts[1]+1); require(leaves+((long long)tasks.size()-expect)==counts[1]+1); }
  const char *names[]={"Nodes","Bisections","Symmetry","Tree","Column","Corner","Other single","Dual","LP calls","Rejected","Using contact"};
  printf("Target R = %a = %.10f   part %lld of %lld   queued %zu\n",R,R,PART,PARTS,tasks.size());
  for (int j=0; j<11; j++)printf("%-17s%12llu\n",names[j],counts[j]);
  printf("Maximum depth    %12d\n",deepest);
  printf("Cut at depth %d   %12lld\n",CUT,done);
  fflush(stdout);
  puts("PASS");
}
