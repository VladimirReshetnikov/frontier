// EXPLORATION TOOL, not used in any statement of the paper.
// Combines the models of symverify2.cpp (with adaptive vertex states) with the row bounds of the endpoint report [E].
// 'explore_combined point s0 [.. s5]' prints the three lower bounds at one sigma; 'explore_combined search N seed' runs a local search.
// No branch-and-bound run of this program was completed.
// Certified branch-and-bound for the centrally symmetric case.
// Proves:  3 + S + sum_e G_e >= R  for every sigma in [0,1]^6 admitted by the tilted tests, where G_e is bounded below by
// Lemma (penalty) and Lemma (tilted tests) of the paper.  All arithmetic is integer fixed point in units 2^-40 with
// directed rounding (every quantity is rounded in the direction that weakens the conclusion).
// usage: symverify R_num R_den [threads]      (e.g. symverify 503 100)
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <atomic>
#include <omp.h>
typedef long long I; typedef __int128 W; typedef unsigned __int128 UW;
static const int SH=40; static const I ONE=(I)1<<SH;
static inline I mulU(I a,I b){ W p=(W)a*b; return (I)((p+(((W)1<<SH)-1))>>SH); }   // ceil(a*b/2^40), a,b>=0
static inline I mulD(I a,I b){ W p=(W)a*b; return (I)(p>>SH); }                      // floor, a,b>=0
static inline I ratU(I x,I num,I den){ W p=(W)x*num; return (I)((p+den-1)/den); }     // ceil(x*num/den), x>=0
static inline I ratD(I x,I num,I den){ W p=(W)x*num; return (I)(p/den); }             // floor(x*num/den), x>=0
// tilts eta_j = K[j]/32 ; d_j = (64-K)/64 ; u_j = eta/d = 2K/(64-K) ; b_j = (64+K)/64
static const int K[]={6,10,13,16,18,20,21,22,23,24,26,28,32,38,46}; static const int J=sizeof(K)/sizeof(K[0]);
static I Cm[J];                  // lower bounds for c(eta_j) = 3 (2 b^2)^{1/3} - 3 - eta
static const int EP[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
static int USE2=1; static I RT, MINW=ONE>>22; static std::atomic<long long> nleaf2(0), nleaf3(0); static std::atomic<long long> nboxes(0), nleaf(0), nempty(0), nsym(0), nfail(0); static std::atomic<int> maxdepth(0);
static void init(){
  for(int j=0;j<J;j++){ // largest x with x^3 <= 2 b^2 * 2^120 = (64+K)^2 * 2^109
    UW target=(UW)(64+K[j])*(64+K[j])<<109; UW lo=0,hi=(UW)1<<42;
    while(hi-lo>1){ UW mid=(lo+hi)/2; if(mid*mid*mid<=target) lo=mid; else hi=mid; }
    Cm[j]=3*(I)lo-3*ONE-(I)K[j]*(ONE/32); } }
struct Arc{ I sig; I eps[J]; I th[J]; };       // upper bounds: sigma^+, eps_j^+, theta_j^+ = sigma^+/u_j
static inline I pen(const Arc&a,I d){ I p=mulU(d,a.sig); for(int j=0;j<J;j++){ I q=mulU(a.eps[j],std::max(d,a.th[j])); if(q<p)p=q; } return p; }
static int cands(const Arc&a,I Wd,I*out){ // approximate breakpoints of d -> min(d sig, min_j eps_j max(d,theta_j)); theta decreasing in j
  int n=0; for(int j=0;j<J;j++) out[n++]=a.th[j];
  // interval j (j=0..J): theta_j <= d <= theta_{j-1} (theta_{-1}=inf, theta_J=0): pen = min(a*d, C), C=min_{j'<j} eps theta, a=min(sig,min_{j'>=j} eps)
  I suf[J+1]; suf[J]=a.sig; for(int j=J-1;j>=0;j--) suf[j]=std::min(suf[j+1],a.eps[j]);
  W C=(W)1<<100;
  for(int j=0;j<=J;j++){ if(j>0){ W kk=(W)a.eps[j-1]*a.th[j-1]; if(kk<C) C=kk; }
    if(j>0 && suf[j]>0){ W x=C/suf[j]; if(x<=(W)Wd) out[n++]=(I)x; } }
  return n; }
static bool evalbox(const I*lo,const I*hi,I&phi){   // returns false if the box contains no admissible sigma; else phi = lower bound
  I Shi=0; for(int e=0;e<6;e++) Shi+=hi[e];
  I Smhi[4]={0,0,0,0}; for(int e=0;e<6;e++){ Smhi[EP[e][0]]+=hi[e]; Smhi[EP[e][1]]+=hi[e]; }
  I tot=3*ONE; for(int e=0;e<6;e++) tot+=lo[e];
  const I DEL=1024;
  for(int e=0;e<6;e++){ Arc a[2]; I sp=hi[e], sm=lo[e];
    for(int side=0;side<2;side++){ int m=EP[e][1-side];        // arc at the end EP[e][side]; tests at the star m
      I A0=Shi-Smhi[m], B0=Smhi[m]-hi[e];                      // sum over pairs not containing m ; over the other two pairs at m
      a[side].sig=sp;
      for(int j=0;j<J;j++){ I L=A0+ratU(B0,K[j],64)-ratD(sm,K[j],64)-Cm[j];   // upper bound of Lambda_{m i}(eta_j)
        if(L<0) return false;
        a[side].eps[j]=std::min(sp,ratU(L,64,64-K[j]));
        a[side].th[j]=ratU(sp,64-K[j],2*K[j]); } }
    I Am=std::min(mulD(sm,ONE-sm),mulD(sp,ONE-sp)), Wd=ONE-sm+2;      // A^- <= sigma(1-sigma) ; slope budget d_i+d_m <= 1-sigma^- (+rounding)
    I cd[4*J+8]; int n=cands(a[0],Wd,cd); I tmp[2*J+4]; int n2=cands(a[1],Wd,tmp); for(int q=0;q<n2;q++) cd[n++]=Wd-tmp[q]; cd[n++]=0; cd[n++]=Wd;
    I best=0; for(int q=0;q<n;q++){ I d=cd[q]; if(d<0||d>Wd) continue; I v=pen(a[0],d+DEL)+pen(a[1],Wd-d+DEL); if(v>best)best=v; if(best>=Am) break; }
    if(best<Am) tot+=Am-best; }
  phi=tot; return true; }

// ---------------- double-tilt star tests at p = 1/2 (tilt u = 1) ----------------
// drops e_{a m} = sigma_{am} - D_{am}(1) of the three arcs pointing to the vertex m satisfy  e_a + e_a' <= kappa_{m;aa'} = S - 1 - sigma_am - sigma_a'm.
static const int NB[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
static const int PI[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
static const int MAXS=160, NGR=256, CST=16; static const I U64=ONE/64;
static const I HL0[]={0,2*U64,4*U64,8*U64,16*U64,32*U64,64*U64,256*U64}; static const int NL0=7;   // initial (coarse) partition of t >= 0
static const I DMIN=ONE/2048;                                                                     // finest width of a t-interval
struct VD{ I E[3],bU[3],bD[3]; };
struct ST{ int a; I tlo,thi; I Ev[3]; };
struct VS{ int n; ST s[MAXS]; I Emax[3]; };
static bool vdata(const I*hi,I Shi,int m,VD&v){   // false: no admissible drops (box empty)
  I kap[3],B2;
  for(int r=0;r<3;r++){ int s=(r+1)%3,t=(r+2)%3; kap[r]=Shi-hi[PI[m][NB[m][s]]]-hi[PI[m][NB[m][t]]]-ONE; if(kap[r]<0) return false; }
  for(int r=0;r<3;r++){ int s=(r+1)%3,t=(r+2)%3; v.E[r]=std::min(hi[PI[m][NB[m][r]]],std::min(kap[s],kap[t])); B2=kap[s]+kap[t]-kap[r];
    v.bD[r]=B2>=0?B2/2:-((-B2+1)/2); v.bU[r]=B2>=0?(B2+1)/2:-((-B2)/2); }
  return true; }
static bool mkstate(const VD&v,int a,I tlo,I thi,ST&s){   // the state "the largest excess e_r - beta_r is attained at r=a and lies in [tlo,thi]"
  if(v.bD[a]+tlo>v.E[a]) return false; s.a=a; s.tlo=tlo; s.thi=thi;
  for(int r=0;r<3;r++){ s.Ev[r]= r==a ? std::min(v.E[r],v.bU[r]+thi) : std::min(v.E[r],v.bU[r]-tlo); if(s.Ev[r]<0) return false; }
  return true; }
static void prune(VS&v){ int n=0;                 // drop dominated states; recompute Emax
  for(int p=0;p<v.n;p++){ bool dom=false;
    for(int q=0;q<v.n&&!dom;q++) if(q!=p){ bool ge=true,eq=true; for(int r=0;r<3;r++){ if(v.s[q].Ev[r]<v.s[p].Ev[r]) ge=false; if(v.s[q].Ev[r]!=v.s[p].Ev[r]) eq=false; }
      if(ge && (!eq || q<p)) dom=true; }
    if(!dom) v.s[n++]=v.s[p]; }
  v.n=n; for(int r=0;r<3;r++){ v.Emax[r]=0; for(int p=0;p<n;p++) v.Emax[r]=std::max(v.Emax[r],v.s[p].Ev[r]); } }
struct PairT{ I sp,Am,Wd; I t[NGR+1],b0[NGR+1],b1[NGR+1]; };
static inline I cellub(const PairT&P,I E0,I E1,int k0,int k1){ // bound for split d in [t_k0,t_k1]
  I p0=std::min(P.b0[k1],mulU(E0,std::max(P.t[k1],P.sp))), p1=std::min(P.b1[k0],mulU(E1,std::max(P.Wd-P.t[k0],P.sp))); return p0+p1; }
static I pairG(const PairT&P,I E0,I E1){      // lower bound of G_e given drop bounds E0,E1 (at u=1) of its two arcs
  I cub[NGR/CST]; int nc=NGR/CST; I best=0;
  for(int j=0;j<nc;j++) cub[j]=cellub(P,E0,E1,j*CST,(j+1)*CST);
  for(;;){ int jm=-1; for(int j=0;j<nc;j++) if(cub[j]>best && (jm<0||cub[j]>cub[jm])) jm=j;
    if(jm<0) break; for(int k=jm*CST;k<(jm+1)*CST;k++){ I v=cellub(P,E0,E1,k,k+1); if(v>best)best=v; } cub[jm]=0; if(best>=P.Am) return 0; }
  return P.Am-best; }
static bool evalbox2(const I*lo,const I*hi){     // true: Phi >= RT certified for every admissible sigma in the box (or the box is empty)
  I Shi=0; for(int e=0;e<6;e++) Shi+=hi[e];
  I Smhi[4]={0,0,0,0}; for(int e=0;e<6;e++){ Smhi[EP[e][0]]+=hi[e]; Smhi[EP[e][1]]+=hi[e]; }
  I need=RT-3*ONE; for(int e=0;e<6;e++) need-=lo[e]; if(need<=0) return true;
  static thread_local PairT P[6]; static thread_local VS vs[4]; VD vd[4];
  for(int m=0;m<4;m++){ if(!vdata(hi,Shi,m,vd[m])) return true; vs[m].n=0;
    { ST s; s.a=-1; s.tlo=s.thi=0; bool ok=true;            // the case e_r <= beta_r for all r (largest excess t <= 0)
      for(int r=0;r<3;r++){ s.Ev[r]=std::min(vd[m].E[r],vd[m].bU[r]); if(s.Ev[r]<0) ok=false; } if(ok) vs[m].s[vs[m].n++]=s; }
    for(int a=0;a<3;a++) for(int k=0;k<NL0;k++){ ST s; if(mkstate(vd[m],a,HL0[k],HL0[k+1],s)) vs[m].s[vs[m].n++]=s; }
    if(vs[m].n==0) return true; prune(vs[m]); }
  for(int e=0;e<6;e++){ Arc a[2]; I sp=hi[e], sm=lo[e];
    for(int side=0;side<2;side++){ int m=EP[e][1-side]; I A0=Shi-Smhi[m], B0=Smhi[m]-hi[e]; a[side].sig=sp;
      for(int j=0;j<J;j++){ I L=A0+ratU(B0,K[j],64)-ratD(sm,K[j],64)-Cm[j]; if(L<0) return true;
        a[side].eps[j]=std::min(sp,ratU(L,64,64-K[j])); a[side].th[j]=ratU(sp,64-K[j],2*K[j]); } }
    PairT&p=P[e]; p.sp=sp; p.Am=std::min(mulD(sm,ONE-sm),mulD(sp,ONE-sp)); p.Wd=ONE-sm+2;
    for(int k=0;k<=NGR;k++){ p.t[k]=(I)(((W)p.Wd*k)/NGR); p.b0[k]=pen(a[0],p.t[k]); p.b1[k]=pen(a[1],p.Wd-p.t[k]); } }
  auto slot=[](int m,int i){ for(int r=0;r<3;r++) if(NB[m][r]==i) return r; return -1; };
  int s0[6],s1[6]; for(int e=0;e<6;e++){ s0[e]=slot(EP[e][1],EP[e][0]); s1[e]=slot(EP[e][0],EP[e][1]); }
  static thread_local I memo[6][MAXS][MAXS];
  for(int round=0;round<400;round++){
    I gmin[6],gsum=0; for(int e=0;e<6;e++){ gmin[e]=pairG(P[e],vs[EP[e][1]].Emax[s0[e]],vs[EP[e][0]].Emax[s1[e]]); gsum+=gmin[e]; }
    if(gsum>=need) return true;
    for(int e=0;e<6;e++) for(int x=0;x<vs[EP[e][0]].n;x++) for(int y=0;y<vs[EP[e][1]].n;y++) memo[e][x][y]=-1;
    auto G=[&](int e,int x,int y)->I{ I&v=memo[e][x][y]; if(v<0) v=pairG(P[e],vs[EP[e][1]].s[y].Ev[s0[e]],vs[EP[e][0]].s[x].Ev[s1[e]]); return v; };
    int bad[4]={-1,-1,-1,-1};
    for(int x0=0;x0<vs[0].n&&bad[0]<0;x0++) for(int x1=0;x1<vs[1].n&&bad[0]<0;x1++){
      I g01=G(0,x0,x1); if(g01+gsum-gmin[0]>=need) continue;
      for(int x2=0;x2<vs[2].n&&bad[0]<0;x2++){ I g2=g01+G(1,x0,x2)+G(3,x1,x2); if(g2+gmin[2]+gmin[4]+gmin[5]>=need) continue;
        for(int x3=0;x3<vs[3].n;x3++){ I g3=g2+G(2,x0,x3); if(g3+gmin[4]+gmin[5]>=need) continue; g3+=G(4,x1,x3); if(g3+gmin[5]>=need) continue;
          if(g3+G(5,x2,x3)<need){ bad[0]=x0; bad[1]=x1; bad[2]=x2; bad[3]=x3; break; } } } }
    if(bad[0]<0) return true;
    bool split=false;                           // refine the t-intervals of the four states of the failing combination
    for(int m=0;m<4;m++){ ST o=vs[m].s[bad[m]]; if(o.a<0) continue; I top=std::min(o.thi,std::max(o.tlo,vd[m].E[o.a]-vd[m].bD[o.a]));   // t cannot exceed E_a - beta_a
      if(top-o.tlo<=DMIN || vs[m].n+1>=MAXS) continue;
      I mid=o.tlo+(top-o.tlo)/2; ST s1,s2; bool k1=mkstate(vd[m],o.a,o.tlo,mid,s1), k2=mkstate(vd[m],o.a,mid,o.thi,s2);
      vs[m].s[bad[m]]=vs[m].s[--vs[m].n]; if(k1) vs[m].s[vs[m].n++]=s1; if(k2) vs[m].s[vs[m].n++]=s2; if(vs[m].n==0) return true;
      prune(vs[m]); split=true; }
    if(!split) return false; }
  return false; }
// ---------------- row bounds of the endpoint report (three tilts with proportional distribution) ----------------
// Phi >= 3 + sum_e sigma_e^2 + sum_m E_m ,  E_m >= (u/T)(T - x + c(T) + (1-T)D)  (T<=u),  E_m >= ((3-u)/(3-T))(c(T)+(2-T)D)  (T>=u),
// u = S_m, x = S/2, D = u - x, c(T) = 3(2-T)^{1/3} - 3 + T/2.   T = k/64.
static const int TK0=36, TK1=110; static I CT[TK1+1];
static void initrow(){ for(int k=TK0;k<=TK1;k++){ UW target=(UW)(128-k)<<114; UW lo=0,hi=(UW)1<<42;
    while(hi-lo>1){ UW mid=(lo+hi)/2; if(mid*mid*mid<=target) lo=mid; else hi=mid; }
    CT[k]=3*(I)lo-3*ONE+(I)k*(ONE/128); } }
static I rowbound(const I*lo,const I*hi){
  I tot=3*ONE; for(int e=0;e<6;e++) tot+=mulD(lo[e],lo[e]);
  for(int m=0;m<4;m++){ I ul=0,uh=0,cl=0,ch=0;
    for(int e=0;e<6;e++){ if(EP[e][0]==m||EP[e][1]==m){ ul+=lo[e]; uh+=hi[e]; } else { cl+=lo[e]; ch+=hi[e]; } }
    I best=0;
    for(int k=TK0;k<=TK1;k++){ I T=(I)k*(ONE/64);
      I IA=T+CT[k]-ratU(uh,k,128)-ratU(ch,128-k,128);                 // lower bound of T - x + c(T) + (1-T) D
      I IB=CT[k]+ratD(ul,128-k,128)-ratU(ch,128-k,128);               // lower bound of c(T) + (2-T) D
      I bA= IA>0 ? ratD(mulD(IA,std::max(ul,T)),64,k) : 0;            // valid where u >= T
      I bB= IB>0 ? ratD(mulD(IB,3*ONE-std::min(uh,T)),64,192-k) : 0;  // valid where u <= T
      I b= ul>=T ? bA : (uh<=T ? bB : std::min(bA,bB));
      if(b>best) best=b; }
    tot+=best; }
  return tot; }
static void rec(I*lo,I*hi,int depth){
  long long nb=++nboxes; if(depth>maxdepth) maxdepth=depth; if((nb&((1LL<<19)-1))==0){ fprintf(stderr,"progress: boxes %lld leaves(simple) %lld leaves(row) %lld leaves(double) %lld fail %lld\n",nb,(long long)nleaf,(long long)nleaf3,(long long)nleaf2,(long long)nfail); fflush(stderr); }
  // symmetry reduction: only sigma with sigma_01 = max and sigma_02 >= sigma_03, sigma_12, sigma_13 need be treated
  I ml=0; for(int e=0;e<6;e++) ml=std::max(ml,lo[e]);
  if(hi[0]<ml || hi[1]<std::max(lo[2],std::max(lo[3],lo[4]))){ nsym++; return; }
  I slo=3*ONE; for(int e=0;e<6;e++) slo+=lo[e];
  if(slo>=RT){ nleaf++; return; }
  if(rowbound(lo,hi)>=RT){ nleaf3++; return; }
  I phi; if(!evalbox(lo,hi,phi)){ nempty++; return; }
  if(phi>=RT){ nleaf++; return; }
  if(USE2 && evalbox2(lo,hi)){ nleaf2++; return; }
  int k=0; for(int e=1;e<6;e++) if(hi[e]-lo[e]>hi[k]-lo[k]) k=e;
  if(hi[k]-lo[k]<MINW){ nfail++; return; }
  I mid=lo[k]+(hi[k]-lo[k])/2, l2[6],h2[6],l3[6],h3[6];
  for(int e=0;e<6;e++){ l2[e]=l3[e]=lo[e]; h2[e]=h3[e]=hi[e]; } h2[k]=mid; l3[k]=mid;
  if(depth<14){
    #pragma omp task firstprivate(l2,h2,depth)
    rec(l2,h2,depth+1);
    #pragma omp task firstprivate(l3,h3,depth)
    rec(l3,h3,depth+1);
  } else { rec(l2,h2,depth+1); rec(l3,h3,depth+1); } }

// ---------------- diagnostics (not part of the proof): value of the combined bound at a point ----------------
#include <random>
#include <cstring>
static double pointvalue(const double*s,double*parts){
  I lo[6],hi[6]; for(int e=0;e<6;e++){ I c=(I)(s[e]*(double)ONE); lo[e]=std::max((I)0,c-16); hi[e]=std::min(ONE,c+16); }
  I v1=rowbound(lo,hi), v2; bool ne=evalbox(lo,hi,v2); if(!ne){ if(parts){parts[0]=parts[1]=parts[2]=99;} return 99; }
  I a=std::max(v1,v2), b=7*ONE;                    // largest target accepted by evalbox2
  RT=a; if(!evalbox2(lo,hi)) b=a; else { for(int it=0;it<22;it++){ I mid=(a+b)/2; RT=mid; if(evalbox2(lo,hi)) a=mid; else b=mid; } }
  if(parts){ parts[0]=(double)v1/ONE; parts[1]=(double)v2/ONE; parts[2]=(double)a/ONE; }
  return (double)std::max(a,std::max(v1,v2))/ONE; }
static int diagmain(int argc,char**argv){
  init(); initrow(); double parts[3];
  if(!strcmp(argv[1],"point")){ double s[6]; for(int e=0;e<6;e++) s[e]=atof(argv[2+(argc>=8?e:0)]); double v=pointvalue(s,parts);
    printf("sigma=(%.4f %.4f %.4f %.4f %.4f %.4f): row bound %.4f  single tilts %.4f  with double tilts %.4f  -> %.4f\n",s[0],s[1],s[2],s[3],s[4],s[5],parts[0],parts[1],parts[2],v); return 0; }
  int nst=atoi(argv[2]); unsigned seed=argc>3?atoi(argv[3]):1; std::mt19937_64 rng(seed); std::uniform_real_distribution<double> U(0,1); std::normal_distribution<double> N(0,1);
  double gb=1e9;
  for(int st=0;st<nst;st++){ double x[6]; double base=0.3+0.2*U(rng), spread=(st%3==0?0.01:(st%3==1?0.05:0.15));
    for(int k=0;k<6;k++) x[k]=std::min(1.0,std::max(0.0,base+spread*N(rng)));
    double fx=pointvalue(x,0), step=0.03;
    while(step>2e-4){ bool imp=false; for(int it=0;it<24;it++){ double y[6]; for(int k=0;k<6;k++) y[k]=std::min(1.0,std::max(0.0,x[k]+step*N(rng))); double fy=pointvalue(y,0); if(fy<fx){ fx=fy; memcpy(x,y,sizeof x); imp=true; } } if(!imp) step*=0.5; }
    if(fx<gb){ gb=fx; pointvalue(x,parts); printf("start %d: %.4f at (%.4f %.4f %.4f %.4f %.4f %.4f)  [row %.4f single %.4f double %.4f]\n",st,fx,x[0],x[1],x[2],x[3],x[4],x[5],parts[0],parts[1],parts[2]); fflush(stdout); } }
  return 0; }
int main(int argc,char**argv){
  if(argc>1 && (!strcmp(argv[1],"point")||!strcmp(argv[1],"search"))) return diagmain(argc,argv);
  if(argc<3){ fprintf(stderr,"usage: %s R_num R_den [threads]\n",argv[0]); return 2; }
  I rn=atoll(argv[1]), rd=atoll(argv[2]); if(argc>3) omp_set_num_threads(atoi(argv[3]));
  RT=(I)(((W)rn*ONE+rd-1)/rd); init(); initrow(); if(argc>4) MINW=ONE>>atoi(argv[4]); if(argc>5) USE2=atoi(argv[5]);
  I lo[6],hi[6]; for(int e=0;e<6;e++){ lo[e]=0; hi[e]=ONE; }
  double t0=omp_get_wtime();
  #pragma omp parallel
  #pragma omp single
  rec(lo,hi,0);
  printf("target R = %lld/%lld ; tilts eta = K/32, K =",rn,rd); for(int j=0;j<J;j++) printf(" %d",K[j]); printf("\n");
  printf("leaves certified by the row bounds: %lld ; with the double-tilt star tests: %lld\n",(long long)nleaf3,(long long)nleaf2); printf("boxes %lld  certified leaves %lld  empty %lld  symmetric-redundant %lld  failures %lld  max depth %d  time %.1fs\n",
    (long long)nboxes,(long long)(nleaf+nleaf2+nleaf3),(long long)nempty,(long long)nsym,(long long)nfail,(int)maxdepth,omp_get_wtime()-t0);
  if(nfail==0) printf("VERIFIED: Phi >= %lld/%lld on [0,1]^6, hence m(K)/|K| <= %lld/%lld = %.6f for centrally symmetric K\n",rn,rd,27*rd,rn,27.0*rd/rn);
  else printf("NOT VERIFIED\n");
  return nfail==0?0:1; }
