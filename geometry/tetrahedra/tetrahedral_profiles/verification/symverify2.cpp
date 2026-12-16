// Certified branch-and-bound for the centrally symmetric case, second model (M_2 of the paper):
// single-tilt star tests at several tilts, the penalty lemma with the joint slope budget, and the double-tilt star tests at u = 1
// treated by vertex states (BAL state and states (a,k), see the proof of the proposition on the two certificates).
// Proves:  3 + S + sum_e G_e >= R  for every sigma in [0,1]^6 admitted by the tilted tests, where G_e is bounded below by
// Lemma (penalty) and Lemma (tilted tests) of the paper.  All arithmetic is integer fixed point in units 2^-40 with
// directed rounding (every quantity is rounded in the direction that weakens the conclusion).
// usage: symverify2 R_num R_den [threads [log2 of the reciprocal of the smallest box width]]      (e.g. symverify2 52 10 2)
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
static I RT, MINW=ONE>>22; static std::atomic<long long> nleaf2(0); static std::atomic<long long> nboxes(0), nleaf(0), nempty(0), nsym(0), nfail(0); static std::atomic<int> maxdepth(0);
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
static const int NL=12; static const I U64=ONE/64;
static const I HL[NL+1]={0,U64,2*U64,3*U64,4*U64,6*U64,8*U64,12*U64,16*U64,24*U64,32*U64,64*U64,256*U64};
static const int NGR=256, CST=16, MAXS=3*NL+1;
struct VS{ int n; I E[MAXS][3]; I Emax[3]; };
static bool vstates(const I*hi,I Shi,int m,VS&v){   // false: no admissible drops (box empty)
  I kap[3],E[3],B2[3];
  for(int r=0;r<3;r++){ int s=(r+1)%3,t=(r+2)%3; kap[r]=Shi-hi[PI[m][NB[m][s]]]-hi[PI[m][NB[m][t]]]-ONE; if(kap[r]<0) return false; }
  for(int r=0;r<3;r++){ int s=(r+1)%3,t=(r+2)%3; E[r]=std::min(hi[PI[m][NB[m][r]]],std::min(kap[s],kap[t])); B2[r]=kap[s]+kap[t]-kap[r]; }
  I bU[3],bD[3]; for(int r=0;r<3;r++){ bD[r]=B2[r]>=0?B2[r]/2:-((-B2[r]+1)/2); bU[r]=B2[r]>=0?(B2[r]+1)/2:-((-B2[r])/2); }
  I cand[MAXS][3]; int nc=0;
  { bool ok=true; for(int r=0;r<3;r++){ cand[nc][r]=std::min(E[r],bU[r]); if(cand[nc][r]<0) ok=false; } if(ok) nc++; }
  for(int a=0;a<3;a++) for(int k=0;k<NL;k++){ if(bD[a]+HL[k]>E[a]) break; bool ok=true;
    for(int r=0;r<3;r++){ cand[nc][r]= r==a ? std::min(E[r],bU[r]+HL[k+1]) : std::min(E[r],bU[r]-HL[k]); if(cand[nc][r]<0) ok=false; }
    if(ok) nc++; }
  v.n=0; for(int r=0;r<3;r++) v.Emax[r]=0;
  for(int p=0;p<nc;p++){ bool dom=false;                      // keep only Pareto-maximal states (a dominated state gives weaker penalties)
    for(int q=0;q<nc&&!dom;q++) if(q!=p){ bool ge=true,eq=true; for(int r=0;r<3;r++){ if(cand[q][r]<cand[p][r]) ge=false; if(cand[q][r]!=cand[p][r]) eq=false; }
      if(ge && (!eq || q<p)) dom=true; }
    if(!dom){ for(int r=0;r<3;r++){ v.E[v.n][r]=cand[p][r]; v.Emax[r]=std::max(v.Emax[r],cand[p][r]); } v.n++; } }
  return v.n>0; }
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
  static thread_local PairT P[6]; VS vs[4];
  for(int m=0;m<4;m++) if(!vstates(hi,Shi,m,vs[m])) return true;
  for(int e=0;e<6;e++){ Arc a[2]; I sp=hi[e], sm=lo[e];
    for(int side=0;side<2;side++){ int m=EP[e][1-side]; I A0=Shi-Smhi[m], B0=Smhi[m]-hi[e]; a[side].sig=sp;
      for(int j=0;j<J;j++){ I L=A0+ratU(B0,K[j],64)-ratD(sm,K[j],64)-Cm[j]; if(L<0) return true;
        a[side].eps[j]=std::min(sp,ratU(L,64,64-K[j])); a[side].th[j]=ratU(sp,64-K[j],2*K[j]); } }
    PairT&p=P[e]; p.sp=sp; p.Am=std::min(mulD(sm,ONE-sm),mulD(sp,ONE-sp)); p.Wd=ONE-sm+2;
    for(int k=0;k<=NGR;k++){ p.t[k]=(I)(((W)p.Wd*k)/NGR); p.b0[k]=pen(a[0],p.t[k]); p.b1[k]=pen(a[1],p.Wd-p.t[k]); } }
  // slot of the arc (i->m) among the arcs pointing to m
  auto slot=[](int m,int i){ for(int r=0;r<3;r++) if(NB[m][r]==i) return r; return -1; };
  int s0[6],s1[6]; for(int e=0;e<6;e++){ s0[e]=slot(EP[e][1],EP[e][0]); s1[e]=slot(EP[e][0],EP[e][1]); }
  I gmin[6],gsum=0; for(int e=0;e<6;e++){ gmin[e]=pairG(P[e],vs[EP[e][1]].Emax[s0[e]],vs[EP[e][0]].Emax[s1[e]]); gsum+=gmin[e]; }
  if(gsum>=need) return true;
  static thread_local I memo[6][MAXS][MAXS];
  for(int e=0;e<6;e++) for(int x=0;x<vs[EP[e][0]].n;x++) for(int y=0;y<vs[EP[e][1]].n;y++) memo[e][x][y]=-1;
  auto G=[&](int e,int x,int y)->I{ I&v=memo[e][x][y]; if(v<0) v=pairG(P[e],vs[EP[e][1]].E[y][s0[e]],vs[EP[e][0]].E[x][s1[e]]); return v; };
  // pairs: 0:{0,1} 1:{0,2} 2:{0,3} 3:{1,2} 4:{1,3} 5:{2,3}
  for(int x0=0;x0<vs[0].n;x0++) for(int x1=0;x1<vs[1].n;x1++){
    I g01=G(0,x0,x1); if(g01+gsum-gmin[0]>=need) continue;
    for(int x2=0;x2<vs[2].n;x2++){ I g2=g01+G(1,x0,x2)+G(3,x1,x2); if(g2+gmin[2]+gmin[4]+gmin[5]>=need) continue;
      for(int x3=0;x3<vs[3].n;x3++){ I g3=g2+G(2,x0,x3); if(g3+gmin[4]+gmin[5]>=need) continue; g3+=G(4,x1,x3); if(g3+gmin[5]>=need) continue;
        if(g3+G(5,x2,x3)<need) return false; } } }
  return true; }
static void rec(I*lo,I*hi,int depth){
  nboxes++; if(depth>maxdepth) maxdepth=depth;
  // symmetry reduction: only sigma with sigma_01 = max and sigma_02 >= sigma_03, sigma_12, sigma_13 need be treated
  I ml=0; for(int e=0;e<6;e++) ml=std::max(ml,lo[e]);
  if(hi[0]<ml || hi[1]<std::max(lo[2],std::max(lo[3],lo[4]))){ nsym++; return; }
  I slo=3*ONE; for(int e=0;e<6;e++) slo+=lo[e];
  if(slo>=RT){ nleaf++; return; }
  I phi; if(!evalbox(lo,hi,phi)){ nempty++; return; }
  if(phi>=RT){ nleaf++; return; }
  if(evalbox2(lo,hi)){ nleaf2++; return; }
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
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: %s R_num R_den [threads]\n",argv[0]); return 2; }
  I rn=atoll(argv[1]), rd=atoll(argv[2]); if(argc>3) omp_set_num_threads(atoi(argv[3]));
  RT=(I)(((W)rn*ONE+rd-1)/rd); init(); if(argc>4) MINW=ONE>>atoi(argv[4]);
  I lo[6],hi[6]; for(int e=0;e<6;e++){ lo[e]=0; hi[e]=ONE; }
  double t0=omp_get_wtime();
  #pragma omp parallel
  #pragma omp single
  rec(lo,hi,0);
  printf("target R = %lld/%lld ; tilts eta = K/32, K =",rn,rd); for(int j=0;j<J;j++) printf(" %d",K[j]); printf("\n");
  printf("leaves certified with the double-tilt star tests: %lld\n",(long long)nleaf2); printf("boxes %lld  certified leaves %lld  empty %lld  symmetric-redundant %lld  failures %lld  max depth %d  time %.1fs\n",
    (long long)nboxes,(long long)(nleaf+nleaf2),(long long)nempty,(long long)nsym,(long long)nfail,(int)maxdepth,omp_get_wtime()-t0);
  if(nfail==0) printf("VERIFIED: Phi >= %lld/%lld on [0,1]^6, hence m(K)/|K| <= %lld/%lld = %.6f for centrally symmetric K\n",rn,rd,27*rd,rn,27.0*rd/rn);
  else printf("NOT VERIFIED\n");
  return nfail==0?0:1; }
