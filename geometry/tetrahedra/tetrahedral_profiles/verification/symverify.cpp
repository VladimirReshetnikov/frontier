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
static I RT; static std::atomic<long long> nboxes(0), nleaf(0), nempty(0), nsym(0), nfail(0); static std::atomic<int> maxdepth(0);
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
static void rec(I*lo,I*hi,int depth){
  nboxes++; if(depth>maxdepth) maxdepth=depth;
  // symmetry reduction: only sigma with sigma_01 = max and sigma_02 >= sigma_03, sigma_12, sigma_13 need be treated
  I ml=0; for(int e=0;e<6;e++) ml=std::max(ml,lo[e]);
  if(hi[0]<ml || hi[1]<std::max(lo[2],std::max(lo[3],lo[4]))){ nsym++; return; }
  I slo=3*ONE; for(int e=0;e<6;e++) slo+=lo[e];
  if(slo>=RT){ nleaf++; return; }
  I phi; if(!evalbox(lo,hi,phi)){ nempty++; return; }
  if(phi>=RT){ nleaf++; return; }
  int k=0; for(int e=1;e<6;e++) if(hi[e]-lo[e]>hi[k]-lo[k]) k=e;
  if(hi[k]-lo[k]<(ONE>>22)){ nfail++; return; }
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
  RT=(I)(((W)rn*ONE+rd-1)/rd); init();
  I lo[6],hi[6]; for(int e=0;e<6;e++){ lo[e]=0; hi[e]=ONE; }
  double t0=omp_get_wtime();
  #pragma omp parallel
  #pragma omp single
  rec(lo,hi,0);
  printf("target R = %lld/%lld ; tilts eta = K/32, K =",rn,rd); for(int j=0;j<J;j++) printf(" %d",K[j]); printf("\n");
  printf("boxes %lld  certified leaves %lld  empty %lld  symmetric-redundant %lld  failures %lld  max depth %d  time %.1fs\n",
    (long long)nboxes,(long long)nleaf,(long long)nempty,(long long)nsym,(long long)nfail,(int)maxdepth,omp_get_wtime()-t0);
  if(nfail==0) printf("VERIFIED: Phi >= %lld/%lld on [0,1]^6, hence m(K)/|K| <= %lld/%lld = %.6f for centrally symmetric K\n",rn,rd,27*rd,rn,27.0*rd/rn);
  else printf("NOT VERIFIED\n");
  return nfail==0?0:1; }
