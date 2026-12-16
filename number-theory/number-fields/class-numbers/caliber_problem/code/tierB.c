/* Tier B: integer certificates  kappa(D) > M  for every fundamental discriminant X0 < D <= B.
 *
 * Lemma 3 of the paper: for a < sqrt(D)/2 the number of reduced forms (a,b,c) of discriminant D
 * with first coefficient a equals
 *      r_D(a) = #{ beta mod 2a : beta^2 = D mod 4a },
 * which is multiplicative with r_D(p^k) = 1 + chi_D(p)  (p not dividing D),
 * r_D(p) = 1 and r_D(p^k) = 0 for k >= 2  (p dividing D).  Hence
 *      kappa(D) >= sum_{a <= A} r_D(a)      whenever 4 A^2 < D.
 * For each D we add up r_D(a), a = 1,2,..., until the sum exceeds M (certificate found) or
 * until 4(a+1)^2 >= D (no certificate: D is written to the output for exact treatment).
 * Only integer arithmetic is used.
 *
 *
 * Optional analytic pre-test (argument PRE=1; uses GRH through Proposition 7 of the paper):
 * with t = log D and the constants of grh_constants.h (X=500, delta=2),
 *      log( sqrt(D) L(1,chi_D) ) >= (1/2 - e1) t + (S_min - e0) + sum_{p<=97} g_p(chi_D(p)),
 * and kappa(D) <= M would force  sqrt(D) L(1,chi_D) < M t - 2 Lambda(M).  If the right-hand side
 * of the first line exceeds log(M t - 2 Lambda(M)) by at least 1e-9, D is certified analytically.
 * Otherwise the integer certificate is tried.
 *
 * usage: tierB X0 B M out_uncertified.txt [PRE]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "grh_constants.h"

typedef uint64_t u64; typedef uint32_t u32;

static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }

/* Jacobi symbol (a/n), n odd positive */
static int jacobi(u64 a,u64 n){ int t=1; a%=n; while(a){ while((a&1)==0){ a>>=1; u64 r=n&7; if(r==3||r==5) t=-t; } u64 tmp=a; a=n; n=tmp; if((a&3)==3&&(n&3)==3) t=-t; a%=n; } return n==1?t:0; }

#define PT 4096          /* Legendre tables for odd primes below PT */
static u32 AMAX;
static u32 *spf_, *rest_, *pidx_; static unsigned char *kge2_;
static u32 *primes; static u32 nprimes;
static signed char **leg;   /* leg[i][r] for primes[i] < PT */

static void setup(u32 amax){
    AMAX=amax;
    spf_=calloc(AMAX+2,sizeof(u32)); rest_=calloc(AMAX+2,sizeof(u32)); pidx_=calloc(AMAX+2,sizeof(u32)); kge2_=calloc(AMAX+2,1);
    primes=malloc((AMAX+2)*sizeof(u32)); nprimes=0;
    for(u32 i=2;i<=AMAX;i++){ if(!spf_[i]){ primes[nprimes]=i; for(u64 j=i;j<=AMAX;j+=i) if(!spf_[j]){ spf_[j]=i; pidx_[j]=nprimes; } nprimes++; } }
    for(u32 a=2;a<=AMAX;a++){ u32 p=spf_[a], m=a, k=0; while(m%p==0){ m/=p; k++; } rest_[a]=m; kge2_[a]=(k>=2); }
    leg=calloc(nprimes,sizeof(signed char*));
    for(u32 i=1;i<nprimes && primes[i]<PT;i++){ u32 p=primes[i]; leg[i]=malloc(p); memset(leg[i],-1,p); leg[i][0]=0; for(u64 x=1;x<p;x++) leg[i][(x*x)%p]=1; }
}

typedef struct { u64 n, analytic, certified, sumA, maxA, maxA_D, chk; u64 *unc; u32 *unck; size_t nunc, cap; } stats_t;

/* returns 1 if certified. D fundamental. */
static inline int certify(u64 D, u32 M, u32 alim, unsigned char *r, signed char *chi, u32 *stamp, u32 tag, stats_t *st){
    u32 sum=1; r[1]=1; u32 a;
    int dodd=(int)(D&1); u64 m4 = dodd? D : D/4;   /* (D/p) = (m4/p) for odd p */
    for(a=2;a<=alim;a++){
        u32 i=pidx_[a]; int c;
        if(stamp[i]!=tag){
            stamp[i]=tag;
            if(i==0) c = dodd ? (((D&7)==1)?1:-1) : 0;
            else { u32 p=primes[i]; c = (p<PT) ? leg[i][m4%p] : jacobi(m4%p,p); }
            chi[i]=(signed char)c;
        } else c=chi[i];
        unsigned g = c ? (unsigned)(1+c) : (kge2_[a]?0u:1u);
        unsigned ra = r[rest_[a]]*g; r[a]=(unsigned char)ra; sum+=ra;
        if(sum>M){ st->certified++; st->sumA+=a; st->chk+=D*(u64)a; if(a>st->maxA){ st->maxA=a; st->maxA_D=D; } return 1; }
    }
    if(st->nunc==st->cap){ st->cap=st->cap?2*st->cap:1024; st->unc=realloc(st->unc,st->cap*sizeof(u64)); st->unck=realloc(st->unck,st->cap*sizeof(u32)); }
    st->unc[st->nunc]=D; st->unck[st->nunc]=sum; st->nunc++;
    return 0;
}

/* analytic pre-test; returns 1 if kappa(D) > M is certified through the GRH bound */
static inline int pretest(u64 D, u32 M){
    double t=log((double)D);
    double acc=(0.5-GRH_E1)*t + GRH_C0 - log((double)M*t - GRH_2LAM) - 1e-9;
    int dodd=(int)(D&1); u64 m4 = dodd? D : D/4;
    for(int i=0;i<GRH_NP;i++){
        int c;
        if(i==0) c = dodd ? (((D&7)==1)?1:-1) : 0;
        else c = leg[i][m4%GRH_P[i]];
        if(c==1) acc+=GRH_G1[i]; else if(c==0) acc+=GRH_G0[i];
        if(acc>=0) return 1;
    }
    return 0;
}

int main(int argc,char**argv){
    if(argc<5){ fprintf(stderr,"usage: %s X0 B M out_uncertified.txt\n",argv[0]); return 1; }
    u64 X0=strtoull(argv[1],0,10), B=strtoull(argv[2],0,10); u32 M=(u32)atoi(argv[3]); int PRE=(argc>5)?atoi(argv[5]):0;
    if(PRE && M!=GRH_M){ fprintf(stderr,"grh_constants.h was generated for M=%d\n",GRH_M); return 1; }
    for(int i=0;i<GRH_NP;i++) if(i>=1 && GRH_P[i]>=PT){ fprintf(stderr,"PT too small\n"); return 1; }
    u32 amax=(u32)(isqrt64(B)/2+2); if(amax<128) amax=128; setup(amax);
    for(int i=0;i<GRH_NP;i++) if(primes[i]!=GRH_P[i]){ fprintf(stderr,"prime table mismatch\n"); return 1; }
    /* primes for the squarefree sieve */
    u64 sq=isqrt64(B)+1; unsigned char *isp=malloc(sq+1); memset(isp,1,sq+1); isp[0]=isp[1]=0;
    for(u64 i=2;i*i<=sq;i++) if(isp[i]) for(u64 j=i*i;j<=sq;j+=i) isp[j]=0;
    u32 *sp=malloc((sq+1)*sizeof(u32)); u32 nsp=0; for(u64 i=2;i<=sq;i++) if(isp[i]) sp[nsp++]=(u32)i;

    const u64 SEG=1u<<21;
    int nth=omp_get_max_threads();
    stats_t *S=calloc(nth,sizeof(stats_t));
    /* pass 0: odd D = 1 mod 4 in (X0,B];  pass 1: D = 4m, m in (X0/4, B/4], m = 2,3 mod 4 */
    for(int pass=0; pass<2; pass++){
        u64 lo0 = pass? X0/4+1 : X0+1, hi0 = pass? B/4 : B;   /* inclusive range of n (n=D or n=m) */
        if(hi0<lo0) continue;
        u64 nseg=(hi0-lo0)/SEG+1;
        #pragma omp parallel
        {
            int t=omp_get_thread_num(); stats_t *st=&S[t];
            unsigned char *flag=malloc(SEG); unsigned char *r=malloc(AMAX+2);
            signed char *chi=malloc(nprimes); u32 *stamp=calloc(nprimes,sizeof(u32)); u32 tag=0;
            #pragma omp for schedule(dynamic,4)
            for(u64 s=0;s<nseg;s++){
                u64 lo=lo0+s*SEG, hi=lo+SEG-1; if(hi>hi0) hi=hi0;
                memset(flag,1,SEG);
                for(u32 i=0;i<nsp;i++){ u64 p2=(u64)sp[i]*sp[i]; if(p2>hi) break; u64 f=((lo+p2-1)/p2)*p2; for(u64 x=f;x<=hi;x+=p2) flag[x-lo]=0; }
                for(u64 n=lo;n<=hi;n++){
                    if(!flag[n-lo]) continue;
                    u64 D;
                    if(pass==0){ if((n&3)!=1) continue; D=n; }
                    else { if((n&3)!=2 && (n&3)!=3) continue; D=4*n; }
                    if(D<=X0 || D>B) continue;
                    /* alim = largest a with 4a^2 < D */
                    u64 rt=isqrt64(D-1); u32 alim=(u32)(rt/2);   /* 4a^2 <= D-1  <=> 2a <= floor(sqrt(D-1)) */
                    if(alim>AMAX) alim=AMAX;
                    tag++; if(tag==0){ memset(stamp,0,nprimes*sizeof(u32)); tag=1; }
                    st->n++;
                    if(PRE && pretest(D,M)){ st->analytic++; continue; }
                    certify(D,M,alim,r,chi,stamp,tag,st);
                }
            }
            free(flag); free(r); free(chi); free(stamp);
        }
    }
    stats_t T; memset(&T,0,sizeof T);
    FILE*f=fopen(argv[4],"w");
    for(int t=0;t<nth;t++){ T.n+=S[t].n; T.analytic+=S[t].analytic; T.certified+=S[t].certified; T.sumA+=S[t].sumA; T.chk+=S[t].chk; if(S[t].maxA>T.maxA){ T.maxA=S[t].maxA; T.maxA_D=S[t].maxA_D; }
        for(size_t i=0;i<S[t].nunc;i++){ fprintf(f,"%llu %u\n",(unsigned long long)S[t].unc[i],S[t].unck[i]); T.nunc++; } }
    fclose(f);
    printf("tierB  X0=%llu  B=%llu  M=%u\n",(unsigned long long)X0,(unsigned long long)B,M);
    printf("  fundamental discriminants in (X0,B]: %llu\n",(unsigned long long)T.n);
    printf("  certified analytically (GRH pre-test): %llu\n",(unsigned long long)T.analytic);
    printf("  certified (sum_{a<=A} r_D(a) > M with 4A^2 < D): %llu\n",(unsigned long long)T.certified);
    printf("  not certified: %llu\n",(unsigned long long)T.nunc);
    printf("  largest A used: %llu (at D=%llu);  mean A: %.2f;  checksum sum(D*A) mod 2^64: %llu\n",
        (unsigned long long)T.maxA,(unsigned long long)T.maxA_D,(double)T.sumA/(double)(T.certified?T.certified:1),(unsigned long long)T.chk);
    return 0;
}
