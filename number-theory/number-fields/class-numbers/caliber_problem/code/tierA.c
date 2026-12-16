/* Tier A: exact caliber kappa(D) for every discriminant D <= X0   (segmented version).
 *
 * Lemma 1 of the paper: for a positive non-square discriminant D,
 *     kappa(D) = #{ (a,b,c') in Z_{>0}^3 :  b^2 + 4 a c' = D,  |a - c'| < b }.
 * We enumerate all such triples with b^2+4ac' <= X0, using the symmetry a <-> c'
 * (triples with a < c' are counted twice, a = c' once).  Only integer arithmetic.
 *
 * The range 1..X0 is cut into blocks of SEG consecutive integers; a block is processed by one
 * thread with a private array of counters, so the program is cache friendly and needs no locking.
 * For a pair (b,a) the admissible c' are  a <= c' <= a+b-1  (this is |a-c'|<b with c'>=a), and
 * within a block [lo,hi] additionally  lo <= b^2+4ac' <= hi.
 * The counters are 16-bit and saturate at SAT = 65000 (square discriminants, which are irrelevant
 * here, have more such triples than that); CAP <= 60000 is required, so a saturated counter is
 * never written as a caliber.
 *
 * tierA_simple.c is the earlier, unsegmented version of the same enumeration; the two programs
 * give identical output files.
 *
 * Output: text lines "D kappa" for every FUNDAMENTAL discriminant D <= X0 with kappa(D) <= CAP,
 * in increasing D, and a summary on stderr.
 *
 * usage: tierA X0 CAP out.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef uint64_t u64; typedef int64_t i64;
static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage: %s X0 CAP out.txt\n",argv[0]); return 1; }
    u64 X0=strtoull(argv[1],0,10); unsigned CAP=(unsigned)atoi(argv[2]);
    if(CAP>60000){ fprintf(stderr,"CAP must be <= 60000\n"); return 1; }
    const unsigned SAT=65000;
    const u64 SEG=1u<<20;
    u64 nseg=X0/SEG+1;
    /* primes for the squarefree sieve */
    u64 sq=isqrt64(X0)+1; unsigned char *isp=malloc(sq+1); memset(isp,1,sq+1); isp[0]=isp[1]=0;
    for(u64 i=2;i*i<=sq;i++) if(isp[i]) for(u64 j=i*i;j<=sq;j+=i) isp[j]=0;
    u64 *sp=malloc((sq+1)*sizeof(u64)); u64 nsp=0; for(u64 i=2;i<=sq;i++) if(isp[i]) sp[nsp++]=i;
    /* per-block results */
    u64 **resD=calloc(nseg,sizeof(u64*)); uint16_t **resK=calloc(nseg,sizeof(uint16_t*)); u64 *resN=calloc(nseg,sizeof(u64));
    u64 total=0, nfund=0, sumk=0, nsat=0;
    #pragma omp parallel reduction(+:total,nfund,sumk,nsat)
    {
        uint16_t *cnt=malloc(SEG*sizeof(uint16_t)); unsigned char *sqf=malloc(SEG);
        #pragma omp for schedule(dynamic,1)
        for(u64 s=0;s<nseg;s++){
            u64 lo=s*SEG, hi=lo+SEG-1; if(hi>X0) hi=X0; if(lo<1) lo=1;
            if(lo>hi) continue;
            u64 base=s*SEG;
            memset(cnt,0,SEG*sizeof(uint16_t));
            u64 bmax=isqrt64(hi);
            for(u64 b=1;b<=bmax;b++){
                u64 b2=b*b; if(b2+4>hi) break;
                u64 rem=hi-b2;                       /* 4 a c' <= rem */
                for(u64 a=1; 4*a*a<=rem; a++){
                    /* D-values of this pair lie in [b2+4a^2, b2+4a(a+b-1)] */
                    if(b2+4*a*(a+b-1)<lo) continue;
                    u64 cmax=rem/(4*a); u64 chi=a+b-1; if(chi<cmax) cmax=chi;
                    u64 cmin=a;
                    if(b2+4*a*a<lo){ cmin=(lo-b2+4*a-1)/(4*a); }      /* smallest c' with b2+4ac' >= lo */
                    if(cmin>cmax) continue;
                    u64 D=b2+4*a*cmin; u64 step=4*a;
                    if(cmin==a){ unsigned v=cnt[D-base]; cnt[D-base]=(uint16_t)(v+(v<SAT?1u:0u)); total+=1; D+=step; cmin++; }
                    for(u64 c=cmin;c<=cmax;c++,D+=step){ unsigned v=cnt[D-base]; cnt[D-base]=(uint16_t)(v+(v<SAT?2u:0u)); }
                    if(cmax>=cmin) total+=2*(cmax-cmin+1);
                }
            }
            /* fundamental discriminants in the block: D=1 mod 4 squarefree, or D=4m, m=2,3 mod 4 squarefree */
            memset(sqf,1,SEG);
            for(u64 i=0;i<nsp;i++){ u64 p2=sp[i]*sp[i]; if(p2>hi) break; u64 f=((lo+p2-1)/p2)*p2; for(u64 x=f;x<=hi;x+=p2) sqf[x-base]=0; }
            u64 cap=1024, n=0; u64 *rd=malloc(cap*sizeof(u64)); uint16_t *rk=malloc(cap*sizeof(uint16_t));
            for(u64 D=lo;D<=hi;D++){
                int fund=0;
                if((D&3)==1) fund=sqf[D-base];
                else if((D&3)==0){ u64 m=D/4; if((m&3)==2||(m&3)==3){ /* m squarefree <=> D has no odd square factor and 16 does not divide D (true here) */
                        fund=1; u64 mm=m; for(u64 i=1;i<nsp;i++){ u64 p=sp[i]; if(p*p>mm) break; if(mm%p==0){ mm/=p; if(mm%p==0){ fund=0; break; } } } } }
                if(!fund || D<5) continue;
                nfund++; sumk+=cnt[D-base]; if(cnt[D-base]>=SAT) nsat++;
                if(cnt[D-base]<=CAP){ if(n==cap){ cap*=2; rd=realloc(rd,cap*sizeof(u64)); rk=realloc(rk,cap*sizeof(uint16_t)); } rd[n]=D; rk[n]=cnt[D-base]; n++; }
            }
            resD[s]=rd; resK[s]=rk; resN[s]=n;
        }
        free(cnt); free(sqf);
    }
    FILE*f=fopen(argv[3],"w"); u64 nout=0;
    for(u64 s=0;s<nseg;s++){ for(u64 i=0;i<resN[s];i++){ if(resD[s][i]>=5){ fprintf(f,"%llu %u\n",(unsigned long long)resD[s][i],(unsigned)resK[s][i]); nout++; } } }
    fclose(f);
    fprintf(stderr,"X0=%llu  triples=%llu  fundamental=%llu  saturated_fundamental=%llu  sum_kappa=%llu  listed(kappa<=%u)=%llu\n",
        (unsigned long long)X0,(unsigned long long)total,(unsigned long long)nfund,(unsigned long long)nsat,(unsigned long long)sumk,CAP,(unsigned long long)nout);
    return 0;
}
