/* Tier A: exact caliber kappa(D) for every discriminant D <= X0.
 *
 * Lemma 1 of the paper: for a positive non-square discriminant D,
 *     kappa(D) = #{ (a,b,c') in Z_{>0}^3 :  b^2 + 4 a c' = D,  |a - c'| < b }.
 * We enumerate all such triples with b^2+4ac' <= X0, using the symmetry a <-> c'
 * (pairs with a < c' are counted twice, a = c' once).  Only integer arithmetic.
 * b even gives D = 0 mod 4 and b odd gives D = 1 mod 4, so the two parities touch
 * disjoint array entries and are run in two threads without any locking.
 *
 * The counters are 16-bit and saturate at SAT = 65000 (square discriminants, which are irrelevant
 * here, have more "reduced" triples than that); a counter that has reached SAT is never written
 * as a caliber, since CAP <= 60000 is required.
 *
 * Output: text lines "D kappa" for every FUNDAMENTAL discriminant D <= X0 with
 * kappa(D) <= CAP, in increasing D, followed by a summary on stderr.
 *
 * usage: tierA X0 CAP out.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef uint64_t u64;

static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage: %s X0 CAP out.txt\n",argv[0]); return 1; }
    u64 X0=strtoull(argv[1],0,10); unsigned CAP=(unsigned)atoi(argv[2]);
    uint16_t *cnt=calloc(X0+1,sizeof(uint16_t));
    if(!cnt){ fprintf(stderr,"alloc failed\n"); return 1; }
    u64 bmax=isqrt64(X0);
    if(CAP>60000){ fprintf(stderr,"CAP must be <= 60000\n"); return 1; }
    const unsigned SAT=65000;
    u64 total=0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(2) reduction(+:total)
    for(int par=0; par<2; par++){
        for(u64 b=(par?1:2); b<=bmax; b+=2){
            u64 rem=X0-b*b;               /* 4 a c' <= rem */
            for(u64 a=1; 4*a*a<=rem; a++){
                u64 cmax=rem/(4*a);       /* c' <= cmax */
                u64 chi=a+b-1;            /* |a-c'|<b  with c'>=a  <=>  c' <= a+b-1 */
                if(chi<cmax) cmax=chi;
                /* c' = a : one form */
                u64 D=b*b+4*a*a;
                { unsigned v=cnt[D]; cnt[D]=(uint16_t)(v+(v<SAT?1u:0u)); } total+=1;
                u64 step=4*a;
                for(u64 c=a+1; c<=cmax; c++){
                    D+=step;
                    { unsigned v=cnt[D]; cnt[D]=(uint16_t)(v+(v<SAT?2u:0u)); } total+=2;
                }
            }
        }
    }
    /* squarefree sieve to recognise fundamental discriminants */
    unsigned char *sq=malloc(X0+1); memset(sq,1,X0+1);
    for(u64 p=2; p*p<=X0; p++) for(u64 m=p*p; m<=X0; m+=p*p) sq[m]=0;
    FILE*f=fopen(argv[3],"w"); u64 nfund=0, nout=0, sumk=0, nsat=0;
    for(u64 D=5; D<=X0; D++){
        int fund=0;
        if(D%4==1) fund=sq[D];
        else if(D%4==0){ u64 m=D/4; fund=(m%4==2||m%4==3)&&sq[m]; }
        if(!fund) continue;
        nfund++; sumk+=cnt[D]; if(cnt[D]>=SAT) nsat++;
        if(cnt[D]<=CAP){ fprintf(f,"%llu %u\n",(unsigned long long)D,(unsigned)cnt[D]); nout++; }
    }
    fclose(f);
    fprintf(stderr,"X0=%llu  triples=%llu  fundamental=%llu  saturated_fundamental=%llu  sum_kappa=%llu  listed(kappa<=%u)=%llu\n",
        (unsigned long long)X0,(unsigned long long)total,(unsigned long long)nfund,(unsigned long long)nsat,(unsigned long long)sumk,CAP,(unsigned long long)nout);
    return 0;
}
