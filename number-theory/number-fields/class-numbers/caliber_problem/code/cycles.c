/* For each line "D kappa" on stdin (D a positive fundamental discriminant) this program
 *   mode 0:  walks the principal cycle of reduced forms and prints  "D kappa l0"  where l0 is its
 *            length (= period of the continued fraction of the reduced principal number);
 *            h(D) = 1 if and only if l0 = kappa.
 *   mode 1:  enumerates ALL reduced forms through Lemma 1, checks their number against kappa,
 *            splits them into cycles of the continued fraction map and prints
 *            "D kappa h  len_1 len_2 ... len_h"  (lengths sorted, principal cycle first is NOT assumed).
 *   mode 2:  input lines "D x" (x ignored); prints "D kappa" with kappa computed from Lemma 1.
 * Integer arithmetic only.   usage: cycles MODE < list.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef long long ll;
static ll isqrtll(ll n){ ll r=(ll)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
/* continued fraction step on a reduced form (a,b,-c'):  omega=(b+sqrt D)/(2a) -> 1/(omega-floor omega) */
static inline void step(ll D, ll r, ll *a, ll *b){ ll q=(*b+r)/(2*(*a)); ll b1=2*(*a)*q-*b; ll a1=(D-b1*b1)/(4*(*a)); *a=a1; *b=b1; }
static int cmp(const void*x,const void*y){ int a=*(const int*)x,b=*(const int*)y; return (a>b)-(a<b); }
int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0; ll D; int kap;
    ll *fa=malloc(70000*sizeof(ll)), *fb=malloc(70000*sizeof(ll)); char *seen=malloc(70000); int *lens=malloc(70000*sizeof(int));
    while(scanf("%lld %d",&D,&kap)==2){
        ll r=isqrtll(D);
        if(mode==0){
            ll b0=((r-D)%2==0)?r:r-1;             /* largest b <= r with b = D mod 2 */
            ll a=1,b=b0; int l=0;
            do{ step(D,r,&a,&b); l++; } while(!(a==1&&b==b0) && l<=kap);
            printf("%lld %d %d\n",D,kap,l);
        } else {
            int n=0;
            for(ll b=1;b<=r;b++){ if((b-D)%2) continue; ll m=(D-b*b)/4; if(m<=0) continue;
                for(ll a=1;a*a<=m;a++) if(m%a==0){ ll c=m/a; if(c-a<b){ if(mode==2){ n+=(c!=a)?2:1; continue; } fa[n]=a; fb[n]=b; n++; if(c!=a){ fa[n]=c; fb[n]=b; n++; } } } }
            if(mode==2){ printf("%lld %d\n",D,n); continue; }
            if(n!=kap){ fprintf(stderr,"COUNT MISMATCH D=%lld kappa=%d forms=%d\n",D,kap,n); return 2; }
            for(int i=0;i<n;i++) seen[i]=0;
            int h=0;
            for(int i=0;i<n;i++) if(!seen[i]){
                ll a=fa[i],b=fb[i]; int l=0;
                do{ int j; for(j=0;j<n;j++) if(fa[j]==a&&fb[j]==b) break;
                    if(j==n||seen[j]){ fprintf(stderr,"CYCLE ERROR D=%lld\n",D); return 3; }
                    seen[j]=1; l++; step(D,r,&a,&b); } while(!(a==fa[i]&&b==fb[i]));
                lens[h++]=l; }
            qsort(lens,h,sizeof(int),cmp);
            printf("%lld %d %d ",D,kap,h); for(int i=0;i<h;i++) printf(" %d",lens[i]); printf("\n");
        }
    }
    return 0;
}
