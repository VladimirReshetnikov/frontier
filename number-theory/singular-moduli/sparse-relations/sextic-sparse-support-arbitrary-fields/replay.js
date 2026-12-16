// Exact finite certificate for arbitrary coefficient fields at class number six.
// Run: node replay.js
// This replay checks the complete order list, the subgroup orbits, and the
// degree-four minors using outward-rounded dyadic interval arithmetic. The
// degree-three and degree-six statements use the preceding coefficient-field
// and rational support theorems described in the companion proof.
// Mark Watkins, Class numbers of imaginary quadratic fields, Table 4:
// https://magma.maths.usyd.edu.au/~watkins/papers/smallcn.pdf
"use strict";

function reduced(D){
 const forms=[];
 for(let a=1;3*a*a<=D;a++)for(let b=-a;b<=a;b++){
  if((b*b+D)%(4*a))continue;const c=(b*b+D)/(4*a);
  if(c<a||(b<0&&(a===c||b===-a)))continue;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  if(gcd(gcd(a,b),c)===1)forms.push([a,b,c]);
 }
 return forms;
}

const orders18=[
 87,104,116,135,140,152,175,176,200,204,207,212,
 216,244,247,300,304,324,339,348,364,368,396,411,
 424,432,436,451,459,460,472,484,492,496,515,531,
 540,588,628,648,675,676,688,700,707,747,748,771,
 808,828,835,843,856,867,891,931,940,963,988,1048,
 1059,1068,1072,1075,1083,1099,1107,1108,1147,1192,1203,1219,
 1267,1315,1323,1347,1363,1432,1563,1588,1603,1612,1675,1708,
 1843,1915,1963,2227,2283,2403,2443,2515,2563,2608,2787,2923,
 3235,3427,3523,3763,4075
];


const precision=512n, unit=1n<<precision;
function need(ok,msg){if(!ok)throw Error(msg);}
function floorDiv(n,d){
 need(d>0n,"positive denominator");
 const q=n/d;return n<0n&&n%d!==0n?q-1n:q;
}
const ceilDiv=(n,d)=>-floorDiv(-n,d);
const I=n=>[BigInt(n)*unit,BigInt(n)*unit];
const frac=(n,d)=>[floorDiv(BigInt(n)*unit,BigInt(d)),ceilDiv(BigInt(n)*unit,BigInt(d))];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const neg=a=>[-a[1],-a[0]];
const sub=(a,b)=>add(a,neg(b));
const mulN=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n];
const divN=(a,n)=>[floorDiv(a[0],n),ceilDiv(a[1],n)];
function mul(a,b){
 const t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
 let low=t[0],high=t[0];
 for(const v of t){if(v<low)low=v;if(v>high)high=v;}
 return [floorDiv(low,unit),ceilDiv(high,unit)];
}
function rec(a){
 need(a[0]>0n,"positive reciprocal");
 return [floorDiv(unit*unit,a[1]),ceilDiv(unit*unit,a[0])];
}
const ratio=(a,b)=>mul(a,rec(b));
function widen(a,eps){need(eps[1]>=0n,"nonnegative error");return [a[0]-eps[1],a[1]+eps[1]];}
function sqrtInt(x){
 need(x>=0n,"nonnegative integer");
 if(x<2n)return x;
 let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));
 for(;;){const b=(a+x/a)/2n;if(b>=a)return a;a=b;}
}
function sqr(a){
 if(a[0]>=0n)return [floorDiv(a[0]*a[0],unit),ceilDiv(a[1]*a[1],unit)];
 if(a[1]<=0n)return sqr(neg(a));
 const n=-a[0]>a[1]?-a[0]:a[1];return [0n,ceilDiv(n*n,unit)];
}
function sqrt(a){return [sqrtInt(a[0]*unit),sqrtInt(a[1]*unit)+1n];}
const cadd=(z,w)=>[add(z[0],w[0]),add(z[1],w[1])];
const cneg=z=>[neg(z[0]),neg(z[1])];
const cconj=z=>[z[0],neg(z[1])];
const cmul=(z,w)=>[sub(mul(z[0],w[0]),mul(z[1],w[1])),add(mul(z[0],w[1]),mul(z[1],w[0]))];
const cscale=(z,a)=>[mul(z[0],a),mul(z[1],a)];
const cnorm=z=>sqrt(add(sqr(z[0]),sqr(z[1])));
const cexact=(x,y=0)=>[I(x),I(y)];
function atanInv(t){
 let sum=I(0),p=t;
 for(let k=0;k<96;k++,p*=t*t){
  const a=frac(1n,BigInt(2*k+1)*p);
  sum=add(sum,k%2?neg(a):a);
 }
 return widen(sum,frac(1n,193n*p));
}
const pi=sub(mulN(atanInv(5n),16n),mulN(atanInv(239n),4n));
function realExp(x){
 const a=divN(x,256n);need(a[0]>=0n&&a[1]<=unit,"exp series on [0,1]");
 let z=I(1),t=z;
 for(let k=1;k<=96;k++){t=divN(mul(t,a),BigInt(k));z=add(z,t);}
 t=divN(mul(t,a),97n);
 z=[z[0],z[1]+2n*t[1]];
 for(let j=0;j<8;j++)z=sqr(z);
 return z;
}
function phase(a,b){
 if(b===0)return cexact(1);
 if(b===a)return cexact(-1);
 const x=divN(mulN(pi,BigInt(b)),BigInt(a));
 need(x[0]>=0n&&x[1]<4n*unit,"phase series on [0,4]");
 let z=cexact(1),t=I(1);
 for(let k=1;k<=96;k++){
  t=divN(mul(t,x),BigInt(k));
  const i=k%2;
  z[i]=add(z[i],k%4>1?neg(t):t);
 }
 const eps=mulN(divN(mul(t,x),97n),2n);
 return z.map(w=>widen(w,eps));
}
function jCoefficients(N){
 const f=Array(N+1).fill(0n);f[0]=1n;
 for(let d=1;d<=N;d++)for(let k=d;k<=N;k+=d)f[k]+=240n*BigInt(d)**3n;
 function mulSeries(a,b){
  const out=Array(N+1).fill(0n);
  for(let i=0;i<=N;i++)if(a[i])for(let j=0;i+j<=N;j++)if(b[j])out[i+j]+=a[i]*b[j];
  return out;
 }
 let q=mulSeries(f,mulSeries(f,f));
 for(let d=1;d<=N;d++){
  const factor=Array(N+1).fill(0n);factor[0]=1n;
  let c=1n;for(let k=1;d*k<=N;k++){c=c*BigInt(23+k)/BigInt(k);factor[d*k]=c;}
  q=mulSeries(q,factor);
 }
 need(q.slice(0,6).join(",")==="1,744,196884,21493760,864299970,20245856256","known q coefficients");
 return q;
}
const seriesDepth=96, series=jCoefficients(seriesDepth);
function intervalJ(D,a,b){
 const x=divN(mul(pi,sqrt(I(D))),BigInt(a));
 const r=realExp(x),mag=rec(r),u=phase(a,b);
 need(mag[1]*200n<unit,"q magnitude < 1/200");
 const q=cscale(u,mag),principal=cscale(cconj(u),r);
 let acc=cexact(series[seriesDepth]);
 for(let k=seriesDepth-1;k>=1;k--)acc=cadd(cmul(acc,q),cexact(series[k]));
 const err=frac(25600n,1n<<BigInt(seriesDepth));
 const j=cadd(principal,acc).map(t=>widen(t,err));
 return {j,abs:cnorm(j),a,b};
}


function pow(a,k){
 let p=I(1);
 while(k){if(k%2)p=mul(p,a);a=sqr(a);k=Math.floor(k/2);}
 return p;
}
function cpow(a,k){
 let p=cexact(1);
 while(k){if(k%2)p=cmul(p,a);a=cmul(a,a);k=Math.floor(k/2);}
 return p;
}
function permutations(n){
 const all=[];
 function visit(p,inv){
  if(p.length===n){all.push({p,sign:inv%2?-1:1});return;}
  for(let i=0;i<n;i++)if(!p.includes(i))visit([...p,i],inv+p.filter(j=>j>i).length);
 }
 visit([],0);
 return all;
}
const permutations4=permutations(4),permutations3=permutations(3);
function tail(m,gaps){
 let sum=I(0);
 for(const {p} of permutations4.slice(1)){
  let term=I(1);
  for(let k=0;k<3;k++){
   const first=p.slice(0,k+1).sort((a,b)=>a-b);
   for(let i=0;i<=k;i++)if(first[i]>i)term=mul(term,pow(ratio(m[i],m[first[i]]),gaps[k]));
  }
  sum=add(sum,term);
 }
 return sum;
}
function minor3(z,a,b){
 let det=cexact(0);
 for(const {p,sign} of permutations3){
  const term=cmul(cpow(z[p[1]],a),cpow(z[p[2]],a+b));
  det=cadd(det,sign===1?term:cneg(term));
 }
 return det;
}
function confirm4075(rows,m){
 const thresholds=[tail(m,[11,1,1])[1],tail(m,[1,10,1])[1]];
 need(thresholds.every(x=>x<unit),"4075 unbounded-gap bounds");
 need(rows[0].b===rows[0].a&&rows[1].b<rows[1].a&&rows[2].b<rows[2].a,"4075 real and complex ordering");
 const drift=mulN(ratio(m[2],m[3]),18n);
 let min=unit,checked=0;
 for(const s of [1,-1]){
  const j=rows.slice(0,3).map(r=>r.j);
  if(s<0)j[1]=cconj(j[1]);
  for(let a=1;a<=10;a++)for(let b=1;b<=9;b++){
   const det=cnorm(minor3(j,a,b)),lead=mul(pow(m[1],a),pow(m[2],a+b)),lower=ratio(det,lead)[0];
   if(lower<min)min=lower;
   need(lower*32n>unit&&lower>drift[1],"4075 three-row minor dominates all other leading positions");
   checked++;
  }
 }
 return {checked,marginFloor10K:Number(10000n*min/unit),
   farTailCeil10K:thresholds.map(a=>Number(ceilDiv(10000n*a,unit))),tinyTail:drift[1]<(unit>>250n)};
}
function runCertificate(){
 let rearrangement=0,worst=0n,worstD=0,outer=null,rowsChecked=0;
 for(const D of orders18){
  const forms=reduced(D), representatives=forms.filter(a=>a[1]>=0);
  need(forms.length===6&&representatives.length===4,"reduced forms for "+D);
  need(representatives.filter(([a,b,c])=>b===0||a===b||a===c).length===2,
       "exactly two real forms for "+D);
  const rows=representatives.map(([a,b])=>intervalJ(D,a,b)).sort((a,b)=>a.abs[0]<b.abs[0]?-1:1);
  need(rows[3].a===1,"principal modulus strictly largest for "+D);
  const m=rows.map(a=>a.abs);
  need(m.every((a,i)=>a[0]>0n&&(!i||a[0]>m[i-1][1])),"four strictly ordered magnitudes for "+D);
  rowsChecked+=rows.length;
  const x=tail(m,[1,1,1])[1];
  if(x<unit){
   rearrangement++;
   if(x>worst){worst=x;worstD=D;}
  }else{
   need(D===4075,"only 4075 needs the last check");
   outer=confirm4075(rows,m);
  }
 }
 need(rearrangement===100&&outer!==null,"complete degree-four certificate");
 return {orders:orders18.length,rowsChecked,rearrangement,worstD,
         worstTailCeil10K:Number(ceilDiv(10000n*worst,unit)),exceptional4075:outer};
}


function factors(n){
 const out=[];
 for(let p=2;p*p<=n;p++)if(n%p===0){
  let a=0;do{n/=p;a++;}while(n%p===0);
  out.push([p,a]);
 }
 if(n>1)out.push([n,1]);
 return out;
}
function modN(a,p){return (a%p+p)%p;}
function squarefree(n){return factors(n).every(([,a])=>a===1);}
function fundamental(D){
 return (modN(-D,4)===1&&squarefree(D))||
        (D%4===0&&[2,3].includes(modN(-D/4,4))&&squarefree(D/4));
}
function character(D,p){
 const residue=modN(D,p);if(residue===0)return 0;
 if(p===2)return [1,7].includes(modN(D,8))?1:-1;
 let k=(p-1)/2,x=residue,r=1;
 while(k){if(k%2)r=r*x%p;x=x*x%p;k=Math.floor(k/2);}
 return r===1?1:-1;
}
const conductors=Array.from({length:648},(_,i)=>i+1).map(f=>{
 const F=factors(f),phi=F.reduce((a,[p,k])=>a*p**(k-1)*(p-1),1);
 return {f,F,phi};
}).filter(r=>r.phi<=18);
function regenerateOrders(){
 const all=[],baseCounts=Array(7).fill(0);
 for(let D=3;D<=3763;D++){
  if(!fundamental(D))continue;
  const h=reduced(D).length;
  if(h>6)continue;
  baseCounts[h]++;
  for(const {f,F} of conductors){
   const i=f===1?1:(D===3?3:D===4?2:1);
   const n=F.reduce((a,[p,k])=>a*p**(k-1)*(p-character(-D,p)),h);
   need(n%i===0,"integer ring class number");
   if(n===6*i)all.push(D*f*f);
  }
 }
 all.sort((a,b)=>a-b);
 need(new Set(all).size===101&&all.join(",")===orders18.join(","),"complete order list");
 need(baseCounts.slice(1).join(",")==="9,18,16,54,25,51","Watkins class-number counts");
 return {baseCounts:baseCounts.slice(1),conductors:conductors.length,maxOrder:all.at(-1)};
}
function groupCensus(){
 const comp=(a,b)=>{
  const i=a%6,j=b%6,c=Math.floor(a/6),d=Math.floor(b/6);
  return modN(i+(c?-j:j),6)+6*(c^d);
 };
 const hist={},quartic=[];
 for(let mask=1;mask<4096;mask+=2){
  const g=Array.from({length:12},(_,j)=>j).filter(j=>(mask>>j)&1);
  if(!g.every(a=>g.every(b=>(mask>>comp(a,b))&1)))continue;
  const orbit=[...new Set(g.map(a=>a%6))].sort((a,b)=>a-b);
  const key=g.length+"/"+orbit.length;hist[key]=(hist[key]??0)+1;
  if(orbit.length===3)need(orbit.join(",")==="0,2,4","degree-three orbit");
  if(orbit.length===4){
   need(g.length===4&&(mask>>3&1),"degree-four subgroup with antipodal symmetry");
   quartic.push(orbit);
  }
 }
 need(quartic.length===2&&quartic.every(e=>e.includes(0)&&e.includes(3)&&
      e.every(x=>e.includes((x+3)%6))),"all degree-four orbits");
 return {subgroups:Object.values(hist).reduce((a,b)=>a+b,0),subgroupOrderAndOrbit:hist,quartic};
}


function complexRec(z){
 return cscale(cconj(z),rec(add(sqr(z[0]),sqr(z[1]))));
}
function complexWiden(z,error){return z.map(t=>widen(t,error));}
function qProductJ(D,a,b,N=32){
 const x=divN(mul(pi,sqrt(I(D))),BigInt(a)),r=realExp(x),inverse=rec(r),u=phase(a,b);
 const q=cscale(u,inverse);
 let p=cexact(1),qn=p,e4=p;
 for(let n=1;n<=N;n++){
  qn=cmul(qn,q);
  let divsum=0;
  for(let d=1;d<=n;d++)if(n%d===0)divsum+=d**3;
  e4=cadd(e4,cscale(qn,I(240*divsum)));
  p=cmul(p,cadd(cexact(1),cneg(qn)));
 }
 e4=complexWiden(e4,frac(2n*2n**BigInt(N),25n**BigInt(N)));
 const pTail=complexWiden(cexact(1),frac(4n,200n**BigInt(N+1)));
 p=cmul(p,pTail);
 return cmul(cscale(cconj(u),r),cmul(cpow(e4,3),complexRec(cpow(p,24))));
}
function plainMinor3(z,a,b){
 const diff=(i,j,e)=>cadd(cpow(z[i],e),cneg(cpow(z[j],e)));
 return cadd(cmul(diff(1,0,a),diff(2,0,a+b)),cneg(cmul(diff(2,0,a),diff(1,0,a+b))));
}
function auditCertificate(){
 let roots=0,margins=0,alternateMin=unit;
 const overlap=(a,b)=>a[0]<=b[1]&&b[0]<=a[1];
 for(const D of orders18){
  const rows=reduced(D).filter(a=>a[1]>=0).map(([a,b])=>{
   const z=qProductJ(D,a,b),main=intervalJ(D,a,b);
   need(z.every((q,i)=>overlap(q,main.j[i])),"two independent q expansions overlap");
   roots++;return {z,m:cnorm(z),a};
  }).sort((a,b)=>a.m[0]<b.m[0]?-1:1);
  const m=rows.map(x=>x.m);
  need(rows[3].a===1,"independent principal root ordering");
  need(m.every((x,i)=>!i||x[0]>m[i-1][1]),"independent absolute value ordering");
  if(D!==4075){
   need(tail(m,[1,1,1])[1]<unit,"independent q product tail");
   continue;
  }
  need(tail(m,[11,1,1])[1]<unit&&tail(m,[1,10,1])[1]<unit,"independent far tail");
  need(mulN(ratio(m[2],m[3]),18n)[1]<(unit>>250n),"independent principal-root error bound");
  for(const s of [1,-1]){
   const j=rows.slice(0,3).map(r=>r.z);
   if(s<0)j[1]=cconj(j[1]);
   for(let a=1;a<=10;a++)for(let b=1;b<=9;b++){
    const lead=mul(pow(m[1],a),pow(m[2],a+b));
    const ratioLower=ratio(cnorm(plainMinor3(j,a,b)),lead)[0];
    if(ratioLower<alternateMin)alternateMin=ratioLower;
    need(ratioLower*32n>unit,"independent 3 by 3 minor certificate");
    margins++;
   }
  }
 }
 return {rootIntervals:roots,smallMinors:margins,smallestCertifiedRatioTimes10000:
         Number(10000n*alternateMin/unit)};
}


function cubicExample(){
 const f=x=>x*x*x-x*x+2*x+1,df=x=>3*x*x-2*x+2;
 need(f(1)!==0&&f(-1)!==0,"example monic irreducible cubic");
 const b=-1,c=2,d=1,disc=b*b*c*c-4*c*c*c-4*b*b*b*d-27*d*d+18*b*c*d;
 need(disc===-87&&reduced(87).length===6,"example discriminant and class number");
 const residual=[3,29].map(p=>Array.from({length:p},(_,x)=>x).filter(x=>f(x)%p===0)
  .map(x=>[x,df(x)%p!==0]));
 need(JSON.stringify(residual)==="[[[1,false],[2,true]],[[9,true],[25,false]]]","simple and double roots at ramified primes");
 return {polynomial:"x^3 - x^2 + 2x + 1",discriminant:disc,residual};
}
// A compact explicit witness at -87, and a direct CM reconstruction of its
// normalized class polynomial. Polynomials in x and theta are ascending.
function explicitFactorization87(){
 const coeff=[372020739562961n,986954172577575n,3835004070048021n,
  736696559278760n,7513655166n,1576818285n,1n];
 const minus=(a,b)=>a.map((v,i)=>v-b[i]);
 const constant=a=>[a,0n,0n];
 const times=(a,b)=>{
  const c=Array(5).fill(0n);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
  // theta^3 = theta^2 - 2 theta - 1.
  for(let i=4;i>=3;i--){c[i-1]+=c[i];c[i-2]-=2n*c[i];c[i-3]-=c[i];}
  return c.slice(0,3);
 };
 const A=[1236486212n,-676132965n,485502462n];
 const B=[6127904636n,-3350850327n,2406102129n];
 const F=[B,A,constant(1n)],rem=coeff.map(constant),Q=[];
 for(let i=6;i>=2;i--){
  Q[i-2]=rem[i];
  for(let j=0;j<=2;j++)rem[i-2+j]=minus(rem[i-2+j],times(Q[i-2],F[j]));
 }
 need(rem.every(c=>c.every(v=>v===0n)),"explicit normalized quadratic times quartic");
 let c=[cexact(1)];
 const rows=reduced(87).filter(([,b])=>b>=0);
 for(const [a,b] of rows){
  let z=cscale(qProductJ(87,a,b,64),frac(1,3375));
  if(a!==1)need(cnorm(z)[1]<unit*10000n,"all nonprincipal normalized moduli below 10000");
  const zs=b>0&&b!==a?[z,cconj(z)]:[z];
  for(const root of zs){
   const w=Array.from({length:c.length+1},()=>cexact(0));
   for(let i=0;i<c.length;i++){w[i]=cadd(w[i],cmul(c[i],cneg(root)));w[i+1]=cadd(w[i+1],c[i]);}
   c=w;
  }
 }
 need(c.length===7,"six CM roots at -87");
 for(let i=0;i<7;i++){
  const [re,im]=c[i],original=coeff[i]*3375n**BigInt(6-i);
  const scaled=mulN(re,3375n**BigInt(6-i));
  need(re[0]<=coeff[i]*unit&&coeff[i]*unit<=re[1]&&im[0]<=0n&&0n<=im[1],
    "normalized class polynomial coefficient enclosure");
  need(scaled[0]>(original-1n)*unit&&scaled[1]<(original+1n)*unit,
    "unique algebraic integer coefficient in the unscaled class polynomial");
 }
 const f=x=>x*x*x-x*x+2*x+1;
 need(f(-1)<0&&f(0)>0,"unique real theta is in (-1,0)");
 need(A[0]>20000n&&A[1]<0n&&A[2]>0n,"real quadratic must contain principal root by Vieta");
 return {normalization:3375,sextic:coeff.map(String),quadratic:[F[0],F[1]].map(c=>c.map(String)),
    quartic:Q.map(c=>c.map(String))};
}
console.log(JSON.stringify({
 orderList:regenerateOrders(), group:groupCensus(), primary:runCertificate(),
 audit:auditCertificate(),example:cubicExample(),explicitFactorization:explicitFactorization87()
},null,2));
