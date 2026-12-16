#!/usr/bin/env node
'use strict';
// Exact quadratic-coefficient support census for class-number-six singular moduli.
// By default prints the three new factorization certificates and the genus-field audit.
// Run with --csv for the complete list of 101 orders and their quadratic coefficient fields.
// Class polynomial pin: https://github.com/VladimirReshetnikov/ProveIt/blob/10802a6b360d5cdce48698261bc305e57a934b1f/Analysis/GeneralizedRiemannHypothesis/Research/grh_sparse_singular_moduli/checks/five_small_witnesses.json
// The proof uses the prior rational seven-term census for 95 orders and the prior quadratic proofs at -87, -432 and -1323.

const HC={"339":["419198194184232019280311537075670994855640493457408","114053138969457254141239955759498317338331054080","33494559320437814886965525300815718579699712","-527926973475401681480399895797881110528","3119834163056249586908843992940544","13207870721923966705729536","1"],"348":["692471208858544440424465339478399814605712890625","-557628723010969157792086142065436920166015625","175290702692535339653340200368891845703125","-29003873161616986468921515894234375000","8632839017824414061478365881968750","-28321147554737698717243875","1"],"675":["-518934241375857119324489861138068922472670611351011328000","365545010929303872566806343360090400895165551083520000","-40403338809853991973278867579964893049937251532800","3283548433378494044784212121590732589681868800","36741609284830353098825275576161864253440","280244748103684391377172529765089280","1"]};
function need(a,s){if(!a)throw Error(s);}
function mod(x,m){return (x%m+m)%m;}
function inverse(a,M){
 let x=M,y=mod(a,M),s=0n,t=1n;
 while(y){const q=x/y;[x,y]=[y,x-q*y];[s,t]=[t,s-q*t];}
 need(x===1n,'base-ring unit');return mod(s,M);
}
function quadratic(D,M){
 D=BigInt(D);
 const norm=([a,b])=>[mod(a,M),mod(b,M)],z=[0n,0n],o=[1n,0n];
 const add=([a,b],[c,d])=>norm([a+c,b+d]),neg=([a,b])=>norm([-a,-b]),sub=(x,y)=>add(x,neg(y));
 const mul=([a,b],[c,d])=>norm([a*c+D*b*d,a*d+b*c]);
 const conjugate=([a,b])=>norm([a,-b]),scale=([a,b],x)=>norm([a*x,b*x]);
 const inv=([a,b])=>scale([a,-b],inverse(a*a-D*b*b,M));
 const eq=([a,b],[c,d])=>a===c&&b===d;
 return {z,o,norm,add,neg,sub,mul,conjugate,scale,inv,eq};
}
function polyProd(a,b,R){
 const c=Array.from({length:a.length+b.length-1},()=>R.z);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=R.add(c[i+j],R.mul(a[i],b[j]));
 return c;
}
function computeCorrection(f,g,R){
 const a=Array.from({length:6},(_,i)=>Array.from({length:12},(_,j)=>{
  if(j<3)return g[i-j]??R.z;
  if(j<6)return f[i-(j-3)]??R.z;
  return +(j===i+6)?R.o:R.z;
 }));
 for(let j=0;j<6;j++){
  let k=j;while(k<6&&R.eq(a[k][j],R.z))k++;
  if(k===6)return null;
  [a[k],a[j]]=[a[j],a[k]];
  const inv=R.inv(a[j][j]);for(let l=j;l<12;l++)a[j][l]=R.mul(inv,a[j][l]);
  for(let k=0;k<6;k++)if(k!==j&&!R.eq(a[k][j],R.z)){
   const u=a[k][j];for(let l=j;l<12;l++)a[k][l]=R.sub(a[k][l],R.mul(u,a[j][l]));
  }
 }
 return a.map(x=>x.slice(6));
}
function liftCubicPoly(h,p,D,f0,g0,K){
 const Q=BigInt(p),M=Q**BigInt(K),F=quadratic(D,Q),R=quadratic(D,M);
 const C=computeCorrection(f0,g0,F);need(C,'coprime starting factors');
 const f=f0.slice(),g=g0.slice(),G=h.map(x=>R.norm([x,0n]));
 let q=Q;
 for(let k=1;k<K;k++,q*=Q){
  const product=polyProd(f,g,R),e=G.slice(0,6).map((x,j)=>{
   const u=R.sub(x,product[j]);need(u.every(t=>t%q===0n),'Hensel divisibility');
   return F.norm(u.map(x=>x/q));
  });
  const v=C.map(a=>a.reduce((s,x,j)=>F.add(s,F.mul(x,e[j])),F.z));
  for(let j=0;j<3;j++){
   f[j]=R.add(f[j],R.scale(v[j],q));g[j]=R.add(g[j],R.scale(v[j+3],q));
  }
 }
 need(polyProd(f,g,R).every((u,i)=>R.eq(u,G[i])),'full lifted product');
 return {f,g,Q,M,R};
}
function candidates(h,D,p){
 const F=quadratic(D,BigInt(p)),field=Array.from({length:p*p},(_,i)=>[BigInt(i%p),BigInt(Math.floor(i/p))]);
 const out=[],HH=h.map(x=>F.norm([x,0n]));
 for(const a of field){
  const aa=F.conjugate(a);
  if(!F.eq(F.mul(a,aa),HH[0]))continue;
  for(const b of field){
   const bb=F.conjugate(b);
   if(!F.eq(F.add(F.mul(a,bb),F.mul(aa,b)),HH[1]))continue;
   for(const c of field){
    const f=[a,b,c,F.o],g=f.map(F.conjugate);
    if(polyProd(f,g,F).every((x,j)=>F.eq(x,HH[j]))&&computeCorrection(f,g,F))out.push([f,g]);
   }
  }
 }
 return out;
}
function rationalParts(Z,B,D,h){
 const {R,M,f,g}=Z,center=x=>{const y=mod(x,M);return y>M/2n?y-M:y;};
 const f1=f.map((x,j)=>x.map(t=>center(2n*B**BigInt(3-j)*t))),g1=g.map((x,j)=>x.map(t=>center(2n*B**BigInt(3-j)*t)));
 if(!f1.every(([a,b],i)=>a===g1[i][0]&&b===-g1[i][1]))return null;
 const c=Array.from({length:7},()=>[0n,0n]);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  const [a,b]=f1[i],[x,y]=g1[j];c[i+j][0]+=a*x+BigInt(D)*b*y;c[i+j][1]+=a*y+b*x;
 }
 if(!c.every(([a,b],i)=>a===4n*h[i]&&b===0n))return null;
 need(f1[3][0]===2n&&f1[3][1]===0n,'monic factor');
 return {f1,g1};
}
function cubicField(d,p,D,B,K){
 need(p%2!==0&&Array.from({length:p},(_,i)=>i).every(i=>i*i%p!==D%p),'unramified quadratic reconstruction chart');
 const H=HC[d].map(BigInt),h=H.map((x,j)=>{const b=B**BigInt(6-j);need(x%b===0n,'integral scaled polynomial');return x/b;});
 const roots=candidates(h,D,p),matches=[];
 for(const f of roots){
  const Z=liftCubicPoly(h,p,D,...f,K),m=rationalParts(Z,B,D,H);
  if(m)matches.push(m);
 }
 need(matches.length===2,'unique pair of quadratic cubics');
 return {order:d,p,D,B:String(B),precision:K,initialPairs:roots.length,
  cubic:matches[0].f1.map(z=>z.map(String)),conjugate:matches[0].g1.map(z=>z.map(String))};
}

function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return BigInt(x);}
function vp3(n){let k=0;if(!n)return 1000;while(n%3n===0n){n/=3n;k++;}return k;}
function liftSquare(value,coefficient,K,seed){
 let b=seed,s=3n;
 for(let j=1;j<K;j++,s*=3n){
  b=[b,b+s,b+2n*s].find(x=>(coefficient*x*x-value)%(3n*s)===0n);
  need(b!==undefined,'lift square root with fixed residue');
 }
 return b;
}
function scaledCoefficients(cubic,scale,M,D){
 const R=quadratic(D,M),inv2=inverse(2n,M);
 return cubic.map((pair,i)=>{
  const b=scale**BigInt(3-i),v=pair.map(BigInt);
  need(v.every(x=>x%b===0n),'integral rational scaling of cubic');
  return R.norm(v.map(x=>x/b*inv2));
 });
}
function cubicProofData(result){
 const {order,D,cubic,conjugate}=result,B=order===675?3n:27n;
 const K=16,M=3n**BigInt(K),R=quadratic(D,M),r=quadratic(D,3n);
 const F=[cubic,conjugate].map(P=>scaledCoefficients(P,B,M,D));
 const center=[];
 let traceRows,scaledTaylorRows;
 if(order!==675){
  const s=liftSquare(-2n,1n,K,2n),b=liftSquare(2n,BigInt(D),K,1n),w=R.scale([s,b],inverse(2n,M));
  const wb=R.conjugate(w);
  const w2=R.mul(w,w),w3=R.mul(w2,w),w4=R.mul(w2,w2);
  need(R.eq(w3,wb)&&R.eq(w4,R.neg(R.o)),'primitive eighth-root phase');
  traceRows=F.map(f=>{
   const opts=[w,wb].filter(z=>r.eq(r.norm(f[0]),r.neg(r.mul(r.mul(r.norm(z),r.norm(z)),r.norm(z)))));
   need(opts.length===1,'phase chart from starting factor');
   const omega=opts[0];center.push(r.norm(omega));
   const O=[R.o,omega,R.mul(omega,omega)];O.push(R.mul(omega,O[2]));
   const g=f.map((_,i)=>{
    const z=f.reduce((s,c,j)=>j<i?s:R.add(s,R.scale(R.mul(c,O[j]),choose(j,i))),R.z);
    const p=3n**BigInt(3-i);
    need(z.every(x=>x%p===0n),'integral depth-one cubic');
    return r.norm(R.mul(z.map(x=>x/p),R.inv(O[3])));
   });
   need(r.eq(g[2],r.z)&&r.eq(g[3],r.o),'vanishing normalized log trace');
   return g.map(a=>a.map(Number));
  });
 }else{
  scaledTaylorRows=F.map(f=>f.map((_,i)=>f.reduce((s,c,j)=>j<i?s:R.add(s,R.scale(c,choose(j,i))),R.z).map(x=>Number(x%9n))));
  need(scaledTaylorRows.every(g=>JSON.stringify(g)==='[[6,0],[3,0],[6,0],[1,0]]'),'ramified cubic Taylor coefficients');
 }
 return {order,D,B:String(B),phaseResidues:center.map(x=>x.map(Number)),traceRows,scaledTaylorRows};
}
function polynomialPowers(c,M,D,P,N){
 const R=quadratic(D,M),f=scaledCoefficients(c,BigInt(P),M,D),a=[[R.o,R.z,R.z]];
 for(let j=1;j<=N;j++){
  const u=a[j-1];
  a.push(f.slice(0,3).map((x,i)=>R.sub(u[i-1]??R.z,R.mul(x,u[2]))));
 }
 function product(x,y){
  const U=Array.from({length:5},()=>R.z);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)U[i+j]=R.add(U[i+j],R.mul(x[i],y[j]));
  for(let j=4;j>=3;j--)for(let i=0;i<3;i++)U[j-3+i]=R.sub(U[j-3+i],R.mul(U[j],f[i]));
  return U.slice(0,3);
 }
 function power(n){
  let a=[R.o,R.z,R.z],b=[R.z,R.o,R.z];
  while(n){if(n&1n)a=product(a,b);n>>=1n;if(n)b=product(b,b);}
  return a;
 }
 return {powers:a,R,power};
}
function auditValuation(result,data,N=256){
 const {order,D,cubic,conjugate}=result,p=BigInt(data.B),M=3n**30n,r=quadratic(D,3n);
 let checked=0,large=0,residueChecks=0,seed=39637;
 const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed);};
 for(const [branch,C] of [cubic,conjugate].entries()){
  const {powers,R,power}=polynomialPowers(C,M,D,p,N);
  const w=[];
  if(order!==675){
   const u=data.phaseResidues[branch].map(BigInt);w.push(r.o);
   for(let j=1;j<8;j++)w.push(r.mul(w.at(-1),u));
  }
  function check(a,b,x,y){
   const V=a*b*(b-a),offset=vp3(V),d=R.sub(R.mul(x[1],y[2]),R.mul(x[2],y[1]));
   const expected=offset+ +(order===675&&a%3n===0n&&b%3n===0n);
   const valuation=Math.min(vp3(d[0]),vp3(d[1]));
   need(valuation===expected,'direct cubic minor valuation formula');
   if(order!==675){
    const z=3n**BigInt(offset),u=r.norm(d.map(n=>n/z*2n*inverse(V/z,3n))),n=Number((a+b-3n)%8n);
    need(r.eq(u,w[n]),'leading cubic minor phase');
    residueChecks++;
   }
  }
  for(let a=1;a<N;a++)for(let b=a+1;b<=N;b++){
   check(BigInt(a),BigInt(b),powers[a],powers[b]);checked++;
  }
  for(let k=0;k<96;k++){
   const a=1n+(rand()<<50n)+rand(),b=a+1n+(rand()<<50n)+rand();
   check(a,b,power(a),power(b));large++;
  }
 }
 return {order,checked,large,residueChecks};
}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function classForms(D){
 const arr=[];
 for(let a=1;3*a*a<=D;a++)for(let b=-a;b<=a;b++){
  if((b*b+D)%(4*a))continue;const c=(b*b+D)/(4*a);
  if(c<a||(b<0&&(a===c||-b===a))||gcd(gcd(a,b),c)!==1)continue;
  arr.push([a,b,c]);
 }
 return arr;
}
function isSquareFree(D){for(let p=2;p*p<=D;p++)if(D%(p*p)===0)return false;return true}
function fundamental(D){
 if(D%4===3)return isSquareFree(D);
 if(D%4!==0)return false;
 const n=D/4;return (n%4===1||n%4===2)&&isSquareFree(n);
}
function modNumber(a,p){return (a%p+p)%p}
function symbol(n,p){
 if(p===2)return n%2===0?0:modNumber(n,8)===1||modNumber(n,8)===7?1:-1;
 if(n%p===0)return 0;
 for(let i=1;i<p;i++)if(i*i%p===modNumber(n,p))return 1;
 return -1;
}
function factors(n){
 const q=[];
 for(let p=2;p<=n;p++)if(n%p===0){q.push(p);while(n%p===0)n/=p}
 return q;
}
function sextics(){
 const X=[],Y={1:0,2:0,3:0,6:0};
 for(let D=3;D<=3763;D++)if(fundamental(D)){
  const h=classForms(D).length;
  if(![1,2,3,6].includes(h))continue;Y[h]++;
  for(let f=1;f<=648;f++){
   let degree=h*f;for(const p of factors(f))degree=(degree/p)*(p-symbol(-D,p));
   if(f>1&&D===3)degree/=3;if(f>1&&D===4)degree/=2;
   if(degree!==6)continue;
   const d=D*f*f,forms=classForms(d);
   if(forms.length!==6)throw Error("order formula");
   const prime=[7,13].find(p=>f%p!==0&&symbol(-D,p)!==1)??0;
   X.push({D,f,d,forms,prime});
  }
 }
 return {X:X.sort((a,b)=>a.d-b.d),Y};
}

function quadraticDiscriminant(r){return r%4===1?r:4*r;}
function dyadicType(r){
 let odd=1;for(const p of factors(r))if(p!==2)odd*=p%4===1?p:-p;
 return quadraticDiscriminant(r)/odd;
}
function deltaSign(t,n){
 if(t===1)return 1;
 need(n%2===1,'odd unit');
 const four=n%4===1?1:-1,eight=n%8===1||n%8===7?1:-1;
 if(t===-4)return four;if(t===8)return eight;
 need(t===-8,'dyadic discriminant');return four*eight;
}
function genusTable(){
 const out=[];let dyadicChecks=0,classChecks=0;
 const X=sextics().X;
 for(const x of X){
  const {D,f,d,forms}=x,primes=factors(D*f),allowed=[];
  let c=1;while(f%(c*2)===0&&c<8)c*=2;
  const T=D%4===3?1:0,N=T?(D+1)/4:D/4;
  for(let k=1;k<1<<primes.length;k++){
   const r=primes.reduce((z,p,j)=>k&(1<<j)?z*p:z,1),h=dyadicType(r);
   if(h===1){allowed.push(r);continue;}
   let passes=true;
   for(let a=0;a<8;a++)for(let b=0;b<8;b+=c){
    const n=modNumber(a*a+T*a*b+N*b*b,8);if(!(n%2))continue;
    dyadicChecks++;if(deltaSign(h,n)===-1)passes=false;
   }
   if(passes)allowed.push(r);
  }
  need(allowed.length===1,'unique positive squareclass exhibited for '+d);
  const r=allowed[0],h=dyadicType(r),n0=quadraticDiscriminant(r);
  let plus=0,minus=0;
  for(const [a,b,c] of forms){
   let n=0;
   for(let i=0;i<=20&&!n;i++)for(let j=0;j<=20;j++){
    const z=a*i*i+b*i*j+c*j*j;
    if(z&&gcd(d,z)===1&&z%2){n=z;break;}
   }
   need(n,'an odd represented unit norm');
   let value=deltaSign(h,n);
   for(const p of factors(r))if(p>2)value*=symbol(n,p);
   if(value===1)plus++;else if(value===-1)minus++;
   classChecks++;
  }
  need(plus===3&&minus===3,'balanced nontrivial quadratic class character');
  out.push({disc:-d,baseDiscriminant:-D,conductor:f,quadraticRadicand:r,quadraticDiscriminant:n0});
 }
 return {rows:out,dyadicChecks,classChecks,distinctFields:new Set(out.map(x=>x.quadraticRadicand)).size};
}

const exceptional=new Map([[-87,29],[-339,113],[-348,29],[-432,3],[-675,5],[-1323,21]]);
function toCsv(rows){
 const out=['order_discriminant,base_discriminant,conductor,quadratic_radicand,quadratic_discriminant,minimum_over_quadratic_subfield,minimum_over_cubic_subfield,rational_minimum'];
 for(const x of rows){
  const rational=exceptional.has(x.disc)?'6_or_7':'7';
  out.push([x.disc,x.baseDiscriminant,x.conductor,x.quadraticRadicand,x.quadraticDiscriminant,4,3,rational].join(','));
 }
 return out.join('\n');
}
const G=genusTable();
need(G.rows.length===101&&G.distinctFields===48&&G.dyadicChecks===8384&&G.classChecks===606,'complete field census totals');
for(const [d,r] of exceptional){
 const x=G.rows.find(a=>a.disc===d);
 need(x?.quadraticRadicand===r,'quadratic field for residual sextic');
}
if(process.argv.includes('--csv')){
 console.log(toCsv(G.rows));
}else{
 for(const [order,p,D,B,K] of [[339,3,113,27n,130],[348,3,29,27n,130],[675,7,5,1n,105]]){
  const factor=cubicField(order,p,D,B,K),local=cubicProofData(factor),audit=auditValuation(factor,local);
  need(audit.checked===65280&&audit.large===192,'exact minor replay count');
  console.log(JSON.stringify({factor,local,audit}));
 }
 console.log(JSON.stringify({orders:G.rows.length,distinctFields:G.distinctFields,dyadicChecks:G.dyadicChecks,classChecks:G.classChecks}));
}

