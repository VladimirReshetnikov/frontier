// Discriminant -675, exact replay of all translated blocks and arbitrary gaps.
// Run node smd675-all-gaps-replay.js with an optional --quick or --local.
// The default runs the full finite certificates. --local checks the affine
// identity, the phase census, the exact archimedean bounds, and the two-root
// witness. --quick additionally exercises the finite-search algorithms on
// smaller block widths.
// Preconditions proved separately: rational independence through span 768,
// the arbitrary-gap five-plus-one result, and rational rank for support <=5.
// See smd675-all-gaps-proof.md for the preceding certificates and citations.
// Pinned class polynomial:
// https://github.com/VladimirReshetnikov/ProveIt/blob/10802a6b360d5cdce48698261bc305e57a934b1f/Analysis/GeneralizedRiemannHypothesis/Research/grh_sparse_singular_moduli/checks/five_small_witnesses.json#L560-L570
"use strict";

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

const coeff675=HC[675].map(BigInt);
const normal675=coeff675.map((x,j)=>{const p=3n**BigInt(6-j);need(x%p===0n,'coefficient scaling');return x/p;});
function detPowers(V,M){
 let a=Array(64).fill(0n);a[0]=1n;
 for(let i=0;i<6;i++){
  const b=Array(64).fill(0n);
  for(let mask=0;mask<64;mask++)if(a[mask]){
   let sign=1n;
   for(let j=5;j>=0;j--)if(mask&(1<<j))sign=-sign;
   else{const t=mask|(1<<j);b[t]=(b[t]+sign*a[mask]*V[i][j])%M;}
  }
  a=b;
 }
 return mod(a[63],M);
}
function powerTable675(K,cap){
 const p=3n**BigInt(K),a=[1n,0n,0n,0n,0n,0n],H=normal675.map(x=>mod(x,p)),P=[a],q=3n**BigInt(K-20);
 const inv4=inverse(4n,q),W=[1n];
 for(let e=1;e<=cap;e++){
  const w=P.at(-1);P.push(H.slice(0,6).map((x,i)=>mod((w[i-1]??0n)-x*w[5],p)));W.push(W.at(-1)*inv4%q);
 }
 return {p,P,W,q};
}
function normalizedValue(x,T){
 let V=3n;for(let j=2;j<6;j++)for(let i=2;i<j;i++)V*=BigInt(x[j]-x[i]);
 need(V!==0n,'distinct majority quotient nodes');
 let power=1n;while(V%(3n*power)===0n)power*=3n;
 need(T.p%power===0n&&T.p/power%T.q===0n,'enough raw precision');
 const ex=x.map((q,j)=>3*q+(j<2?j:2)),C=detPowers(ex.map(a=>T.P[a]),T.p);
 need(C%power===0n,'exact division by Vandermonde content');
 return Number(mod(C/power*inverse(V/power,T.q)*T.W[x.reduce((a,b)=>a+b,0)],T.q));
}
function digitsBound(d){
 return Math.ceil((7*d-3)/6);
}
function r17(x,m){return (x%m+m)%m;}
function factorial(n){let v=1;for(let j=2;j<=n;j++)v*=j;return v;}
function v17(x){if(!x)return 1000;let v=0;while(x%3===0){x/=3;v++;}return v;}
function coeffs675(K,M){
 let degree=0;while(digitsBound(degree+1)<K)degree++;
 need(K-v17(factorial(degree))>=M&&degree<=10,'interpolation precision');
 const raw=powerTable675(K+20,250),q=3**K,m=3**M,p=[1,16,256,4096,65536,1048576],z=[];
 need(raw.q===BigInt(q),'working power precision');
 function gen(t,n){if(t.length===6){z.push(t);return;}for(let j=0;j<=n;j++)gen([...t,j],n-j);}
 gen([],degree);
 const idx=a=>a.reduce((s,x,i)=>s+x*p[i],0),F=new Map();
 for(const x of z)F.set(idx(x),normalizedValue(x.map((a,j)=>a+12*j),raw));
 const reversed=z.slice().reverse();
 for(let i=0;i<6;i++)for(let k=1;k<=degree;k++)for(const x of reversed)if(x[i]>=k){
  const n=idx(x);F.set(n,r17(F.get(n)-F.get(n-p[i]),q));
 }
 const falling=Array.from({length:6},(_,i)=>{
  const s=[[1]];
  for(let j=1;j<=degree;j++)s.push(Array.from({length:j+1},(_,k)=>r17((s[j-1][k-1]??0)-(12*i+j-1)*(s[j-1][k]??0),m)));
  return s;
 });
 const C=new Map();
 for(const x of z){
  const a=F.get(idx(x)),b=x.reduce((c,d)=>c*factorial(d),1),p3=3**v17(b);
  need(a%p3===0,'minor content in Newton interpolation');
  const c=r17((a/p3%m)*Number(inverse(BigInt(b/p3),BigInt(m))),m);if(!c)continue;
  function add(i,k,v){
   if(i===6){C.set(k,r17((C.get(k)??0)+v*c,m));return;}
   for(let j=0;j<=x[i];j++){const a=falling[i][x[i]][j];if(a)add(i+1,k+j*p[i],v*a%m);}
  }
  add(0,0,1);
 }
 return {nodes:z.length,degree,coeff:z.map(x=>[x,C.get(idx(x))??0]).filter(([,n])=>n)};
}
function shiftCoefficients(C,s,m){
 const out=new Map();
 for(const [x,c] of C){
  function add(i,t,k,v){
   if(i===6){const key=t.join(',')+':'+k;out.set(key,r17((out.get(key)??0)+v,m));return;}
   if(!s.has(i))return add(i+1,[...t,x[i]],k,v);
   for(let j=0;j<=x[i];j++)add(i+1,[...t,x[i]-j],k+j,v*Number(choose(x[i],j))%m);
  }
  add(0,[],0,c);
 }
 return [...out.entries()].filter(([,v])=>v).map(([s,v])=>{const [k,d]=s.split(':');return [k,+d,v];});
}

function exactQuadratic(D){
 const b=BigInt(D),z=[0n,0n];
 const S=(x,n)=>x.map(a=>a*n),add=([a,x],[c,y])=>[a+c,x+y],mul=([a,x],[c,y])=>[a*c+b*x*y,a*y+c*x];
 const sign=([a,c])=>{
  if(a>=0n&&c>=0n)return a||c?1:0;
  if(a<=0n&&c<=0n)return -1;
  const A=a*a-b*c*c;return (A>0n?1:-1)*(a>0n?1:-1);
 };
 const abs=x=>sign(x)>=0?x:S(x,-1n);
 const discriminant=f=>{
  const [d,c,b,a]=f,a2=mul(a,a),b2=mul(b,b),c2=mul(c,c),d2=mul(d,d);
  return [mul(b2,c2),S(mul(mul(a,c),c2),-4n),S(mul(mul(b,b2),d),-4n),S(mul(a2,d2),-27n),S(mul(mul(a,b),mul(c,d)),18n)].reduce(add,z);
 };
 return {sign,abs,add,mul,S,discriminant,z};
}
function arch675(result){
 const H=HC[675].map(BigInt),N=x=>x<0n?-x:x;
 const p=1n<<18n,Q=1n<<118n,D=13n<<114n,s=1700n,r=4400n;
 const sum=(t,i)=>H.reduce((a,b,j)=>j===i?a:a+N(b)*t**BigInt(j),0n);
 need(N(H[5])*p**5n>sum(p,5),'five nondominant roots below 2^18');
 need(Q**6n>sum(Q,6),'all roots below 2^118');
 need(N(H[5])-5n*p>D,'principal magnitude lower bound');
 need(N(H[1])*r>sum(r,1)&&H[0]<0n&&H.reduce((a,b,j)=>a+b*s**BigInt(j),0n)>0n,'small isolated positive root');
 const K=exactQuadratic(5),cp=[result.cubic,result.conjugate].map(f=>f.map(c=>c.map(BigInt)));
 need(cp.every(f=>K.sign(K.discriminant(f))<0),'one real root in each cubic');
 const lc=cp.filter(f=>K.sign(K.add(K.abs(f[2]),[-6n*p,0n]))>0);
 need(lc.length===1,'identify principal cubic by trace');
 const f=lc[0],g=cp.find(a=>a!==f),A=K.abs(f[0]),B=K.abs(g[0]);
 need(K.sign(K.add(K.S(B,D),K.S(A,-128n*s)))>0,'medium-pair contrast to lower pair');
 need(K.sign(K.add(B,[-256n*s**3n,0n]))>0,'medium-pair contrast to smallest real root');
 need(D*D>128n*p*p,'dominant root also exceeds lower triple threshold');
 return {topProductBaseBits:[7,2],dominantCeilBits:118,otherCeilBits:18,principalLowerBound:String(D)};
}
function gapCutoff675(a,b,c,d){
 const E=6+18*(a+b+c+d)+100*Math.max(b,d);
 return Math.ceil(2*(6*E+5)/7);
}

function certificate675(r){
 const ex=new Map([["000000",7*81],["100000",2*81],["010000",3*81],
  ["001000",81],["000100",81],["000010",81],["000001",81]]);
 const actual=new Map(r.coeff.map(([a,v])=>[a.join(""),v]));
 let checks=0;
 for(const k of new Set([...ex.keys(),...actual.keys()])){
  need((actual.get(k)??0)%729===(ex.get(k)??0),'ordinary coefficient of normalized determinant mod 9');checks++;
 }
 return checks;
}
function chart675(e,m,r){
 const K=[0,0,0];for(const x of e)K[r17(x,3)]++;
 const b=K.indexOf(4);if(b<0||!K.every(Boolean))return null;
 const s=2-b,w=[2,3,1];let C=7,D=0;
 for(let i=0;i<6;i++){
  const k=r17(e[i]+s,3);C+=w[k]*Math.floor((e[i]+s)/3);
  if(i>=m)D+=w[k];
 }
 need(D>=1&&D<=8,'a nonempty proper block has nonzero slope modulo 9');
 const flat=D%3===0;
 if(flat&&C%3!==0)return {r,flat,impossible:true};
 const a=flat?C/3:C,d=flat?D/3:D;
 const u=r17(-a*(d%3),3); // the inverse of a nonzero element of F_3 is itself
 return {r,flat,impossible:false,u};
}
function shapeCensus675(m){
 const hist=[0,0,0,0],T=[];
 for(let n=0;n<9**4;n++){
  const u=Array.from({length:4},(_,i)=>Math.floor(n/9**i)%9);
  const A=[0,...u.slice(0,m-1)],B=[0,...u.slice(m-1)];
  let k=0;
  for(let r=0;r<3;r++){
   const z=chart675([...A,...B.map(x=>x+r)],m,r);
   if(z&&!z.impossible)k++;
  }
  need(k<=(m===3?2:1),'complete shape bound');
  hist[k]++;
 }
 return {m,hist,all:9**4,certified:hist[0],share:hist[0]/9**4};
}
const H=HC[675].map(BigInt);
function modTable(p,nMax){
 const r=x=>(x%p+p)%p,Q=BigInt(p),Z=H.slice(0,6).map(x=>r(Number(x%Q)));
 const A=new Uint32Array(5*(nMax+1)),v=[1,0,0,0,0,0];
 for(let e=0;e<=nMax;e++){
  for(let j=0;j<5;j++)A[5*e+j]=v[j+1];
  const z=v[5];
  for(let j=5;j>=0;j--)v[j]=r((v[j-1]??0)-Z[j]*z);
 }
 const M=new Int32Array(25);
 function detTest(e){
  for(let i=0;i<5;i++){
   const p=5*e[i+1],w=5*i;
   for(let j=0;j<5;j++)M[w+j]=A[p+j];
  }
  for(let i=0;i<5;i++){
   let k=i;while(k<5&&!M[5*k+i])k++;
   if(k===5)return false;
   for(let j=i;j<5;j++){const w=M[5*k+j];M[5*k+j]=M[5*i+j];M[5*i+j]=w;}
   const pivot=M[6*i];
   for(let k=i+1;k<5;k++){
    const d=M[5*k+i];
    if(d)for(let j=i+1;j<5;j++)M[5*k+j]=r(pivot*M[5*k+j]-d*M[5*i+j]);
   }
  }
  return true;
 }
 detTest.projection=(a,b)=>{
  const u=A.subarray(5*a,5*a+5),v=A.subarray(5*b,5*b+5);
  let i=-1,j=-1,uv=0;
  for(let x=0;x<5&&i<0;x++)for(let y=x+1;y<5;y++){
   const w=r(u[x]*v[y]-u[y]*v[x]);if(w){i=x;j=y;uv=w;break;}
  }
  need(i>=0,'fixed projected columns have rank two');
  const P=new Uint32Array(3*(nMax+1));
  for(let k=0,l=0;k<5;k++)if(k!==i&&k!==j){
   const ui=r(u[j]*v[k]-u[k]*v[j]),uj=r(u[k]*v[i]-u[i]*v[k]);
   for(let n=0;n<=nMax;n++){
    const o=5*n;
    P[3*n+l]=r(ui*A[o+i]+uj*A[o+j]+uv*A[o+k]);
   }
   l++;
  }
  return (n,b,c)=>{
   const x=3*n,y=3*b,z=3*c;
   const q0=(P[y+1]*P[z+2]-P[y+2]*P[z+1])%p,q1=(P[y+2]*P[z]-P[y]*P[z+2])%p,q2=(P[y]*P[z+1]-P[y+1]*P[z])%p;
   return (P[x]*q0+P[x+1]*q1+P[x+2]*q2)%p!==0;
  };
 };
 return detTest;
}

function chartTable675(){
 const P=new Uint16Array(27**4);
 let charts=0;
 for(let a=0;a<27;a++)for(let b=0;b<27;b++)for(let c=0;c<27;c++)for(let d=0;d<27;d++){
  const s=[0,a,b,0,c,d],index=a+27*b+729*c+19683*d;
  let n=0,phase=0;
  for(let r=0;r<3;r++){
   s[3]=r;s[4]=r+c;s[5]=r+d;
   const x=chart675(s,3,r);if(!x||x.impossible)continue;
   n|=(1+r+4*+x.flat+8*x.u)<<(5*phase);phase++;charts++;
  }
  need(phase<=2,'only two local phases');
  P[index]=n;
 }
 return {P,charts};
}
function powers675(cap,K){
 const M=3n**BigInt(K),H=normal675.slice(0,6).map(x=>mod(x,M)),X=new Array(5*(cap+1));
 const y=[1n,0n,0n,0n,0n,0n];
 for(let e=0;e<=cap;e++){
  for(let j=0;j<5;j++)X[5*e+j]=y[j+1];
  const v=y[5];
  for(let i=5;i>=0;i--)y[i]=mod((y[i-1]??0n)-H[i]*v,M);
 }
 return {X,M,cap};
}
function projectPadic675(a,b,W,seen,images,tag){
 const {X,M}=W,A=X.slice(5*a,5*a+5),B=X.slice(5*b,5*b+5);
 let i=-1,j=-1,delta=0n,v=10000;
 const pair=(p,q)=>mod(A[p]*B[q]-A[q]*B[p],M);
 for(let p=0;p<5;p++)for(let q=p+1;q<5;q++){
  const z=pair(p,q),w=z?vp3(z):10000;
  if(w<v){i=p;j=q;delta=z;v=w;}
 }
 need(i>=0,'fixed lower pair has rank two');
 const P=3n**BigInt(v),m=M/P;
 const piv=delta/P;
 const coord=[];
 for(let k=0;k<5;k++)if(k!==i&&k!==j)coord.push([k,pair(j,k)/P,pair(k,i)/P]);
 const source=e=>{
  if(seen[e]===tag)return 3*e;
  need(e>=0&&e<=W.cap,'raw power table coverage');
  const q=5*e,k=3*e;
  for(let z=0;z<3;z++){
   const [l,p,s]=coord[z];
   images[k+z]=mod(p*X[q+i]+s*X[q+j]+piv*X[q+l],m);
  }
  seen[e]=tag;return k;
 };
 function detValue(e0,e1,e2){
  const x=source(e0),y=source(e1),z=source(e2);
  return images[x]*(images[y+1]*images[z+2]-images[y+2]*images[z+1])+
   images[x+1]*(images[y+2]*images[z]-images[y]*images[z+2])+
   images[x+2]*(images[y]*images[z+1]-images[y+1]*images[z]);
 }
 return {detValue,v};
}
function relativePairs675(a,b,c,d,r){
 const left=[0,a,b],right=[0,c,d],o=[];
 for(const l of left)for(const u of right){
  const z=r+u-l;
  if(z%3===0)o.push(z/3);
 }
 return o;
}
function integralVal3(a){
 need(a!==0,'strictly separated probe');
 let n=0;while(a%3===0){a/=3;n++;}return n;
}
function insideV675(a,b){
 let v=0;
 for(const x of [a,b,b-a])if(x%3===0)v+=integralVal3(x/3);
 return v;
}
function arbitraryGap675(B,covered=0){
 need(Number.isInteger(B)&&B>=6&&B<=128,'width 6..128');
 const top=gapCutoff675(B-1,B,B-1,B)+B,K=52,prime3=Array.from({length:K+1},(_,i)=>3n**BigInt(i)),powers=prime3.map(Number);
 let digits=1;while(powers[digits]<=Math.floor(top/3))digits++;
 const raw=powers675(6*powers[digits]+2*B+3,K),seen=new Uint32Array(raw.cap+1),cache=new Array(3*(raw.cap+1));
 const chart=chartTable675(),P=chart.P,Q=modTable(1000003,top);
 let tag=0,Q2;
 const stat={width:B,previousWidth:covered,shapes:0,nominal:0,eligiblePhases:0,probes:0,candidates:0,skippedDigits:0,
  firstPrimeFailures:[],samples:[],largestPrecision:0,largestPrefixValuation:0};
 const rem=Array.from({length:B+1},(_,i)=>i%27);
 for(let a=1;a<B;a++)for(let b=a+1;b<=B;b++){
  const prefix=rem[a]+27*rem[b],VL=insideV675(a,b),S=projectPadic675(a,b,raw,seen,cache,++tag);
  stat.largestPrefixValuation=Math.max(stat.largestPrefixValuation,S.v);
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   if(b<=covered&&d<=covered)continue;
   stat.shapes++;
   const lo=Math.max(b+1,769-d),hi=gapCutoff675(a,b,c,d)-1;
   if(lo>hi)continue;
   stat.nominal+=hi-lo+1;
   for(let x=P[prefix+729*rem[c]+19683*rem[d]];x;x>>=5){
    const r=(x&3)-1,eps=(x>>2)&1,base=(x>>3)&3;
    need(r>=0&&base<3,'encoded chart');
    const qlo=Math.ceil((lo-r)/3),qhi=Math.floor((hi-r)/3);
    if(qlo>qhi)continue;
    stat.eligiblePhases++;
    const h=relativePairs675(a,b,c,d,r),V=VL+insideV675(c,d),C=5+eps+V;
    let fin=1;while(powers[fin]<=qhi-qlo)fin++;
    let u=base,excluded=false;
    function hasInteger(q,k){return q+powers[k]*Math.ceil((qlo-q)/powers[k])<=qhi;}
    function passes(q,k){
     const s=powers[k];
     let u=q;while(3*u+r<=b)u+=s;
     let z=C+k;for(const x of h)z+=integralVal3(u+x);
     const T=3*u+r,detExp=z-S.v;
     need(z<=K&&detExp>0,'raw local precision');
     stat.probes++;stat.largestPrecision=Math.max(stat.largestPrecision,z);
     return S.detValue(T,T+c,T+d)%prime3[detExp]===0n;
    }
    for(let k=2;k<=fin;k++){
     if(!hasInteger(u,k-1)){excluded=true;stat.skippedDigits++;break;}
     const step=powers[k-1];
     if(!passes(u,k)){u+=step;if(!passes(u,k))u+=step;}
    }
    if(excluded)continue;
    const q=u+powers[fin]*Math.ceil((qlo-u)/powers[fin]);
    if(q>qhi)continue;
    const T=3*q+r,e=[0,a,b,T,T+c,T+d];stat.candidates++;
    if(!Q(e)){
     stat.firstPrimeFailures.push(e);Q2??=modTable(1000033,top);
     need(Q2(e),'remaining ordinary gap');
    }
    if(stat.candidates%16001===1&&stat.samples.length<96)stat.samples.push({e,eps,digits:fin});
   }
  }
 }
 return {stat,rootTableCharts:chart.charts,top,exponentDigits:digits,rawPrecision:K};
}

function referenceDet(poly,mod){
 const n=poly.length-1,r=zmod(mod),f=poly.slice(0,n).map(r);
 const one=Array(n).fill(0n),x=Array(n).fill(0n);one[0]=1n;x[1]=1n;
 function mul(A,B){
  const Z=Array(2*n-1).fill(0n);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)Z[i+j]=r(Z[i+j]+A[i]*B[j]);
  for(let k=2*n-2;k>=n;k--)for(let i=0;i<n;i++)Z[k-n+i]=r(Z[k-n+i]-Z[k]*f[i]);
  return Z.slice(0,n);
 }
 function pow(e){
  let a=one,b=x;e=BigInt(e);
  while(e){if(e&1n)a=mul(a,b);e>>=1n;if(e)b=mul(b,b);}
  return a;
 }
 return e=>{
  let w=Array(1<<n).fill(0n);w[0]=1n;
  for(const col of e.map(pow)){
   const z=Array(1<<n).fill(0n);
   for(let mask=0;mask<(1<<n);mask++)if(w[mask]){
    let sign=1n;
    for(let j=n-1;j>=0;j--)if(mask&(1<<j))sign=-sign;
    else{const m=mask|(1<<j);z[m]=r(z[m]+sign*w[mask]*col[j]);}
   }
   w=z;
  }
  return w.at(-1);
 };
}


function det3small(V,R){
 const [a,b,c]=V;
 return R.add(R.add(R.mul(a[0],R.sub(R.mul(b[1],c[2]),R.mul(b[2],c[1]))),
 R.mul(a[1],R.sub(R.mul(b[2],c[0]),R.mul(b[0],c[2])))),
 R.mul(a[2],R.sub(R.mul(b[0],c[1]),R.mul(b[1],c[0]))));
}
function resultant675(result,K=30){
 const M=3n**BigInt(K),R=quadratic(5,M),f=scaledCoefficients(result.cubic,3n,M,5),g=scaledCoefficients(result.conjugate,3n,M,5);
 const diff=g.slice(0,3).map((x,i)=>R.sub(x,f[i]));
 const rows=[diff];
 for(let i=1;i<3;i++){const a=rows.at(-1);rows.push(f.slice(0,3).map((x,j)=>R.sub(a[j-1]??R.z,R.mul(x,a[2]))));}
 const det=det3small(rows,R);
 return {real:String(det[0]),imag:String(det[1]),v:Math.min(...det.map(vp3)),diff:diff.map(x=>x.map(String))};
}


function auditAffine675(){
 const M=3n**80n,R=referenceDet(normal675,M),Q=9n;
 function pow(a,n,m){let v=1n;while(n){if(n&1n)v=v*a%m;a=a*a%m;n>>=1n;}return v;}
 let seed=48351,checked=0;
 const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed);};
 while(checked<240){
  const x=Array.from({length:6},()=>((rand()<<31n)+rand()));
  if(new Set(x.slice(2)).size<4)continue;
  const e=x.map((q,j)=>3n*q+BigInt(j<2?j:2)),S=x.reduce((a,b)=>a+b,0n);
  let V=243n;for(let j=2;j<6;j++)for(let i=2;i<j;i++)V*=x[j]-x[i];
  const p=3n**BigInt(vp3(V)),v=R(e);
  need(v%p===0n&&M/p%Q===0n,'signed affine normalization precision');
  const f=mod(v/p*inverse(V/p,Q)*pow(inverse(4n,Q),S,Q),Q);
  const c=mod(7n+2n*x[0]+3n*x[1]+x.slice(2).reduce((a,b)=>a+b,0n),Q);
  need(f===c,'independent signed affine determinant formula');
  checked++;
 }
 return checked;
}


function witness675(){
 const fixed=[0,1,2],moved=[0,3,6],roots=[],A=referenceDet(normal675,3n**80n);
 for(let r=0;r<3;r++){
  const data=chart675([...fixed,...moved.map(x=>x+r)],3,r);
  need(data&&data.flat&&(data.impossible===(r===2)),'witness chart compatibility');
  if(data.impossible)continue;
  let q=BigInt(data.u);
  for(let k=2;k<=20;k++){
   const step=3n**BigInt(k-1),hit=[];
   for(const x of [q,q+step,q+2n*step]){
    const y=3n*x+BigInt(r),e=[0n,1n,2n,y,y+3n,y+6n];
    let v=0;
    for(let j=1;j<6;j++)for(let i=0;i<j;i++)if((e[j]-e[i])%3n===0n)v+=vp3((e[j]-e[i])/3n);
    need(v<40,'witness offsets are distinct');
    if(A(e)%3n**BigInt(6+v+k)===0n)hit.push(x);
   }
   need(hit.length===1,'witness local root isolation');
   q=hit[0];
  }
  roots.push({r,qMod3Pow20:String(q),TMod3Pow21:String(3n*q+BigInt(r))});
 }
 const cut=gapCutoff675(1,2,3,6),P=modTable(1000003,cut+6),Q=modTable(1000033,cut+6);
 let tested=0,close=0;
 for(let T=1-cut;T<cut;T++){
  const e=[0,1,2,T,T+3,T+6];if(new Set(e).size!==6){close++;continue;}
  const a=e.sort((x,y)=>x-y),base=a[0],v=a.map(x=>x-base);
  need(P(v)||Q(v),'ordinary independence of the sharp two-root family');
  tested++;
 }
 return {fixed,moved,roots,archCutoff:cut,finiteTests:tested,duplicates:close};
}

function v(x,p,k){let a=0;if(!x)return k;while(x%p===0n){x/=p;a++;}return a;}
function zmod(p){return x=>(x%p+p)%p;}
function factor(p,m,shift,K){
 const P=BigInt(p),M=P**BigInt(K),N=6-m,extra=3*m;
 const Hs=H.map((x,j)=>{
  const q=P**BigInt(shift*(6-j));need(x%q===0n,'integral Newton chart');return x/q;
 });
 const rp=zmod(P),F=Array(m).fill(0n).concat(1n),G=Hs.slice(m).map(rp);
 need(Hs.slice(0,m).every(x=>x%P===0n)&&G[0]!==0n,'coprime factorization at first digit');
 let inv=1n;while(inv*G[0]%P!==1n)inv++;
 const multiply=(a,b)=>{
  const x=Array(a.length+b.length-1).fill(0n);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]+=a[i]*b[j];return x;
 };
 const mod=rp,power=K+extra;
 let q=P;
 for(let k=1;k<power;k++,q*=P){
  const product=multiply(F,G);
  const Err=Hs.slice(0,6).map((x,j)=>{need((x-product[j])%q===0n,'Hensel lift agreement');return rp((x-product[j])/q);});
  const D=Array(m).fill(0n);
  for(let i=0;i<m;i++){
   let a=Err[i];
   for(let j=1;j<=i&&j<=N;j++)a-=G[j]*D[i-j];
   D[i]=rp(a*inv);
  }
  const C=multiply(D,G),E=Array(N).fill(0n);
  for(let j=0;j<N;j++)E[j]=rp(Err[m+j]-(C[m+j]??0n));
  for(let j=0;j<m;j++)F[j]+=q*D[j];
  for(let j=0;j<N;j++)G[j]+=q*E[j];
 }
 need(multiply(F,G).every((x,j)=>(x-Hs[j])%q===0n),'complete factor lift');
 const Fn=F.map((x,j)=>{
  const a=P**BigInt(3*(m-j));need(x%a===0n,'scale upper slope');return (x/a)%M;
 });
 const all=G.map(x=>x%M);
 need(Fn[0]%P!==0n&&all[0]%P!==0n,'unit slopes');
 return {Fn,G:all,modulus:M,p:P,K};
}
function discVal(f,p,K){
 const n=f.length-1,M=p**BigInt(K),r=zmod(M),s=[BigInt(n)];
 for(let i=1;i<=2*(n-1);i++){
  let q=i<=n?BigInt(i)*f[n-i]:0n;
  for(let j=1;j<=Math.min(i-1,n);j++)q+=f[n-j]*s[i-j];
  s.push(r(-q));
 }
 let a=Array(1<<n).fill(0n);a[0]=1n;
 for(let i=0;i<n;i++){
  const b=Array(1<<n).fill(0n);
  for(let mask=0;mask<(1<<n);mask++)if(a[mask]){
   let eps=1n;
   for(let j=n-1;j>=0;j--)if(mask&(1<<j))eps=-eps;
   else{const key=mask|(1<<j);b[key]=r(b[key]+eps*a[mask]*s[i+j]);}
  }
  a=b;
 }
 return v(a.at(-1),p,K);
}
function powerBasis(f,B,mod){
 const n=f.length-1,r=zmod(mod),a=[Array(n).fill(0n)];a[0][0]=1n;
 for(let k=1;k<=B;k++){const z=a[k-1];a.push(Array.from({length:n},(_,i)=>r((z[i-1]??0n)-f[i]*z[n-1])));}
 return a;
}function closeGaps(p,m,shift,B,K){
 const R=factor(p,m,shift,K),D1=discVal(R.Fn,R.p,K),D2=discVal(R.G,R.p,K),D=D1+D2;
 need(D1<K&&D2<K,'local discriminant');
 const f2=m===2?R.Fn:R.G,f4=m===2?R.G:R.Fn;
 const X=powerBasis(f2,B,R.modulus),Y=powerBasis(f4,B,R.modulus);
 const pair=[],quartetCount=Math.round(B*(B-1)*(B-2)/6);
 let pairMax=0,fourMax=0;
 for(let a=1;a<=B;a++){
  const value=v(X[a][1],R.p,K);need(value<K,'nonzero pair');
  pair.push({a,value,weight:6*a+2*value});pairMax=Math.max(pairMax,value);
 }
 pair.sort((x,y)=>x.weight-y.weight);
 const counts={p,m,B,K,pairs:B,quartets:quartetCount,pairMax,fourMax:0,maxSixSpan:0,withinOldSpan:0,above768Cases:0,mod9Cases:0,fallback:[]};
 const max=Math.max((m*B)+Math.ceil((4*(K-1)+D)/6),768);
 const Q1=modTable(1000003,max);
 let Q2;
 for(let a=1;a<=B-2;a++){
  const [,x,y,z]=Y[a];
  for(let b=a+1;b<=B-1;b++){
   const [,u,v0,w]=Y[b],A=y*w-z*v0,B0=z*u-x*w,C=x*v0-y*u;
   for(let c=b+1;c<=B;c++){
    const [,l,n,o]=Y[c],raw=(A*l+B0*n+C*o)%R.modulus;
    const value=v(raw,R.p,K);need(value<K,'nonzero quartet');
    fourMax=Math.max(fourMax,value);
    const fourWeight=6*(m===2?c:a+b+c)+2*value,min=6*769-D-fourWeight;
    const maxSpan=Math.floor((D+fourWeight+pair.at(-1).weight)/6);
    counts.maxSixSpan=Math.max(counts.maxSixSpan,maxSpan);
    if(maxSpan<=768){counts.withinOldSpan++;continue;}
    let j=pair.length-1;
    for(;j>=0&&pair[j].weight>=min;j--){
     const s=pair[j].a,Tmax=(m===2?s:a+b+c)+Math.floor((D+2*(value+pair[j].value))/6);
     const Tmin=Math.max((m===2?s:c)+1,769-(m===2?c:s));
     counts.above768Cases+=Math.max(0,Tmax-Tmin+1);
     for(let T=Tmin;T<=Tmax;T++){
      const e=m===2?[0,s,T,T+a,T+b,T+c]:[0,a,b,c,T,T+s];
      if(!allowed675(e))continue;
      counts.mod9Cases++;
      if(!Q1(e)){
       counts.fallback.push(e);Q2??=modTable(1000033,max);
       need(Q2(e),'pair quartet fallback');
      }
     }
    }
   }
  }
 }
 counts.fourMax=fourMax;counts.discs=[D1,D2];return counts;
}


function allowed675(e){
 const f=[0,0,0];for(const x of e)f[x%3]++;
 const r=f.indexOf(4);if(r<0||f.includes(0))return false;
 const w=[2,0,1];let z=1;
 for(const x of e){const u=x+2-r;z+=w[u%3]*Math.floor(u/3);}
 return z%3===0;
}

function auditPair(p,m,shift,B,K){
 const Z=factor(p,m,shift,K),R=Z.p,D=discVal(Z.Fn,R,K)+discVal(Z.G,R,K);
 const A=referenceDet(Z.Fn,Z.modulus),C=referenceDet(Z.G,Z.modulus),
       X=referenceDet(H,1000003n),Y=referenceDet(H,1000033n);
 let seed=63136,checked=0,locals=0;
 function rand(k){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%k;}
 const F=powerBasis(Z.Fn,B,Z.modulus),G=powerBasis(Z.G,B,Z.modulus);
 function smallV(e,w){
  if(e.length===2)return v(w[e[1]][1],R,K);
  const [,a,b,c]=w[e[1]],[,x,y,z]=w[e[2]],[,s,t,u]=w[e[3]];
  const d=a*(y*u-z*t)+b*(z*s-x*u)+c*(x*t-y*s);
  return v(d%Z.modulus,R,K);
 }
 for(let i=0;i<1024;i++){
  const pair=[0,B-rand(m===2?4:7)],set=new Set([B-rand(4)]);
  while(set.size<3)set.add(B-rand(m===2?38:12));
  const quart=[0,...[...set].sort((a,b)=>a-b)],
   e=m===2?pair:quart,f=m===2?quart:pair;
  const u=v(A(e),R,K),w=v(C(f),R,K);locals+=2;
  need(u===smallV(e,F)&&w===smallV(f,G),'independent local minor');
  const sum=e.reduce((a,b)=>a+b,0),hi=sum+Math.floor((2*(u+w)+D)/6),lo=Math.max(e.at(-1)+1,769-f.at(-1));
  for(let T=lo;T<=hi;T++){
   const raw=[...e,...f.map(x=>T+x)];
   if(allowed675(raw)){need(X(raw)!==0n||Y(raw)!==0n,'independent pair/quartet modular audit');checked++;}
  }
 }
 return {locals,checked};
}


function auditSweep675(O){
 const u=referenceDet(normal675,3n**52n),p=referenceDet(H,1000003n),q=referenceDet(H,1000033n);
 function base(e,n){
  let v=5+n;
  for(let j=1;j<6;j++)for(let i=0;i<j;i++)if((e[j]-e[i])%3===0)v+=integralVal3((e[j]-e[i])/3);
  return v;
 }
 let n=0;
 for(const x of O.stat.samples){
  const {e,eps,digits}=x;
  need(u(e)%3n**BigInt(base(e,eps)+digits)===0n,'independent root digit audit');
  for(const z of [-3,3]){
   const f=e.map((x,i)=>i<3?x:x+z),v=base(f,eps),a=u(f);
   need(a%3n**BigInt(v)===0n&&a%3n**BigInt(v+1)!==0n,'adjacent valuation audit');
   n++;
  }
  need(p(e)!==0n||q(e)!==0n,'independent ordinary gap sample');n+=2;
 }
 for(const e of O.stat.firstPrimeFailures){
  need(p(e)===0n&&q(e)!==0n,'independent ordinary fallback');n+=2;
 }
 need(O.stat.nominal===countNominal675(O.stat.width,O.stat.previousWidth),'independent nominal range audit');
 return n;
}
function countNominal675(B,previous=0){
 let n=0;
 for(let b=2;b<=B;b++)for(let d=2;d<=B;d++){
  if(b<=previous&&d<=previous)continue;
  const c=216*(b+d)+1200*Math.max(b,d)+7*d-5301;
  for(let t=2;t<=b+d-2;t++){
   const multiplicity=Math.max(0,Math.min(t-1,b-1)-Math.max(1,t-(d-1))+1);
   n+=multiplicity*Math.max(0,Math.ceil((216*t+c)/7));
  }
 }
 return n;
}


function bigAlgebra675(M,smallCap){
 const H=normal675.map(x=>mod(x,M)),R=x=>mod(x,M),one=[1n,0n,0n,0n,0n,0n],Y=[0n,1n,0n,0n,0n,0n];
 function step(a){return H.slice(0,6).map((x,j)=>R((a[j-1]??0n)-x*a[5]));}
 function prod(A,B){
  const z=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)z[i+j]+=A[i]*B[j];
  for(let i=10;i>=6;i--){const u=R(z[i]);for(let k=0;k<6;k++)z[i-6+k]-=u*H[k];}
  return z.slice(0,6).map(R);
 }
 function action(x){
  const rows=[x];for(let j=1;j<6;j++)rows.push(step(rows.at(-1)));
  return Array.from({length:6},(_,i)=>rows.map(a=>a[i]));
 }
 function apply(A,x){
  return A.map(a=>R(a[0]*x[0]+a[1]*x[1]+a[2]*x[2]+a[3]*x[3]+a[4]*x[4]+a[5]*x[5]));
 }
 const powers=[one];for(let i=1;i<=smallCap;i++)powers.push(step(powers.at(-1)));
 return {M,Y,one,powers,prod,action,apply};
}
function projectPair675(fixed,M){
 const f=fixed.map(x=>x.slice(1)),p=[];
 function minor(i,j,k){
  const [a,b,c]=f;
  return mod(a[i]*(b[j]*c[k]-b[k]*c[j])+a[j]*(b[k]*c[i]-b[i]*c[k])+a[k]*(b[i]*c[j]-b[j]*c[i]),M);
 }
 let least=1000,pivot=null;
 for(let i=0;i<3;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<5;k++){
  const x=minor(i,j,k),v=vp3(x);
  if(v<least){least=v;pivot=[i,j,k];}
 }
 need(pivot,'fixed quartet has rank four');
 const Q=3n**BigInt(least),[i,j,k]=pivot;
 for(let l=0;l<5;l++)if(!pivot.includes(l)){
  const a=Array(6).fill(0n);
  a[i+1]=-minor(j,k,l)/Q;a[j+1]=minor(i,k,l)/Q;a[k+1]=-minor(i,j,l)/Q;a[l+1]=minor(i,j,k)/Q;
  p.push(a);
 }
 const dot=(a,b)=>a[1]*b[1]+a[2]*b[2]+a[3]*b[3]+a[4]*b[4]+a[5]*b[5];
 function det(a,b){
  const L=M/Q;return (dot(p[0],a)%L)*(dot(p[1],b)%L)-(dot(p[1],a)%L)*(dot(p[0],b)%L);
 }
 return {det,least};
}
function primeRank675(p,B,maxBits){
 const H=normal675.map(x=>Number(mod(x,BigInt(p)))),r=x=>r17(x,p),
       one=[1,0,0,0,0,0],y=[0,1,0,0,0,0],M=new Float64Array(25);
 const advance=a=>H.slice(0,6).map((x,j)=>r((a[j-1]??0)-x*a[5]));
 const small=[one];for(let j=1;j<=B;j++)small.push(advance(small.at(-1)));
 function action(x){
  const a=[x];for(let j=1;j<6;j++)a.push(advance(a.at(-1)));
  return Array.from({length:6},(_,j)=>a.map(t=>t[j]));
 }
 function apply(A,v){return A.map(a=>r(a[0]*v[0]+a[1]*v[1]+a[2]*v[2]+a[3]*v[3]+a[4]*v[4]+a[5]*v[5]));}
 const steps=[];let x=y;
 for(let i=0;i<maxBits;i++){const A=action(x);steps.push(A);x=apply(A,x);}
 const offsets=small.map(action);
 function rank(a,b,c,T,d){
  let z=one,n=T,k=0;
  while(n){if(n&1n)z=apply(steps[k],z);n>>=1n;k++;}
  const rows=[small[a],small[b],small[c],z,apply(offsets[d],z)];
  for(let i=0;i<5;i++)for(let j=0;j<5;j++)M[5*i+j]=rows[i][j+1];
  for(let i=0;i<5;i++){
   let k=i;while(k<5&&!M[5*k+i])k++;if(k===5)return false;
   for(let j=i;j<5;j++){const u=M[5*i+j];M[5*i+j]=M[5*k+j];M[5*k+j]=u;}
   const pivot=M[6*i];
   for(let k=i+1;k<5;k++){
    const s=M[5*k+i];if(s)for(let j=i+1;j<5;j++)M[5*k+j]=r(pivot*M[5*k+j]-s*M[5*i+j]);
   }
  }
  return true;
 }
 return rank;
}
function wideCutoff675(a,b,c,d){return (1n<<80n)*BigInt(1+a+b+c+d)**2n;}
function vWithin675(e){
 let v=0;for(let j=1;j<e.length;j++)for(let i=0;i<j;i++)if((e[j]-e[i])%3===0)v+=integralVal3((e[j]-e[i])/3);
 return v;
}
function quartetPair675(B,covered=0){
 need(Number.isInteger(B)&&B>=6&&B<=64,'quartet-pair width 6..64');
 const K=230,P=Array.from({length:K+1},(_,i)=>3n**BigInt(i)),L=bigAlgebra675(P[K],B+9),actions=[];
 let x=L.Y;
 for(let i=0;i<74;i++){actions.push(L.action(x));x=L.prod(L.prod(x,x),x);}
 const rank=primeRank675(1000003,B,120);
 let rank2;
 const stat={width:B,previousWidth:covered,shapes:0,nominal:0n,eligible:0,probes:0,ordinaryTests:0,largestPrecision:0,largestLocalDigits:0,
  firstPrimeFailures:[],samples:[]};
 const e=[0,0,0,0,0,0];
 for(let a=1;a<B-1;a++)for(let b=a+1;b<B;b++)for(let c=b+1;c<=B;c++){
  e[1]=a;e[2]=b;e[3]=c;
  const fixed=[0,a,b,c],S=projectPair675([L.powers[a],L.powers[b],L.powers[c]],P[K]),u0=vWithin675(fixed);
  for(let d=1;d<=B;d++){
   if(c<=covered&&d<=covered)continue;
   stat.shapes++;
   const lo=Math.max(c+1,769-d),hi=wideCutoff675(a,b,c,d)-1n;stat.nominal+=hi-BigInt(lo)+1n;
   let local=0;
   for(let r=0;r<3;r++){
    e[4]=r;e[5]=r+d;const C=chart675(e,4,r);
    if(!C||C.impossible)continue;
    need(++local===1,'at most one pair-quartet phase');
    stat.eligible++;
    const cross=[];
    for(const x of fixed)for(const y of [r,r+d])if((y-x)%3===0)cross.push(BigInt((y-x)/3));
    const base=5+ +C.flat+u0+(d%3===0?integralVal3(d/3):0);
    const qlo=BigInt(Math.ceil((lo-r)/3)),qhi=(hi-BigInt(r))/3n;
    let fin=1;while(P[fin]<=qhi-qlo)fin++;
    stat.largestLocalDigits=Math.max(stat.largestLocalDigits,fin);
    let u=BigInt(C.u),V=L.powers[3*C.u+r],W=L.powers[3*C.u+r+d],rr=BigInt(r);
    function add(step,k){u+=step;V=L.apply(actions[k],V);W=L.apply(actions[k],W);}
    function probe(k){
     let U=u,A=V,B=W;
     while(3n*U+rr<=BigInt(c)){U+=P[k];A=L.apply(actions[k+1],A);B=L.apply(actions[k+1],B);}
     let i=base+k;for(const j of cross)i+=vp3(U+j);
     need(i<=K&&i>S.least,'gigantic shift has enough raw precision');
     stat.probes++;stat.largestPrecision=Math.max(stat.largestPrecision,i);
     return S.det(A,B)%P[i-S.least]===0n;
    }
    for(let k=2;k<=fin;k++){
     if(!probe(k)){const s=P[k-1];add(s,k);if(!probe(k))add(s,k);}
    }
    if(u<qlo)u+=P[fin]*((qlo-u+P[fin]-1n)/P[fin]);
    if(u>qhi)continue;
    const T=3n*u+rr,entry=[a,b,c,String(T),d];stat.ordinaryTests++;
    if(!rank(a,b,c,T,d)){
     stat.firstPrimeFailures.push(entry);rank2??=primeRank675(1000033,B,120);
     need(rank2(a,b,c,T,d),'remaining giant shift first failure');
    }
    if(stat.ordinaryTests%143===1&&stat.samples.length<96)stat.samples.push({entry,digits:fin,eps:+C.flat});
   }
  }
 }
 stat.nominal=String(stat.nominal);
 return stat;
}

function nominalQuartets675(B){
 let count=0n,S=0n,S2=0n,pairs=0n,p2=0n;
 for(let a=1;a<B-1;a++)for(let b=a+1;b<B;b++)for(let c=b+1;c<=B;c++){
  const s=BigInt(1+a+b+c);count++;S+=s;S2+=s*s;
 }
 for(let d=1;d<=B;d++){pairs+=BigInt(d);p2+=BigInt(d*d);}
 return (1n<<80n)*(BigInt(B)*S2+2n*S*pairs+count*p2)+count*(pairs-769n*BigInt(B));
}
function auditQuartet675(R){
 const A=referenceDet(normal675,3n**230n),B=referenceDet(H,1000003n),C=referenceDet(H,1000033n);
 function base(e,eps){
  let v=5+eps;
  for(let j=1;j<e.length;j++)for(let i=0;i<j;i++)if((e[j]-e[i])%3n===0n)v+=vp3((e[j]-e[i])/3n);
  return v;
 }
 const ex=([a,b,c,T,d])=>[0n,BigInt(a),BigInt(b),BigInt(c),BigInt(T),BigInt(T)+BigInt(d)];
 let checked=0;
 for(const p of R.samples){
  const e=ex(p.entry),v=base(e,p.eps),u=A(e);
  need(u%3n**BigInt(v+p.digits)===0n,'big shift normalized p-adic digit class');
  for(const z of [-3n,3n]){
   const a=e.map((x,i)=>i<4?x:x+z),v=base(a,p.eps),U=A(a);
   need(U%3n**BigInt(v)===0n&&U%3n**BigInt(v+1)!==0n,'neighbor of big-shift root class');
   checked++;
  }
  need(B(e)!==0n||C(e)!==0n,'independent huge ordinary candidate');checked+=2;
 }
 for(const entry of R.firstPrimeFailures){
  const e=ex(entry);need(B(e)===0n&&C(e)!==0n,'independent huge ordinary fallback');checked+=2;
 }
 need(BigInt(R.nominal)===nominalQuartets675(R.width)-nominalQuartets675(R.previousWidth),'independent wide nominal interval count');
 return checked;
}
function checkBakerConstants(){
 const a=(1n<<38n)*12n**2n*2000n**2n*4n*4n;
 need(a<(1n<<72n)&&84n*3n<256n&&(1n<<79n)>1420n,'explicit logarithm cutoff constants');
 return String(a);
}

function main(){
 const args=process.argv.slice(2);
 need(args.every(arg=>arg==='--local'||arg==='--quick') && args.length<=1,
      'Usage: node smd675-all-gaps-replay.js [--local|--quick]');
 const local=args.includes('--local'), quick=args.includes('--quick');
 const field=cubicField(675,7,5,1n,105), cube=cubicProofData(field);
 const res=resultant675(field);
 need(res.v===6,'resultant valuation');
 const affine=coeffs675(8,6), checks=certificate675(affine);
 const shapes=[1,2,3].map(shapeCensus675);
 const expect=[[4401,2160,0,0],[4563,1998,0,0],[4887,1566,108,0]];
 need(JSON.stringify(shapes.map(x=>x.hist))===JSON.stringify(expect),'phase census');
 const witness=witness675();
 need(witness.roots.map(x=>x.TMod3Pow21).join(',')==='7801549968,655950067','witness roots');
 console.log({cube,archimedean:arch675(field),affineChecks:checks,independentAffine:auditAffine675(),
              shapes,witness,logarithm:checkBakerConstants()});
 if(local) return;
 const B=quick?48:384,K=40,pair=closeGaps(11,2,0,B,K);
 if(!quick) need(pair.above768Cases===1480419&&pair.mod9Cases===57266&&pair.fallback.length===0,
                   'width 384 pair and quartet counts');
 console.log({pair,pairAudit:auditPair(11,2,0,B,K)});
 for(const [width,covered] of (quick?[[32,0]]:[[96,0],[128,96]])){
  const r=arbitraryGap675(width,covered);
  const stats=r.stat;
  if(!quick){
   const expect=width===96?[20793600,385974711963,70063792,3392405,2]:
                         [45270784,1262138101846,162998917,5771949,10];
   const actual=[stats.shapes,stats.nominal,stats.probes,stats.candidates,stats.firstPrimeFailures.length];
   need(actual.every((n,i)=>n===expect[i]),'complete triple sweep counts');
  }
  console.log({triples:{...stats,samples:stats.samples.length},audit:auditSweep675(r)});
 }
 for(const [width,covered] of (quick?[[12,0]]:[[48,0],[64,48]])){
  const r=quartetPair675(width,covered);
  if(!quick){
   const expect=width===48?[830208,'10582757123600767415238003712897664',23933624,151424]:
                         [1836288,'49032812955828197601219462113588608',53170077,341047];
   const actual=[r.shapes,r.nominal,r.probes,r.ordinaryTests];
   need(actual.every((n,i)=>n===expect[i])&&r.firstPrimeFailures.length===0,
        'complete quartet and pair sweep counts');
  }
  console.log({quartetAndPair:{...r,samples:r.samples.length},audit:auditQuartet675(r)});
 }
}
main();

