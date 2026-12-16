// Exact densities of factorial cuts and two fixed cubic CM support certificates.
"use strict";


function need(x,m){if(!x)throw Error(m);}
function digitSum(n,p){let s=0;for(;n;n=Math.floor(n/p))s+=n%p;return s;}
function wInt(n,p,v,u=1){return (u*(p-1)-v)*n+v*digitSum(n,p);}
function radius(a,p,v,u=1){
 const limit=v*(p-1)*a-u*(p-1);
 if(limit<0)return -1;
 const coeff=u*(p-1)-v;
 for(let n=Math.floor(limit/coeff);n>=0;n--)if(wInt(n,p,v,u)<=limit)return n;
 throw Error("nonempty radius interval");
}
function mod(n,m){return (n%m+m)%m;}
function inv(n,m){
 let a=n,b=m,x=1n,y=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}
 need(a===1n,"invertible residue");return mod(x,m);
}
function periodicBad(u,qs,rs,scales){
 for(let j=0;j<qs.length;j++){
  const q=qs[j],r=BigInt(rs[j]);
  for(const l of scales){const x=mod(l*u,q);if(x<=r||q-x<=r)return true;}
 }
 return false;
}
function actualBad(t,qs,rs){
 for(let j=0;j<qs.length;j++){
  const q=qs[j],r=BigInt(rs[j]);
  if(q>2n*t)break;
  const x=t%q;
  if((t>=q&&x<=r)||q-x<=r)return true;
 }
 return false;
}
function reduceFraction(n,d){
 let a=n<0n?-n:n,b=d;
 while(b){const t=a%b;a=b;b=t;}return {n:n/a,d:d/a};
}
function addF(x,y){return reduceFraction(x.n*y.d+y.n*x.d,x.d*y.d);}
function subF(x,y){return addF(x,{n:-y.n,d:y.d});}
function mulF(x,y){return reduceFraction(x.n*y.n,x.d*y.d);}
const ONE={n:1n,d:1n};
function shortDecimal(x,places){
 const z=(x.n*10n**BigInt(places))/x.d;
 return "0."+z.toString().padStart(places,"0");
}
function decimalRange(lo,hi,places=40){
 const lower=shortDecimal(lo,places),upper=shortDecimal(hi,places);
 need(lower===upper,"stable decimal prefix");
 const width=subF(hi,lo);
 return {prefix:lower,exactWidth:String(width.n)+"/"+width.d};
}
function scalar(p,m,A,u=1){
 need(p>=2*m+1&&u>0,"prime and depth in the permitted regime");
 const first=Math.ceil(u/m);
 need(A>=first,"density truncation reaches the first nonempty radius");
 const P=BigInt(p),qs=[],rs=[],cs=[];
 let num=0n,q=1n;
 const cap=2*m;
 for(let a=1;a<=A;a++){
  q*=P;const R=radius(a,p,m,u),prev=Math.max(0,rs.at(-1)??0);
  need(2n*BigInt(R)<q,"radius below half the modulus");
  let c=a===first?1:0;
  for(let j=prev+1;j<=R;j++){
   const t=BigInt(j),good=!periodicBad(t,qs,rs,[1n]);
   need(good===!actualBad(t,qs,rs),"no artificial zero-centred band on the new radius layer");
   if(good)c+=2;
  }
  need(c<=cap&&c<p,"small density digits");
  num=num*P+BigInt(c);cs.push(c);qs.push(q);rs.push(R);
 }
 const bad=reduceFraction(num,q),upper=subF(ONE,bad),tail=reduceFraction(BigInt(cap),(P-1n)*q),lower=subF(upper,tail);
 return {p,m,u,qs,rs,cs,bad,lower,upper};
}
function groupResidues(p){
 const G=new Map();let z=1,k=0;
 do{G.set(z,k%3);z=2*z%p;k++;}while(z!==1);
 need(k%3===0,"a three-way conditional residue partition");
 return {G,ord:k};
}
function powerDensity(p,A){
 const P=BigInt(p),M=[1n,2n,3n],qs=[],rs=[],cs=[],cc=[];
 const {G,ord}=groupResidues(p);
 need((2n**BigInt(ord)-1n)%P===0n&&(2n**BigInt(ord)-1n)%(P*P)!==0n,"power order lifts by p");
 let q=1n,total=0n,subtotal=[0n,0n,0n];
 for(let a=1;a<=A;a++){
  q*=P;const R=radius(a,p,1),prev=rs.at(-1)??0,newSet=new Map();
  for(const l of M){
   const li=inv(l,q);
   for(let j=prev+1;j<=R;j++)for(const sign of [-1n,1n]){
    const u=mod(sign*li*BigInt(j),q),cl=G.get(Number(u%P));
    if(cl===undefined||periodicBad(u,qs,rs,M))continue;
    newSet.set(String(u),cl);
   }
  }
  need(newSet.size<=6,"at most six new power residue classes per layer");
  total=total*P+BigInt(newSet.size);cs.push(newSet.size);
  const C=[0,0,0];for(const cl of newSet.values())C[cl]++;
  cc.push(C);
  subtotal=subtotal.map((n,j)=>P*n+BigInt(C[j]));
  qs.push(q);rs.push(R);
 }
 function interval(n,d){
  const l=reduceFraction(n,d),width=reduceFraction(6n,(P-1n)*d);
  return {l,u:addF(l,width)};
 }
 const d=BigInt(ord)*(q/P),marginal=interval(total,d),conditioned=subtotal.map(n=>interval(n,d/3n));
 return {p,qs,rs,cs,cc,ord,marginal,conditioned};
}
function combination(a,b){
 const mean=x=>reduceFraction(x.n,3n*x.d);
 let loUnion=ONE,hiUnion=ONE,loBoth={n:0n,d:1n},hiBoth={n:0n,d:1n};
 for(let r=0;r<3;r++){
  const x=a.conditioned[r],y=b.conditioned[r];
  loUnion=subF(loUnion,mean(mulF(x.u,y.u)));
  hiUnion=subF(hiUnion,mean(mulF(x.l,y.l)));
  loBoth=addF(loBoth,mean(mulF(subF(ONE,x.u),subF(ONE,y.u))));
  hiBoth=addF(hiBoth,mean(mulF(subF(ONE,x.l),subF(ONE,y.l))));
 }
 return {loUnion,hiUnion,loBoth,hiBoth};
}


function validatePositiveCuts(p,m,N,u=1){
 const s=scalar(p,m,16,u),cap=3*N+1;
 const W=Array.from({length:cap+1},(_,i)=>wInt(i,p,m,u)),tail=Array(cap+1);
 tail[cap]=W[cap];for(let i=cap-1;i>=0;i--)tail[i]=Math.min(W[i],tail[i+1]);
 let prior=0,good=0;
 for(let t=1;t<=N;t++){
  prior=Math.max(prior,W[t-1]);
  const ok=prior<tail[t];
  need(ok===!actualBad(BigInt(t),s.qs,s.rs),"factorial windows and positive forbidden bands agree");
  good+=+ok;
 }
 return {p,m,u,checked:N,good};
}
function minFiniteResidues(p,m,A){
 const s=scalar(p,m,A),q=s.qs.at(-1);
 let bad=0n;
 for(let i=0n;i<q;i++)if(periodicBad(i,s.qs,s.rs,[1n]))bad++;
 need(bad*s.bad.d===q*s.bad.n,"complete periodic scalar count");
 return {p,m,places:A,count:Number(q),bad:Number(bad)};
}
function minPowerResidues(p,A){
 const r=powerDensity(p,A),{G}=groupResidues(p),q=r.qs.at(-1),cnt=[0n,0n,0n],num=[0n,0n,0n];
 for(let u=0n;u<q;u++){
  const k=G.get(Number(u%BigInt(p)));
  if(k===undefined)continue;
  num[k]++;if(periodicBad(u,r.qs,r.rs,[1n,2n,3n]))cnt[k]++;
 }
 for(let k=0;k<3;k++)need(cnt[k]*r.conditioned[k].l.d===num[k]*r.conditioned[k].l.n,"full subperiod counts");
 return {p,A,group:Number(num.reduce((a,b)=>a+b)),bad:cnt.map(Number)};
}
function exactWindow(t,p){
 const P=BigInt(p),factor=P-2n;let L=0n,q=t;
 for(;q;q/=P)L++;
 const W=(P-1n)*L/factor+1n,lo=t>W?t-W:0n;
 function value(n){
  let z=factor*n;for(;n;n/=P)z+=n%P;return z;
 }
 let l=-1n,r=null;
 for(let j=lo;j<t;j++){const v=value(j);if(l<v)l=v;}
 for(let j=t;j<t+W;j++){const v=value(j);if(r===null||r>v)r=v;}
 return l<r;
}
function auditExponentWindows(A=256){
 const all=[7,13].map(p=>powerDensity(p,100));
 return all.map(r=>{
  let safe=0,examples=[];
  for(let k=0;k<=A;k++){
   const t=1n<<BigInt(k);let ok=true;
   for(const l of [1n,2n,3n]){
    const d=l*t,z=exactWindow(d,r.p);
    need(z===!actualBad(d,r.qs,r.rs),"explicit powers of two and full comparison windows");
    if(!z)ok=false;
   }
   safe+=+ok;if(k<=15)examples.push({k,ok});
  }
  return {p:r.p,checked:3*(A+1),safe,examples};
 });
}
function auditJointCRT(){
 const a=powerDensity(7,3),b=powerDensity(13,3);
 const Q=a.qs.at(-1),S=b.qs.at(-1),period=Number((3n*(Q/7n))*(12n*(S/13n))/3n);
 const M=[1n,2n,3n],exactify=r=>({...r,conditioned:r.conditioned.map(({l})=>({l,u:l}))}),
   e=combination(exactify(a),exactify(b));
 let u=1n,v=1n,countUnion=0,countBoth=0;
 for(let k=0;k<period;k++){
  const A=!periodicBad(u,a.qs,a.rs,M),B=!periodicBad(v,b.qs,b.rs,M);
  if(A||B)countUnion++;if(A&&B)countBoth++;
  u=(u*2n)%Q;v=(v*2n)%S;
 }
 need(BigInt(countUnion)*e.loUnion.d===BigInt(period)*e.loUnion.n&&BigInt(countBoth)*e.loBoth.d===BigInt(period)*e.loBoth.n,
      "independent full joint CRT period");
 return {period,countUnion,countBoth};
}


function fields() {
 const samples=[
  {D:23,p:7,poly:x=>x*x*x-x-1,deriv:x=>3*x*x-1,simple:3,double:10,disc:4-27},
  {D:31,p:13,poly:x=>x*x*x-x*x-1,deriv:x=>3*x*x-2*x,simple:10,double:11,disc:-4-27},
 ];
 return samples.map(({D,p,poly,deriv,simple,double,disc})=>{
  const sq=new Set(Array.from({length:p},(_,x)=>x*x%p));
  need(disc===-D&&poly(1)!==0&&poly(-1)!==0,"irreducible cubic and discriminant");
  need(poly(simple)%D===0&&deriv(simple)%D!==0&&poly(double)%D===0&&deriv(double)%D===0,
       "simple and double roots modulo the discriminant prime");
  need((8-D%8)%8===1&&!sq.has((p-D%p)%p),"2 splits and the local prime is inert");
  return {D,p,simple,double};
 });
}
function scalarUnion(a,b) {
 const h=(x,y)=>subF(ONE,mulF(subF(ONE,x),subF(ONE,y)));
 return decimalRange(h(a.lower,b.lower),h(a.upper,b.upper),50);
}

function shortCutTable(p,m,max){
 const cap=3*max+1,W=Array.from({length:cap+1},(_,i)=>wInt(i,p,m));
 let last=W[cap],min=Array(cap+1);
 for(let i=cap;i>=0;i--){last=Math.min(last,W[i]);min[i]=last;}
 let prev=0;
 const good=Array(max+1).fill(false);
 for(let i=1;i<=max;i++){prev=Math.max(prev,W[i-1]);good[i]=prev<min[i];}
 return good;
}
function alternativeLayerCounts(p,A){
 const P=BigInt(p),s=scalar(p,1,A),pow=powerDensity(p,A),{G}=groupResidues(p);
 const good=shortCutTable(p,1,s.rs.at(-1)),M=[1,2,3];
 let scalarChecks=0,conditionalChecks=0,finiteCongruences=0;
 for(let a=0;a<A;a++){
  const prev=s.rs[a-1]??0,R=s.rs[a],L=[];
  for(let j=prev+1;j<=R;j++)if(good[j])L.push(j);
  need((a===0?1:0)+2*L.length===s.cs[a],"independent scalar layer by full weights");
  scalarChecks++;
  if(a===0)continue;
  need(6n*BigInt(R)<s.qs[a]&&L.length<=1,"distinct signs and scales on the new layer");
  const C=[0,0,0];
  for(const j of L)for(const l of M)for(const sign of [-1,1]){
   const r=G.get(Number(mod(BigInt(sign*j)*inv(BigInt(l),P),P)));
   if(r===undefined)continue;
   let bad=false;
   for(const mu of M){
    const n=mu*sign*j;
    for(let b=0;b<a;b++){
     const q=s.qs[b],R0=s.rs[b];
     if(q>BigInt(Math.abs(n)+l*prev)){
      if(n%l===0&&Math.abs(n/l)<=prev)bad=true;
      break;
     }
     for(let h=-R0;h<=R0;h++){
      finiteCongruences++;
      if(BigInt(n-l*h)%q===0n){bad=true;break;}
     }
     if(bad)break;
    }
    if(bad)break;
   }
   if(!bad)C[r]++;
  }
  need(C.every((n,r)=>n===pow.cc[a][r]),"signed small-integer congruences agree with every conditional count");
  conditionalChecks+=3;
 }
 return {p,scalarChecks,conditionalChecks,finiteCongruences};
}

function main() {
 const A=100,p7=powerDensity(7,A),p13=powerDensity(13,A),u=combination(p7,p13);
 const good=q=>decimalRange(subF(ONE,q.u),subF(ONE,q.l),50);
 const s7=scalar(7,1,A),s13=scalar(13,1,A),h7=scalar(7,2,A);
 const mainValues={
  inert7:decimalRange(s7.lower,s7.upper,50),
  ramified7:decimalRange(h7.lower,h7.upper,50),
  inert13:decimalRange(s13.lower,s13.upper,50),
  powersAt7:good(p7.marginal),powersAt13:good(p13.marginal),
  conditional7:p7.conditioned.map(good),conditional13:p13.conditioned.map(good),
  either:decimalRange(u.loUnion,u.hiUnion,50),both:decimalRange(u.loBoth,u.hiBoth,50),
  realizedSizes:scalarUnion(s7,s13),
 };
 need(s7.cs[0]===1&&s7.cs.slice(1,42).every(c=>c===2)&&s7.cs[42]===0,"first missing base-seven digit");
 const checks={
  positiveCuts:[[7,1,1],[7,2,1],[7,3,1],[7,3,2],[13,1,1]].map(([p,m,u])=>validatePositiveCuts(p,m,250000,u)),
  periodicScalars:[[7,1,6],[7,2,6],[13,1,4]].map(([p,m,A])=>minFiniteResidues(p,m,A)),
  periodicPowers:[[7,6],[13,4]].map(([p,A])=>minPowerResidues(p,A)),
  exactPowerWindows:auditExponentWindows(),jointCRT:auditJointCRT(),
  allLayers:[7,13].map(p=>alternativeLayerCounts(p,A)),
 };
 const seq=[s7.cs,h7.cs,s13.cs,p7.cs,p13.cs];
 console.log(JSON.stringify({fields:fields(),mainValues,checks,
                  baseDigitPrefixes:seq.map(row=>row.slice(0,60).join(""))},null,2));
}
main();

