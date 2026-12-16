// Standalone Node.js exact modulo-12 certificate for discriminant −87.
// Use --list to emit the 6,310 certified residue multisets and --deeper to test two extra digits.
// The precision-one mod-3 proof for the singleton and balanced profiles is in the accompanying note.
"use strict";
const text=value=>console.log(JSON.stringify(value));

function modRing(k){
 const n=3n**BigInt(k), red=x=>(x%n+n)%n, one=[1n,0n], zero=[0n,0n];
 const add=(a,b)=>[red(a[0]+b[0]),red(a[1]+b[1])], neg=a=>a.map(x=>red(-x));
 const mul=(a,b)=>[red(a[0]*b[0]+29n*a[1]*b[1]),red(a[0]*b[1]+a[1]*b[0])];
 const scale=(a,b)=>a.map(x=>red(x*b));
 function invInt(x){
  let a=n,b=red(x),s=0n,t=1n;
  while(b){const d=a/b;[a,b]=[b,a-d*b];[s,t]=[t,s-d*t]}
  if(a!==1n)throw Error("nonunit");
  return red(s);
 }
 const inv=a=>scale([a[0],-a[1]],invInt(a[0]**2n-29n*a[1]**2n));
 return {n,red,add,neg,mul,scale,inv,invInt,one,zero};
}
const vp=(n)=>{if(n===0)throw Error("positive input only");let s=0;while(n%3===0){n/=3;s++}return s};
function cubics(mu){
 const C=modRing(3*mu+8), R=modRing(mu);
 const base=[162986063n,394299225n,1576818285n,2n], radical=[29405825n,73046013n,292807803n,0n];
 const eta=[5n,7n], conjugate=[5n,-7n];
 const binom=[[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n]];
 let s=1n;
 for(let j=1;j<3*mu+8;j*=2)s=C.red(s-(29n*s*s+1n)*C.invInt(58n*s));
 if(C.red(29n*s*s+1n)!==0n)throw Error("Teichmuller computation");
 const tau=[0n,s];
 const polys=[0,1].map(i=>{
  const center=i?conjugate:eta, product=i?C.mul(eta,tau):eta, inverse=C.inv(product);
  const shifted=[];
  for(let j=0;j<3;j++){
   let q=C.zero;
   for(let k=j;k<4;k++){
    let t=[base[k],i?-radical[k]:radical[k]];
    for(let r=j;r<k;r++)t=C.mul(t,center);
    q=C.add(q,C.scale(t,binom[k][j]));
   }
   const scale=9n**BigInt(3-j);
   if(q.some(v=>v%scale))throw Error("nonintegral cubic");
   shifted.push(C.scale(q.map(v=>v/scale),C.invInt(2n)));
  }
  // The small ring uses the extra precision lost in the cubic shift.
  const K=modRing(3*mu+2);
  function prod(a,b,F=K){
   const w=Array(5).fill(F.zero);
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]=F.add(w[i+j],F.mul(a[i],b[j]));
   for(let k=4;k>=3;k--)for(let j=0;j<3;j++)w[k-3+j]=F.add(w[k-3+j],F.neg(F.mul(w[k],shifted[j])));
   return w.slice(0,3);
  }
  const A=[K.add(K.mul(center,inverse),K.neg(K.one)),K.scale(inverse,9n),K.zero];
  if(A.some(p=>p.some(x=>x%3n)))throw Error("not a principal unit");
  let P=[K.one,K.zero,K.zero],Z=[R.zero,R.zero,R.zero];
  for(let j=1;j<=2*(mu+2);j++){
   P=prod(P,A);
   const k=vp(j);if(j-k-1>=mu)continue;
   const div=3n**BigInt(k+1), und=BigInt(j)/3n**BigInt(k);
   const u=R.invInt(und)*(j%2?1n:-1n);
   Z=Z.map((c,l)=>{
    if(P[l].some(x=>x%div))throw Error("log division");
    return R.add(c,R.scale(P[l].map(x=>x/div),u));
   });
  }
  const M=Array.from({length:3},(_,j)=>prod(Z,Array.from({length:3},(_,i)=>i===j?R.one:R.zero),R));
  let trace=R.zero,sum=R.zero,det=R.zero;
  for(let i=0;i<3;i++)trace=R.add(trace,M[i][i]);
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)sum=R.add(sum,R.add(R.mul(M[i][i],M[j][j]),R.neg(R.mul(M[i][j],M[j][i]))));
  for(const [a,b,c,sign] of [[0,1,2,1n],[0,2,1,-1n],[1,0,2,-1n],[1,2,0,1n],[2,0,1,1n],[2,1,0,-1n]])
   det=R.add(det,R.scale(R.mul(R.mul(M[0][a],M[1][b]),M[2][c]),sign));
  return [R.neg(det),sum,R.neg(trace)];
 });
 return {polys,tau:tau.map(R.red)};
}

function dynRing(mu){
 const q=3**mu,enc=(a,b)=>((a%q+q)%q)+q*((b%q+q)%q), iq=[0];
 for(let a=1;a<q;a++)if(a%3)for(let b=1;b<q;b++)if(a*b%q===1){iq[a]=b;break}
 const add=(a,b)=>enc(a%q+b%q,(a/q|0)+(b/q|0));
 const neg=a=>enc(-(a%q),-(a/q|0));
 const mul=(a,b)=>{const x=a%q,y=a/q|0,u=b%q,v=b/q|0;return enc(x*u+29*y*v,x*v+y*u)};
 function inv(a){const x=a%q,y=a/q|0,b=iq[((x*x-29*y*y)%q+q)%q];if(!b)throw Error("unit inverse");return enc(b*x,-b*y)}
 function vp(a){
  if(!a)return mu;let x=a%q,y=a/q|0,i=0;
  while(x%3===0&&y%3===0){i++;x/=3;y/=3}return i;
 }
 const reduce=(a,t)=>enc((a%q)/3**t,(a/q|0)/3**t);
 return {q,enc,add,neg,mul,inv,vp,reduce,iq};
}
function dynamicFactory(mu){
 const {polys,tau}=cubics(mu),R=dynRing(mu), {q,enc,add,neg,mul,iq}=R;
 const phase=[1],tauN=enc(...tau.map(Number));
 for(let k=1;k<4;k++)phase.push(mul(tauN,phase[k-1]));
 const cap=2*(mu+6);
 const V=polys.map(P=>{
  const coeff=P.map(z=>neg(enc(...z.map(Number)))), out=[[1,0,0]];
  for(let j=1;j<=cap;j++){
   const [a,b,c]=out[j-1];out[j]=[mul(c,coeff[0]),add(a,mul(c,coeff[1])),add(b,mul(c,coeff[2]))];
  }
  return out;
 });
 const w=[0], units=[1];let v=0;
 for(let j=1;j<=cap;j++){const t=vp(j);v+=t;w.push(j-v);units.push(units[j-1]*(j/3**t)%q)}
 function columns(n,r){
  const h=Array(cap+1).fill(0);h[0]=1;
  return n.map((k,j)=>{
   for(let m=1;m<=cap;m++)h[m]=(h[m]+k*h[m-1])%q;
   const c=[0,0,0,0,0,0];
   for(let l=j;l<=cap;l++){
    const val=w[l]-w[j];if(val>=mu)continue;
    const s=3**val*units[j]*iq[units[l]]*h[l-j]%q;
    for(let i=0;i<3;i++){
     c[i]=add(c[i],mul(s,V[0][l][i]));
     c[i+3]=add(c[i+3],mul(phase[r],mul(s,V[1][l][i])));
    }
   }
   return c;
  });
 }
 const A=Array.from({length:6},()=>new Uint32Array(6));
 function determinant(cols){
  for(let i=0;i<6;i++)A[i].set(cols[i]);
  let total=0,prod=1;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,best=mu;
   for(let i=j;i<6&&best;i++)for(let k=j;k<6;k++){
    const t=R.vp(A[i][k]);if(t<best){best=t;ii=i;jj=k;if(!best)break}
   }
   total+=best;if(total>=mu||ii<0)return 0;
   const t=A[ii];A[ii]=A[j];A[j]=t;
   if(ii!==j)prod=neg(prod);
   if(jj!==j){
    prod=neg(prod);for(let i=j;i<6;i++){const v=A[i][jj];A[i][jj]=A[i][j];A[i][j]=v}
   }
   const pivot=A[j][j], inv=R.inv(R.reduce(pivot,best));prod=mul(prod,pivot);
   for(let i=j+1;i<6;i++)if(A[i][j]){
    const f=mul(R.reduce(A[i][j],best),inv);
    for(let k=j+1;k<6;k++)A[i][k]=add(A[i][k],neg(mul(f,A[j][k])));
   }
  }
  return prod;
 }
 return {R,columns,determinant};
}
function profileSample(mu,L){
 const {R,columns,determinant}=dynamicFactory(mu);
 let seeded=8712,next=()=>{seeded=(Math.imul(1664525,seeded)+1013904223)>>>0;return seeded%R.q};
 return L.map(m=>{
  const counts=Array(mu+1).fill(0);
  for(let k=0;k<120;k++){
   const E=m.map((t,r)=>columns(Array.from({length:t},next),r)).flat();
   counts[R.vp(determinant(E))]++;
  }
  return [m.join(""),counts];
 });
}

function universal(maxDepth,L){
 const lists=Array.from({length:7},()=>[]);
 for(let m=0;m<=6;m++){
  function words(start,z){
   if(z.length===m){lists[m].push(z);return}
   for(let i=start;i<3;i++)words(i,[...z,i]);
  }
  words(0,[]);
 }
 const tests=[];
 for(let mu=3;mu<=maxDepth;mu++){
  const F=dynamicFactory(mu), lattice=[];
  function vectors(left,i,s){
   if(i===6){if(s.some(Boolean))lattice.push(s);return}
   for(let z=0;z<=left;z++)vectors(left-z,i+1,[...s,z]);
  }
  vectors(mu-1,0,[]);
  const tables=Array.from({length:4},()=>new Map());
  function col(e,r){
   const k=e.join(",");if(!tables[r].has(k))tables[r].set(k,F.columns(e,r));return tables[r].get(k);
  }
  const det=E=>F.determinant(E.flatMap(col));
  tests.push({mu,lattice,det,F});
 }
 const rows=[], data=[];
 for(const m of L){
  const rot=Array.from({length:4},(_,i)=>m.map((_,j)=>m[(i+j)%4]).join(""));
  const row={m,orbit:new Set(rot).size,total:0,pass:Array(maxDepth+1).fill(0),nonconstant:Array(maxDepth+1).fill(0)};
  const simple=Math.max(...m)===6||m.filter(n=>n===3).length===2;
  for(const a of lists[m[0]])for(const b of lists[m[1]])for(const c of lists[m[2]])for(const d of lists[m[3]]){
   const E=[a,b,c,d];row.total++;
   if(simple){row.pass[1]++;data.push({m,E,mu:1});continue}
   for(const {mu,lattice,det,F} of tests){
    const d=det(E);
    if(!d)continue;
    const constant=lattice.every(z=>{
     let k=0;return det(E.map(g=>g.map(e=>e+3*z[k++])))===d;
    });
    if(!constant){row.nonconstant[mu]++;continue}
    row.pass[mu]++;data.push({m,E,mu,valuation:F.R.vp(d),val:d});break;
   }
  }
  rows.push(row);
 }
 const totals=rows.reduce((t,r)=>t.map((x,i)=>x+r.orbit*r.pass[i]),Array(maxDepth+1).fill(0));
 return {rows,totals,data};
}

const rawH=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt);
function insist(ok,label){if(!ok)throw Error(label)}
function checkAlgebra(){
 const H=rawH.map((h,i)=>{
  const d=3375n**BigInt(6-i);insist(h%d===0n,"integral scaled class polynomial");return h/d;
 });
 const p=[162986063n,394299225n,1576818285n,2n], q=[29405825n,73046013n,292807803n,0n];
 const rational=Array(7).fill(0n), radical=rational.slice();
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  rational[i+j]+=p[i]*p[j]-29n*q[i]*q[j];radical[i+j]+=q[i]*p[j]-p[i]*q[j];
 }
 insist(rational.every((x,i)=>x===4n*H[i]&&radical[i]===0n),"exact quadratic cubic factorization");
 for(let k=1;k<=5;k++){
  const a=cubics(k),b=cubics(k+1),R=modRing(k);
  insist(a.polys.every((P,i)=>P.every((c,j)=>c.every((x,l)=>x===R.red(b.polys[i][j][l])))),"cubic precision consistency");
 }
 const one=JSON.stringify(cubics(1).polys,(_,x)=>typeof x==="bigint"?String(x):x);
 insist(one==='[[["0","0"],["0","0"],["0","0"]],[["0","2"],["0","0"],["0","0"]]]',"reduction has two trinomial centers with distinct flags");
 return H;
}
function rawAudit(L){
 const H=checkAlgebra(),q=3n**96n,red=x=>(x%q+q)%q;
 const pow=[[1n,0n,0n,0n,0n,0n]];
 for(let j=1;j<=320;j++){
  const a=pow[j-1],k=a[5];
  pow.push(a.map((_,i)=>red((a[i-1]??0n)-k*H[i])));
 }
 const permutations=[];
 function pluck(s,A,e){
  if(!A.length){permutations.push([s,e]);return}
  A.forEach((x,i)=>pluck([...s,x],A.filter((_,j)=>i!==j),i%2?-e:e));
 }
 pluck([],[0,1,2,3,4,5],1n);
 function rawDet(E){
  const cols=E.flat().map(j=>pow[j]);
  return red(permutations.reduce((a,[s,e])=>a+e*s.reduce((x,i,j)=>red(x*cols[j][i]),1n),0n));
 }
 function vv(x){
  if(!x)return 96;
  let n=0;while(x%3n===0n){x/=3n;n++}
  return n;
 }
 const F=dynamicFactory(7);
 let seed=479731,sample=0,high=0;
 function digit(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%79}
 for(const m of L)for(let iter=0;iter<24;iter++){
  const E=m.map((n,r)=>{
   const A=new Set();while(A.size<n)A.add(r+4*digit());
   return [...A].sort((x,y)=>x-y);
  });
  let shift=6;
  for(const S of E){
   for(let j=0;j<S.length;j++){
    if(j)shift-=j;
    for(let h=1;h<=j;h++)shift+=vp(h);
    for(let i=0;i<j;i++)shift-=vp(S[j]-S[i]);
   }
  }
  const exact=rawDet(E), predicted=F.R.vp(F.determinant(E.flatMap(F.columns)));
  const actual=Math.min(7,vv(exact)+shift);
  insist(predicted===actual,`raw vs normalized determinant valuation: ${JSON.stringify({E,predicted,actual})}`);
  sample++;high=Math.max(high,vv(exact));
 }
 return {sample,maxRawValuation:high};
}

function profiles(){
 const out=[];
 for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++)for(let c=0;c<=6-a-b;c++){
  const m=[a,b,c,6-a-b-c],s=m.join("");
  if(s===Array.from({length:4},(_,i)=>m.map((_,j)=>m[(i+j)%4]).join("")).sort()[0])out.push(m);
 }
 return out;
}
function listAll(result){
 const cert=new Map();
 for(const {E,mu} of result.data){
  const residues=E.flatMap((G,r)=>G.map(s=>Array.from({length:12},(_,i)=>i).find(i=>i%4===r&&i%3===s)));
  for(let t=0;t<4;t++){
   const u=residues.map(x=>(x+t)%12).sort((a,b)=>a-b);
   cert.set(u.join(","),{u,mu});
  }
 }
 return [...cert.values()].sort((a,b)=>a.u.join(",").localeCompare(b.u.join(",")));
}
function verifySimpleRules(result){
 const counts=new Map(result.data.map(({m,E,mu})=>[JSON.stringify([m,E]),mu]));
 function mod(x){return (x%3+3)%3}
 function es(v){return [mod(v.reduce((a,b)=>a+b,0)),mod(v.flatMap((a,i)=>v.slice(i+1).map(b=>a*b)).reduce((a,b)=>a+b,0))]}
 const lists=Array.from({length:7},()=>[]);
 for(let k=0;k<=6;k++){
  function add(start,a){
   if(a.length===k){lists[k].push(a);return}
   for(let n=start;n<3;n++)add(n,[...a,n]);
  }
  add(0,[]);
 }
 let checked=0;
 for(const m of profiles()){
  const sorted=m.filter(Boolean).sort((a,b)=>b-a).join("");
  if(!["51","42","321","3111"].includes(sorted))continue;
  for(const a of lists[m[0]])for(const b of lists[m[1]])for(const c of lists[m[2]])for(const d of lists[m[3]]){
   const E=[a,b,c,d], at=t=>E[m.indexOf(t)];
   let expect,prec=3;
   if(sorted==="51"){
    const [e1,e2]=es(at(5).map(x=>mod(x-at(1)[0])));
    expect=mod(e1-e2)!==0;
   }else if(sorted==="42"){
    const [u,v]=at(2),s=mod(2*(u+v));
    const [e1,e2]=es(at(4).map(x=>mod(x-s)));
    expect=mod(1-e1-e1*e1+e2+(u-v)**2)!==0;
   }else if(sorted==="321"){
    expect=at(2).every(x=>x!==at(1)[0]);
   }else{
    prec=4;expect=new Set(E.filter(x=>x.length===1).map(x=>x[0])).size===3;
   }
   insist((counts.get(JSON.stringify([m,E]))===prec)===expect,"closed rule matches exact stencil");
   checked++;
  }
 }
 return checked;
}
const L=profiles(), maxDepth=process.argv.includes("--deeper")?7:5;
const result=universal(maxDepth,L);
insist(result.totals.join(",")===([0,712,0,3456,1368,774,...(maxDepth===7?[0,0]:[])]).join(","),"coarse residue census");
const all=listAll(result);
insist(all.length===6310,"complete expanded set");
const facts=[1,1,2,6,24,120,720];
const weight=all.reduce((s,{u})=>s+720/Array.from({length:12},(_,i)=>i).reduce((c,i)=>c*facts[u.filter(x=>x===i).length],1),0);
insist(weight===1256472,"ordered residue census");
text({counts:result.totals,total:all.length,orderedResidueTuples:weight,formulaChecks:verifySimpleRules(result),audit:rawAudit(L)});
if(process.argv.includes("--list"))text(all);

