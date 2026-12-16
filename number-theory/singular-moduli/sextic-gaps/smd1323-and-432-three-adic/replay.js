#!/usr/bin/env node
'use strict';
// Replay the coefficientwise 3-adic determinant certificates for D=-432 and D=-1323.
// Ring elements a+b*pi are encoded as a+3^K*b, where pi^2=3.
// The BigInt audit uses an independent power basis and subset determinant.

const coeffs={"432":["42889619864187195342544128412237640625000000000000","3869372376492639837782614434923625000000000000","34904627315764077727184412247908187500000000","1007059405271040783775694468925000000000","280179539493990596285512318134750000","-22804995243537595825782822000","1"],"1323":["-72439556854674001987775810026867243692368764040380416000000000000000000","160646066542491131624777841902946733373266611306233856000000000000000","24790720034570729021150166040824934325726349537312768000000000000","4449399299679990355983977223021057142086975948324864000000000","-13649922805621928254271947049916308437038520074240000000","42320664238412524773562978234934635103614353408000","1"]};
function need(x,m){if(!x)throw Error(m)}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x}
function vp(x,p=3){if(!x)return 100;let v=0;while(x%p===0){x/=p;v++}return v}
function ring3(d,K){
 need(Number.isInteger(K)&&K>=2&&K<=7,'supported exact precision');
 const q=3**K,r=x=>(x%q+q)%q,a=x=>x%q,b=x=>Math.floor(x/q),enc=(x,y)=>r(x)+q*r(y),P=BigInt(q);
 const H=coeffs[d].map((x,i)=>{const k=3n**BigInt(6-i);need(BigInt(x)%k===0n,'normalizing H');return BigInt(x)/k;});
 const inv=[];
 for(let h=1;h<q;h++)if(h%3){let x=q,y=h,s=0,t=1;while(y){const d=Math.floor(x/y);[x,y]=[y,x-d*y];[s,t]=[t,s-d*t]}inv[h]=r(s)}
 const add=(x,y)=>enc(a(x)+a(y),b(x)+b(y)), neg=x=>enc(-a(x),-b(x));
 function mul(x,y){const u=a(x),v=b(x),w=a(y),z=b(y);return enc(u*w+3*v*z,u*z+v*w)}
 const ord=x=>Math.min(2*K,2*vp(a(x)),2*vp(b(x))+1);
 function divide(x,f){
  const k=3**(f>>1), A=a(x)/k,B=b(x)/k;
  return f&1?enc(B,A/3):enc(A,B);
 }
 function unitInv(x){const v=inv[r(a(x)**2-3*b(x)**2)];need(v!==undefined,"inverse of norm");return enc(a(x)*v,-b(x)*v)}
 const G=[],center=2;
 for(let i=0;i<6;i++){
  const c=H.reduce((s,x,j)=>j<i?s:s+x*BigInt(choose(j,i))*BigInt(center)**BigInt(j),0n),w=3n**BigInt(Math.ceil((6-i)/2));
  need(c%w===0n,"t integral");
  const s=Number(c/w%P)*inv[center**6%q];G.push(i%2?enc(0,s):enc(s,0));
 }
 need(G.every((z,i)=>a(z)%3===(i===0?2:0)),'G mod pi');
 function tmul(A,B){
  const U=Array(11).fill(0);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)U[i+j]=add(U[i+j],mul(A[i],B[j]));
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)U[j-6+i]=add(U[j-6+i],neg(mul(U[j],G[i])));
  return U.slice(0,6);
 }
 const cap=K+8, w=[0],S=[[1]],un=[1], DP=[[1,0,0,0,0,0]];
 const par=[[1,0,0,0,0,0],[1,q,0,0,0,0]];
 par.push(tmul(par[1],par[1]));
 for(let i=1;i<=cap;i++){
  const v=vp(i);w.push(w[i-1]+3-2*v);un.push(r(un[i-1]*(i/3**v)));
  S.push(Array.from({length:i+1},(_,j)=>r((S[i-1][j-1]??0)-(i-1)*(S[i-1][j]??0))));
  DP.push(tmul(DP[i-1],[0,1,q,1,0,0]));
 }
 const dirs=par.map(A=>DP.map(B=>tmul(A,B)));
 function cols(phase,rep){
  const h=Array(cap+1).fill(0);h[0]=1;
  return rep.map((x,j)=>{
   for(let i=1;i<=cap;i++)h[i]=r(h[i]+x*h[i-1]);
   const v=[0,0,0,0,0,0];
   for(let k=j;k<=cap;k++){
    const t=w[k]-w[j];need(t>=0,"factorial weight");if(t>=2*K)continue;
    let s=0;for(let i=j;i<=k;i++)s=r(s+r(S[k][i]*h[i-j]));
    s=r(r(s*un[j])*inv[un[k]]);s=r(s*3**(t>>1));if(t&1)s*=q;
    for(let i=0;i<6;i++)v[i]=add(v[i],mul(s,dirs[phase][k][i]));
   }
   return v;
  });
 }
 function det(V){
  const A=V.map(x=>x.slice());let prod=1,v=0;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,p=2*K;
   for(let i=j;i<6&&p;i++)for(let k=j;k<6;k++){
    const z=ord(A[i][k]);if(z<p){p=z;ii=i;jj=k;if(!p)break}
   }
   v+=p;if(v>=2*K)return 0;
   if(ii!==j){[A[ii],A[j]]=[A[j],A[ii]];prod=neg(prod)}
   if(jj!==j){for(const w of A)[w[j],w[jj]]=[w[jj],w[j]];prod=neg(prod)}
   const pivot=A[j][j],u=unitInv(divide(pivot,p));prod=mul(prod,pivot);
   for(let i=j+1;i<6;i++)if(A[i][j]){
    const f=mul(u,divide(A[i][j],p));
    need(add(A[i][j],neg(mul(f,pivot)))===0,"exact quotient elimination");
    for(let k=j+1;k<6;k++)A[i][k]=add(A[i][k],neg(mul(f,A[j][k])));
   }
  }
  return prod;
 }
 return {G,cols,det,ord,q,add,neg,enc};
}
function sample3(d,K){
 const R=ring3(d,K),P={};let seed=832989;
 const rng=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%R.q};
 for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++){
  const c=6-a-b,m=[a,b,c],key=m.join(""),r=Array.from({length:3},(_,i)=>m.map((_,j)=>m[(i+j)%3]).join("")).sort()[0];
  if(key!==r)continue;const hist={};
  for(let j=0;j<160;j++){
   const V=m.flatMap((n,i)=>R.cols(i,Array.from({length:n},rng)));
   const k=R.ord(R.det(V));hist[k]=(hist[k]??0)+1;
  }P[key]=hist;
 }
 return P;
}

const V={"006":0,"015":3,"024":6,"033":3,"042":6,"051":3,"114":5,"123":5,"132":5,"222":6};
function certificate3(d) {
 const K=6,R=ring3(d,K),D=K+1;
 const indices=[];
 function gen(x,left){if(x.length===6){indices.push(x);return;}for(let k=0;k<=left;k++)gen([...x,k],left-k);}
 gen([],D);
 const index=x=>x.reduce((s,z,i)=>s+z*8**i,0);
 const factv=Array.from({length:D+1},(_,i)=>Array.from({length:i},(_,j)=>vp(j+1)).reduce((a,b)=>a+b,0));
 const rows=[];
 for(const [key,v] of Object.entries(V)){
  const m=[...key].map(Number);
  const f=x=>{const y=x.slice();return R.det(m.flatMap((n,i)=>R.cols(i,y.splice(0,n))));};
  const c=f(Array(6).fill(0));
  const ex=key==="024"||key==="042";
  need(ex||R.ord(c)===v,`constant valuation ${d} ${key}`);
  const target=x=>ex?R.enc(27*((key==="042"?2:0)+(key==="042"?1:2)*x.reduce((a,b)=>a+b,0)),0):c;
  const M=new Map(indices.map(x=>[index(x),R.add(f(x),R.neg(target(x)))]));
  const descending=indices.slice().reverse();
  for(let i=0;i<6;i++){
   for(let k=1;k<=D;k++){
    for(const x of descending)if(x[i]>=k){
     const b=index(x);M.set(b,R.add(M.get(b),R.neg(M.get(b-8**i))));
    }
   }
  }
  for(const x of indices){
   const vfact=x.reduce((s,z)=>s+factv[z],0),req=(ex?8:v+1)+2*vfact;
   need(req<=2*K&&R.ord(M.get(index(x)))>=req,`Newton test ${d} ${key} ${x} requires ${req} has ${R.ord(M.get(index(x)))}`);
  }
  rows.push([key,v,indices.length,c]);
 }
 return rows;
}
if(typeof process==="object"&&process.argv.includes("--sample"))for (const d of [432,1323]) console.log(d,sample3(d,7));

function rawAudit(d) {
 const modulus=3n**40n, reduce=x=>(x%modulus+modulus)%modulus;
 const R=ring3(d,7);
 // Use the power basis of y=alpha/3 and independent subset expansion.
 const H=coeffs[d].map((x,i)=>reduce(BigInt(x)/3n**BigInt(6-i))).slice(0,6);
 const powers=[[1n,0n,0n,0n,0n,0n]];
 for(let j=1;j<=400;j++){
  const u=powers[j-1];powers.push(H.map((h,i)=>reduce((u[i-1]??0n)-h*u[5])));
 }
 function det(v) {
  let a=Array(64).fill(0n);a[0]=1n;
  for(let i=0;i<6;i++) {
   const b=Array(64).fill(0n);
   for(let mask=0;mask<64;mask++)if(a[mask]){
    let sign=1n;
    for(let j=5;j>=0;j--)if(mask&(1<<j))sign=-sign;
    else {const k=mask|(1<<j);b[k]=reduce(b[k]+sign*a[mask]*v[i][j]);}
   }
   a=b;
  }
  return a[63];
 }
 function val(x){let v=0;while(x&&x%3n===0n){v++;x/=3n}return x?v:40;}
 let seed=21,checked=0,deep=0;
 function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%127;}
 for(const key of Object.keys(V)) for(let rep=0;rep<64;rep++){
  const m=[...key].map(Number);
  const q=m.map(n=>{const x=new Set();while(x.size<n)x.add(rng());return [...x];});
  const columns=q.flatMap((u,r)=>u.map(j=>powers[3*j+r]));
  const actual=val(det(columns));
  let adjust=-15;
  for(const u of q)for(let j=0;j<u.length;j++){
   adjust+=3*j;
   for(let k=1;k<=j;k++)adjust-=2*vp(k);
   for(let k=0;k<j;k++)adjust+=2*vp(Math.abs(u[j]-u[k]));
  }
  const F=R.det(q.flatMap((u,r)=>R.cols(r,u))),v=R.ord(F);
  need(v<14?2*actual===v+adjust:2*actual>=14+adjust,`raw valuation d=${d} pattern=${key}`);
  checked++;if(v>=14)deep++;
 }
 return {checked,deep};
}

for (const d of [432,1323]) console.log(JSON.stringify({discriminant:-d,coefficients:certificate3(d),independentRawAudit:rawAudit(d)}));

