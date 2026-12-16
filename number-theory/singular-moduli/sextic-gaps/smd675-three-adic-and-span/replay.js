#!/usr/bin/env node
'use strict';
// Exact certificate for the mixed exponent profiles at discriminant -675.
// Class polynomial source: https://github.com/VladimirReshetnikov/ProveIt/blob/10802a6b360d5cdce48698261bc305e57a934b1f/Analysis/GeneralizedRiemannHypothesis/Research/grh_sparse_singular_moduli/checks/five_small_witnesses.json#L560-L570
// For the ramified basis a+b*pi+c*pi^2, encode its reduced coordinates in base 3^K.
// At K <= 9 the cubic norm and all other intermediates fit exactly in a JS Number.
const Hcoeffs=["-518934241375857119324489861138068922472670611351011328000","365545010929303872566806343360090400895165551083520000","-40403338809853991973278867579964893049937251532800","3283548433378494044784212121590732589681868800","36741609284830353098825275576161864253440","280244748103684391377172529765089280","1"];
function need(x,m){if(!x)throw Error(m)}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x}
function vp(x,p=3){if(!x)return 100;let v=0;while(x%p===0){x/=p;v++}return v}
function ring3(K){
 need(Number.isInteger(K)&&K>=2&&K<=9,'supported exact precision');
 const q=3**K,r=x=>(x%q+q)%q,a=x=>x%q,b=x=>Math.floor(x/q)%q,c=x=>Math.floor(x/(q*q)),enc=(x=0,y=0,z=0)=>r(x)+q*r(y)+q*q*r(z),P=BigInt(q);
 const H=Hcoeffs.map((x,i)=>{const k=3n**BigInt(6-i);need(BigInt(x)%k===0n,'normalizing H');return BigInt(x)/k;});
 const inv=[];
 for(let h=1;h<q;h++)if(h%3){let x=q,y=h,s=0,t=1;while(y){const d=Math.floor(x/y);[x,y]=[y,x-d*y];[s,t]=[t,s-d*t]}inv[h]=r(s)}
 const add=(x,y)=>enc(a(x)+a(y),b(x)+b(y),c(x)+c(y)), neg=x=>enc(-a(x),-b(x),-c(x));
 function mul(x,y){const A=a(x),B=b(x),C=c(x),U=a(y),V=b(y),W=c(y);return enc(A*U+3*(B*W+C*V),A*V+B*U+3*C*W,A*W+B*V+C*U)}
 const ord=x=>Math.min(3*K,3*vp(a(x)),3*vp(b(x))+1,3*vp(c(x))+2);
 function divide(x,f){
  const k=3**Math.floor(f/3),A=a(x)/k,B=b(x)/k,C=c(x)/k;
  return [()=>enc(A,B,C),()=>enc(B,C,A/3),()=>enc(C,A/3,B/3)][f%3]();
 }
 function unitInv(x){const u=a(x),v=b(x),w=c(x),I=inv[r(u**3+3*v**3+9*w**3-9*u*v*w)];need(I!==undefined,'inverse norm');return enc((u*u-3*v*w)*I,(3*w*w-u*v)*I,(v*v-u*w)*I);}
 const G=[];
 for(let i=0;i<6;i++){
  const c=H.reduce((s,x,j)=>j<i?s:s+x*BigInt(choose(j,i)),0n),w=3n**BigInt(Math.ceil((6-i)/3));
  need(c%w===0n,"t integral");
  const s=Number(c/w%P);G.push(i%3===0?enc(s):i%3===1?enc(0,s):enc(0,0,s));
 }
 need(G.every((g,i)=>a(g)%3===(i===0||i===3?1:0)), 'G mod pi is (t-1)^6');
 function tmul(A,B){
  const U=Array(11).fill(0);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)U[i+j]=add(U[i+j],mul(A[i],B[j]));
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)U[j-6+i]=add(U[j-6+i],neg(mul(U[j],G[i])));
  return U.slice(0,6);
 }
 const cap=2*K+12, w=[0],S=[[1]],un=[1], DP=[[1,0,0,0,0,0]];
 const par=[[1,0,0,0,0,0],[1,q,0,0,0,0]];
 par.push(tmul(par[1],par[1]));
 for(let i=1;i<=cap;i++){
  const v=vp(i);w.push(w[i-1]+3-3*v);un.push(r(un[i-1]*(i/3**v)));
  S.push(Array.from({length:i+1},(_,j)=>r((S[i-1][j-1]??0)-(i-1)*(S[i-1][j]??0))));
  DP.push(tmul(DP[i-1],[0,q,q*q,1,0,0]));
 }
 const dirs=par.map(A=>DP.map(B=>tmul(A,B)));
 function cols(phase,rep){
  const h=Array(cap+1).fill(0);h[0]=1;
  return rep.map((x,j)=>{
   for(let i=1;i<=cap;i++)h[i]=r(h[i]+x*h[i-1]);
   const v=[0,0,0,0,0,0];
   for(let k=j;k<=cap;k++){
    const t=w[k]-w[j];need(t>=0,"factorial weight");if(t>=3*K)continue;
    let s=0;for(let i=j;i<=k;i++)s=r(s+r(S[k][i]*h[i-j]));
    s=r(r(s*un[j])*inv[un[k]]);s=r(s*3**(t/3));
    for(let i=0;i<6;i++)v[i]=add(v[i],mul(s,dirs[phase][k][i]));
   }
   return v;
  });
 }
 function det(V){
  const A=V.map(x=>x.slice());let prod=1,v=0;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,p=3*K;
   for(let i=j;i<6&&p;i++)for(let k=j;k<6;k++){
    const z=ord(A[i][k]);if(z<p){p=z;ii=i;jj=k;if(!p)break}
   }
   v+=p;if(v>=3*K)return 0;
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
 return {G,cols,det,ord,q,add,neg,enc,a,b,c};
}
const constants={"015":18,"024":12,"033":9,"042":15,"051":21,"114":15,"123":6,"132":6,"222":6};
function proof675(key){
 const m=[...key].map(Number), v=constants[key],K=Math.ceil((v+1)/3),R=ring3(K);
 const defect=m.reduce((s,n)=>s+[0,0,0,1,1,2,4][n],0);
 const D=Math.floor(2*v/3)+defect;
 const f=x=>{const y=[0,...x];return R.det(m.flatMap((n,i)=>R.cols(i,y.splice(0,n))));};
 const c=f(Array(5).fill(0));need(R.ord(c)===v,'constant valuation');
 // When the first quotient is zero for 114, q_1 contributes zero,
 // q_2 has zero slope, and the four remaining quotients have slope one.
 const expected=x=>key==="114"?R.enc(3**5*(1+x.slice(1).reduce((s,t)=>s+t,0))):c;
 let tested=0;
 function run(x,left){
  if(x.length===5){
   const delta=R.add(f(x),R.neg(expected(x)));
   need(R.ord(delta)>v,`certificate ${key} ${x}: v=${R.ord(delta)}, expected >${v}`);
   tested++;return;
  }
  for(let j=0;j<=left;j++)run([...x,j],left-j);
 }
 run([],D);
 return {key,K,D,tested,c};
}

function quotient675(R,x,which){
 let A,B,C;
 if(which===0){A=R.cols(0,x.slice(0,2)).slice(1);B=R.cols(1,[0]);C=R.cols(2,x.slice(2));}
 else if(which===1){A=R.cols(0,[0]);B=R.cols(1,x.slice(0,2)).slice(1);C=R.cols(2,x.slice(2));}
 else{A=R.cols(0,[0]);B=R.cols(1,[x[0]]);C=R.cols(2,x.slice(1));C.splice(3,1);}
 return R.det([...A,...B,...C]);
}
function quotientProof675(w){
 const K=w===1?6:5,R=ring3(K),D=w===1?12:w===0?9:10,v=w===1?18:15;
 const c=quotient675(R,Array(6).fill(0),w);
 const target=x=>w===1?R.enc(243*(2+x.slice(2).reduce((s,t)=>s+t,0))):R.enc(81*(w===0?2:1));
 let checked=0;
 function run(x,left){
  if(x.length===6){
   const o=R.ord(R.add(quotient675(R,x,w),R.neg(target(x))));
   need(o>=v,`quotient proof for ${w}, node ${x}: has ${o}, needs ${v}`);
   checked++;return;
  }
  for(let i=0;i<=left;i++)run([...x,i],left-i);
 }
 run([],D);return {direction:w,K,D,checked,c};
}

const Halpha=Hcoeffs.map(BigInt);
function modarith(p,original=false){
 const rem=x=>(x%p+p)%p;
 const H=Halpha.map((a,i)=>rem(original?a:a/3n**BigInt(6-i))).slice(0,6);
 const one=[1n,0n,0n,0n,0n,0n],y=[0n,1n,0n,0n,0n,0n];
 function prod(A,B){
  const z=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)z[i+j]=rem(z[i+j]+A[i]*B[j]);
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)z[j-6+i]=rem(z[j-6+i]-z[j]*H[i]);
  return z.slice(0,6);
 }
 function unitInv(z){
  let x=p,y=z,s=0n,t=1n;
  while(y){const q=x/y;[x,y]=[y,x-q*y];[s,t]=[t,s-q*t];}
  need(x===1n,'constant coefficient is a unit');return rem(s);
 }
 function inverseY(){const z=-unitInv(H[0]);return [...H.slice(1),1n].map(c=>rem(z*c));}
 function pow(n){let a=one,b=y;if(n<0n){n=-n;b=inverseY();}while(n){if(n&1n)a=prod(a,b);n>>=1n;if(n)b=prod(b,b);}return a;}
 function det(v){
  let a=Array(64).fill(0n);a[0]=1n;
  for(let i=0;i<6;i++){
   const b=Array(64).fill(0n);
   for(let m=0;m<64;m++)if(a[m]){
    let s=1n;
    for(let j=5;j>=0;j--)if(m&(1<<j))s=-s;
    else{const k=m|(1<<j);b[k]=rem(b[k]+s*a[m]*v[i][j]);}
   }
   a=b;
  }
  return a[63];
 }
 return {pow,det,prod,y,one};
}
function raw675(){
 const M=modarith(3n**40n),N=ring3(9);let seed=21,count=0,deep=0;
 const bounded=Array.from({length:384},(_,i)=>M.pow(BigInt(i)));
 function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%127;}
 function val(x){let n=0;while(x&&x%3n===0n){n++;x/=3n;}return x?n:40;}
 for(const key of Object.keys(constants))for(let j=0;j<64;j++){
  const q=[...key].map(Number).map(n=>{const x=new Set();while(x.size<n)x.add(rng());return [...x];});
  const actual=val(M.det(q.flatMap((u,r)=>u.map(e=>bounded[3*e+r]))));
  let adjustment=-15;
  for(const u of q)for(let j=0;j<u.length;j++){
   adjustment+=3*j;
   for(let k=1;k<=j;k++)adjustment-=3*vp(k);
   for(let k=0;k<j;k++)adjustment+=3*vp(Math.abs(u[j]-u[k]));
  }
  const f=N.ord(N.det(q.flatMap((u,r)=>N.cols(r,u))));
  need(f<27?3*actual===f+adjustment:3*actual>=f+adjustment,'independent raw audit');
  count++;if(f===27)deep++;
 }
 const B=modarith(7n);need(B.det(Array.from({length:6},(_,i)=>B.pow(BigInt(3*i))))!==0n,'distinct cubes');
 return {count,deep};
}
function example675(){
 const abs=x=>x<0n?-x:x, small=1n<<20n,large=1n<<119n;
 need(abs(Halpha[5])*small**5n>small**6n+Halpha.slice(0,5).reduce((s,c,i)=>s+abs(c)*small**BigInt(i),0n),'small Rouche');
 need(large**6n>Halpha.slice(0,6).reduce((s,c,i)=>s+abs(c)*large**BigInt(i),0n),'large Rouche');
 need(abs(Halpha[5])-5n*small>(1n<<117n),'principal lower bound');
 const inner=4096n;
 need(abs(Halpha[1])*inner>Halpha.reduce((s,c,i)=>i===1?s:s+abs(c)*inner**BigInt(i),0n),'smallest root Rouche');
 need(Halpha[0]<0n&&Halpha.reduce((s,c,i)=>s+c*2048n**BigInt(i),0n)>0n,'real root in (0,2048)');
 const fixed=[3n,2n,5n,8n,11n],L=modarith(1000003n),B=modarith(1000033n),P=modarith(3n**33n);
 function complete(M){const A=fixed.map(M.pow);return q=>M.det([...A,M.pow(3n*q+1n)]);}
 const fixedColumns=fixed.map(L.pow),stride=L.pow(3n),fallback=[];
 let tail=L.pow(3n*(-6917n)+1n);
 for(let q=-6917n;q<=70n;q++){
  if(L.det([...fixedColumns,tail])===0n)fallback.push(q);
  tail=L.prod(tail,stride);
 }
 const retry=complete(B);for(const q of fallback)need(retry(q)!==0n,'second-modulus check');
 const local=complete(P);let q=0n,step=1n,threshold=3n**8n;
 for(let j=0;j<25;j++){
  const options=[q,q+step,q+2n*step].filter(x=>local(x)%threshold===0n);
  need(options.length===1,'unique digit in flat direction');
  q=options[0];step*=3n;threshold*=3n;
 }
 let value=local(q),v=0;while(value&&value%3n===0n){value/=3n;v++;}
 need(v===32,'exact deep example valuation');
 return {q:q.toString(),e:(3n*q+1n).toString(),raw_valuation:v,small_checked:6988,fallback:fallback.map(String)};
}

const profiles=Object.keys(constants).map(proof675);
const directions=[0,1,2].map(quotientProof675);
console.log(JSON.stringify({profiles,directions,audit:raw675(),example:example675()}));

