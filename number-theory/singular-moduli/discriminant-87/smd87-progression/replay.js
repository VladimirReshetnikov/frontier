// Standalone Node.js replay. Run with node smd87-progression-independent-replay.js.
// No packages required. Integers in the class rings use BigInt.
// Configuration entries are [prime, period, lifting depth, known quotient digits, scaling].
// Expected certified pairs: 242888 before cancellation and 6408 after cancellation.
// The 4720 remaining pairs survive the test that checks every relevant error monomial.
"use strict";
const state=new Map();
const store=(key,value)=>state.set(key,value);
const load=key=>state.get(key);
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875"].map(BigInt);
const cfg0=[[2,63,4,3,0],[2,126,5,2,0],[2,252,6,1,0],[2,504,7,0,0],[3,24,1,1,3],[3,72,2,0,3],[5,8,1,0,3]];
function config([pn,m,s,mu,scale]){
 const p=BigInt(pn), N=25, pw=Array.from({length:181},(_,i)=>p**BigInt(i)), Q=pw[N], R=pw[N+s];
 const mod=(n,q=Q)=>((n%=q)<0n?n+q:n);
 const val=x=>{if(!x)return N;let i=0;while(x%p===0n){x/=p;i++}return i};
 const inv=(a,q=Q)=>{let b=q,u=1n,v=0n;while(b){const d=a/b;[a,b]=[b,a-d*b];[u,v]=[v,u-d*v]}if(a!==1n)throw Error("inv");return mod(u,q)};
 const Hn=H.map((x,i)=>{const z=pw[scale*(6-i)];if(x%z)throw Error("H");return -x/z});
 const step=(v,q)=>[mod(v[5]*Hn[0],q),...v.slice(0,5).map((x,i)=>mod(x+v[5]*Hn[i+1],q))];
 const one=[1n,0n,0n,0n,0n,0n];
 const beta=[one]; for(let i=1;i<=m;i++)beta.push(step(beta[i-1],R));
 const D=beta[m].map((x,i)=>{x-=one[i];if(x%pw[s])throw Error("D");return mod(x/pw[s])});
 const power=[one];
 function mult(v,w){let a=one.map(()=>0n);for(let k=5;k>=0;k--)a=step(a,Q).map((x,i)=>mod(x+w[k]*v[i]));return a}
 for(let i=1;i<=180;i++)power.push(mult(D,power[i-1]));
 const dirs=new Map();
 function dir(a,h){if(!dirs.has(a)){let d=power;for(let i=0;i<a;i++)d=d.map(v=>step(v,Q));dirs.set(a,d)}return dirs.get(a)[h]}
 const fv=[0],fu=[1n], stir=[[1n]];
 for(let h=1;h<=180;h++){let j=BigInt(h),v=val(j);fv.push(fv[h-1]+v);fu.push(mod(fu[h-1]*(j/pw[v])));stir.push(Array.from({length:h+1},(_,i)=>mod((stir[h-1][i-1]??0n)-BigInt(h-1)*(stir[h-1][i]??0n))))}
 const fui=fu.map(x=>inv(x));
 const B=(h,j)=>s*(h-j)-fv[h]+fv[j];
 function cutoff(j,T){return Math.max(j+1,Math.ceil((T+5/(pn-1))/(s-1/(pn-1))+j));}
 const minB=(h0,j)=>{let b=B(h0,j);for(let h=h0+1;h<cutoff(j,b);h++)b=Math.min(b,B(h,j));return b};
 const cache=new Map();
 function block(a,ns,stage){
  const id=[a,+stage,...ns].join(",");
  if(cache.has(id))return cache.get(id);
  const size=ns.length, P=[], S=[];
  for(let j=0;j<size;j++){
   const first=stage?size:j+1;
   S.push(mu+minB(first,j));
   if(!mu){P.push(dir(a,j));continue}
   const L=cutoff(j,N), complete=Array(L).fill(0n);complete[0]=1n;
   for(let k=0;k<=j;k++)for(let i=1;i<L;i++)complete[i]=mod(complete[i]+BigInt(ns[k])*complete[i-1]);
   const v=dir(a,j).slice();
   const A=Array(L).fill(0n);A[j]=1n;
   for(let h=j+1;h<L;h++){
    const b=B(h,j);if(b>=N)continue;
    let c=0n;for(let ell=j;ell<=h;ell++)c+=stir[h][ell]*complete[ell-j];
    if(b<0)throw Error("negative B");
    A[h]=mod(pw[b]*fu[j]*fui[h]*mod(c));
    const d=dir(a,h);for(let i=0;i<6;i++)v[i]=mod(v[i]+A[h]*d[i]);
   }
   P.push(v);P[j].coeff=A;
  }
  if(mu&&stage)for(let j=size-2;j>=0;j--)for(let ell=j+1;ell<size;ell++){
   const k=P[j].coeff[ell];for(let i=0;i<6;i++)P[j][i]=mod(P[j][i]-k*P[ell][i]);
  }
  const res={P,S};cache.set(id,res);return res;
 }
 function input(d,e,stage){
  const groups=new Map();
  for(const n of [0,d,2*d%504,3*d%504,4*d%504,e]){
   const a=n%m;if(!groups.has(a))groups.set(a,[]);
   groups.get(a).push(Math.floor(n/m)%(pn**mu));
  }
  const cols=[],prec=[],tails=[];
  for(const [a,queries] of groups){
   const nodes=queries.sort((a,b)=>a-b),{P,S}=block(a,nodes,stage);
   for(let j=0;j<P.length;j++){cols.push(P[j]);prec.push(S[j]);tails.push([a,P.length,j])}
  }
  return [cols,prec,tails];
 }
 return {pn,m,s,mu,pw,N,Q,mod,val,inv,B,cutoff,input,dir};
}

function pivot(C,columns,S,U=null){
 const q=C.pw[S], M=Array.from({length:6},(_,i)=>columns.map(c=>C.mod(c[i],q)));
 const order=[0,1,2,3,4,5];let v=0;
 for(let i=0;i<6;i++){
  let vi=S, row=-1,col=-1;
  for(let j=i;j<6&&vi;j++)for(let k=i;k<6;k++){
   const x=C.val(M[j][k]);
   if(x<vi){vi=x;row=j;col=k;if(!vi)break}
  }
  if(vi===S)return null;
  v+=vi;
  [M[i],M[row]]=[M[row],M[i]];if(U)[U[i],U[row]]=[U[row],U[i]];
  for(const r of M)[r[i],r[col]]=[r[col],r[i]];
  [order[i],order[col]]=[order[col],order[i]];
  const g=C.pw[vi], w=C.inv(M[i][i]/g,q);
  for(let j=i+1;j<6;j++){
   const f=C.mod(M[j][i]/g*w,q);
   if(f){
    for(let k=i+1;k<6;k++)M[j][k]=C.mod(M[j][k]-f*M[i][k],q);
    if(U)for(let k=0;k<6;k++)U[j][k]=C.mod(U[j][k]-f*U[i][k],q);
   }
   M[j][i]=0n;
  }
 }
 return {v,M,order};
}
function scalar(C,cols,prec){
 prec=prec.map(x=>Math.min(C.N,x));
 const S=Math.max(...prec);
 const shifted=cols.map((col,i)=>col.map(x=>x*C.pw[S-prec[i]]));
 return !!pivot(C,shifted,S);
}
function directional(C,cols,tails){
 const U=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>BigInt(i===j)));
 const data=pivot(C,cols,C.N,U);
 if(!data||data.v>=12)return false;
 const {v,M,order}=data, det=M.reduce((r,row,i)=>r*row[i],1n);
 const adj=Array.from({length:6},()=>Array(6).fill(0n));
 for(let i=5;i>=0;i--)for(let k=0;k<6;k++){
  let w=det*U[i][k];for(let r=i+1;r<6;r++)w-=M[i][r]*adj[order[r]][k];
  if(w%M[i][i])throw Error("noninteger adj");
  adj[order[i]][k]=w/M[i][i];
 }
 const adjMod=adj.map(row=>row.map(x=>C.mod(x)));
 const getWeights=(a,m,j)=>{
  const high=6*v+2, w=Array(6).fill(high-v);
  const end=C.cutoff(j,high-C.mu+1);
  for(let h=m;h<end;h++){
   const b=C.mu+C.B(h,j);if(b>high)continue;
   const d=C.dir(a,h);
   for(let i=0;i<6;i++){
    if(w[i]<=b-v)continue;
    let prod=0n;for(let k=0;k<6;k++)prod+=adjMod[i][k]*d[k];
    w[i]=Math.min(w[i],b+Math.min(C.val(C.mod(prod)),C.N)-v);
   }
  }
  return w;
 };
 const W=tails.map(abj=>getWeights(...abj));
 for(let start=0;start<6;start++){
  function explore(end,mask,dist){
   if(dist+W[end][start]<=0)return false;
   for(let j=start+1;j<6;j++)if(!(mask&(1<<j))&&!explore(j,mask|(1<<j),dist+W[end][j]))return false;
   return true;
  }
  if(!explore(start,1<<start,0))return false;
 }
 return true;
}

const Cs=cfg0.map(config);const s0=Array(7).fill(0),s1=Cs.map(()=>[0,0]);let F=[],R=[];
for(let d=0;d<504;d++){
 for(let e=0;e<504;e++){
  let i=0;
  for(;i<Cs.length;i++){let C=Cs[i];if(scalar(C,...C.input(d,e,0))){s0[i]++;break}}
  if(i===Cs.length)R.push([d,e]);
 }
 if(d%100===0)notify({d,s0,residual:R.length});
}
store("pass0",{s0,R});
for(const [d,e] of R){
 let i=0;
 for(;i<Cs.length;i++){
  let C=Cs[i], [P,S,T]=C.input(d,e,1);
  if(scalar(C,P,S)){s1[i][0]++;break}
  if(directional(C,P,T)){s1[i][1]++;break}
 }
 if(i===Cs.length)F.push([d,e]);
}
store("results",{s0,s1,F});text({s0,s1,count:F.length,zero:F.filter(x=>x[0]===0)})

function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
let z=[1n,0n,0n,0n,0n,0n];
for(let i=0;i<504;i++)z=[-z[5]*H[0],...z.slice(0,5).map((a,j)=>a-z[5]*H[j+1])];
const g=z.slice(1).reduce(gcd,0n), id=gcd(g,z[0]-1n);
let unit=g;
while(gcd(unit,H[0])!==1n)unit/=gcd(unit,H[0]);
text({projectiveContentDigits:String(g).length,identityContent:String(id),unitProjectiveContent:String(unit)});
store("projective",{g:g.toString(),identity:id.toString(),goodPart:unit.toString(),scalarConstant:(z[0]%g).toString()});
function full(C,cols,tails){
 const data=pivot(C,cols,C.N);
 if(!data||data.v>=12)return false;
 const v=data.v, Y=cols.slice();
 const choices=tails.map(([a,m,j])=>{
  const options=[];
  for(let h=m;h<C.cutoff(j,v+1-C.mu);h++){
   const b=C.mu+C.B(h,j);if(b<=v)options.push([b,C.dir(a,h)]);
  }
  return options;
 });
 function check(i,total){
  for(let j=i;j<6;j++)for(const [b,d] of choices[j]){
   if(total+b>v)continue;
   Y[j]=d;
   const node=pivot(C,Y,v-total-b+1);
   if(node&&node.v<=v-total-b)return false;
   if(!check(j+1,total+b))return false;
   Y[j]=cols[j];
  }
  return true;
 }
 return check(0,0);
}
const Fs=load("results").F, good=[],bad=[];
for(const [d,e] of Fs){let i=0;for(;i<Cs.length;i++){const C=Cs[i],[P,S,T]=C.input(d,e,1);if(full(C,P,T))break}
 if(i===Cs.length)bad.push([d,e]);else good.push([d,e,i]);}
store("exterior",{good,bad});text({n:good.length,first:good.slice(0,15),remaining:bad.length});

// F is the final unresolved list.
const unresolved=Array(504).fill(0);
let hash=0xcbf29ce484222325n;
for(const [d,e] of F){
 unresolved[d]++;
 hash=BigInt.asUintN(64,(hash^BigInt(504*d+e))*0x100000001b3n);
}
text({fullyCertifiedSteps:unresolved.filter(x=>x===0).length,unresolvedFingerprint:hash.toString(16)});
if(process.argv.includes("--dump-unresolved"))text(F);

function key(d,e){
 const aa=[0,d,2*d%504,3*d%504,4*d%504,e];
 return aa.map(a=>aa.map(b=>(b-a+504)%504).sort((a,b)=>a-b).join(",")).sort()[0];
}
const wanted=new Set(F.map(([d,e])=>key(d,e)));
const missingCodes=new Set(F.map(([d,e])=>504*d+e));
for(let d=0;d<504&&wanted.size;d++)for(let e=0;e<504&&wanted.size;e++){
 if(!missingCodes.has(504*d+e))wanted.delete(key(d,e));
}
const residualAfterReindexing=F.filter(([d,e])=>wanted.has(key(d,e)));
text({additionalByReindexing:F.length-residualAfterReindexing.length,
      outstanding:residualAfterReindexing.length});

const assert=require("node:assert/strict");
assert.deepEqual(s0,[236908,0,0,0,1100,0,4880]);
assert.deepEqual(s1,[[12,522],[8,1248],[0,0],[0,0],[0,4316],[0,0],[0,302]]);
assert.equal(F.length,4720);
assert.equal(hash.toString(16),"89ea7f7dc2e94826");
assert.equal(good.length,0);
assert.equal(id,128n);assert.equal(unit,128n);
assert(F.every(([d,e])=>missingCodes.has(504*((504-d)%504)+(e-4*d+2016)%504)));
const stepCounts={};
for(let d=0;d<504;d++)if(unresolved[d]===0){
 const g=String(gcd(BigInt(d),504n));stepCounts[g]=1+(stepCounts[g]||0)
}
assert.deepEqual(stepCounts,{"1":144,"2":32,"3":36,"4":28,"6":12,"7":8,"8":14,"24":6});
text(stepCounts);
if(process.argv.includes("--csv")){
 require("node:fs").writeFileSync("unresolved.csv","step,sixth_residue\n"+F.map(r=>r.join(",")).join("\n")+"\n");
}

