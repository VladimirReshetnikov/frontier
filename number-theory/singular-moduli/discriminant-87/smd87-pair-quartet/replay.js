// Standalone Node.js verification for discriminant −87 with a lower pair and an upper quartet.
// The prior span-320 theorem supplies the shared finite base.
// Use --audit-only for the exact class-polynomial tests and direct small cross-checks.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt), p1=67108859,p2=1000003;
const caps=[1956,603,-104,148,-104,603], target=[0,1,3,5], all=[0,1,2,3,4,5];
const weights=[5869,587,3163,9030], weights2=[7677,132,3163,9030], K=252,C=-37681;
function assert(ok,msg){if(!ok)throw Error(msg)}
const limitFor=(a,b,c,d)=>Math.ceil((C+weights[0]*a+weights[1]*b+weights[2]*c+weights[3]*d)/K)-1;
function checkCertificate(){
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
 const times=(a,b)=>[a[0]*b[0]+29n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
 const p=[[162986063n,29405825n],[394299225n,73046013n],[1576818285n,292807803n],[2n,0n]];
 const coeff=Array.from({length:7},()=>[0n,0n]);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)coeff[i+j]=add(coeff[i+j],times(p[i],[p[j][0],-p[j][1]]));
 for(let k=0;k<7;k++)assert(coeff[k][0]*3375n**BigInt(6-k)===4n*H[k]&&coeff[k][1]===0n,"exact quadratic cubic factorization");
 const point=[5n,7n], q=[[0n,0n],[0n,0n],[0n,0n],[0n,0n]];
 const binom=[[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n]];
 for(let k=0;k<4;k++)for(let j=0;j<=k;j++){
  let term=p[k];for(let s=j;s<k;s++)term=times(term,point);
  q[j]=add(q[j],term.map(x=>x*binom[k][j]));
 }
 assert(q.every((v,j)=>v.every(x=>x%(3n**BigInt(2*(3-j)))===0n)),"both cubic disks have depth two");
 assert(q.every((v,j)=>v.some(x=>x%(3n**BigInt(2*(3-j)+1))!==0n)),"exact cubic disk valuations");
 assert(point.some(x=>x%3n!==0n),"cubic center unit in the unramified quadratic field");
 const Q=1000n, F=H.map((h,i)=>h/3375n**BigInt(6-i));
 const z=[[-1576818280235n,0n],[220n,683524n],[-125n,294n],[-4956n,0n],[-125n,-294n],[220n,-683524n]];
 const abs=x=>x<0n?-x:x;
 const max=(a,b)=>a>b?a:b;
 const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
 const addG=([a,b],[c,d])=>[a+c,b+d];
 let L=[],U=[];
 for(let j=0;j<6;j++){
  // Complex coefficients of Q^6 F((z_j+W)/Q), using Gaussian integers.
  let p=[[F[6],0n]];
  for(let k=5;k>=0;k--){
   const q=Array.from({length:p.length+1},()=>[0n,0n]);
   for(let r=0;r<p.length;r++){q[r]=addG(q[r],mul(z[j],p[r]));q[r+1]=addG(q[r+1],p[r]);}
   q[0][0]+=F[k]*Q**BigInt(6-k);
   p=q;
  }
  assert(max(...p[1].map(abs))>p.reduce((t,g,k)=>k===1?t:t+abs(g[0])+abs(g[1]),0n),"Gaussian disk Rouche");
  const q=z[j][0]**2n+z[j][1]**2n;
  let v=1n<<BigInt(Math.ceil(q.toString(2).length/2));
  for(;;){const w=(v+q/v)>>1n;if(w>=v)break;v=w;}
  assert(v*v<=q&&(v+1n)**2n>q,"integer square root");
  L.push(v-1n);U.push(v+2n);
  const c=BigInt(caps[j]), A=U[j]**64n, B=Q**64n;
  assert(c<0n?A*2n**(-c)<B:A<B*2n**c,"disk magnitude cap");
 }
 for(const i of target)for(const j of [2,4]){
  const g=BigInt(i===3?K:2*K);
  assert(L[i]**64n>U[j]**64n*2n**g,"gap per replaced root");
 }
 for(const swap of [false,true]){
  const Z=z.slice(); if(swap)[Z[2],Z[4]]=[Z[4],Z[2]];
  let t=1n;
  for(let k=0;k<6;k++){
   const S=target.map(i=>(i+k)%6);
   for(const J of [S,all.filter(i=>!S.includes(i))])
    for(let a=0;a<J.length;a++)for(let b=a+1;b<J.length;b++){
     const A=Z[J[a]],B=Z[J[b]];
     const h=max(abs(A[0]-B[0]),abs(A[1]-B[1]))-2n;
     assert(h>0n,"separate root disks"); t*=h;
    }
  }
  assert(t**64n>Q**2688n*2n**40070n,"cyclic product of Vandermondes");
 }
 assert((14n*48n**6n)**64n<2n**2389n&&2389-40070===C,"Laplace constant");
 assert([1,1,2,3].reduce((t,e,i)=>t+e*(2*weights[i]-weights2[i]),0)>=-C
   &&weights.every((w,i)=>2*w>=weights2[i]),"one swap bound also covers two");
 const cap=S=>[Math.max(...all.filter(i=>!S.includes(i)).map(i=>caps[i])),...S.map(i=>caps[i]).sort((a,b)=>a-b).slice(1)];
 const sum=[0,0,0,0];
 for(let j=1;j<6;j++)cap(target.map(i=>(i+j)%6)).forEach((x,k)=>sum[k]+=x);
 for(let i=0;i<5;i++)for(let j=i+1;j<6;j++){
  const S=all.filter(k=>k!==i&&k!==j), lost=target.filter(k=>!S.includes(k));
  if(!lost.length)continue;
  const mult=lost.length===1&&lost[0]===3?1:2;
  assert(cap(S).every((x,k)=>x+sum[k]<=(mult===1?weights[k]:weights2[k])),"upper bound for every Laplace alternative");
 }
}
function isPrime(n){if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true}
function ring(p,N){
 assert(p<2**26&&isPrime(p),"exact prime arithmetic");
 const mod=x=>{x%=p;return x<0?x+p:x};
 function inv(n){
  let a=n,b=p,s=1,t=0;
  while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}
  assert(a===1,"nonzero field inverse");return mod(s);
 }
 const poly=H.slice(0,6).map(c=>mod(-Number(c%BigInt(p))));
 const powers=[[1,0,0,0,0,0]];
 for(let e=1;e<=N;e++){
  const v=powers[e-1], z=v[5];
  powers.push([mod(z*poly[0]),...v.slice(0,5).map((x,j)=>mod(x+z*poly[j+1]))]);
 }
 function project(V,start){
  const i=V[start].findIndex(x=>x!==0);if(i<0)return null;
  const q=inv(V[start][i]), base=V[start].map(x=>mod(x*q)), out=Array(N+1);
  for(let j=start+1;j<=N;j++){const v=V[j],t=v[i],w=[];
   for(let k=0;k<v.length;k++)if(k!==i)w.push(mod(v[k]-t*base[k]));
   out[j]=w;
  }
  return out;
 }
 function determinant(exponents){
  const M=exponents.map(e=>powers[e].slice());let value=1;
  for(let i=0;i<6;i++){
   let j=i;while(j<6&&!M[j][i])j++;if(j===6)return 0;
   if(j!==i){[M[i],M[j]]=[M[j],M[i]];value=mod(-value)}
   value=mod(value*M[i][i]);const q=inv(M[i][i]);
   for(let k=i+1;k<6;k++)if(M[k][i]){
    const t=mod(M[k][i]*q);for(let j=i+1;j<6;j++)M[k][j]=mod(M[k][j]-t*M[i][j]);
    M[k][i]=0;
   }
  }
  return value;
 }
 return {mod,inv,powers,project,determinant};
}

function verify(B,low,p=p1){
 const cap=limitFor(B,B-2,B-1,B)+B,A=ring(p,cap),D=ring(p2,cap),V=A.powers.map(v=>v.slice(1));
 const u=Array.from({length:B+1},()=>new Float64Array(3)), lower=new Int32Array(B+1);
 const x=new Float64Array(B+1),y=new Float64Array(B+1),prod=new Float64Array(B+1),key=new Float64Array(B+1);
 const seen=new Map(),zero=[],exceptions=[],failures=[];
 let count=0,prefixes=0,visits=0,deg=0,zeroCols=0,hash=0xcbf29ce484222325n;
 function exception(a,g,b,c,d){
  const es=[0,a,g,g+b,g+c,g+d];
  assert(A.determinant(es)===0,"first-prime determinant");
  const v=D.determinant(es);exceptions.push([es,v]);if(!v)failures.push(es);
  for(const k of es)hash=BigInt.asUintN(64,(hash^BigInt(k))*0x100000001b3n);
 }
 for(let a=1;a<=B;a++){
  const W=A.project(V,a);
  const top=limitFor(a,B-2,B-1,B);
  for(let g=Math.max(a+1,low+1-B);g<=top;g++){
   const k=W?W[g].findIndex(v=>v!==0):-1;
   if(k>=0){
    const coords=[0,1,2,3].filter(i=>i!==k), h=W[g], f=h[k];
    for(let j=1;j<=B;j++){const z=W[g+j];for(let i=0;i<3;i++)u[j][i]=A.mod(f*z[coords[i]]-z[k]*h[coords[i]])}
   }
   const line=K*g-C-weights[0]*a;
   for(let b=1;b<=B-2;b++){
    if(line>=weights[1]*b+weights[2]*(B-1)+weights[3]*B)continue;
    prefixes++;
    for(let d=b+1;d<=B;d++){
     lower[d]=g+d<=low?d:Math.max(b+1,Math.floor((line-weights[1]*b-weights[3]*d)/weights[2])+1);
     count+=Math.max(0,d-lower[d]);
    }
    const s=k>=0?u[b].findIndex(v=>v!==0):-1;
    if(s<0){
     deg++;for(let d=b+2;d<=B;d++)for(let c=lower[d];c<d;c++)exception(a,g,b,c,d);
     continue;
    }
    const i=s===0?1:0,j=s===2?1:2, w=u[b];
    prod[b]=1;visits+=B-b;
    for(let d=b+1;d<=B;d++){
     const z=u[d];x[d]=A.mod(w[s]*z[i]-z[s]*w[i]);y[d]=A.mod(w[s]*z[j]-z[s]*w[j]);
     prod[d]=y[d]?A.mod(prod[d-1]*y[d]):prod[d-1];
    }
    let t=A.inv(prod[B]);
    for(let d=B;d>b;d--){
     if(!y[d]){key[d]=x[d]?p:-1;continue}
     key[d]=A.mod(x[d]*A.mod(t*prod[d-1]));t=A.mod(t*y[d]);
    }
    seen.clear();zero.length=0;
    for(let d=b+1;d<=B;d++){
     const v=key[d],lo=lower[d];
     if(v===-1){
      zeroCols++;for(let c=lo;c<d;c++)exception(a,g,b,c,d);
      zero.push(d);continue;
     }
     for(const c of zero)if(c>=lo)exception(a,g,b,c,d);
     const old=seen.get(v);
     if(typeof old==="number"){if(old>=lo)exception(a,g,b,old,d);seen.set(v,[old,d])}
     else if(old){for(const c of old)if(c>=lo)exception(a,g,b,c,d);old.push(d)}
     else seen.set(v,d);
    }
   }
  }
  if(a%12===0)notify({a,count,visits,exceptions:exceptions.length,failures});
 }
 return {B,low,cap,count,prefixes,visits,deg,zeroCols,exceptions,failures,hash:hash.toString(16).padStart(16,"0")};
}
function exactDet(prime,N){
 const p=BigInt(prime), mod=x=>(x%p+p)%p;
 const neg=H.slice(0,6).map(h=>mod(-h));
 function mul(a,b){
  const w=Array(11).fill(0n);for(let i=0;i<6;i++)for(let j=0;j<6;j++)w[i+j]+=a[i]*b[j];
  for(let k=10;k>=6;k--)for(let j=0;j<6;j++)w[k-6+j]+=w[k]*neg[j];
  return w.slice(0,6).map(mod);
 }
 const one=[1n,0n,0n,0n,0n,0n], x=[0n,1n,0n,0n,0n,0n];
 function power(n){let a=one,b=x;while(n){if(n&1)a=mul(a,b);b=mul(b,b);n>>=1}return a}
 const cols=Array.from({length:N+1},(_,i)=>power(i));
 return es=>{
  const M=Array.from({length:6},(_,i)=>es.map(e=>cols[e][i]));
  let s=1n,b=1n;
  for(let i=0;i<5;i++){
   let k=i;while(k<6&&!M[k][i])k++;if(k===6)return 0n;
   if(k!==i){[M[i],M[k]]=[M[k],M[i]];s=-s}
   const a=M[i][i];
   for(let j=i+1;j<6;j++){
    for(let k=i+1;k<6;k++){const z=a*M[j][k]-M[j][i]*M[i][k];assert(z%b===0n,"exact Bareiss division");M[j][k]=z/b}
    M[j][i]=0n;
   }
   b=a;
  }
  return mod(s*M[5][5]);
 };
}

function countByShape(B,low,each=null){
 let n=0;
 for(let a=1;a<=B;a++)for(let b=1;b<B-1;b++)for(let c=b+1;c<B;c++)for(let d=c+1;d<=B;d++){
  const from=Math.max(a+1,low+1-d), through=limitFor(a,b,c,d);
  if(through<from)continue;
  n+=through-from+1;
  if(each)for(let g=from;g<=through;g++)each([0,a,g,g+b,g+c,g+d]);
 }
 return n;
}
function audit(){
 for(const p of [2,7,101]){
  const result=verify(4,32,p), det=exactDet(p,result.cap), expected=new Set();
  const n=countByShape(4,32,es=>{if(det(es)===0n)expected.add(es.join(","))});
  const actual=new Set(result.exceptions.map(([es])=>es.join(",")));
  assert(n===result.count&&expected.size===actual.size&&actual.size===result.exceptions.length
   &&[...expected].every(key=>actual.has(key)),"complete direct small comparison");
  text({auditPrime:p,supports:n,exceptions:expected.size,degenerate:result.deg,zeroColumns:result.zeroCols});
 }
 const residues=[0,43,350,359,381,398];
 let progressions=0;
 for(const a of residues)for(let d=0;d<504;d++){
  const remaining=new Set(residues);let j=0;for(;j<5;j++)if(!remaining.delete((a+j*d)%504))break;
  if(j===5)progressions++;
 }
 const base=350, limit=limitFor(43,9,31,48), det=exactDet(p2,limit+48), values=[];
 for(let g=base;g<=limit;g+=504){const val=det([0,43,g,g+9,g+31,g+48]);assert(val!==0n,"example determinants");values.push(String(val))}
 assert(progressions===0,"no five-term progression modulo 504");
 text({residues,progressions,values,analyticCutoff:limit+1});
}
function fullAudit(result){
 assert(countByShape(result.B,result.low)===result.count,"independent complete support count");
 const first=exactDet(p1,result.cap),second=exactDet(p2,result.cap);
 assert(result.exceptions.every(([es,v])=>first(es)===0n&&second(es)===BigInt(v)&&v>0),"independent exact exception determinants");
}

checkCertificate();
audit();
if(!process.argv.includes("--audit-only")){
 const t=process.argv.find(arg=>arg.startsWith("--span=")), B=t?Number(t.slice(7)):64;
 assert(Number.isInteger(B)&&B>=3&&B<=96,"safe replay width");
 const result=verify(B,320);fullAudit(result);
 assert(result.failures.length===0,"all first-prime exceptions passed the backup");
 if(B===64)assert(result.count===6741704443&&result.cap===4633&&result.visits===449476093
  &&result.prefixes===13921107&&result.exceptions.length===88&&result.hash==="fd5d1ca374fbda19","strengthened replay counts");
 text(result);
}

