// Standalone Node.js replay for two successive triples of exponent span at most 80.
// The finite replay uses the previously certified span-320 theorem for small total spans.
// Run with --audit-only for exact integer inequalities and smaller independent tests.
// Field products use exact integers below 2^52. The root tests use BigInt.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt);
const caps=[1956,603,-104,148,-104,603];
const weights=[2253,7677,2001,7222], weights2=[2708,9030,2001,7222], constant=-30837, gapWeight=454;
const p1=67108859, p2=1000003, all=[0,1,2,3,4,5], target=[0,1,5];
function assert(ok,label){if(!ok)throw Error(label)}
function upperNumerator(a,b,c,d){return constant+weights[0]*a+weights[1]*b+weights[2]*c+weights[3]*d}
const limitFor=(a,b,c,d)=>Math.ceil(upperNumerator(a,b,c,d)/gapWeight)-1;
function certificate(){
 const forms=[];
 for(let a=1;a<=5;a++)for(let b=-a;b<=a;b++){
  if((b*b+87)%(4*a))continue;
  const c=(b*b+87)/(4*a);
  if(c<a||(b<0&&(a===c||a===-b)))continue;
  forms.push([a,b,c]);
 }
 assert(JSON.stringify(forms)==="[[1,1,22],[2,-1,11],[2,1,11],[3,3,8],[4,-3,6],[4,3,6]]","reduced CM forms");
 const Q=1000n, F=H.map((h,i)=>h/3375n**BigInt(6-i));
 const z=[[-1576818280235n,0n],[220n,683524n],[-125n,294n],[-4956n,0n],[-125n,-294n],[220n,-683524n]];
 const abs=x=>x<0n?-x:x;
 const max=(a,b)=>a>b?a:b;
 const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
 const add=([a,b],[c,d])=>[a+c,b+d];
 let L=[],U=[];
 for(let j=0;j<6;j++){
  // Complex coefficients of Q^6 F((z_j+W)/Q), using Gaussian integers.
  let p=[[F[6],0n]];
  for(let k=5;k>=0;k--){
   const q=Array.from({length:p.length+1},()=>[0n,0n]);
   for(let r=0;r<p.length;r++){q[r]=add(q[r],mul(z[j],p[r]));q[r+1]=add(q[r+1],p[r]);}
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
 for(const i of [0,1,5])for(const j of [2,3,4]){
  const g=BigInt(i===0?2*gapWeight:gapWeight);
  assert(L[i]**64n>U[j]**64n*2n**g,"binary gap per replaced root");
 }
 for(const swap of [false,true]){
  const Z=z.slice();
  if(swap)[Z[2],Z[4]]=[Z[4],Z[2]];
  let t=1n;
  for(let k=0;k<6;k++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++){
   const A=Z[(k+a)%6],B=Z[(k+b)%6];
   const h=max(abs(A[0]-B[0]),abs(A[1]-B[1]))-2n;
   assert(h>0n,"separate root disks");
   t*=h*h;
  }
  assert(t**64n>Q**2304n*2n**33095n,"cyclic Vandermonde product");
 }
 assert(19n**64n*36n**384n<2n**2258n&&2258-33095===constant,"determinant coefficient constant");
 assert([1,2,1,2].reduce((t,e,i)=>t+e*(2*weights[i]-weights2[i]),0)>=-constant
   &&weights.every((w,i)=>2*w>=weights2[i]),"one swap bound also covers two");
 const coeff=S=>{
  const A=all.filter(i=>!S.includes(i)).map(i=>caps[i]).sort((a,b)=>a-b);
  const B=S.map(i=>caps[i]).sort((a,b)=>a-b);
  return [A[1],A[2],B[1],B[2]];
 };
 const sum=Array(4).fill(0);
 for(let k=1;k<6;k++)coeff(target.map(i=>(i+k)%6)).forEach((v,j)=>sum[j]+=v);
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
  const S=[i,j,k];if(S.every(v=>target.includes(v)))continue;
  const outside=S.filter(v=>!target.includes(v)).length;
  const multiplicity=outside===1&&S.includes(0)?1:2;
  assert(coeff(S).every((v,j)=>sum[j]+v<=(multiplicity===1?weights[j]:weights2[j])),"Laplace coefficient bound");
 }
 function expInterval(a,b){
  // Taylor truncation at degree 120 with a geometric bound for the remainder.
  a=BigInt(a);b=BigInt(b);
  const N=120;
  let f=1n;for(let n=1;n<=N;n++)f*=BigInt(n);
  const scale=f*b**BigInt(N);
  let term=scale, sum=term;
  for(let j=1;j<=N;j++){
   const num=term*a, den=b*BigInt(j);
   assert(num%den===0n,"Taylor integer scale");
   term=num/den;sum+=term;
  }
  assert(2n*a < b*BigInt(N+1),"Taylor geometric tail");
  const extra=2n*((term*a+b*BigInt(N+1)-1n)/(b*BigInt(N+1)));
  return [sum,sum+extra,scale];
 }
 for(const [a,b,t,lower] of [[20,1,100000000,true],[15,1,4000000,false],[29,2,1000000,true],[10,1,30000,false],[9,1,8000,true],[15,2,2000,false]]){
  const [lo,hi,q]=expInterval(a,b);
  assert(lower?lo>BigInt(t)*q:hi<BigInt(t)*q,"ordering by CM leading coefficient");
 }
 for(let j=0;j<7;j++)assert(H[j]%(3375n**BigInt(6-j))===0n,"integrality of scaled conjugates");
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
 const cap=limitFor(B-1,B,B-1,B)+B, A=ring(p,cap), back=ring(p2,cap);
 const V=A.powers.map(v=>v.slice(1));
 const sx=new Float64Array(B+1),sy=new Float64Array(B+1),pp=new Float64Array(B+1),key=new Float64Array(B+1);
 const lower=new Int32Array(B+1), zero=[], seen=new Map();
 let tested=0, prefixes=0, visits=0, deg=0, zeros=0, hash=0xcbf29ce484222325n;
 const exceptional=[], failures=[];
 function issue(a,b,g,c,d){
  const seq=[0,a,b,g,g+c,g+d];
  assert(A.determinant(seq)===0,"direct primary exception determinant");
  const value=back.determinant(seq);
  if(!value)failures.push(seq);
  exceptional.push([seq,value]);
  for(const e of seq)hash=BigInt.asUintN(64,(hash^BigInt(e))*0x100000001b3n);
 }
 for(let a=1;a<B;a++){
  const U=A.project(V,a);
  for(let b=a+1;b<=B;b++){
   const W=U?A.project(U,b):null;
   const base=constant+weights[0]*a+weights[1]*b;
   const last=limitFor(a,b,B-1,B);
   for(let g=Math.max(b+1,low+1-B);g<=last;g++){
    prefixes++;
    for(let d=1;d<=B;d++){
     lower[d]=g+d<=low?d:Math.max(1,Math.floor((gapWeight*g-base-weights[3]*d)/weights[2])+1);
     tested+=Math.max(0,d-lower[d]);
    }
    const k=W?W[g].findIndex(x=>x!==0):-1;
    if(k===-1){
     deg++;for(let d=2;d<=B;d++)for(let c=lower[d];c<d;c++)issue(a,b,g,c,d);
     continue;
    }
    const i=k===0?1:0,j=k===2?1:2;
    const [u,v,w]=[W[g][k],W[g][i],W[g][j]];
    pp[0]=1;visits+=B;
    for(let c=1;c<=B;c++){
     const z=W[g+c],x=A.mod(z[i]*u-z[k]*v),y=A.mod(z[j]*u-z[k]*w);
     sx[c]=x;sy[c]=y;pp[c]=y?A.mod(pp[c-1]*y):pp[c-1];
    }
    let q=A.inv(pp[B]);
    for(let d=B;d>=1;d--){
     const x=sx[d],y=sy[d];
     if(!y){key[d]=x?p:-1;continue}
     key[d]=A.mod(x*A.mod(q*pp[d-1]));q=A.mod(q*y);
    }
    seen.clear();zero.length=0;
    for(let d=1;d<=B;d++){
     const s=key[d],min=lower[d];
     if(s===-1){
      zeros++;for(let c=min;c<d;c++)issue(a,b,g,c,d);
      zero.push(d);continue;
     }
     for(const c of zero)if(c>=min)issue(a,b,g,c,d);
     const old=seen.get(s);
     if(typeof old==="number"){
      if(old>=min)issue(a,b,g,old,d);
      seen.set(s,[old,d]);
     }else if(old){
      for(const c of old)if(c>=min)issue(a,b,g,c,d);
      old.push(d);
     }else seen.set(s,d);
    }
   }
  }
  if(a%16===0)notify({a,tested,prefixes,visits,exceptions:exceptional.length,failures});
 }
 return {B,low,cap,prefixes,visits,tested,deg,zeros,exceptions:exceptional.length,failures,hash:hash.toString(16).padStart(16,"0"),exceptional};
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
 for(let a=1;a<B;a++)for(let b=a+1;b<=B;b++)
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   const from=Math.max(b+1,low+1-d), through=limitFor(a,b,c,d);
   if(through<from)continue;
   n+=through-from+1;
   if(each)for(let g=from;g<=through;g++)each([0,a,b,g,g+c,g+d]);
  }
 return n;
}
function audit(){
 for(const p of [2,7,101]){
  const result=verify(4,30,p), exact=exactDet(p,result.cap), zeros=new Set();
  const n=countByShape(4,30,es=>{if(exact(es)===0n)zeros.add(es.join(","))});
  const projected=new Set(result.exceptional.map(([es])=>es.join(",")));
  assert(n===result.tested&&projected.size===result.exceptions&&zeros.size===projected.size&&[...zeros].every(x=>projected.has(x)),"complete independent small exception set");
  text({auditPrime:p,supports:n,exceptions:zeros.size,degeneratePrefixes:result.deg,zeroColumns:result.zeros});
 }
 const ex=[0,7,63,350,369,414];
 const p2Value=exactDet(p2,414)(ex);
 let progressions=0;
 for(const a of ex)for(let step=0;step<504;step++){
  const left=new Set(ex.map(x=>x%504));let i=0;
  for(;i<5;i++)if(!left.delete((a+i*step)%504))break;
  if(i===5)progressions++;
 }
 assert(progressions===0&&p2Value!==0n,"example checked independently");
 text({example:ex,exampleDet:String(p2Value),progressions});
}
function fullAudit(result){
 const first=exactDet(p1,result.cap), second=exactDet(p2,result.cap);
 assert(countByShape(result.B,result.low)===result.tested,"independent count by shape");
 assert(result.exceptional.every(([es,v])=>first(es)===0n&&second(es)===BigInt(v)&&v>0),"exact audit of every reported exception");
}

certificate();
audit();
if(!process.argv.includes("--audit-only")){
 const result=verify(80,320);
 fullAudit(result);
 assert(!result.failures.length&&result.tested===16882927866&&result.cap===3377
 &&result.prefixes===7455955&&result.visits===596476400&&result.exceptions===254
 &&result.hash==="b88ffc6be2b2b02a","full replay verification");
 text(result);
}

