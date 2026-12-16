// Standalone Node.js certificate. Run with no arguments for the complete default case.
// Run with --audit-only for the direct BigInt comparisons and fixed example.
// Run with --span=N for another highest-five span between 4 and 320, assuming span 320 is certified.
// The prime-field arithmetic products use exact integers below 2^52.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt);
const caps=[687,687,907,1354,1354,2706];
const radii=[1686n,18456n,2323700n,5321761811875n];
const outlierConstant=-43130, gapFactor=3097;
const weights=[58,2283,3624,10384];
const modeUpper=process.argv.includes("--upper");
const p1=67108859, p2=1000003;
function assert(ok,label){if(!ok)throw Error(label)}
function certificate(){
 const factors=[[3n,18n],[5n,18n],[23n,3n],[53n,3n],[59n,3n]];
 assert(factors.reduce((v,[p,e])=>v*p**e,1n)===H[0],"constant term factorization");
 for(const p of [3n,5n]){
  for(let j=0;j<6;j++)assert(H[j]%(p**BigInt(3*(6-j)))===0n,"root scaling");
  assert(H[0]%(p**19n)!==0n,"unit norm after root scaling");
 }
 for(const p of [23n,53n,59n])assert(H[1]%p!==0n,"simple zero modulo prime");
 for(const [i,k,j] of [[0,2,0],[1,3,2],[2,5,3],[3,6,5]]){
  const r=radii[i], h=H[k]??1n;
  const size=H.reduce((v,c,s)=>s===k?v:v+c*r**BigInt(s),k===6?0n:r**6n);
  assert(h*r**BigInt(k)>size,"Rouche count");
  assert(r**64n<2n**BigInt(caps[j]),"magnitude cap");
 }
 const F=H.map((c,i)=>c/3375n**BigInt(6-i));
 const f=F.slice().reverse(), df=f.slice(0,-1).map((c,i)=>c*BigInt(6-i));
 const mat=Array.from({length:11},()=>Array(11).fill(0n));
 for(let i=0;i<5;i++)for(let j=0;j<f.length;j++)mat[i][i+j]=f[j];
 for(let i=0;i<6;i++)for(let j=0;j<df.length;j++)mat[5+i][i+j]=df[j];
 let prev=1n;
 for(let i=0;i<10;i++){
  let j=i;while(j<11&&!mat[j][i])j++;
  assert(j!==11,"discriminant pivot");
  if(j!==i)[mat[i],mat[j]]=[mat[j],mat[i]];
  const pivot=mat[i][i];
  for(let r=i+1;r<11;r++){
   for(let c=i+1;c<11;c++){
    const num=mat[r][c]*pivot-mat[r][i]*mat[i][c];
    assert(num%prev===0n,"discriminant exact division");
    mat[r][c]=num/prev;
   }
   mat[r][i]=0n;
  }
  prev=pivot;
 }
 let D=mat[10][10]<0n?-mat[10][10]:mat[10][10];
 const disc=D;
 const vs=[];
 for(const p of [23n,53n,59n]){let n=0;while(D%p===0n){D/=p;n++}vs.push(n)}
 assert(vs.join(",")==="12,2,4","discriminant valuations");
 assert((120n**384n<<43130n)<D**128n,"discriminant-improved lower constant");
 assert(((5n*120n**6n)**64n<<54408n)<disc**128n,"discriminant-improved upper constant");
 assert((H[5]-5n*radii[2])**64n>(radii[2]**64n<<1352n),"upper gap");

 assert(71921n**192n>=2n**BigInt(gapFactor),"lower-outlier prime factor");
 assert(23*53*59===71921,"prime product");
 text({discriminant:String(disc),primeFree:String(D),valuations:vs});
 const scaled=[-64,-64,157,604,604,1956], scale=3375n**64n;
 for(const [i,j] of [[0,0],[1,2],[2,3],[3,5]]){
  const a=radii[i]**64n, t=scaled[j];
  assert(t<0?a*2n**BigInt(-t)<scale:a<scale*2n**BigInt(t),"scaled magnitude cap");
 }
 const sharp=Array(4).fill(0);
 for(let i=0;i<6;i++)scaled.filter((_,j)=>i!==j).slice(1).forEach((v,j)=>sharp[j]+=v);
 assert(sharp.join(",")===weights.join(","),"sharper norm weights");
 const upper=scaled.slice(0,5).map((_,i)=>scaled.filter((_,j)=>j!==i).slice(1));
 const wup=upper[0].map((_,j)=>upper.reduce((v,u)=>v+u[j],upper[0][j]));
 assert(wup.join(",")==="279,2730,3624,11736","upper weights");


}
const limitFor=(a,b,c,d)=>modeUpper?Math.ceil((-54408+279*a+2730*b+3624*c+11736*d)/1352)-1:d+Math.ceil((outlierConstant+weights[0]*(d-c)+weights[1]*(d-b)+weights[2]*(d-a)+weights[3]*d)/gapFactor)-1;
const maxFor=(B)=>modeUpper?limitFor(B-3,B-2,B-1,B):limitFor(1,2,3,B);
function isPrime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true}
function ring(p,N){
 assert(p<2**26&&isPrime(p),"prime and exact numeric range");
 const mod=x=>{x%=p;return x<0?x+p:x};
 function inverse(n){
  let a=n,b=p,s=1,t=0;
  while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}
  assert(a===1,"inverse exists");return mod(s);
 }
 const poly=H.map(x=>Number(x%BigInt(p))), invH0=inverse(poly[0]);
 const vectors=[[1,0,0,0,0,0]];
 for(let e=1;e<=N;e++){
  const v=vectors[e-1], z=mod(-v[0]*invH0);
  if(modeUpper) vectors.push([mod(-v[5]*poly[0]),...[1,2,3,4,5].map(i=>mod(v[i-1]-v[5]*poly[i]))]);
  else vectors.push([1,2,3,4,5].map(i=>mod(v[i]+poly[i]*z)).concat(z));
 }
 function project(vs,start,cap){
  const i=vs[start].findIndex(x=>x!==0);if(i<0)return null;
  const u=inverse(vs[start][i]),base=vs[start].map(x=>mod(x*u)), out=Array(cap+1);
  for(let j=start+1;j<=cap;j++){
   const v=vs[j],f=v[i],r=[];
   for(let k=0;k<v.length;k++)if(k!==i)r.push(mod(v[k]-f*base[k]));
   out[j]=r;
  }
  return out;
 }
 function determinant(exponents){
  const M=exponents.map(e=>vectors[e].slice());let value=1;
  for(let i=0;i<6;i++){
   let j=i;while(j<6&&!M[j][i])j++;if(j===6)return 0;
   if(i!==j){[M[i],M[j]]=[M[j],M[i]];value=mod(-value)}
   value=mod(value*M[i][i]);const u=inverse(M[i][i]);
   for(let k=i+1;k<6;k++)if(M[k][i]){
    const f=mod(M[k][i]*u);
    for(let j=i+1;j<6;j++)M[k][j]=mod(M[k][j]-f*M[i][j]);
    M[k][i]=0;
   }
  }
  return value;
 }
 return {mod,inverse,vectors,project,determinant};
}
function verify(B,low,p=p1){
 assert(B<=low,"the two ranges in this verifier must be disjoint");
 const cap=maxFor(B), C=ring(p,cap), back=ring(p2,cap);
 const origin=C.vectors.map(v=>v.slice(1));
 const index=new Int32Array(cap+1), lo=new Int32Array(B+1);
 const xs=new Float64Array(cap+1), ys=new Float64Array(cap+1), prod=new Float64Array(cap+1), key=new Float64Array(cap+1);
 const seen=new Map(), zero=[];
 let prefixes=0, tested=0, visits=0, bad=0, deg=0, firstZeroCols=0, screened=0, hash=0xcbf29ce484222325n;
 const failures=[], exceptional=[];
 function exception(a,b,c,d,e){
  const seq=[0,a,b,c,d,e];
  assert(C.determinant(seq)===0,"every exception is checked directly");
  const residual=back.determinant(seq);
  if(!residual)failures.push(seq);
  else screened++;
  bad++;exceptional.push([seq,residual]);
  for(const v of seq)hash=BigInt.asUintN(64,(hash^BigInt(v))*0x100000001b3n);
 }
 for(let a=1;a<=B-3;a++){
  const V=C.project(origin,a,cap);
  for(let b=a+1;b<=B-2;b++){
   const W=V?C.project(V,b,cap):null;
   for(let c=b+1;c<=B-1;c++){
    const ceiling=limitFor(a,b,c,B);if(ceiling<=low)continue;
    let first=c+1;
    while(first<=B&&limitFor(a,b,c,first)<=low)first++;
    for(let d=first;d<=B;d++){const end=limitFor(a,b,c,d);lo[d]=end;tested+=end-low;prefixes++}
    const k=W?W[c].findIndex(x=>x!==0):-1;
    if(k<0){
     deg++;for(let d=first;d<=B;d++)for(let e=low+1;e<=lo[d];e++)exception(a,b,c,d,e);
     continue;
    }
    const i=k===0?1:0, j=k===2?1:2;
    const [u,v,w]=[W[c][k],W[c][i],W[c][j]];
    let len=0;
    for(let d=first;d<=B;d++)index[len++]=d;
    for(let e=low+1;e<=ceiling;e++)index[len++]=e;
    visits+=len;
    prod[0]=1;
    for(let z=0;z<len;z++){
     const t=W[index[z]],x=C.mod(t[i]*u-t[k]*v),y=C.mod(t[j]*u-t[k]*w);
     xs[z]=x;ys[z]=y;prod[z+1]=y?C.mod(prod[z]*y):prod[z];
    }
    let factor=C.inverse(prod[len]);
    for(let z=len-1;z>=0;z--){
     const x=xs[z], y=ys[z];
     if(!y){key[z]=x?p:-1;continue}
     key[z]=C.mod(x*C.mod(factor*prod[z]));factor=C.mod(factor*y);
    }
    seen.clear();zero.length=0;
    const dCount=B-first+1;
    for(let z=0;z<dCount;z++){
     const d=index[z], s=key[z];
     if(s===-1){zero.push(d);firstZeroCols++;continue}
     const old=seen.get(s);
     if(old===undefined)seen.set(s,d);
     else if(typeof old==="number")seen.set(s,[old,d]);
     else old.push(d);
    }
    for(let z=dCount;z<len;z++){
     const e=index[z],s=key[z];
     if(s===-1){
      for(let d=first;d<=B;d++)if(e<=lo[d])exception(a,b,c,d,e);
      continue;
     }
     for(const d of zero)if(e<=lo[d])exception(a,b,c,d,e);
     const old=seen.get(s);
     if(typeof old==="number"){if(e<=lo[old])exception(a,b,c,old,e)}
     else if(old)for(const d of old)if(e<=lo[d])exception(a,b,c,d,e);
    }
   }
  }
  if(a%32===0)notify({a,tested,visits,bad,failures});
 }
 return {B,low,p,cap,prefixes,tested,visits,bad,deg,firstZeroCols,screened,failures,hash:hash.toString(16).padStart(16,"0"),exceptional};
}

function directDeterminant(prime,cap){
 const p=BigInt(prime), mod=x=>(x%p+p)%p;
 const neg=H.map(x=>mod(-x));
 function multiply(a,b){
  const res=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)res[i+j]+=a[i]*b[j];
  for(let i=10;i>=6;i--)for(let j=0;j<6;j++)res[i-6+j]+=res[i]*neg[j];
  return res.slice(0,6).map(mod);
 }
 const one=[1n,0n,0n,0n,0n,0n], X=[0n,1n,0n,0n,0n,0n];
 function power(n){let a=one,b=X;while(n){if(n&1)a=multiply(a,b);b=multiply(b,b);n>>=1}return a}
 const vectors=Array.from({length:cap+1},(_,i)=>power(i));
 return exponents=>{
  const e=exponents[5], M=Array.from({length:6},(_,i)=>exponents.map(k=>vectors[modeUpper?k:e-k][i]));
  let prev=1n, sign=1n;
  for(let i=0;i<5;i++){
   let j=i;while(j<6&&!M[j][i])j++;
   if(j===6)return 0n;
   if(j!==i){[M[j],M[i]]=[M[i],M[j]];sign=-sign}
   const pivot=M[i][i];
   for(let j=i+1;j<6;j++){
    for(let k=i+1;k<6;k++){
     const num=M[j][k]*pivot-M[j][i]*M[i][k];
     assert(num%prev===0n,"Bareiss exact division");M[j][k]=num/prev;
    }
    M[j][i]=0n;
   }
   prev=pivot;
  }
  return mod(sign*M[5][5]);
 };
}
function runAudit(){
 for(const p of [2,7,101]){
  const B=modeUpper?12:8;
  const r=verify(B,19,p), det=directDeterminant(p,r.cap), zeros=new Set();let count=0;
  for(let a=1;a<=B-3;a++)for(let b=a+1;b<=B-2;b++)for(let c=b+1;c<=B-1;c++)for(let d=c+1;d<=B;d++){
   for(let e=20;e<=limitFor(a,b,c,d);e++){
    const seq=[0,a,b,c,d,e];count++;
    if(det(seq)===0n)zeros.add(seq.join(","));
   }
  }
  assert(count===r.tested&&zeros.size===r.bad&&r.exceptional.every(([seq])=>zeros.has(seq.join(","))),"independent exhaustive small comparison");
  text({p,count,zeros:zeros.size,degeneratePrefixes:r.deg,zeroFifthColumns:r.firstZeroCols});
 }
 if(modeUpper)return;
 const e=426, src=[0,e-128,e-46,e-17,e-1,e], residues=src.map(k=>k%504);
 let progressions=0;
 for(const a of residues)for(let d=0;d<504;d++){
  const s=new Set(residues);let i=0;for(;i<5;i++)if(!s.delete((a+i*d)%504))break;
  if(i===5)progressions++;
 }
 const exampleDet=directDeterminant(p2,e)([0,1,17,46,128,e]);
 assert(progressions===0&&exampleDet!==0n,"example outside progression packet");
 text({example:src,exampleDet:String(exampleDet),progressions});
}
function auditLargeExceptions(result){
 const first=directDeterminant(p1,result.cap), second=directDeterminant(p2,result.cap);
 assert(result.exceptional.every(([seq])=>first(seq)===0n&&second(seq)!==0n),"independent large exception test");
}

certificate();
runAudit();
if(!process.argv.includes("--audit-only")){
 const param=process.argv.find(x=>x.startsWith("--span="));
 const B=param?Number(param.slice(7)):(modeUpper?128:160);
 assert(Number.isSafeInteger(B)&&B>=4&&B<=320,"span input");
 if(maxFor(B)>320){
  const result=verify(B,320);
  auditLargeExceptions(result);
  assert(!result.failures.length,"every candidate passes the second prime");
  if(modeUpper&&B===128)
   assert(result.tested===9091869276&&result.bad===127&&result.hash==="5252d83f0e9666d2","upper counts");
  if(!modeUpper&&B===160)
   assert(result.tested===10216042987&&result.bad===151&&result.hash==="7749e23049959a6b","lower counts");

  text(result);
 }else text({B,scope:"all below analytic cutoff are in the previously certified full span",cap:maxFor(B)});
}

