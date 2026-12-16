// Node.js, no dependencies. Default runs the full certificate then an independent audit.
// Pass --audit-only to compare the projection algorithm with direct BigInt Bareiss tests.
// Modular products in Number arithmetic use primes < 2^26, so all sizes are exact.
// The rational class polynomial is encoded with BigInt coefficients.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875"].map(BigInt);
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true}
function ring(p,N){
 if(!prime(p)||p>=2**26)throw Error("unsafe modulus");
 const mod=x=>{x%=p;return x<0?x+p:x};
 function inverse(n){let a=n,b=p,s=1,t=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}if(a!==1)throw Error("inverse of zero");return mod(s)}
 const neg=H.map(h=>mod(-Number(h%BigInt(p))));
 const vectors=[[1,0,0,0,0,0]];
 for(let e=1;e<=N;e++){const old=vectors[e-1],x=old[5];vectors.push([mod(x*neg[0]),...old.slice(0,5).map((v,i)=>mod(v+x*neg[i+1]))]);}
 function project(vs,start,cap){
  const i=vs[start].findIndex(x=>x!==0);
  if(i===-1)return null;
  const base=vs[start], u=inverse(base[i]), t=base.map(x=>mod(x*u));
  const out=Array(cap+1);
  for(let j=start+1;j<=cap;j++){const v=vs[j],a=v[i],w=[];
   for(let k=0;k<v.length;k++)if(k!==i)w.push(mod(v[k]-a*t[k]));
   out[j]=w;
  }
  return out;
 }
 return {p,mod,inverse,vectors,project};
}
function determinant(p,H,N){
 const C=ring(p,N);
 return es=>{
  const M=es.map(e=>C.vectors[e].slice());let d=1;
  for(let i=0;i<6;i++){
   let j=i;while(j<6&&!M[j][i])j++;if(j===6)return 0;
   if(j!==i){[M[i],M[j]]=[M[j],M[i]];d=C.mod(-d)}
   d=C.mod(d*M[i][i]);const inv=C.inverse(M[i][i]);
   for(let k=i+1;k<6;k++)if(M[k][i]){const q=C.mod(M[k][i]*inv);for(let l=i+1;l<6;l++)M[k][l]=C.mod(M[k][l]-q*M[i][l]);M[k][i]=0}
  }
  return d;
 };
}
function verify(N,p){
 const C=ring(p,N), origin=C.vectors.map(v=>v.slice(1));
 const numerator=new Float64Array(N+1),denominator=new Float64Array(N+1),prefix=new Float64Array(N+1),invDen=new Float64Array(N+1);
 const checks=determinant(p,H,N), backup=determinant(1000003,H,N), third=determinant(65537,H,N);
 const failure=[];let visits=0, quad=0, deg=0, covered=0, fixed=0, fixed3=0, hash=0xcbf29ce484222325n;
 let n=0,seen=new Map();
 function bad(a,b,c,d,e){
  const es=[0,a,b,c,d,e];
  if(checks(es)!==0)throw Error("false candidate "+es);
  for(const x of es)hash=BigInt.asUintN(64,(hash^BigInt(x))*0x100000001b3n);
  n++;if(backup(es)!==0){fixed++;return}
  if(third(es)!==0){fixed3++;return}
  failure.push(es);
 }
 for(let a=1;a<=N-4;a++){
  const V=C.project(origin,a,N);
  for(let b=a+1;b<=N-3;b++){
   const W=V?C.project(V,b,N):null;
   for(let c=b+1;c<=N-2;c++){
    quad++;
    const k=W?W[c].findIndex(x=>x!==0):-1;
    if(k===-1){
     deg++;
     for(let d=c+1;d<N;d++)for(let e=d+1;e<=N;e++)bad(a,b,c,d,e);
     continue;
    }
    const i=k===0?1:0,j=k===2?1:2;
    const [u,v,w]=[W[c][k],W[c][i],W[c][j]];
    prefix[c]=1;
    const zero=[];
    for(let d=c+1;d<=N;d++){
     visits++;
     const t=W[d], x=C.mod(t[i]*u-t[k]*v), y=C.mod(t[j]*u-t[k]*w);
     numerator[d]=x;denominator[d]=y;
     if(!x&&!y)zero.push(d);
     prefix[d]=y?C.mod(prefix[d-1]*y):prefix[d-1];
    }
    let back=C.inverse(prefix[N]);
    for(let d=N;d>c;d--){
     const y=denominator[d];if(!y)continue;
     invDen[d]=C.mod(back*prefix[d-1]);back=C.mod(back*y);
    }
    seen.clear();
    for(let d=c+1;d<=N;d++){
     const x=numerator[d],y=denominator[d];if(!x&&!y)continue;
     const s=y?C.mod(x*invDen[d]):p;
     const prior=seen.get(s);
     if(prior===undefined)seen.set(s,d);
     else {
      let chain=prior;
      if(typeof prior==="number"){chain=[prior];seen.set(s,chain);}
      for(const e of chain)bad(a,b,c,e,d);
      chain.push(d);
     }
    }
    for(const d of zero)for(let e=c+1;e<=N;e++)if(e!==d&&(e>d||numerator[e]||denominator[e]))bad(a,b,c,Math.min(d,e),Math.max(d,e));
    covered+=(N-c)*(N-c-1)/2;
   }
  }
  if(a%64===0)notify({a,quad,visits,n,failure});
 }
 return {p,N,quad,visits,deg,covered,n,fixed,fixed3,failure,hash:hash.toString(16).padStart(16,"0")};
}

function roots(){
 const example=[0,1,17,46,96,426], S=new Set(example);
 for(const a of example)for(let d=1;d<504;d++){
  const prog=Array.from({length:5},(_,i)=>(a+i*d)%504);
  if(new Set(prog).size===5&&prog.every(x=>S.has(x)))throw Error("example has a progression");
 }
 const R=2323700n, A=5321761811875n;
 const radii=[1686n,1686n,18456n,R,R,A], caps=[687n,687n,907n,1354n,1354n,2706n];
 for(let i=0;i<6;i++)if(radii[i]**64n>=(1n<<caps[i]))throw Error("log cap");
 if((H[5]-5n*R)**64n<=R**64n*(1n<<1352n))throw Error("log gap");
 if((5n*120n**6n)**64n>=(1n<<2801n))throw Error("log constant");
 const bound=caps.slice(0,5).map((_,i)=>caps.filter((_,j)=>j!==i).slice(1));
 const coefficients=[0,1,2,3].map(j=>bound.reduce((r,b)=>r+b[j],bound[0][j]));
 if(coefficients.join(",")!=="4782,7230,8124,16236")throw Error("coefficients");
 const at=(r,k)=>H.reduce((z,h,i)=>i===k?z:z+h*r**BigInt(i),0n);
 for(const [r,k] of [[1686n,2],[18456n,3],[R,5]])
  if(!(H[k]*r**BigInt(k)>r**6n+at(r,k)))throw Error("root count at radius "+r);
 if(!(A**6n>at(A,-1)&&H[5]-5n*R>(1n<<21n)*R))throw Error("dominance bound");
}
const limitFor=(a,b,c,d)=>Math.ceil((2801+4782*a+7230*b+8124*c+16236*d)/1352)-1;
function verifyTail(B,p,lower){
 roots();
 const cap=Math.max(lower, limitFor(B-3,B-2,B-1,B));
 const C=ring(p,cap), origin=C.vectors.map(v=>v.slice(1));
 const checks=determinant(p,H,cap), backup=determinant(1000003,H,cap), third=determinant(65537,H,cap);
 let prefixes=0, tested=0, exceptions=0, repaired=0, repaired3=0, degen=0, fp=0xcbf29ce484222325n;
 const failures=[];
 function bad(a,b,c,d,e){
  const es=[0,a,b,c,d,e];
  if(checks(es)!==0)throw Error("false candidate "+es);
  exceptions++;
  for(const x of es)fp=BigInt.asUintN(64,(fp^BigInt(x))*0x100000001b3n);
  if(backup(es)!==0){repaired++;return}
  if(third(es)!==0){repaired3++;return}
  failures.push(es);
 }
 for(let a=1;a<=B-3;a++){
  const V=C.project(origin,a,cap);
  for(let b=a+1;b<=B-2;b++){
   const W=V?C.project(V,b,cap):null;
   for(let c=b+1;c<=B-1;c++){
    const Z=W?C.project(W,c,cap):null;
    for(let d=c+1;d<=B;d++){
     prefixes++;
     const max=limitFor(a,b,c,d);
     const min=Math.max(d+1,lower+1);
     if(max<min)continue;
     tested+=max-min+1;
     const u=Z?Z[d][0]:0,v=Z?Z[d][1]:0;
     if(u===0&&v===0){degen++;for(let e=min;e<=max;e++)bad(a,b,c,d,e);continue;}
     for(let e=min;e<=max;e++){
      const z=Z[e];if((u*z[1]-v*z[0])%p===0)bad(a,b,c,d,e);
     }
    }
   }
  }
  if(a%16===0)notify({a,prefixes,tested,exceptions,failures});
 }
 return {B,lower,cap,prefixes,tested,exceptions,repaired,repaired3,degen,failures,fingerprint:fp.toString(16)};
}

function audit(pn,N,B,includeSpan){
 const p=BigInt(pn), mod=x=>(x%p+p)%p;
 const neg=H.map(x=>mod(-x));
 function product(a,b){
  const v=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)v[i+j]+=a[i]*b[j];
  for(let i=10;i>=6;i--)for(let j=0;j<6;j++)v[i-6+j]+=v[i]*neg[j];
  return v.slice(0,6).map(mod);
 }
 const x=[0n,1n,0n,0n,0n,0n], one=[1n,0n,0n,0n,0n,0n];
 function power(n){let a=one,b=x;while(n){if(n&1)a=product(a,b);b=product(b,b);n>>=1}return a}
 const cols=Array.from({length:N+1},(_,i)=>power(i));
 function bareiss(es){
  const A=Array.from({length:6},(_,i)=>es.map(j=>cols[j][i]));
  let previous=1n;
  for(let i=0;i<5;i++){
   let pivot=i;while(pivot<6&&!A[pivot][i])pivot++;
   if(pivot===6)return 0n;
   if(i!==pivot)[A[i],A[pivot]]=[A[pivot],A[i]];
   for(let j=i+1;j<6;j++){for(let k=i+1;k<6;k++){
    const entry=A[j][k]*A[i][i]-A[j][i]*A[i][k];
    if(entry%previous)throw Error("nonexact Bareiss division");
    A[j][k]=entry/previous;
   }A[j][i]=0n}
   previous=A[i][i];
  }
  return mod(A[5][5]);
 }
 let n=0,zero=0,tailN=0,tailZero=0;
 if(includeSpan)for(let a=1;a<=N-4;a++)for(let b=a+1;b<=N-3;b++)for(let c=b+1;c<=N-2;c++)for(let d=c+1;d<N;d++)for(let e=d+1;e<=N;e++){
  n++;if(!bareiss([0,a,b,c,d,e]))zero++;
 }
 for(let a=1;a<=B-3;a++)for(let b=a+1;b<=B-2;b++)for(let c=b+1;c<=B-1;c++)for(let d=c+1;d<=B;d++){
  const max=limitFor(a,b,c,d);
  if(max>N)continue;
  for(let e=d+1;e<=max;e++){
   tailN++;if(!bareiss([0,a,b,c,d,e]))tailZero++;
  }
 }
 return {n,zero,tailN,tailZero};
}

function runAudit(){
 const small=verify(28,101), direct=audit(101,28,0,true);
 const shape=verifyTail(7,101,0), directTail=audit(101,shape.cap,7,false);
 if(small.n!==direct.zero||small.covered!==direct.n)throw Error("span audit mismatch");
 if(shape.tested!==directTail.tailN||shape.exceptions!==directTail.tailZero)throw Error("tail audit mismatch");
 text({audit:{span:direct,tail:directTail}});
}
if(process.argv.includes("--audit-only"))runAudit();
else{
 const finite=verify(320,67108859);
 if(finite.deg!==0||finite.covered!==27097728064||finite.n!==431||finite.fixed!==431||finite.failure.length||finite.hash!=="13099b38d11459e7")throw Error("unexpected span result");
 text({finite});
 const tail=verifyTail(96,67108859,320);
 if(tail.degen!==0||tail.cap!==2557||tail.prefixes!==3321960||tail.tested!==4116947823||tail.exceptions!==53||tail.repaired!==53||tail.failures.length||tail.fingerprint!=="84bb931c265582de")throw Error("unexpected tail result");
 text({tail});
 runAudit();
}

