// Standalone Node.js certificate for the discriminant −87 upper-pair gap.
// Read the accompanying written argument for the Matveev cutoff.
// Use --audit-only to replay the explicit algebra, local polynomial and candidate tests.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875"].map(BigInt);
const bits=220, target=110, Hmax=Math.ceil(bits/3), precision=bits+Hmax+2;
const mask=(1n<<BigInt(bits))-1n, full=(1n<<BigInt(precision))-1n;
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
function assert(x,message){if(!x)throw Error(message)}
function val(x,cap=precision){
 if(!x)return cap;
 let i=0;while((x&1n)===0n){x>>=1n;i++}return i;
}
function invertOdd(x,k){
 const m=(1n<<BigInt(k))-1n;
 assert(x&1n,"odd inverse");
 let y=1n;for(let j=1;j<k;j*=2)y=(y*(2n-x*y))&m;
 return y;
}
function ring(M){
 const neg=H.map(h=>(-h%M+M)%M), md=x=>(x%M+M)%M, one=[1n,0n,0n,0n,0n,0n];
 function step(v){const z=v[5];return [md(z*neg[0]),...v.slice(0,5).map((a,i)=>md(a+z*neg[i+1]))]}
 function multiply(a,b){
  let w=Array(6).fill(0n);for(let k=5;k>=0;k--)w=step(w).map((v,i)=>md(v+a[k]*b[i]));
  return w;
 }
 function power(n){let a=one,b=step(one);while(n){if(n&1n)a=multiply(a,b);b=multiply(b,b);n>>=1n}return a}
 return {one,step,power,md};
}
function det(cols){
 const M=Array.from({length:cols.length},(_,j)=>cols.map(x=>x[j]));
 let sign=1n, prev=1n;
 for(let i=0;i<M.length-1;i++){
  let j=i;while(j<M.length&&!M[j][i])j++;if(j===M.length)return 0n;
  if(j!==i){[M[i],M[j]]=[M[j],M[i]];sign=-sign}
  const p=M[i][i];
  for(let l=i+1;l<M.length;l++){
   for(let k=i+1;k<M.length;k++){
    const v=p*M[l][k]-M[l][i]*M[i][k];assert(v%prev===0n,"exact Bareiss division");M[l][k]=v/prev;
   }
   M[l][i]=0n;
  }
  prev=p;
 }
 return sign*M[M.length-1][M.length-1];
}
function coeffsOfQuartet(four){
 return pairs.map(([i,j])=>{
  const order=[0,1,2,3,4,5].filter(k=>k!==i&&k!==j);
  const v=det(four.map(col=>order.map(k=>col[k])));
  return ( ( (i+j+1)%2 ? -v : v))&full;
 });
}
const falling=[[1n]], binomial=[[1n]], finv=[1n], fval=[0];
let unit=1n;
for(let h=1;h<=Hmax;h++){
 const fac=BigInt(h), k=val(fac);
 fval[h]=fval[h-1]+k;unit=(unit*(fac>>BigInt(k)))&mask;finv[h]=invertOdd(unit,bits);
 const old=falling[h-1];
 falling[h]=Array.from({length:h+1},(_,j)=>((old[j-1]??0n)-BigInt(h-1)*(old[j]??0n))&mask);
 const row=binomial[h-1];binomial[h]=Array.from({length:h+1},(_,j)=>(row[j-1]??0n)+(row[j]??0n));
}
function polynomial(values){
 const result=Array(Hmax+1).fill(0n);
 for(let h=0;h<=Hmax;h++){
  const c=values[0]>>BigInt(fval[h]);assert((c<<BigInt(fval[h]))===values[0],"divisible Newton coefficient");
  if(4*h<precision)assert(val(values[0])>=4*h,"Newton divisibility from the 63-period wedge");
  const u=(c*finv[h])&mask;
  for(let k=0;k<=h;k++)result[k]=(result[k]+u*falling[h][k])&mask;
  for(let i=0;i<Hmax-h;i++)values[i]=(values[i+1]-values[i])&full;
 }
 return result;
}
function divide(P,root){
 const q=Array(P.length-1).fill(0n);
 q[q.length-1]=P[P.length-1];
 for(let i=q.length-2;i>=0;i--)q[i]=(P[i+1]+root*q[i+1])&mask;
 assert(((P[0]+root*q[0])&mask)===0n,"known collision factor");
 return q;
}
function evaluate(P,x,m){let a=0n;for(let j=P.length-1;j>=0;j--)a=(a*x+P[j])&m;return a}
function derivative(P,x,m){let a=0n;for(let j=P.length-1;j>=1;j--)a=(a*x+BigInt(j)*P[j])&m;return a}
function isolate(P,need){
 const roots=[];let nodes=0;let maxDepth=0;
 function solve(P,prec,u,depth){
  assert(++nodes<4096,"root subdivision limit");
  maxDepth=Math.max(depth,maxDepth);
  if(depth===need){roots.push(u);return}
  const co=P.reduce((a,x)=>Math.min(a,val(x,prec)),prec);
  assert(co<prec,"insufficient polynomial precision");
  prec-=co;
  if(co)P=P.map(x=>x>>BigInt(co));
  const m=(1n<<BigInt(prec))-1n;
  for(let r=0n;r<=1n;r++){
   if(evaluate(P,r,1n))continue;
   const n=need-depth;
   if(derivative(P,r,1n)){
    assert(prec>=n,"insufficient Hensel precision");
    let x=r,k=1;
    while(k<n){
     k=Math.min(2*k,n);const mod=(1n<<BigInt(k))-1n;
     x=(x-evaluate(P,x,mod)*invertOdd(derivative(P,x,mod),k))&mod;
    }
    roots.push(u+(x<<BigInt(depth)));
   }else{
    assert(n===1||prec>1,"insufficient multiple-root precision");
    const poly=P.map((_,i)=>{
     let w=P[i];
     if(r)for(let j=i+1;j<P.length;j++)w+=binomial[j][i]*P[j];
     return (w<<BigInt(i))&m;
    });
    solve(poly,prec,u+(r<<BigInt(depth)),depth+1);
   }
  }
 }
 solve(P,bits,0n,0);
 return {roots,nodes,maxDepth};
}
function auditGap(B){
 const R=ring(1n<<BigInt(precision)), maximum=63*(Hmax+1)+B;
 const pow=[R.one];for(let e=1;e<=maximum;e++)pow.push(R.step(pow[e-1]));
 assert(pow[63].every((x,i)=>((x-R.one[i])&15n)===0n),"x^63 is one mod 16");
 const fields=[1000003n,67108859n,65537n].map(ring);
 let shapes=0,branches=0,fast=0,polys=0,localLeaves=0,admissible=0,maxNodes=0,maxDepth=0;
 const failures=[], examples=[];
 let hash=0xcbf29ce484222325n;
 for(let d=1;d<=B;d++){
  const ext=pow.slice(0,pow.length-d).map((v,n)=>pairs.map(([i,j])=>(v[i]*pow[n+d][j]-v[j]*pow[n+d][i])&full));
  for(let a=1;a<B-1;a++)for(let b=a+1;b<B;b++)for(let c=b+1;c<=B;c++){
   shapes++;
   const low=[0,a,b,c], coeff=coeffsOfQuartet(low.map(e=>pow[e]));
   const bound=(1n<<90n)*BigInt(1+a+b+c+d)**2n;
   assert(bound<(1n<<BigInt(target)),"root modulus exceeds cutoff");
   function f(j){return ext[j].reduce((u,x,i)=>u+x*coeff[i],0n)&full}
   for(let r=0;r<63;r++){
    branches++;
    const rootList=low.concat(low.map(x=>x-d)).filter(x=>((x%63+63)%63)===r).map(x=>BigInt((x-r)/63));
    const f0=f(r);
    if(!rootList.length&&val(f0)<4){fast++;continue}
    polys++;
    const P=polynomial(Array.from({length:Hmax+1},(_,j)=>f(r+63*j)));
    const Q=rootList.reduce((z,k)=>divide(z,k),P);
    const {roots,nodes,maxDepth:depth}=isolate(Q,target);
    maxDepth=Math.max(maxDepth,depth);maxNodes=Math.max(maxNodes,nodes);
    localLeaves+=roots.length;
    for(const q of roots){
     const G=63n*q+BigInt(r);
     if(G<=BigInt(c)||G>=bound)continue;
     admissible++;
     const E=[0n,BigInt(a),BigInt(b),BigInt(c),G,G+BigInt(d)];
     const rests=fields.map(F=>F.md(det(E.map(j=>F.power(j)))));
     if(!rests.some(x=>x))failures.push(E.map(String));
     else examples.push([E.map(String),rests.map(String)]);
     for(const x of E)hash=BigInt.asUintN(64,(hash^x)*0x100000001b3n);
    }
   }
  }
  notify({d,shapes,branches,fast,polys,admissible,failures});
 }
 return {B,shapes,branches,fast,polys,localLeaves,admissible,maxNodes,maxDepth,failures,examples,hash:hash.toString(16).padStart(16,"0")};
}

function checkAnalyticConstants(){
 function circle(r,i){
  const values=[...H,1n].map((h,j)=>h*r**BigInt(j));
  assert(2n*values[i]>values.reduce((a,b)=>a+b,0n),"strict Rouche test");
 }
 for(const [r,i] of [[1686n,2],[18456n,3],[2280000n,3],[2323700n,5],[5321761811875n,6]])circle(r,i);
 const lower=H[5]-5n*2323700n;
 assert(lower>2n**42n&&1686n<2n**11n,"one conjugate of the root ratio exceeds 2^31");
 assert(5321761811875n<3375n*(2n**31n),"scaled height cap");
 assert(64n*18456n<2280000n&&64n*2323700n<lower,"nondominant product gap");
 assert(144n*4n*800n*800n*4n<2n**32n,"explicit logarithm coefficient");
}
const allTerms=[];
function permutation(prefix=[],remaining=[0,1,2,3,4,5],sgn=1n){
 if(remaining.length===0){allTerms.push([prefix,sgn]);return}
 remaining.forEach((x,i)=>permutation([...prefix,x],remaining.filter((_,j)=>j!==i),i%2?-sgn:sgn));
}
permutation();
function independentDet(modulus,E){
 const m=BigInt(modulus), red=x=>(x%m+m)%m;
 const neg=H.map(h=>red(-h));
 function times(a,b){
  const c=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)c[i+j]+=a[i]*b[j];
  for(let i=10;i>=6;i--)for(let j=0;j<6;j++)c[i-6+j]+=c[i]*neg[j];
  return c.slice(0,6).map(red);
 }
 function power(n){
  let a=[1n,0n,0n,0n,0n,0n], b=[0n,1n,0n,0n,0n,0n];
  while(n){if(n&1n)a=times(a,b);b=times(b,b);n>>=1n}
  return a;
 }
 const v=E.map(k=>power(BigInt(k)));
 return red(allTerms.reduce((sum,[s,g])=>sum+g*s.reduce((p,i,j)=>p*v[j][i],1n),0n));
}
function auditAlgorithms(){
 let comparisons=0,collisions=0;
 const R=ring(1n<<BigInt(precision));
 for(const [a,b,c,d,r] of [[1,2,3,1,1],[1,3,6,2,61],[2,4,10,12,12],[4,8,15,9,54],[5,11,16,16,48],[2,6,13,9,51]]){
  const raw=(q,m)=>independentDet(m,[0n,BigInt(a),BigInt(b),BigInt(c),BigInt(r)+63n*q,BigInt(r+d)+63n*q]);
  const sample=Array.from({length:Hmax+1},(_,j)=>det([0n,BigInt(a),BigInt(b),BigInt(c),BigInt(r+63*j),BigInt(r+63*j+d)].map(R.power))&full);
  const P=polynomial(sample);
  for(const q of [0n,1n,7n,1234n,(1n<<109n)+123n]){
   assert(evaluate(P,q,mask)===raw(q,mask+1n),"Newton polynomial against convolution and Leibniz determinant");
   comparisons++;
  }
  const low=[0,a,b,c], roots=low.concat(low.map(x=>x-d)).filter(x=>((x%63+63)%63)===r).map(x=>BigInt((x-r)/63));
  const Q=roots.reduce((p,t)=>divide(p,t),P);
  for(const q of [2n,17n,719n])assert(evaluate(P,q,mask)===(evaluate(Q,q,mask)*roots.reduce((v,x)=>v*(q-x),1n)&mask),"factored zeros");
  collisions+=roots.length;
 }
 const mul=[1n];
 function addRoot(P,r){
  const Q=Array(P.length+1).fill(0n);
  for(let i=0;i<P.length;i++){
   Q[i]=(Q[i]-r*P[i])&mask;
   Q[i+1]=(Q[i+1]+P[i])&mask;
  }
  return Q;
 }
 const known=[1n,5n,9n,137n,286n], factored=known.reduce(addRoot,mul);
 const result=isolate(factored,30);
 assert(result.roots.length===known.length&&known.every(r=>result.roots.includes(r)),"known multibranch root set");
 assert(isolate([1n,0n,1n],30).roots.length===0,"no 2-adic root of X squared plus one");
 const ex=[0n,5n,11n,16n,426n,442n], residues=ex.map(Number);
 let progressions=0;
 for(const a of residues)for(let d=0;d<504;d++){
  const left=new Set(residues);let j=0;for(;j<5;j++)if(!left.delete((a+j*d)%504))break;
  if(j===5)progressions++;
 }
 const direct=independentDet(1000003n,ex);
 assert(!progressions&&direct!==0n,"example outside known progressions");
 text({comparisons,collisions,plantedRoots:known.length,example:ex.map(String),exampleDet:String(direct),progressions});
}
function countBand(B){
 let total=0n;
 for(let a=1;a<B-1;a++)for(let b=a+1;b<B;b++)for(let c=b+1;c<=B;c++)for(let d=1;d<=B;d++)
  total+=((1n<<90n)*BigInt(1+a+b+c+d)**2n)-BigInt(c+1);
 return total;
}
function auditCandidates(result){
 assert(result.admissible===result.examples.length,"all finite candidate exponents were retained");
 for(const [es,row] of result.examples)
  assert([1000003n,67108859n,65537n].map(p=>String(independentDet(p,es))).join(",")===row.join(","),"independent candidate determinant");
}

checkAnalyticConstants();
auditAlgorithms();
if(!process.argv.includes("--audit-only")){
 const flag=process.argv.find(a=>a.startsWith("--width="));
 const B=flag?Number(flag.slice(8)):16;
 assert(Number.isInteger(B)&&B>=3&&B<=64,"supported widths");
 const r=auditGap(B);
 assert(!r.failures.length,"all residual integer candidates passed an exact determinant");
 auditCandidates(r);
 if(B===16)assert(r.shapes===8960&&r.branches===564480&&r.fast===454941
  &&r.polys===109539&&r.localLeaves===31512&&r.admissible===3
  &&r.hash==="08a7632cd7b8c587"&&countBand(B)===14436163491724104952919643190599360n,
  "full replay statistics");
 text({...r,finiteRange:String(countBand(B))});
}

