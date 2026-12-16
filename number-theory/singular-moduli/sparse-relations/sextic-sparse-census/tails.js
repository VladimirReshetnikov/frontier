// Exact numerical replay for a 2-adic determinant valuation bound at discriminant -87.
"use strict";

const w=[0,4,7,11,13,17];
function pTail(K, p=2, parameters=w.slice(1).map((v,i)=>[v,i+1])){
 const unit=BigInt(p)**BigInt(K);
 let A=Array(K).fill(0n);A[0]=1n;
 for(const [c,k] of parameters){
  function survival(t){
    if(t<=c)return unit;
    const q=Math.ceil((t-c)/k),n=BigInt(k)*BigInt(p)**BigInt(K-q);
    return n<unit?n:unit;
  }
  const mass=Array.from({length:K},(_,i)=>survival(i)-survival(i+1));
  const next=Array(K).fill(0n);
  for(let i=0;i<K;i++)if(A[i])for(let j=0;i+j<K;j++)if(mass[j])next[i+j]+=A[i]*mass[j];
  A=next;
 }
 const d=unit**BigInt(parameters.length);
 return [d-A.reduce((s,x)=>s+x,0n),d];
}

const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt);
function requireExact(ok,msg){if(!ok)throw Error(msg)}
function verifyLogBasis(){
 let v=[1,0,0,0,0,0];
 const h=H.map(x=>Number(x&31n));
 for(let n=0;n<63;n++){const last=v[5];v=v.map((_,i)=>((v[i-1]??0)-last*h[i])&31)}
 const one=[1,0,0,0,0,0], D=v.map((x,i)=>((x-one[i])&31)/16);
 requireExact(D.every(Number.isInteger),"x to the 63rd equals one mod sixteen");
 const rel=h.reduce((a,b,i)=>a+((b&1)<<i),0);
 const mul=(a,b)=>{
  let c=0;for(let i=0;i<6;i++)if((b>>i)&1)c^=a<<i;
  for(let j=10;j>=6;j--)if((c>>j)&1)c^=rel<<(j-6);
  return c;
 };
 const d=D.reduce((a,b,i)=>a+(b<<i),0), rows=[1];while(rows.length<6)rows.push(mul(rows.at(-1),d));
 const basis=[];
 for(let x of rows){
  while(x){const i=31-Math.clz32(x);if(!basis[i]){basis[i]=x;break}x^=basis[i]}
  requireExact(x,"the six powers of D are a basis mod two");
 }
 return {v,D,rows};
}
function brute(K,params){
 const q=2n**BigInt(K);
 function survival(t,c,k){
  if(t<=c)return q;
  const x=BigInt(k)*2n**BigInt(K-Math.ceil((t-c)/k));
  return x>=q?q:x;
 }
 const values=params.map(([c,k])=>Array.from({length:K},(_,i)=>survival(i,c,k)-survival(i+1,c,k)));
 function sum(k,t,weight){
  if(k===params.length)return weight;
  let z=0n;for(let j=0;j<K-t;j++)z+=sum(k+1,t+j,weight*values[k][j]);return z;
 }
 const den=q**BigInt(params.length);
 return [den-sum(0,0,1n),den];
}
function show(n,d){
 const precision=24n,r=n*10n**precision/d;
 return r.toString().padStart(Number(precision)+1,"0").replace(/(?=\d{24}$)/,".");
}
for(let K=3;K<=14;K++)for(const params of [[[0,1],[2,2]],[[0,3],[1,2],[2,2]],[[4,1],[11,3],[13,4]]])
 requireExact(brute(K,params).join(",")===pTail(K,2,params).join(","),"exact brute convolution");
console.log(JSON.stringify({basis:verifyLogBasis(),smallConvolutions:36}));
const levels=[128,145,162,179,195,200,212,229,256,262,295,300];
for(const K of levels){const [a,b]=pTail(K);console.log(JSON.stringify({precision:K,tailTruncatedDown:show(a,b),numerator:String(a),denominator:String(b)}))}
for(const [e,k] of [[3,145],[4,162],[5,179],[6,195],[7,212],[8,229],[10,262],[12,295]]){
 const [n,d]=pTail(k),[n0,d0]=pTail(k-1),ten=10n**BigInt(e);
 requireExact(ten*n<=d&&ten*n0>d0,"least precision of this explicit upper bound");
}

