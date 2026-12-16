#!/usr/bin/env node
'use strict';
// Exact two-sided outlier replay. Run with Node.js, optionally choosing a span in 5..160.
// Class polynomials are pinned to ProveIt revision 10802a6b360d5cdce48698261bc305e57a934b1f.
// Prior 3-adic valuation formulas for -675 and -1323 are used as paper inputs.

const H=["-518934241375857119324489861138068922472670611351011328000","365545010929303872566806343360090400895165551083520000","-40403338809853991973278867579964893049937251532800","3283548433378494044784212121590732589681868800","36741609284830353098825275576161864253440","280244748103684391377172529765089280","1"].map(BigInt);
const H1323=["-72439556854674001987775810026867243692368764040380416000000000000000000","160646066542491131624777841902946733373266611306233856000000000000000","24790720034570729021150166040824934325726349537312768000000000000","4449399299679990355983977223021057142086975948324864000000000","-13649922805621928254271947049916308437038520074240000000","42320664238412524773562978234934635103614353408000","1"].map(BigInt);
let HY;
const dataByOrder={
 675:{H,maxBits:119,restBits:18,dominantBits:117,small:1700,near:4400,lowerP:3,lowerB:4},
 1323:{H:H1323,maxBits:165,restBits:20,dominantBits:164,small:450,near:3400,lowerP:3,lowerB:8}
};
const P3=Array.from({length:41},(_,i)=>3n**BigInt(i)), p3n=P3.map(Number);
function need(value,why){if(!value)throw Error(why);}
function t3(x){if(!x)throw Error('valuation at zero');let v=0;while(x%3===0){x/=3;v++;}return v;}
const Abs=x=>x<0n?-x:x;
function archCheck(data){
 const {H,maxBits,restBits,dominantBits,small,near,lowerP,lowerB}=data;
 const R=2n**BigInt(restBits),U=2n**BigInt(maxBits),L=BigInt(near);
 need(Abs(H[5])*R**5n>R**6n+H.slice(0,5).reduce((s,x,j)=>s+Abs(x)*R**BigInt(j),0n),'outer five-root disk');
 need(U**6n>H.slice(0,6).reduce((s,x,j)=>s+Abs(x)*U**BigInt(j),0n),'all roots below outer radius');
 need(Abs(H[5])-5n*R>2n**BigInt(dominantBits),'dominant root lower bound');
 need(Abs(H[1])*L>H.reduce((s,x,j)=>j===1?s:s+Abs(x)*L**BigInt(j),0n),'smallest-root disk');
 need(H[0]<0n&&H.reduce((s,x,j)=>s+x*BigInt(small)**BigInt(j),0n)>0n,'small positive root');
 need(L**BigInt(lowerP)>BigInt(small)**BigInt(lowerP)*2n**BigInt(lowerB),'lower dominance rate');
}
function boundsFor(data,S,d){
 const A0=7+data.restBits*S,A=A0+(data.maxBits-data.restBits)*d;
 return [
  1-Math.ceil((A0+5*A+3)*data.lowerP/data.lowerB),
  Math.ceil((6*A+3)/(data.dominantBits-data.restBits))-1
 ];
}
function localPowers(cap,exponent){
 const modulus=P3[exponent],norm=x=>(x%modulus+modulus)%modulus;
 const h=HY.slice(0,6).map(norm),v=[1n,0n,0n,0n,0n,0n],out=new BigUint64Array(5*(cap+1));
 for(let e=0;e<=cap;e++){
  for(let j=1;j<6;j++)out[5*e+j-1]=v[j];
  if(e===cap)break;
  const lead=v[5];
  for(let j=5;j>=0;j--)v[j]=norm((v[j-1]??0n)-h[j]*lead);
 }
 return out;
}
function symmetricPowerTable(p,lo,hi){
 const r=x=>(x%p+p)%p,h=HY.slice(0,6).map(x=>r(Number(x%BigInt(p))));
 let inverse0;
 {let x=p,y=h[0],s=0,t=1;while(y){const q=Math.floor(x/y);[x,y]=[y,x-q*y];[s,t]=[t,s-q*t];}need(x===1,'prime denominator');inverse0=r(s);}
 const pow=new Uint32Array(5*(hi-lo+1));
 let w=[1,0,0,0,0,0];
 for(let e=0;e<=hi;e++){
  for(let j=1;j<6;j++)pow[5*(e-lo)+j-1]=w[j];
  const lead=w[5];
  for(let j=5;j>=0;j--)w[j]=r((w[j-1]??0)-h[j]*lead);
 }
 w=[1,0,0,0,0,0];
 for(let e=-1;e>=lo;e--){
  const last=r(-w[0]*inverse0);
  for(let j=0;j<5;j++)w[j]=r(w[j+1]+h[j+1]*last);
  w[5]=last;
  for(let j=1;j<6;j++)pow[5*(e-lo)+j-1]=w[j];
 }
 function independent(e){
  const a=e.map(x=>Array.from(pow.subarray(5*(x-lo),5*(x-lo)+5)));
  for(let i=0;i<5;i++){
   let pivot=i;while(pivot<5&&!a[pivot][i])pivot++;
   if(pivot===5)return false;
   [a[i],a[pivot]]=[a[pivot],a[i]];
   for(let j=i+1;j<5;j++)if(a[j][i]){
    const c=a[j][i],z=a[i][i];
    for(let k=i+1;k<5;k++)a[j][k]=r(z*a[j][k]-c*a[i][k]);
   }
  }
  return true;
 }
 return {independent};
}
const lists=Array.from({length:6},()=>[]);
for(let mask=0;mask<32;mask++){
 let rank=0;for(let j=0;j<5;j++)rank+=(mask>>j)&1;
 lists[rank].push(mask);
}
function wedgeFactory(modulus,powers){
 const edges=lists.map((level,rank)=>level.map(mask=>{
  const all=[];for(let j=4,sign=1;j>=0;j--)if(mask&(1<<j)){
    all.push([lists[rank-1].indexOf(mask^(1<<j)),j,sign]);sign=-sign;
  }
  return all;
 }));
 function extend(source,e,rank){
  const o=5*e;
  return edges[rank].map(row=>{
   let sum=0n;
   for(const [i,j,sign] of row) {
    const x=source[i]*powers[o+j];sum+=sign===1?x:-x;
   }
   return sum%modulus;
  });
 }
 return {extend,ending:edges[5][0]};
}
function singleton675(e){
 const hit=[0,0,0];for(const n of e)hit[n%3]++;
 const m=hit.indexOf(4)>=0?4:3,major=hit.indexOf(m);
 if(major<0||!((m===4&&hit.includes(0))||(m===3&&hit.every(Boolean))))return null;
 const r=m===4?hit.indexOf(0):major,s=(2-major+3)%3,rp=(r+s)%3,c=Math.floor((r+s)/3);
 const fixed=[];
 let q0=null,sum=0,V=0;
 for(const n of e){
  if(n%3===major){
   const a=Math.floor(n/3);for(const b of fixed)V+=t3(a-b);
   fixed.push(a);sum+=Math.floor((n+s)/3);
  }else if((n+s)%3===0){q0=Math.floor((n+s)/3);}
 }
 if(rp===1){
  need(q0!==null,'flat phase chart');
  return {r,flat:true,V,ms:[],start:0,firstDigit:0,obstructed:(1-q0+sum)%3!==0};
 }
 const required=rp===0?1+sum:q0-1-sum;
 return {r,V,flat:false,ms:m===3?fixed:[],start:1,firstDigit:((required-c)%3+3)%3,obstructed:false};
}
function singleton1323(e){
 const hits=[[],[],[]];for(const n of e)hits[n%3].push(Math.floor(n/3));
 const sizes=hits.map(x=>x.length),m=sizes.indexOf(0);
 if(m<0)return null;
 const major=sizes.findIndex(x=>x>=3);
 if(major<0||sizes[major]===5)return null;
 const minor=3-m-major,m3=sizes[major]===3;
 const r=m3?major:minor;
 let V=0;
 for(const a of hits)for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)V+=t3(a[i]-a[j]);
 const b=(minor-m+3)%3,S=e.reduce((a,b)=>a+b,0),n=((6*m+b-S)%9+9)%9;
 need(n%3===r,'first digit compatible with phase');
 return {r,V,flat:false,ms:hits[r],start:1,firstDigit:Math.floor(n/3),obstructed:false};
}
function replay(order,B,options={}){
 const dataOrder=dataByOrder[order];
 need(dataOrder,'supported order');
 const singletonData=order===675?singleton675:singleton1323;
 HY=dataOrder.H.map((x,i)=>{const z=3n**BigInt(6-i);need(x%z===0n,'integral normalization');return x/z;});
 need(Number.isInteger(B)&&B>=5&&B<=160,'span in 5..160');
 archCheck(dataOrder);
 const [lo,hi]=boundsFor(dataOrder,4*B-6,B);
 let digits=0;while(p3n[digits]<=Math.ceil((hi-lo)/3))digits++;
 // v3 <= 3 for nonzero differences of the fixed majority quotients.
 const K=20+2*digits;
 need(K<=40,'cofactor format uses unsigned 64-bit words');
 const modulus=P3[K],pow=localPowers(6*p3n[digits]+3,K),W=wedgeFactory(modulus,pow),
       Q1=symmetricPowerTable(1000003,lo,hi);
 let Q2;
 const count={order,span:B,all:0,eligible:0,flatObstructed:0,lifted:0,seriesProbes:0,finiteCount:0,unselected:0,duplicate:0,checkedModP:0,fallback:[],above:0,below:0,interior:0,beyond768:0,largestRawPrecision:0};
 const samples=[],sampleStep=Math.max(137,Math.floor(B*(B-1)*(B-2)*(B-3)/(24*256)));
 function shape(e,wedge,data){
  const {r,V,flat,ms,start,firstDigit}=data;
  const [minN,maxN]=boundsFor(dataOrder,e[1]+e[2]+e[3]+e[4],e[4]);
  const low=Math.ceil((minN-r)/3),high=Math.floor((maxN-r)/3);
  count.finiteCount+=Math.max(0,high-low+1-ms.length);count.lifted++;
  let lim=0;while(p3n[lim]<=high-low)lim++;
  let q=firstDigit;
  const z=W.ending.map(([i,j,sign])=>[j,sign===1?wedge[i]:-wedge[i]]).sort((a,b)=>a[0]-b[0]).map(x=>x[1]);
  function test(n,k){
   let v=V+(flat?6:5);
   while(ms.includes(n))n+=p3n[k];
   for(const b of ms)v+=t3(n-b);
   const idx=5*(3*n+r);
   need(v+k<=K&&idx+4<pow.length,'raw lift precision and table');
   count.seriesProbes++;count.largestRawPrecision=Math.max(count.largestRawPrecision,v+k);
   const D=z[0]*pow[idx]+z[1]*pow[idx+1]+z[2]*pow[idx+2]+z[3]*pow[idx+3]+z[4]*pow[idx+4];
   return D%P3[v+k]===0n;
  }
  for(let k=start+1;k<=lim;k++){
   const step=p3n[k-1];
   if(!test(q,k)){q+=step;if(!test(q,k))q+=step;}
  }
  const q0=q+p3n[lim]*Math.ceil((low-q)/p3n[lim]);
  if(q0>high){count.unselected++;return;}
  const n=3*q0+r;
  if(e.includes(n)){count.duplicate++;return;}
  const input=[...e.slice(1),n];
  if(!Q1.independent(input)){
   count.fallback.push([e,n]);Q2??=symmetricPowerTable(1000033,lo,hi);
   need(Q2.independent(input),'second-prime check failed');
  }
  count.checkedModP++;
  if(Math.max(n,e[4])-Math.min(0,n)>768)count.beyond768++;
  if(n<0)count.below++;else if(n>e[4])count.above++;else count.interior++;
  if(options.sample&&samples.length<64&&count.checkedModP%sampleStep===1)samples.push({e,n,q:q0,data,low,high,lim});
 }
 for(let a=1;a<=B-3;a++){
  const A=W.extend([1n],a,1);
  for(let b=a+1;b<=B-2;b++){
   const Q=W.extend(A,b,2);
   for(let c=b+1;c<=B-1;c++){
    const R=W.extend(Q,c,3);
    for(let d=c+1;d<=B;d++){
     const e=[0,a,b,c,d];count.all++;
     const data=singletonData(e);
     if(!data)continue;count.eligible++;
     if(data.obstructed){count.flatObstructed++;continue;}
     shape(e,W.extend(R,d,4),data);
    }
   }
  }
 }
 return {count,samples,bounds:{lo,hi,K,digits}};
}

function binom(n,k) {
 let z=1;
 for(let i=1;i<=k;i++)z=z*(n+1-i)/i;
 return z;
}
function independentCounts(order,B){
 const capacity=Array(9).fill(0),c=Array(9).fill(0);
 for(let n=1;n<=B;n++)capacity[n%9]++;
 let count=0,eligible=0,flatObstructed=0;
 function rec(j,left,weight){
  if(j===8){
   c[j]=left;
   weight*=binom(capacity[j],left);
   const f=c.slice();f[0]++;
   const phases=[0,1,2].map(r=>f[r]+f[r+3]+f[r+6]);
   const profile=phases.slice().sort((a,b)=>a-b).join('');
   count+=weight;
   if((order===675&&profile!=='014'&&profile!=='113')||
      (order===1323&&profile!=='014'&&profile!=='023'))return;
   eligible+=weight;
   if(order===675&&profile==='014'){
    const majority=phases.indexOf(4),unoccupied=phases.indexOf(0),d=(2-majority+3)%3;
    if((unoccupied+d)%3===1){
     let singleton=0,total=0;
     for(let r=0;r<9;r++)if(f[r]){
      if(r%3===majority)total+=f[r]*(r+d);
      else singleton=r+d;
     }
     if((singleton-total-4)%9!==0)flatObstructed+=weight;
    }
   }
   return;
  }
  for(let k=0;k<=left;k++){c[j]=k;rec(j+1,left-k,weight*binom(capacity[j],k));}
 }
 rec(0,4,1);
 return {count,eligible,flatObstructed};
}
function referenceArithmetic(poly,M){
 const r=x=>(x%M+M)%M,f=poly.slice(0,6).map(r);
 const one=[1n,0n,0n,0n,0n,0n],z=[0n,1n,0n,0n,0n,0n];
 function mul(A,B){
  const Z=Array(11).fill(0n);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)Z[i+j]=r(Z[i+j]+A[i]*B[j]);
  for(let k=10;k>=6;k--)for(let i=0;i<6;i++)Z[k-6+i]=r(Z[k-6+i]-Z[k]*f[i]);
  return Z.slice(0,6);
 }
 let x=M,y=f[0],s=0n,t=1n;
 while(y){const q=x/y;[x,y]=[y,x-q*y];[s,t]=[t,s-q*t];}
 need(x===1n,'independent power inverse');
 const inverse=[...f.slice(1),1n].map(a=>r(-s*a));
 function power(n){
  let a=one,b=n<0?inverse:z;
  n=Math.abs(n);
  while(n){if(n&1)a=mul(a,b);n>>=1;if(n)b=mul(b,b);}
  return a;
 }
 function det(exponents){
  const columns=exponents.map(power);
  let values=Array(64).fill(0n);
  values[0]=1n;
  for(let k=0;k<6;k++){
   const next=Array(64).fill(0n);
   for(let mask=0;mask<64;mask++)if(values[mask]){
    let sign=1n;
    for(let j=5;j>=0;j--)if(mask&(1<<j))sign=-sign;
    else{const m=mask|(1<<j);next[m]=r(next[m]+sign*values[mask]*columns[k][j]);}
   }
   values=next;
  }
  return values[63];
 }
 return {det};
}
function verify(result){
 const {count,samples}=result,{order,span}=count;
 const summary=independentCounts(order,span);
 need(summary.count===count.all&&summary.eligible===count.eligible&&summary.flatObstructed===count.flatObstructed,'independent shape counts');
 const poly=dataByOrder[order].H.map((x,i)=>x/P3[6-i]);
 const A=referenceArithmetic(poly,P3[40]),B=referenceArithmetic(poly,1000003n),C=referenceArithmetic(poly,1000033n);
 function bias(a,flat){
  let v=flat?6:5;
  for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)if((a[i]-a[j])%3===0)v+=t3((a[i]-a[j])/3);
  return v;
 }
 let check=0;
 for(const {e,n,data,lim} of samples){
  const a=[...e,n],v=bias(a,data.flat),det=A.det(a);
  need((det%P3[v+lim])===0n,'sampled completion has required precision');
  for(const z of [n-3,n+3])if(!e.includes(z)){
   const b=[...e,z],d=bias(b,data.flat);
   need(A.det(b)%P3[d+1]!==0n&&A.det(b)%P3[d]===0n,'independent neighboring root valuation');
   check++;
  }
  need(B.det(a)!==0n||C.det(a)!==0n,'independent modular completion');
  check+=2;
 }
 for(const [e,n] of count.fallback){
  need(B.det([...e,n])===0n&&C.det([...e,n])!==0n,'independent audit of every fallback');
  check+=2;
 }
 return {shapeCounts:summary,auditedSamples:samples.length,independentDeterminants:check};
}

const span=Number(process.argv[2]??160);
for(const order of [675,1323]){
 const result=replay(order,span,{sample:true}),audit=verify(result);
 if(span===160){
  const expected=order===675?[218059252535,4405573,7]:[161044650983,6711409,5];
  const c=result.count;
  need(c.finiteCount===expected[0]&&c.checkedModP===expected[1]&&c.fallback.length===expected[2],
     'full-span expected counts');
 }
 console.log(JSON.stringify({count:result.count,bounds:result.bounds,audit}));
}

