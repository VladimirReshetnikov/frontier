// Exact arithmetic replay of the digit certificates and fixed cubic ladder.
"use strict";
function need(condition, message) {
 if (!condition) throw Error(message);
}

function digits20(n,p){let s=0n,L=0n;for(;n;n/=p){s+=n%p;L++;}return [s,L];}
function windowCut20(t,p,scale,mult){
 // depth is mult/scale, so scaled weight = ((p-1)mult-scale)n + scale*s_p(n).
 const A=(p-1n)*mult-scale;
 need(A>0n&&t>0n,"positive reduced depth");
 const [,L]=digits20(t,p),W=(scale*(p-1n)*L)/A+1n;
 function wt(n){return A*n+scale*digits20(n,p)[0];}
 let lo=t>W?t-W:0n,max=null,min=null,a=null,b=null,n=0;
 for(let i=lo;i<t;i++){const w=wt(i);if(max===null||w>max){max=w;a=i;}n++;}
 for(let i=t;i<t+W;i++){const w=wt(i);if(min===null||w<min){min=w;b=i;}n++;}
 return {yes:min>max,W:String(W),gap:String(min-max),leftOffset:String(a-t),rightOffset:String(b-t),evaluations:n};
}

function modpow20(a,k,m){
 let r=1n;a%=m;
 while(k){if(k&1n)r=r*a%m;a=a*a%m;k>>=1n;}
 return r;
}

function tripleLadder20(N){
 let q=49n,ord=21n,k=8n,rows=[];
 for(let s=1;s<=N;s++){
  const x=(q-5n)/4n;
  need(k<ord&&modpow20(2n,k,q)===x,"canonical triple-cut exponent");
  const suffix=[x,2n*x,3n*x].map(n=>n.toString(7));
  need(suffix[0]==="15".repeat(s-1)+"14"&&suffix[1]==="3".repeat(2*s-1)+"1"&&
       suffix[2]==="51".repeat(s-1)+"45","all three digit suffixes");
  if(s>=2)need(27n*(q/7n)+59n<20n*x,"the finite comparison windows avoid every multiple of the suffix modulus");
  rows.push({s,k:String(k),suffix,modulus:String(q),relativeDegrees:["2^"+k,"2^"+(k+1n)],
             rationalDegree:"3*2^"+k,conductor:"2^"+(k+1n)});
  if(s===N)break;
  for(let j=0;j<2;j++){
   q*=7n;
   // (q-5)/4 is integral only at even exponent. Take its residue from the next even modulus.
   const evenMod=j===0?7n*q:q,goal=((evenMod-5n)/4n)%q,opts=[];
   for(let u=0n;u<7n;u++){const z=k+u*ord;if(modpow20(2n,z,q)===goal)opts.push(z);}
   need(opts.length===1,"one lifted exponent digit for the three cuts");
   k=opts[0];ord*=7n;
  }
 }
 return rows;
}

function isPrime(n) {
 if (n<2n) return false;
 if (n%2n===0n) return n===2n;
 for(let p=3n;p*p<=n;p+=2n) if(n%p===0n)return false;
 return true;
}
function baseSevenInAlphabet(n) {
 for(;n;n/=7n){
  const j=n%7n;
  if(j<2n||j>4n)return false;
 }
 return true;
}
function cubicExample() {
 const f=x=>x*x*x-x-1, df=x=>3*x*x-1;
 const roots=Array.from({length:23},(_,x)=>x).filter(x=>f(x)%23===0).map(x=>[x,df(x)%23!==0]);
 need(f(1)!==0&&f(-1)!==0&&4-27===-23,"irreducible cubic and discriminant");
 need(JSON.stringify(roots)==="[[3,true],[10,false]]","simple residual cubic root at 23");
 const squares=Array.from({length:7},(_,x)=>x*x%7);
 need(!squares.includes(5)&&((-23%8+8)%8)===1,"7 inert and 2 split in the quadratic field");
 return {polynomial:"T^3-T-1",discriminant:-23,roots};
}
function ramifiedExamples() {
 const samples=[
  [13451201n,1921600n,7n],
  [64592673601n,4613762400n,14n],
  [226080122419n,226080122418n,1n],
 ];
 return samples.map(([l,t,d])=>{
  need(isPrime(l)&&[1n,2n,4n].includes(l%7n),"prime conductor splits in Q(sqrt(-7))");
  need(l-1n===d*t&&baseSevenInAlphabet(t),"relative degree and safe base-seven digits");
  const cut=windowCut20(t,7n,2n,1n);
  need(cut.yes,"independent exact half-depth window");
  return {l:String(l),relativeDegree:String(t),coefficientDegree:String(d),
          support:String(t+1n),discriminant:String(-7n*l*l),baseSeven:t.toString(7),cut};
 });
}
function alphabetAudit() {
 let checks=0;
 for(const [p,c,length] of [[3n,1n,6],[5n,1n,6],[7n,2n,7],[13n,2n,4]]){
  const scale=(p-1n)*(c+1n),mult=p+c;
  let layer=[0n];
  for(let k=1;k<=length;k++){
   const next=[];
   for(const x of layer)for(let y=c;y<=p-1n-c;y++){
    const t=p*x+y;
    need(windowCut20(t,p,scale,mult).yes,"exact factorial cut at the alphabet threshold");
    next.push(t);checks++;
   }
   layer=next;
  }
 }
 return checks;
}
function main() {
 const rows=tripleLadder20(20);
 need(rows[3].k==="1928648"&&rows[7].k==="10059750970592","explicit exponents");
 const concrete=[];
 for(const row of rows.slice(0,2)){
  const d=2n**BigInt(row.k);
  const sizes=[d,2n*d,3n*d].map(t=>windowCut20(t,7n,1n,1n));
  need(sizes.every(w=>w.yes),"materialized exact windows for the rational and both cubic support sizes");
  concrete.push({s:row.s,k:row.k,checks:sizes});
 }
 console.log(JSON.stringify({cubic:cubicExample(),ladder:rows,concrete,
                             alphabetDiagnostics:alphabetAudit(),ramified:ramifiedExamples()},null,2));
}
main();
