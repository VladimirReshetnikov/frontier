'use strict';
const S=10n**28n;
function floor(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ceil(a,b){return -floor(-a,b)}
function rat(a,b=1){const z=BigInt(a)*S,d=BigInt(b);return [floor(z,d),ceil(z,d)];}
function plus(a,b){return [a[0]+b[0],a[1]+b[1]]}
function neg(a){return [-a[1],-a[0]]}
function sub(a,b){return plus(a,neg(b))}
function times(a,b){
 const values=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);
 return [floor(values[0],S),ceil(values[3],S)];
}
function divide(a,b){return [floor(a[0],BigInt(b)),ceil(a[1],BigInt(b))]}
function rootInt(n){let lo=0n,hi=n+1n;while(hi-lo>1n){const m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m;}return lo;}
function sqrt(a){return [rootInt(a[0]*S),rootInt(a[1]*S)+1n]}
function atanRecip(q){
 let result=rat(0),power=BigInt(q);
 for(let k=0;k<22;k++){
  const term=rat(1,BigInt(2*k+1)*power);
  result=plus(result,k%2?neg(term):term);
  power*=BigInt(q*q);
 }
 return [result[0],result[1]+rat(1,45n*power)[1]];
}
const pi=sub(times(rat(16),atanRecip(5)),times(rat(4),atanRecip(239)));
const pi2=times(pi,pi);
function series(z,shift){
 let term=rat(1),sum=term;
 for(let k=1;k<=24;k++){
  term=divide(times(term,z),(2*k+shift-1)*(2*k+shift));
  sum=plus(sum,k%2?neg(term):term);
 }
 const tail=divide(times(term,z),(49+shift)*(50+shift));
 return [sum[0]-tail[1],sum[1]];
}
function sincSq(x){return series(times(pi2,x),1)}
function cov(d){
 return divide(plus(sincSq(plus(rat(2),times(rat(2),d))),sincSq(sub(rat(2),times(rat(2),d)))),2);
}
function greater(a,b){return a[0]>b[1]}
function lowerTest(a,b){return a[1]<b[0]}

function requireBetween(x,a,b,name){
 if(!greater(x,a)||!lowerTest(x,b))throw Error(name);
}
const V3=plus(rat(3,2),times(rat(6),cov(rat(0))));
const V4=plus(rat(2),times(rat(12),cov(rat(1,3))));
const d1=divide(plus(rat(1),sqrt(rat(5))),6);
const d2=divide(sub(rat(1),sqrt(rat(5))),6);
const V5=plus(rat(5,2),times(rat(10),plus(cov(d1),cov(d2))));
requireBetween(V3,rat(198,1000),rat(199,1000),"V3");
requireBetween(V4,rat(15,100),rat(16,100),"V4");
requireBetween(V5,rat(14,100),rat(15,100),"V5");
function variance(n,counts){
 if(counts.reduce((s,[m])=>s+m,0)!==n*(n-1)/2)throw Error("pair count");
 return counts.reduce((s,[m,d])=>plus(s,times(rat(2*m),cov(d))),rat(n,2));
}
const V28=variance(28,[[93,rat(1)],[216,rat(0)],[21,divide(sqrt(rat(7)),3)],
 [9,divide(sqrt(rat(2)),3)],[18,divide(sqrt(rat(2)),6)],
 [18,divide(sqrt(rat(6)),6)],[3,rat(2,3)]]);
const V29=variance(29,[[92,rat(1)],[240,rat(0)],[36,sqrt(rat(1,6))],
 [32,sqrt(rat(5,6))],[2,rat(2,3)],[4,rat(1,6)]]);
requireBetween(V28,rat(1417,100),rat(1418,100),"V28");
requireBetween(V29,rat(1520,100),rat(1521,100),"V29");
const pi4=times(pi2,pi2);
if(!lowerTest(pi4,rat(195,2)))throw Error("small-rank cutoff");
const display=(x)=>Number(x[0])/Number(S);
console.log(Object.fromEntries(Object.entries({V3,V4,V5,V28,V29}).map(([k,v])=>[k,display(v)])));
console.log("All comparisons certified by integer interval arithmetic.");

