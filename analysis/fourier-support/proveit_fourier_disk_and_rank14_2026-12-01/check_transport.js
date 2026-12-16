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

function ratio(a,b){
 if(a[0]<0n||b[0]<=0n)throw Error("ratio signs");
 return [floor(a[0]*S,b[1]),ceil(a[1]*S,b[0])];
}
function cosp(x){return series(times(pi2,times(x,x)),0);}
const boundary=sqrt(rat(1,3)), N=8192;
let sum=rat(0);
for(let j=0;j<N;j++){
 const u=times(boundary,rat(2*j+1,2*N));
 const v=divide(sub(sqrt(sub(rat(4),times(rat(3),times(u,u)))),u),2);
 const q=ratio(plus(v,times(rat(2),u)),times(rat(3),plus(v,u)));
 const diff=sub(cosp(u),cosp(v));
 sum=plus(sum,times(q,times(diff,diff)));
}
const midpoints=divide(times(boundary,sum),N);
const err=rat(5,N*N); // ||integrand''|| <= 120, and b^3 < 1
const result=sub(rat(1,2),plus(midpoints,[-err[1],err[1]]));
if(result[0]<=rat(354382,10000000)[1]||result[1]>=rat(354385,10000000)[0])throw Error("variance bounds");
if(times(rat(14),result)[1]+rat(210,55000)[1]>=rat(1,2)[0])throw Error("radius gap");
console.log(result.map(x=>Number(x)/Number(S)));

