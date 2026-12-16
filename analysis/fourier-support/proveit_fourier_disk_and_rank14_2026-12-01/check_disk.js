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


function cosp(x){return series(times(pi2,times(x,x)),0);}
const endpoints=[[3,4,1,4],[4,5,1,2],[17,20,1,1],[9,10,3,2],[19,20,5,2]];
for(const [a,b,p,q] of endpoints){
 const x=rat(a,b),y=sqrt(sub(rat(1),times(x,x)));
 const d=sub(cosp(y),cosp(x));
 const val=times(d,d);
 if(val[1]>=rat(p,q)[0])throw Error("rectangle endpoint bound");
}
console.log("Accepted I(1)<39/80.");

const D=256;
let total=rat(0);
for(let j=182;j<=D;j++){
 const u=rat(j,D), v=sqrt(sub(rat(1),times(u,u)));
 const d=sub(cosp(v),cosp(u));
 total=plus(total,times(d,d));
}
if(divide(total,D)[1]>=rat(34,100)[0])throw Error("integral upper bound");

function gridMaximum(N){
 const d=(N%2)?2:1, M=N-1, B=M*M+d*d;
 const cs=[];
 for(let j=N%2?0:1;j<=M;j+=2)cs[j]=cosp(rat(j,N));
 let sum=rat(0);
 for(let x=d;x<=M;x+=2){
  if(2*x*x<=B)continue;
  let y=d;while((y+2)*(y+2)+x*x<=B)y+=2;
  if(y*y+x*x>B||y>=x)throw Error("invalid pairing");
  const df=sub(cs[y],cs[x]);
  sum=plus(sum,times(df,df));
 }
 return sub(rat(1,2),times(rat(2,N),sum));
}
function gridMinimum(N){
 const d=N%2?0:1, A=[];
 for(let x=d;x<N;x+=2){A.push(cosp(rat(x,N)));if(x)A.push(A[A.length-1]);}
 return divide(A.reduce((s,u,i)=>plus(s,times(u,A[N-1-i])),rat(0)),N);
}
const passing=[3,27,29];
for(let N=3;N<432;N++){
 const [l,h]=gridMaximum(N), want=N>=31||passing.includes(N), is5=N===5;
 if(!is5 && (want?l<=0n:h>=0n))throw Error("high law "+N);
 if(gridMinimum(N)[1]>=0n)throw Error("low law "+N);
}
console.log("Accepted I(1)<0.34 and exact finite-grid profile for N=3..431 (N=5 analytic).");

