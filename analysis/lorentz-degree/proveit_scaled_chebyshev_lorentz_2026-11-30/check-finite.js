// Exact coefficient verification of the eventual formula on small even n.
const times=(a,b)=>{
  const c=Array(a.length+b.length-1).fill(0n);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
  return c;
};
const subtract=(a,b)=>a.map((x,i)=>x-b[i]);
const scalar=(a,b)=>a.map(x=>x*b);
function Q(n){
  const m=BigInt(n*n), A=[m+1n,-m-1n], B=[m,m], B2=times(B,B);
  let a=[1n],b=A,power=B;
  for(let j=2;j<=n;j++){
    [a,b]=[b,subtract(scalar(times(A,b),2n),times(B2,a))];
    power=times(power,B);
  }
  return b.map((x,i)=>x+2n*power[i]);
}
function predicted(n){
  const s=1+1/n**2, v=n*Math.acosh(s), T=Math.cosh(v), U=Math.sinh(v), h=Math.sqrt(s*s-1);
  const a=2+T,b=4*s*n*U/h,c=4*s*s*(n*n*T/h**2-n*s*U/h**3);
  return Math.ceil((a+b+Math.sqrt((a+b)**2-4*a*(b+c)))/(2*a));
}
const records=[];
for(let n=2;n<=64;n+=2){
  const d=predicted(n),m=d-n;
  const p=Q(n), binom=[1n];
  for(let j=1;j<=m;j++)binom.push(binom.at(-1)*BigInt(m-j+1)/BigInt(j));
  const coeff=times(p,binom);
  const lower=p[2]+BigInt(m-1)*p[1]+BigInt((m-1)*(m-2)/2)*p[0];
  if(!coeff.every(x=>x>=0n)||lower>=0n)throw Error("verification failed at n="+n);
  records.push([n,d]);
}
console.log(JSON.stringify(records));
