function witness(n) {
 const M=Math.sqrt(n/2), m=M/n;
 const a=(m-0.5)/(1-m), p=(0.5-m*m)/(1.5-2*m), k=n*p;
 const E=(n-k)*Math.acos(a)**2;
 function orbit(j,delta) {
  const low=Math.cos(Math.sqrt((E+delta)/(n-j)));
  const s=j+(n-j)*low-M;
  const q=j+(n-j)*low*low-n/2;
  return {j,low,s,q};
 }
 function mixture(delta) {
  let lo=Math.max(0,k-2), hi=Math.min(n-0.5,k+2);
  if(orbit(lo,delta).q>0||orbit(hi,delta).q<0)throw Error("count bracket");
  for(let i=0;i<50;i++) {
   const mid=(hi+lo)/2;
   if(orbit(mid,delta).q<0)lo=mid;
   else hi=mid;
  }
  const j=Math.floor((hi+lo)/2);
  const A=orbit(j,delta), B=orbit(j+1,delta);
  const weight=B.q/(B.q-A.q);
  const error=weight*A.s*(2*M+A.s)+(1-weight)*B.s*(2*M+B.s);
  return {A,B,weight,error};
 }
 let lo=0, hi=1/Math.sqrt(n);
 if(mixture(lo).error < -1e-8 || mixture(hi).error>0)throw Error("energy bracket");
 for(let i=0;i<43;i++) {
  const mid=(hi+lo)/2;
  if(mixture(mid).error>0)lo=mid;
  else hi=mid;
 }
 const g=Math.acos(a)**2,gPrime=-2*Math.acos(a)/Math.sqrt(1-a*a);
 const A=(-g-gPrime*(1-a))/(1-a)**2, beta=gPrime-2*A*a;
 const s=1-a+g/gPrime, rho=k-Math.floor(k);
 const predicted=-beta*s*s*rho*(1-rho)/(2*M);
 return {n,k,lower:E,energy:E+hi,gap:hi,predicted,scaledError:n*(hi-predicted),...mixture(hi)};
}
for(const n of [10,25,50,100,200,500,1000,5000,10000]) {
 const w=witness(n);
 console.log(n,w.gap,w.predicted,w.scaledError,w.error);
}

