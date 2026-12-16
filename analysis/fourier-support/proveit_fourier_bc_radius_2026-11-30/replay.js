const g0=(2*Math.PI/3)**2;
const alpha=2*g0/3;
function witness(n) {
 const baseline=alpha*(n+0.5);
 function mix(E) {
  const kReal=n-E/g0;
  const k=Math.floor(kReal);
  function point(j) {
   const c=Math.cos(Math.sqrt(E/(n-j)));
   const S=j+(n-j)*c;
   const W=(n-j)*(c-1)*(c+0.5);
   return {S,W,k:j,c};
  }
  const A=point(k),B=point(k+1),weight=B.W/(B.W-A.W);
  const S=weight*A.S+(1-weight)*B.S;
  const S2=weight*A.S**2+(1-weight)*B.S**2;
  return {A,B,weight,S,residual:S2-(n-0.5)*S-n/2,originWeight:-S/(n-S)};
 }
 let lo=baseline-4/n,hi=baseline+4/n;
 if(mix(lo).residual>0||mix(hi).residual<0)throw Error("bracket");
 for(let i=0;i<44;i++) {
  const E=(lo+hi)/2;
  if(mix(E).residual<0)lo=E;
  else hi=E;
 }
 return {n,baseline,energy:hi,gap:hi-baseline,scaledGap:n*(hi-baseline),...mix(hi)};
}
for(const n of [6,7,8,25,100,999,1000,1001,9999,10000,10001]) {
 const w=witness(n);
 console.log([n,w.gap,w.scaledGap,w.originWeight,w.residual]);
}

