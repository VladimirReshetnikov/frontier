function solveLinear(A,b) {
 A=A.map((r,i)=>[...r,b[i]]); const d=b.length;
 for(let i=0;i<d;i++){
  let p=i;for(let j=i+1;j<d;j++) if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;
  [A[i],A[p]]=[A[p],A[i]];
  const a=A[i][i];if(Math.abs(a)<1e-10)throw Error("singular");
  for(let k=i;k<=d;k++)A[i][k]/=a;
  for(let j=0;j<d;j++)if(j!==i){const z=A[j][i];for(let k=i;k<=d;k++)A[j][k]-=z*A[i][k];}
 }
 return A.map(r=>r[d]);
}
const x=[1,3,5].map(j=>(j*Math.PI/6)**2), c=x.map(t=>Math.cos(Math.sqrt(t)));
const g1 = x.map(t=>-2*Math.sqrt(t)/Math.sin(Math.sqrt(t)));
const rows=c.flatMap(v=>[Array.from({length:6},(_,i)=>v**i),Array.from({length:6},(_,i)=>i?i*v**(i-1):0)]);
const P=solveLinear(rows,x.flatMap((u,j)=>[u,g1[j]]));
const b=c.map((v,j)=>{
 const t=Math.sqrt(x[j]), g2=2/(1-v*v)-2*v*t/(1-v*v)**1.5;
 const p2=P.reduce((s,a,i)=>s+(i>1?i*(i-1)*a*v**(i-2):0),0);
 return (g2-p2)*Math.sin(t)**2/(8*x[j]);
});
const omega=b.map(a=>1/a), alpha=35*Math.PI**2/108, a=2*Math.PI**2/9;
const D=omega.reduce((s,w)=>s+w/3,0);
console.log('Predicted unrestricted coefficient',a*a*(2/9)/D);
const v=[2,-3,1],vd=v.reduce((s,u,j)=>s+u*c[j],0);
function run(n) {
 const L=Math.ceil(Math.sqrt(n)/Math.abs(vd)), U0=Math.floor(4*n/3);
 const k0=Math.floor(n/3)-1;
 function residual(z){
  const [e1,e2,h0,h1,delta,lam]=z, h=[h0,h1,0];
  const p=4*n/3-U0+e1+3*e2, q=(n/3+e2-k0)/3;
  const out=Array(6).fill(0);
  for(const [u,pU] of [[U0,1-p],[U0+1,p]]) for(const [k,pK] of [[k0,1-q],[k0+3,q]]) {
   const K=[n-u+2*k,u-3*k,k];
   for(const [sign,pS] of [[0,1-lam],[1,lam/2],[-1,lam/2]]) {
    const R=K.map((w,j)=>w+sign*L*v[j]),prob=pU*pK*pS;
    if(Math.min(...R)<0)throw Error('negative count');
    const base=a*(u-4*n/3);
    const factor=(delta-base-R.reduce((s,w,j)=>s+w*h[j]/n,0))/R.reduce((s,w,j)=>s+w*omega[j],0);
    const y=x.map((t,j)=>Math.sqrt(t+h[j]/n+factor*omega[j]));
    for(let l=1;l<=5;l++)out[l-1]+=prob*R.reduce((s,w,j)=>s+w*Math.cos(l*y[j]),0);
    const S=R.reduce((s,w,j)=>s+w*Math.cos(y[j]),0);
    out[5]+=prob*S*S/n;
   }
  }
  out[5]-=.5;
  return out;
 }
 let z=[0,0,0,0,0,.5];
 for(let i=0;i<9;i++){
  const r=residual(z);
  if(Math.max(...r.map(Math.abs))<2e-10)break;
  const h=1e-4;
  const C=z.map((_,j)=>residual(z.map((w,k)=>k===j?w+h:w)).map((w,k)=>(w-r[k])/h));
  const dz=solveLinear(C.map((_,j)=>C.map(row=>row[j])),r);
  z=z.map((w,j)=>w-dz[j]);
 }
 const err=Math.max(...residual(z).map(Math.abs));
 if(err>1e-8)throw Error('numerical residual large');
 console.log(n,n*z[4],err);
}
for(const n of [1000,1001,3001,3002,10000,10001])run(n);
