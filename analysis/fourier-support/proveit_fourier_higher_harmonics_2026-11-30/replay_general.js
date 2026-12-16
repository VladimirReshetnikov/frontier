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
function witness(m,n){
 const even=m%2===0, J=Math.floor(m/2)+1, N=m+1;
 const theta=Array.from({length:J},(_,j)=>Math.PI*(2*j+(even?0:1))/N);
 const x=theta.map(t=>t*t), c=theta.map(Math.cos);
 const weight=theta.map((_,j)=>(even&&j===0?1:2)/N);
 const alpha=x.reduce((s,a,j)=>s+a*weight[j],0);
 const v=theta.map((_,j)=>(even?[3,-4,1]:[2,-3,1])[j]??0);
 const vd=v.reduce((s,z,j)=>s+z*c[j],0);
 const L=Math.ceil(Math.sqrt(n)/Math.abs(vd));
 const low=weight.slice(0,-1).map(w=>Math.floor(n*w)-1);
 const mask=theta.map((_,j)=>j).filter(j=>j<J-1&&(!even||j>0));
 function residual(z){
  const h=z.at(-1),delta=z.at(-2);
  const H=theta.map(()=>0);mask.forEach((j,i)=>H[j]=z[J-1+i]);
  const p=low.map((a,j)=>(n*weight[j]+z[j]-a)/3);
  const out=Array(m+1).fill(0);
  for(let bits=0;bits<2**(J-1);bits++){
   const K=[];let prob=1;
   for(let j=0;j<J-1;j++){
    const on=(bits>>j)&1;
    prob*=on?p[j]:1-p[j];K.push(low[j]+3*on);
   }
   K.push(n-K.reduce((a,b)=>a+b,0));
   for(const [shift,w] of [[0,1-h],[L,h/2],[-L,h/2]]){
    const C=K.map((k,j)=>k+shift*v[j]);
    const b=(n*alpha+delta)/C.reduce((s,k,j)=>s+k*(x[j]+H[j]/n),0);
    for(let j=0;j<J;j++){
     const t=Math.sqrt(b*(x[j]+H[j]/n));
     for(let q=1;q<=m;q++)out[q-1]+=prob*w*C[j]*Math.cos(q*t);
    }
    const S=C.reduce((s,k,j)=>s+k*Math.cos(Math.sqrt(b*(x[j]+H[j]/n))),0);
    out[m]+=prob*w*S*S/n;
   }
  }
  out[m]-=.5;
  return out;
 }
 let z=[...Array(m).fill(0),.5];
 for(let i=0;i<9;i++){
  const r=residual(z);
  if(Math.max(...r.map(Math.abs))<2e-10)break;
  const h=1e-4;
  const A=z.map((_,j)=>residual(z.map((x,k)=>k===j?x+h:x)).map((y,k)=>(y-r[k])/h));
  const step=solveLinear(A.map((_,j)=>A.map(v=>v[j])),r);
  z=z.map((x,j)=>x-step[j]);
 }
 const r=residual(z);
 return {m,n,h:z.at(-1),gap:z.at(-2),scaledGap:n*z.at(-2),residual:Math.max(...r.map(Math.abs))};
}
for(const m of [5,7,8])for(const n of [1001,3001,10001])console.log(witness(m,n));

