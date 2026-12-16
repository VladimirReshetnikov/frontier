// Node.js exact three-prime residue census at discriminant −87.
// The input certificates are rebuilt here. Default performs all replay passes.
// --audit-only replays the smaller independent controls. --powers adds the base subgroup census.
"use strict";
const text=value=>console.log(JSON.stringify(value));
const notify=()=>{};
const H=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875"].map(BigInt);
const cfg0=[[2,63,4,3,0],[2,126,5,2,0],[2,252,6,1,0],[2,504,7,0,0],[3,24,1,1,3],[3,72,2,0,3],[5,8,1,0,3]];
function config([pn,m,s,mu,scale]){
 const p=BigInt(pn), N=25, pw=Array.from({length:181},(_,i)=>p**BigInt(i)), Q=pw[N], R=pw[N+s];
 const mod=(n,q=Q)=>((n%=q)<0n?n+q:n);
 const val=x=>{if(!x)return N;let i=0;while(x%p===0n){x/=p;i++}return i};
 const inv=(a,q=Q)=>{let b=q,u=1n,v=0n;while(b){const d=a/b;[a,b]=[b,a-d*b];[u,v]=[v,u-d*v]}if(a!==1n)throw Error("inv");return mod(u,q)};
 const Hn=H.map((x,i)=>{const z=pw[scale*(6-i)];if(x%z)throw Error("H");return -x/z});
 const step=(v,q)=>[mod(v[5]*Hn[0],q),...v.slice(0,5).map((x,i)=>mod(x+v[5]*Hn[i+1],q))];
 const one=[1n,0n,0n,0n,0n,0n];
 const beta=[one]; for(let i=1;i<=m;i++)beta.push(step(beta[i-1],R));
 const D=beta[m].map((x,i)=>{x-=one[i];if(x%pw[s])throw Error("D");return mod(x/pw[s])});
 const power=[one];
 function mult(v,w){let a=one.map(()=>0n);for(let k=5;k>=0;k--)a=step(a,Q).map((x,i)=>mod(x+w[k]*v[i]));return a}
 for(let i=1;i<=180;i++)power.push(mult(D,power[i-1]));
 const dirs=new Map();
 function dir(a,h){if(!dirs.has(a)){let d=power;for(let i=0;i<a;i++)d=d.map(v=>step(v,Q));dirs.set(a,d)}return dirs.get(a)[h]}
 const fv=[0],fu=[1n], stir=[[1n]];
 for(let h=1;h<=180;h++){let j=BigInt(h),v=val(j);fv.push(fv[h-1]+v);fu.push(mod(fu[h-1]*(j/pw[v])));stir.push(Array.from({length:h+1},(_,i)=>mod((stir[h-1][i-1]??0n)-BigInt(h-1)*(stir[h-1][i]??0n))))}
 const fui=fu.map(x=>inv(x));
 const B=(h,j)=>s*(h-j)-fv[h]+fv[j];
 function cutoff(j,T){return Math.max(j+1,Math.ceil((T+5/(pn-1))/(s-1/(pn-1))+j));}
 const minB=(h0,j)=>{let b=B(h0,j);for(let h=h0+1;h<cutoff(j,b);h++)b=Math.min(b,B(h,j));return b};
 const cache=new Map();
 function block(a,ns,stage){
  const id=[a,+stage,...ns].join(",");
  if(cache.has(id))return cache.get(id);
  const size=ns.length, P=[], S=[];
  for(let j=0;j<size;j++){
   const first=stage?size:j+1;
   S.push(mu+minB(first,j));
   if(!mu){P.push(dir(a,j));continue}
   const L=cutoff(j,N), complete=Array(L).fill(0n);complete[0]=1n;
   for(let k=0;k<=j;k++)for(let i=1;i<L;i++)complete[i]=mod(complete[i]+BigInt(ns[k])*complete[i-1]);
   const v=dir(a,j).slice();
   const A=Array(L).fill(0n);A[j]=1n;
   for(let h=j+1;h<L;h++){
    const b=B(h,j);if(b>=N)continue;
    let c=0n;for(let ell=j;ell<=h;ell++)c+=stir[h][ell]*complete[ell-j];
    if(b<0)throw Error("negative B");
    A[h]=mod(pw[b]*fu[j]*fui[h]*mod(c));
    const d=dir(a,h);for(let i=0;i<6;i++)v[i]=mod(v[i]+A[h]*d[i]);
   }
   P.push(v);P[j].coeff=A;
  }
  if(mu&&stage)for(let j=size-2;j>=0;j--)for(let ell=j+1;ell<size;ell++){
   const k=P[j].coeff[ell];for(let i=0;i<6;i++)P[j][i]=mod(P[j][i]-k*P[ell][i]);
  }
  const res={P,S};cache.set(id,res);return res;
 }
 function input(d,e,stage){
  const groups=new Map();
  for(const n of [0,d,2*d%504,3*d%504,4*d%504,e]){
   const a=n%m;if(!groups.has(a))groups.set(a,[]);
   groups.get(a).push(Math.floor(n/m)%(pn**mu));
  }
  const cols=[],prec=[],tails=[];
  for(const [a,queries] of groups){
   const nodes=queries.sort((a,b)=>a-b),{P,S}=block(a,nodes,stage);
   for(let j=0;j<P.length;j++){cols.push(P[j]);prec.push(S[j]);tails.push([a,P.length,j])}
  }
  return [cols,prec,tails];
 }
 return {pn,m,s,mu,pw,N,Q,mod,val,inv,B,cutoff,input,dir};
}

function pivot(C,columns,S,U=null){
 const q=C.pw[S], M=Array.from({length:6},(_,i)=>columns.map(c=>C.mod(c[i],q)));
 const order=[0,1,2,3,4,5];let v=0;
 for(let i=0;i<6;i++){
  let vi=S, row=-1,col=-1;
  for(let j=i;j<6&&vi;j++)for(let k=i;k<6;k++){
   const x=C.val(M[j][k]);
   if(x<vi){vi=x;row=j;col=k;if(!vi)break}
  }
  if(vi===S)return null;
  v+=vi;
  [M[i],M[row]]=[M[row],M[i]];if(U)[U[i],U[row]]=[U[row],U[i]];
  for(const r of M)[r[i],r[col]]=[r[col],r[i]];
  [order[i],order[col]]=[order[col],order[i]];
  const g=C.pw[vi], w=C.inv(M[i][i]/g,q);
  for(let j=i+1;j<6;j++){
   const f=C.mod(M[j][i]/g*w,q);
   if(f){
    for(let k=i+1;k<6;k++)M[j][k]=C.mod(M[j][k]-f*M[i][k],q);
    if(U)for(let k=0;k<6;k++)U[j][k]=C.mod(U[j][k]-f*U[i][k],q);
   }
   M[j][i]=0n;
  }
 }
 return {v,M,order};
}
function scalar(C,cols,prec){
 prec=prec.map(x=>Math.min(C.N,x));
 const S=Math.max(...prec);
 const shifted=cols.map((col,i)=>col.map(x=>x*C.pw[S-prec[i]]));
 return !!pivot(C,shifted,S);
}
function directional(C,cols,tails){
 const U=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>BigInt(i===j)));
 const data=pivot(C,cols,C.N,U);
 if(!data||data.v>=12)return false;
 const {v,M,order}=data, det=M.reduce((r,row,i)=>r*row[i],1n);
 const adj=Array.from({length:6},()=>Array(6).fill(0n));
 for(let i=5;i>=0;i--)for(let k=0;k<6;k++){
  let w=det*U[i][k];for(let r=i+1;r<6;r++)w-=M[i][r]*adj[order[r]][k];
  if(w%M[i][i])throw Error("noninteger adj");
  adj[order[i]][k]=w/M[i][i];
 }
 const adjMod=adj.map(row=>row.map(x=>C.mod(x)));
 const getWeights=(a,m,j)=>{
  const high=6*v+2, w=Array(6).fill(high-v);
  const end=C.cutoff(j,high-C.mu+1);
  for(let h=m;h<end;h++){
   const b=C.mu+C.B(h,j);if(b>high)continue;
   const d=C.dir(a,h);
   for(let i=0;i<6;i++){
    if(w[i]<=b-v)continue;
    let prod=0n;for(let k=0;k<6;k++)prod+=adjMod[i][k]*d[k];
    w[i]=Math.min(w[i],b+Math.min(C.val(C.mod(prod)),C.N)-v);
   }
  }
  return w;
 };
 const W=tails.map(abj=>getWeights(...abj));
 for(let start=0;start<6;start++){
  function explore(end,mask,dist){
   if(dist+W[end][start]<=0)return false;
   for(let j=start+1;j<6;j++)if(!(mask&(1<<j))&&!explore(j,mask|(1<<j),dist+W[end][j]))return false;
   return true;
  }
  if(!explore(start,1<<start,0))return false;
 }
 return true;
}


function demand(x,label){if(!x)throw Error(label)}
const fac=[1,1,2,6,24,120,720];
const gcdN=(a,b)=>b?gcdN(b,a%b):a;
function forMultiset(M,f){
 const v=[0,0,0,0,0,0];
 function go(i,r){if(i===6){f(v);return}for(let a=r;a<M;a++){v[i]=a;go(i+1,a)}}
 go(1,0);
}
const ps2=[[],[4],[7,3],[11,7,4],[13,9,6,2],[17,13,10,6,4],[20,16,13,9,7,3]];
function classify2(){
 const C=config([2,63,4,0,0]),dirs=Array.from({length:63},(_,a)=>Array.from({length:6},(_,j)=>C.dir(a,j).map(Number)));
 const binary=dirs.map(d=>d.map(col=>col.reduce((v,x,i)=>v|((x&1)<<i),0)));
 const S=new Uint8Array(6), V=Array(6), parts=[];const M=Array.from({length:6},()=>new Uint32Array(6));
 const basis=new Uint8Array(6);
 const iv=Array.from({length:1<<19},(_,i)=>{
  const x=(i<<1)+1;let z=1;for(let j=1;j<20;j*=2)z=Math.imul(z,2-Math.imul(x,z));return z&0xfffff;
 });
 function ctz(x){return 31-Math.clz32(x&-x)}
 function numeric(cols,precision,mx){
  const mod=(1<<mx)-1;
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)M[i][j]=(cols[j][i]<<(mx-precision[j]))&mod;
  for(let i=0;i<6;i++){
   let b=mx,r=-1,c=-1;
   for(let j=i;j<6&&b;j++)for(let k=i;k<6;k++)if(M[j][k]){
    const a=ctz(M[j][k]);if(a<b){b=a;r=j;c=k;if(!a)break}
   }
   if(b===mx)return false;
   const row=M[i];M[i]=M[r];M[r]=row;
   if(c!==i)for(const rr of M){const t=rr[i];rr[i]=rr[c];rr[c]=t;}
   const inv=iv[M[i][i]>>>(b+1)];
   for(let j=i+1;j<6;j++){
    const f=Math.imul(M[j][i]>>>b,inv)&mod;
    if(f)for(let k=i+1;k<6;k++)M[j][k]=(M[j][k]-Math.imul(f,M[i][k]))&mod;
   }
  }
  return true;
 }
 return E=>{
  let u=0,max=0,full=true,rank=0;
  parts.length=0;basis.fill(0);
  for(let i=0;i<6;){
   const r=E[i];let j=i+1;
   while(j<6&&E[j]===r)j++;
   const m=j-i;u++;max=Math.max(max,ps2[m][0]);
   for(let k=0;k<m;k++){
    V[i+k]=dirs[r][k];S[i+k]=ps2[m][k];let x=binary[r][k];
    while(x){
     const b=ctz(x);
     if(basis[b])x^=basis[b];else{basis[b]=x;rank++;break}
    }
   }
   i=j;
  }
  if(rank===6&&u===6)return [true,u];
  if(numeric(V,S,max))return [true,u];
  if(u>3)return [false,u];
  const cols=[],tails=[];
  for(let i=0;i<6;){
   const a=E[i];let j=i+1;while(j<6&&E[j]===a)j++;
   for(let k=0;k<j-i;k++){cols.push(C.dir(a,k));tails.push([a,j-i,k]);}i=j;
  }
  return [directional(C,cols,tails),u];
 };
}
function build5(){
 const C=config([5,8,1,0,3]),good=new Set(),cnt=Array(7).fill(0);let ordered=0;
 forMultiset(8,E=>{
  const dirs=[],tails=[];let u=0;
  for(let i=0;i<6;){
   const a=E[i];let j=i+1;while(j<6&&E[j]===a)j++;
   for(let k=0;k<j-i;k++){dirs.push(C.dir(a,k));tails.push([a,j-i,k]);}i=j;u++;
  }
  if(directional(C,dirs,tails)){good.add(E.join(","));cnt[u]++;ordered+=weight(E)}
 });
 demand(cnt.join(",")==="0,1,18,144,188,125,12"&&ordered===20491,"reproduces the mod-8 certificate");
 return good;
}
function weight(E){
 let weight=120;
 for(let a=1;a<6;){
  let b=a+1;while(b<6&&E[b]===E[a])b++;
  weight/=fac[b-a];a=b;
 }
 return Math.round(weight);
}

const cycleTypes=[
 {parts:[1,1,1,1,1],multiplicity:1},{parts:[2,1,1,1],multiplicity:10},{parts:[2,2,1],multiplicity:15},
 {parts:[3,1,1],multiplicity:20},{parts:[3,2],multiplicity:20},{parts:[4,1],multiplicity:30},{parts:[5],multiplicity:24}
];
function buildHistogram(modulus,classifier){
 const divisors=Array.from({length:modulus},(_,i)=>i+1).filter(g=>modulus%g===0);
 const exact=Object.fromEntries(divisors.map(g=>[g,cycleTypes.map(()=>new Map())]));
 let bad=0,orderedBad=0,total=0;const yes=Array(7).fill(0);
 function add(E){
  let g=modulus, repeated=false;const residues=[],mult=[],counts=[0,0,0];
  for(let j=1;j<6;j++){g=gcdN(g,E[j]);counts[E[j]%3]++}
  for(let j=1;j<6;){
   let k=j+1;while(k<6&&E[k]===E[j])k++;
   residues.push(E[j]);mult.push(k-j);if(k-j>1)repeated=true;
   j=k;
  }
  let weight=120;for(const m of mult)weight/=fac[m];
  const key=counts.join("");const H=exact[g];
  H[0].set(key,(H[0].get(key)??0)+Math.round(weight));orderedBad+=Math.round(weight);
  if(!repeated)return;
  for(let z=1;z<cycleTypes.length;z++){
   const {parts}=cycleTypes[z], HZ=H[z], typeCounts=Array(18).fill(0);
   const leaf=parts.findIndex(d=>d===1), end=leaf<0?parts.length:leaf;
   function rec(j){
    if(j===end){
     const rest=parts.length-j;let ways=fac[rest];
     for(let i=0;i<residues.length;i++){
      typeCounts[3+residues[i]%3]+=mult[i];ways/=fac[mult[i]];
     }
     const key=typeCounts.join("");HZ.set(key,(HZ.get(key)??0)+Math.round(ways));
     for(let i=0;i<residues.length;i++)typeCounts[3+residues[i]%3]-=mult[i];
     return;
    }
    const l=parts[j];for(let i=0;i<residues.length;i++)if(mult[i]>=l){
     const t=3*l+residues[i]%3;mult[i]-=l;typeCounts[t]++;
     rec(j+1);typeCounts[t]--;mult[i]+=l;
    }
   }
   rec(0);
  }
 }
 forMultiset(modulus,E=>{
  const [cert,occupied]=classifier(E);
  total++;if(cert){yes[occupied]++;return}bad++;add(E);
 });
 return {modulus,bad,total,orderedBad,yes,exact:Object.fromEntries(divisors.map(g=>[g,exact[g].map(x=>Array.from(x))]))};
}
function modRing(k){
 const n=3n**BigInt(k), red=x=>(x%n+n)%n, one=[1n,0n], zero=[0n,0n];
 const add=(a,b)=>[red(a[0]+b[0]),red(a[1]+b[1])], neg=a=>a.map(x=>red(-x));
 const mul=(a,b)=>[red(a[0]*b[0]+29n*a[1]*b[1]),red(a[0]*b[1]+a[1]*b[0])];
 const scale=(a,b)=>a.map(x=>red(x*b));
 function invInt(x){
  let a=n,b=red(x),s=0n,t=1n;
  while(b){const d=a/b;[a,b]=[b,a-d*b];[s,t]=[t,s-d*t]}
  if(a!==1n)throw Error("nonunit");
  return red(s);
 }
 const inv=a=>scale([a[0],-a[1]],invInt(a[0]**2n-29n*a[1]**2n));
 return {n,red,add,neg,mul,scale,inv,invInt,one,zero};
}
const vp=(n)=>{if(n===0)throw Error("positive input only");let s=0;while(n%3===0){n/=3;s++}return s};
function cubics(mu){
 const C=modRing(3*mu+8), R=modRing(mu);
 const base=[162986063n,394299225n,1576818285n,2n], radical=[29405825n,73046013n,292807803n,0n];
 const eta=[5n,7n], conjugate=[5n,-7n];
 const binom=[[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n]];
 let s=1n;
 for(let j=1;j<3*mu+8;j*=2)s=C.red(s-(29n*s*s+1n)*C.invInt(58n*s));
 if(C.red(29n*s*s+1n)!==0n)throw Error("Teichmuller computation");
 const tau=[0n,s];
 const polys=[0,1].map(i=>{
  const center=i?conjugate:eta, product=i?C.mul(eta,tau):eta, inverse=C.inv(product);
  const shifted=[];
  for(let j=0;j<3;j++){
   let q=C.zero;
   for(let k=j;k<4;k++){
    let t=[base[k],i?-radical[k]:radical[k]];
    for(let r=j;r<k;r++)t=C.mul(t,center);
    q=C.add(q,C.scale(t,binom[k][j]));
   }
   const scale=9n**BigInt(3-j);
   if(q.some(v=>v%scale))throw Error("nonintegral cubic");
   shifted.push(C.scale(q.map(v=>v/scale),C.invInt(2n)));
  }
  // The small ring uses the extra precision lost in the cubic shift.
  const K=modRing(3*mu+2);
  function prod(a,b,F=K){
   const w=Array(5).fill(F.zero);
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]=F.add(w[i+j],F.mul(a[i],b[j]));
   for(let k=4;k>=3;k--)for(let j=0;j<3;j++)w[k-3+j]=F.add(w[k-3+j],F.neg(F.mul(w[k],shifted[j])));
   return w.slice(0,3);
  }
  const A=[K.add(K.mul(center,inverse),K.neg(K.one)),K.scale(inverse,9n),K.zero];
  if(A.some(p=>p.some(x=>x%3n)))throw Error("not a principal unit");
  let P=[K.one,K.zero,K.zero],Z=[R.zero,R.zero,R.zero];
  for(let j=1;j<=2*(mu+2);j++){
   P=prod(P,A);
   const k=vp(j);if(j-k-1>=mu)continue;
   const div=3n**BigInt(k+1), und=BigInt(j)/3n**BigInt(k);
   const u=R.invInt(und)*(j%2?1n:-1n);
   Z=Z.map((c,l)=>{
    if(P[l].some(x=>x%div))throw Error("log division");
    return R.add(c,R.scale(P[l].map(x=>x/div),u));
   });
  }
  const M=Array.from({length:3},(_,j)=>prod(Z,Array.from({length:3},(_,i)=>i===j?R.one:R.zero),R));
  let trace=R.zero,sum=R.zero,det=R.zero;
  for(let i=0;i<3;i++)trace=R.add(trace,M[i][i]);
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)sum=R.add(sum,R.add(R.mul(M[i][i],M[j][j]),R.neg(R.mul(M[i][j],M[j][i]))));
  for(const [a,b,c,sign] of [[0,1,2,1n],[0,2,1,-1n],[1,0,2,-1n],[1,2,0,1n],[2,0,1,1n],[2,1,0,-1n]])
   det=R.add(det,R.scale(R.mul(R.mul(M[0][a],M[1][b]),M[2][c]),sign));
  return [R.neg(det),sum,R.neg(trace)];
 });
 return {polys,tau:tau.map(R.red)};
}

function dynRing(mu){
 const q=3**mu,enc=(a,b)=>((a%q+q)%q)+q*((b%q+q)%q), iq=[0];
 for(let a=1;a<q;a++)if(a%3)for(let b=1;b<q;b++)if(a*b%q===1){iq[a]=b;break}
 const add=(a,b)=>enc(a%q+b%q,(a/q|0)+(b/q|0));
 const neg=a=>enc(-(a%q),-(a/q|0));
 const mul=(a,b)=>{const x=a%q,y=a/q|0,u=b%q,v=b/q|0;return enc(x*u+29*y*v,x*v+y*u)};
 function inv(a){const x=a%q,y=a/q|0,b=iq[((x*x-29*y*y)%q+q)%q];if(!b)throw Error("unit inverse");return enc(b*x,-b*y)}
 function vp(a){
  if(!a)return mu;let x=a%q,y=a/q|0,i=0;
  while(x%3===0&&y%3===0){i++;x/=3;y/=3}return i;
 }
 const reduce=(a,t)=>enc((a%q)/3**t,(a/q|0)/3**t);
 return {q,enc,add,neg,mul,inv,vp,reduce,iq};
}
function dynamicFactory(mu){
 const {polys,tau}=cubics(mu),R=dynRing(mu), {q,enc,add,neg,mul,iq}=R;
 const phase=[1],tauN=enc(...tau.map(Number));
 for(let k=1;k<4;k++)phase.push(mul(tauN,phase[k-1]));
 const cap=2*(mu+6);
 const V=polys.map(P=>{
  const coeff=P.map(z=>neg(enc(...z.map(Number)))), out=[[1,0,0]];
  for(let j=1;j<=cap;j++){
   const [a,b,c]=out[j-1];out[j]=[mul(c,coeff[0]),add(a,mul(c,coeff[1])),add(b,mul(c,coeff[2]))];
  }
  return out;
 });
 const w=[0], units=[1];let v=0;
 for(let j=1;j<=cap;j++){const t=vp(j);v+=t;w.push(j-v);units.push(units[j-1]*(j/3**t)%q)}
 function columns(n,r){
  const h=Array(cap+1).fill(0);h[0]=1;
  return n.map((k,j)=>{
   for(let m=1;m<=cap;m++)h[m]=(h[m]+k*h[m-1])%q;
   const c=[0,0,0,0,0,0];
   for(let l=j;l<=cap;l++){
    const val=w[l]-w[j];if(val>=mu)continue;
    const s=3**val*units[j]*iq[units[l]]*h[l-j]%q;
    for(let i=0;i<3;i++){
     c[i]=add(c[i],mul(s,V[0][l][i]));
     c[i+3]=add(c[i+3],mul(phase[r],mul(s,V[1][l][i])));
    }
   }
   return c;
  });
 }
 const A=Array.from({length:6},()=>new Uint32Array(6));
 function determinant(cols){
  for(let i=0;i<6;i++)A[i].set(cols[i]);
  let total=0,prod=1;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,best=mu;
   for(let i=j;i<6&&best;i++)for(let k=j;k<6;k++){
    const t=R.vp(A[i][k]);if(t<best){best=t;ii=i;jj=k;if(!best)break}
   }
   total+=best;if(total>=mu||ii<0)return 0;
   const t=A[ii];A[ii]=A[j];A[j]=t;
   if(ii!==j)prod=neg(prod);
   if(jj!==j){
    prod=neg(prod);for(let i=j;i<6;i++){const v=A[i][jj];A[i][jj]=A[i][j];A[i][j]=v}
   }
   const pivot=A[j][j], inv=R.inv(R.reduce(pivot,best));prod=mul(prod,pivot);
   for(let i=j+1;i<6;i++)if(A[i][j]){
    const f=mul(R.reduce(A[i][j],best),inv);
    for(let k=j+1;k<6;k++)A[i][k]=add(A[i][k],neg(mul(f,A[j][k])));
   }
  }
  return prod;
 }
 return {R,columns,determinant};
}
function profileSample(mu,L){
 const {R,columns,determinant}=dynamicFactory(mu);
 let seeded=8712,next=()=>{seeded=(Math.imul(1664525,seeded)+1013904223)>>>0;return seeded%R.q};
 return L.map(m=>{
  const counts=Array(mu+1).fill(0);
  for(let k=0;k<120;k++){
   const E=m.map((t,r)=>columns(Array.from({length:t},next),r)).flat();
   counts[R.vp(determinant(E))]++;
  }
  return [m.join(""),counts];
 });
}

function universal(maxDepth,L){
 const lists=Array.from({length:7},()=>[]);
 for(let m=0;m<=6;m++){
  function words(start,z){
   if(z.length===m){lists[m].push(z);return}
   for(let i=start;i<3;i++)words(i,[...z,i]);
  }
  words(0,[]);
 }
 const tests=[];
 for(let mu=3;mu<=maxDepth;mu++){
  const F=dynamicFactory(mu), lattice=[];
  function vectors(left,i,s){
   if(i===6){if(s.some(Boolean))lattice.push(s);return}
   for(let z=0;z<=left;z++)vectors(left-z,i+1,[...s,z]);
  }
  vectors(mu-1,0,[]);
  const tables=Array.from({length:4},()=>new Map());
  function col(e,r){
   const k=e.join(",");if(!tables[r].has(k))tables[r].set(k,F.columns(e,r));return tables[r].get(k);
  }
  const det=E=>F.determinant(E.flatMap(col));
  tests.push({mu,lattice,det,F});
 }
 const rows=[], data=[];
 for(const m of L){
  const rot=Array.from({length:4},(_,i)=>m.map((_,j)=>m[(i+j)%4]).join(""));
  const row={m,orbit:new Set(rot).size,total:0,pass:Array(maxDepth+1).fill(0),nonconstant:Array(maxDepth+1).fill(0)};
  const simple=Math.max(...m)===6||m.filter(n=>n===3).length===2;
  for(const a of lists[m[0]])for(const b of lists[m[1]])for(const c of lists[m[2]])for(const d of lists[m[3]]){
   const E=[a,b,c,d];row.total++;
   if(simple){row.pass[1]++;data.push({m,E,mu:1});continue}
   for(const {mu,lattice,det,F} of tests){
    const d=det(E);
    if(!d)continue;
    const constant=lattice.every(z=>{
     let k=0;return det(E.map(g=>g.map(e=>e+3*z[k++])))===d;
    });
    if(!constant){row.nonconstant[mu]++;continue}
    row.pass[mu]++;data.push({m,E,mu,valuation:F.R.vp(d),val:d});break;
   }
  }
  rows.push(row);
 }
 const totals=rows.reduce((t,r)=>t.map((x,i)=>x+r.orbit*r.pass[i]),Array(maxDepth+1).fill(0));
 return {rows,totals,data};
}

const rawH=["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"].map(BigInt);
function insist(ok,label){if(!ok)throw Error(label)}
function checkAlgebra(){
 const H=rawH.map((h,i)=>{
  const d=3375n**BigInt(6-i);insist(h%d===0n,"integral scaled class polynomial");return h/d;
 });
 const p=[162986063n,394299225n,1576818285n,2n], q=[29405825n,73046013n,292807803n,0n];
 const rational=Array(7).fill(0n), radical=rational.slice();
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  rational[i+j]+=p[i]*p[j]-29n*q[i]*q[j];radical[i+j]+=q[i]*p[j]-p[i]*q[j];
 }
 insist(rational.every((x,i)=>x===4n*H[i]&&radical[i]===0n),"exact quadratic cubic factorization");
 for(let k=1;k<=5;k++){
  const a=cubics(k),b=cubics(k+1),R=modRing(k);
  insist(a.polys.every((P,i)=>P.every((c,j)=>c.every((x,l)=>x===R.red(b.polys[i][j][l])))),"cubic precision consistency");
 }
 const one=JSON.stringify(cubics(1).polys,(_,x)=>typeof x==="bigint"?String(x):x);
 insist(one==='[[["0","0"],["0","0"],["0","0"]],[["0","2"],["0","0"],["0","0"]]]',"reduction has two trinomial centers with distinct flags");
 return H;
}
function rawAudit(L){
 const H=checkAlgebra(),q=3n**96n,red=x=>(x%q+q)%q;
 const pow=[[1n,0n,0n,0n,0n,0n]];
 for(let j=1;j<=320;j++){
  const a=pow[j-1],k=a[5];
  pow.push(a.map((_,i)=>red((a[i-1]??0n)-k*H[i])));
 }
 const permutations=[];
 function pluck(s,A,e){
  if(!A.length){permutations.push([s,e]);return}
  A.forEach((x,i)=>pluck([...s,x],A.filter((_,j)=>i!==j),i%2?-e:e));
 }
 pluck([],[0,1,2,3,4,5],1n);
 function rawDet(E){
  const cols=E.flat().map(j=>pow[j]);
  return red(permutations.reduce((a,[s,e])=>a+e*s.reduce((x,i,j)=>red(x*cols[j][i]),1n),0n));
 }
 function vv(x){
  if(!x)return 96;
  let n=0;while(x%3n===0n){x/=3n;n++}
  return n;
 }
 const F=dynamicFactory(7);
 let seed=479731,sample=0,high=0;
 function digit(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%79}
 for(const m of L)for(let iter=0;iter<24;iter++){
  const E=m.map((n,r)=>{
   const A=new Set();while(A.size<n)A.add(r+4*digit());
   return [...A].sort((x,y)=>x-y);
  });
  let shift=6;
  for(const S of E){
   for(let j=0;j<S.length;j++){
    if(j)shift-=j;
    for(let h=1;h<=j;h++)shift+=vp(h);
    for(let i=0;i<j;i++)shift-=vp(S[j]-S[i]);
   }
  }
  const exact=rawDet(E), predicted=F.R.vp(F.determinant(E.flatMap(F.columns)));
  const actual=Math.min(7,vv(exact)+shift);
  insist(predicted===actual,`raw vs normalized determinant valuation: ${JSON.stringify({E,predicted,actual})}`);
  sample++;high=Math.max(high,vv(exact));
 }
 return {sample,maxRawValuation:high};
}

function profiles(){
 const out=[];
 for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++)for(let c=0;c<=6-a-b;c++){
  const m=[a,b,c,6-a-b-c],s=m.join("");
  if(s===Array.from({length:4},(_,i)=>m.map((_,j)=>m[(i+j)%4]).join("")).sort()[0])out.push(m);
 }
 return out;
}
function listAll(result){
 const cert=new Map();
 for(const {E,mu} of result.data){
  const residues=E.flatMap((G,r)=>G.map(s=>Array.from({length:12},(_,i)=>i).find(i=>i%4===r&&i%3===s)));
  for(let t=0;t<4;t++){
   const u=residues.map(x=>(x+t)%12).sort((a,b)=>a-b);
   cert.set(u.join(","),{u,mu});
  }
 }
 return [...cert.values()].sort((a,b)=>a.u.join(",").localeCompare(b.u.join(",")));
}
function verifySimpleRules(result){
 const counts=new Map(result.data.map(({m,E,mu})=>[JSON.stringify([m,E]),mu]));
 function mod(x){return (x%3+3)%3}
 function es(v){return [mod(v.reduce((a,b)=>a+b,0)),mod(v.flatMap((a,i)=>v.slice(i+1).map(b=>a*b)).reduce((a,b)=>a+b,0))]}
 const lists=Array.from({length:7},()=>[]);
 for(let k=0;k<=6;k++){
  function add(start,a){
   if(a.length===k){lists[k].push(a);return}
   for(let n=start;n<3;n++)add(n,[...a,n]);
  }
  add(0,[]);
 }
 let checked=0;
 for(const m of profiles()){
  const sorted=m.filter(Boolean).sort((a,b)=>b-a).join("");
  if(!["51","42","321","3111"].includes(sorted))continue;
  for(const a of lists[m[0]])for(const b of lists[m[1]])for(const c of lists[m[2]])for(const d of lists[m[3]]){
   const E=[a,b,c,d], at=t=>E[m.indexOf(t)];
   let expect,prec=3;
   if(sorted==="51"){
    const [e1,e2]=es(at(5).map(x=>mod(x-at(1)[0])));
    expect=mod(e1-e2)!==0;
   }else if(sorted==="42"){
    const [u,v]=at(2),s=mod(2*(u+v));
    const [e1,e2]=es(at(4).map(x=>mod(x-s)));
    expect=mod(1-e1-e1*e1+e2+(u-v)**2)!==0;
   }else if(sorted==="321"){
    expect=at(2).every(x=>x!==at(1)[0]);
   }else{
    prec=4;expect=new Set(E.filter(x=>x.length===1).map(x=>x[0])).size===3;
   }
   insist((counts.get(JSON.stringify([m,E]))===prec)===expect,"closed rule matches exact stencil");
   checked++;
  }
 }
 return checked;
}

function addD(hist,z,d){
 const out=new Map();
 for(const [g,arr] of Object.entries(hist.exact))if(Number(g)%d===0)
  for(const [key,n] of arr[z])out.set(key,(out.get(key)??0n)+BigInt(n));
 return out;
}
function chooseN(n,k){
 let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n+1-j)/BigInt(j);return b;
}
function layoutCount(key,z){
 if(z===0)return BigInt(120/key.split("").reduce((p,i)=>p*fac[+i],1));
 const k=key.split("").map(Number);
 let n=1;
 for(let a=1;a<=5;a++){const u=k[3*a],v=k[3*a+1],w=k[3*a+2];n*=fac[u+v+w]/(fac[u]*fac[v]*fac[w])}
 return BigInt(n);
}
function burnside(H,d){
 const sum=cycleTypes.reduce((total,{multiplicity},i)=>total+BigInt(multiplicity)*[...addD(H,i,d).values()].reduce((a,b)=>a+b,0n),0n);
 demand(sum%120n===0n,"integral local Burnside count");return sum/120n;
}
function compose(H,J,d=1){
 const m=H.modulus,n=J.modulus,l=m*n/3, h=gcdN(m,d),j=gcdN(n,d), byCycle=[],parts={};
 for(let z=0;z<cycleTypes.length;z++){
  const U=addD(H,z,h),V=addD(J,z,j);let both=0n, prodM=0n;
  for(const [key,count] of U){
   const other=V.get(key);if(other===undefined)continue;
   const t=layoutCount(key,z), number=count*other;
   demand(number%t===0n&&count%t===0n&&other%t===0n,"layout divisibility");
   const add=number/t;both+=add;prodM+=add;
   if(z===0)parts[key]=[count,other,t,add].map(String);
  }
  byCycle.push(both);
 }
 const sum=byCycle.reduce((t,x,i)=>t+x*BigInt(cycleTypes[i].multiplicity),0n);
 demand(sum%120n===0n,"integral joint Burnside count");
 const ot=BigInt(l/d)**5n, mt=chooseN(l/d+4,5);
 return {d,ot:String(ot),mt:String(mt),badOrdered:String(byCycle[0]),badMulti:String(sum/120n),
 complete:sum===0n,byCycle:byCycle.map(String),parts};
}
function toyAudit(){
 const f=(E)=>[E.reduce((a,b)=>a+b*b,0)%4!==1,0],
  g=(E)=>[E.filter(x=>x%3===0).length%2!==1,0];
 const H=buildHistogram(6,f),J=buildHistogram(9,g);
 for(const d of [1,2,3,6,9,18]){
  let b=0, w=0;const result=compose(H,J,d);
  forMultiset(18,E=>{
   if(E.some(x=>x%d))return;
   if(f(E.map(x=>x%6).sort((a,b)=>a-b))[0]||g(E.map(x=>x%9).sort((a,b)=>a-b))[0])return;
   b++;w+=weight(E);
  });
  demand(result.badMulti===String(b)&&result.badOrdered===String(w),"direct CRT count comparison");
 }
}

function failure24(g3,g5){
 const U=new Set();
 forMultiset(24,E=>{
  if(!g3.has(E.map(x=>x%12).sort((a,b)=>a-b).join(","))&&!g5.has(E.map(x=>x%8).sort((a,b)=>a-b).join(",")))U.add(E.join(","));
 });
 return U;
}
const Q=65537, zeta=[1,16,256,4096,65536,65521,65281,61441], inv8=57345;
function digits8(n){return [n&7,(n>>3)&7,(n>>6)&7,(n>>9)&7,(n>>12)&7]}
function code8(v){return v.reduceRight((a,b)=>8*a+b,0)}
function histogramFourier(U){
 const H=new Map(), N=32768, temp=new Uint32Array(8);
 const crt=Array.from({length:3},(_,i)=>Array.from({length:8},(_,j)=>Array.from({length:24},(_,k)=>k).find(k=>k%3===i&&k%8===j)));
 const mul=(a,b)=>a*b%Q;
 for(let a=0;a<=5;a++)for(let b=0;b<=5-a;b++){
  const c=5-a-b,key=a*6+b;
  const residues=[...Array(a).fill(0),...Array(b).fill(1),...Array(c).fill(2)];
  const F=Uint32Array.from({length:N},(_,n)=>Number(U.has([0,...digits8(n).map((u,i)=>crt[residues[i]][u])].sort((a,b)=>a-b).join(","))));
  for(let place=1;place<N;place*=8){
   for(let block=0;block<N;block+=8*place)for(let offset=0;offset<place;offset++){
    const start=block+offset;
    for(let j=0;j<8;j++)temp[j]=F[start+j*place];
    for(let k=0;k<8;k++){
     let t=0;for(let j=0;j<8;j++)t+=temp[j]*zeta[(k*j)&7];
     F[start+k*place]=t%Q;
    }
   }
  }
  const table=new Int32Array(8*N).fill(-1);
  H.set(key,{F,table,residues});
 }
 function count(key,coeff,target){
  const {F,table}=H.get(key), idx=code8(coeff)*8+target;
  let result=table[idx];if(result>=0)return result;
  let x=0;
  for(let k=0;k<8;k++)x+=F[code8(coeff.map(t=>t*k&7))]*zeta[(-k*target)&7];
  result=mul(x%Q,inv8);
  demand(result<=F[0],"exact modular Fourier recovery");
  table[idx]=result;return result;
 }
 return {H,count,crt};
}
function determinantSmall(){
 const rows=Array.from({length:6},()=>new Int16Array(6)), iv=Array(128);
 for(let i=0;i<128;i++){
  const x=2*i+1;let z=1;
  for(let k=1;k<8;k*=2)z=(z*(2-x*z))&255;
  iv[i]=z;
 }
 const val=Array.from({length:256},(_,i)=>i?31-Math.clz32(i&-i):8);
 return function det(cols,bits){
  const mask=(1<<bits)-1;
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)rows[i][j]=cols[j][i]&mask;
  let prod=1,t=0;
  for(let i=0;i<6;i++){
   let b=bits,r=-1,c=-1;
   for(let j=i;j<6&&b;j++)for(let k=i;k<6;k++){
    const w=val[rows[j][k]];if(w<b){b=w;r=j;c=k;if(!w)break}
   }
   t+=b;if(t>=bits||r<0)return 0;
   if(r!==i){const w=rows[r];rows[r]=rows[i];rows[i]=w;prod=-prod}
   if(c!==i){for(const row of rows){const w=row[i];row[i]=row[c];row[c]=w}prod=-prod}
   const pivot=rows[i][i], inv=iv[pivot>>>(b+1)];
   prod=(prod*pivot)&mask;
   for(let j=i+1;j<6;j++){
    const f=((rows[j][i]>>>b)*inv)&mask;
    if(f)for(let k=i+1;k<6;k++)rows[j][k]=(rows[j][k]-f*rows[i][k])&mask;
   }
  }
  return prod&mask;
 };
}
function fourierAudit(F,U){
 let checked=0,seed=31911;
 function rand(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed}
 for(const [key,{residues}] of F.H)for(let rep=0;rep<3;rep++){
  const coeff=Array.from({length:5},()=>rand()>>>29), hist=Array(8).fill(0);
  for(let i=0;i<32768;i++){
   const v=digits8(i), s=[0,...v.map((x,j)=>F.crt[residues[j]][x])].sort((a,b)=>a-b);
   if(U.has(s.join(",")))hist[v.reduce((a,b,j)=>a+b*coeff[j],0)&7]++;
  }
  demand(hist.every((n,b)=>F.count(key,coeff,b)===n),"exact Fourier agrees with explicit 8^5 scan");
  checked++;
 }
 return checked;
}

function refiner(U){
 const F=histogramFourier(U), audit=fourierAudit(F,U), det=determinantSmall(), C=config([2,63,4,0,0]);
 const cols=Array.from({length:63},(_,i)=>C.dir(i,0).map(Number));
 const dirs=Array.from({length:63},(_,i)=>C.dir(i,1).map(Number));
 let old=0,newBad=0,higherBad=0,n=0,raw=0,constants=0;
 const residual128=Array(5).fill(0),residual256=Array(5).fill(0);
 const val=d=>d?31-Math.clz32(d&-d):4;
 function row(E){
  n++;
  const groups=[[],[],[]];for(let j=1;j<=5;j++)groups[E[j]%3].push(j);
  const order=groups.flat(),key=groups[0].length*6+groups[1].length;
  const {F:table}=F.H.get(key), w=weight(E);
  old+=table[0]*w;
  let distinct=1;for(let j=1;j<=5;j++)if(E[j]!==E[j-1])distinct++;
  let rhs=0;
  const d=[0,0,0,0,0,0];
  if(distinct>=5){
   const A=E.map(e=>cols[e]),base=det(A,8);
   demand((base&15)===0,"uncertified residue implies raw zero mod sixteen");
   rhs=base>>>4;
   for(let j=1;j<6;j++){
    const prev=A[j];A[j]=dirs[E[j]];d[j]=det(A,4);A[j]=prev;rhs+=d[j]*E[j];
   }
  }
  const v=order.map(j=>d[j]), tier=Math.min(...v.map(val));
  const left=F.count(key,v.map(a=>a&7),rhs&7);
  newBad+=left*w;residual128[tier]+=left*w;
  if(left!==table[0]&&distinct===6)raw++;
  if(left!==table[0]&&!d.some(Boolean))constants++;
  const more=tier===0?16*left:rhs%2?0:32*F.count(key,v.map(a=>a/2),(rhs/2)&7);
  higherBad+=more*w;residual256[tier]+=more*w;
  if(n%200000===0)notify({n,newBad,higherBad});
 }
 function done(){return {audit,old,newBad,higherBad,baseFailures:n,statesImprovedDistinct:raw,
   constantExclusions:constants,residual128,residual256}}
 return {row,done};
}

function auditAffine(){
 const det=determinantSmall(),C=config([2,63,4,0,0]),dirs=Array.from({length:63},(_,i)=>C.dir(i,1).map(Number));
 const h=H.map(x=>Number(x&255n)),powers=[[1,0,0,0,0,0]];
 for(let i=1;i<=1008;i++){
  const v=powers[i-1],t=v[5];
  powers.push(v.map((_,j)=>((v[j-1]??0)-t*h[j])&255));
 }
 demand(powers[1008].every((x,i)=>x===powers[0][i]),"direct period at mod 256");
 const per=[];function gen(v,A,sign){
  if(!A.length){per.push([v,sign]);return}
  A.forEach((x,i)=>gen([...v,x],A.filter((_,j)=>j!==i),i%2?-sign:sign));
 }
 gen([],[0,1,2,3,4,5],1);
 function leibniz(cols){return per.reduce((a,[p,s])=>a+s*p.reduce((t,x,i)=>(t*cols[i][x])&255,1),0)&255}
 let seed=918331;
 const next=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed};
 for(let k=0;k<2160;k++){
  const r=[0,...Array.from({length:5},()=>next()%63)], q=[0,...Array.from({length:5},()=>next()>>>28)];
  if(k%3===0)r[2]=r[1];
  if(k%7===0)r[3]=r[1];
  const A=r.map(x=>powers[x]), base=det(A,8);
  demand(base===leibniz(A),"base pivot equals raw permutation determinant");
  let b=base;
  for(let j=1;j<6;j++){
   const old=A[j];A[j]=dirs[r[j]];
   b+=16*q[j]*det(A,4);
   A[j]=old;
  }
  demand((b&255)===leibniz(r.map((x,j)=>powers[x+63*q[j]])),"affine CRT digit expansion");
 }
 return 2160;
}
function summarize(union, refine){
 const cycles=union.byCycle.map(BigInt), volumes=[];
 for(const [level,M,bad] of [[0,504,refine.newBad],[1,1008,refine.higherBad]]){
  const den=BigInt(M)**5n, un=chooseN(M+4,5);
  const sum=cycles.reduce((z,x,i)=>i===0?z:z+x*BigInt(cycleTypes[i].multiplicity)
   *2n**BigInt(level*cycleTypes[i].parts.length),BigInt(bad));
  demand(sum%120n===0n,"anchored Burnside after raw determinant test");
  volumes.push({M,ordered:String(den),passOrdered:String(den-BigInt(bad)),multi:String(un),passMulti:String(un-sum/120n)});
 }
 return volumes;
}

if (require.main === module) {
demand(auditAffine()===2160,"independent exact affine replay");
toyAudit();
const g3=new Set(listAll(universal(5,profiles())).map(({u})=>u.join(","))),g5=build5();
const U=failure24(g3,g5), hist35=buildHistogram(24,E=>[!U.has(E.join(",")),0]);
demand(g3.size===6310&&g5.size===488&&hist35.bad===19036&&hist35.orderedBad===1584972,"known mod-24 input");
if(process.argv.includes("--audit-only")){
 demand(fourierAudit(histogramFourier(U),U)===63,"every template checked");
 text({audit:"passed"}); 
}else{
 const test=classify2(), lift=refiner(U);
 const hist2=buildHistogram(63,E=>{const x=test(E);if(!x[0])lift.row(E);return x;});
 const out=lift.done(), original=compose(hist2,hist35,1);
 demand(hist2.yes.join(",")==="0,1,284,16305,320984,2379690,5866242"&&hist2.orderedBad===104379808,"prior mod-63 test counts");
 demand(burnside(hist2,1)===BigInt(hist2.bad)&&burnside(hist35,1)===BigInt(hist35.bad),"Burnside individual check");
 demand(original.badOrdered==="710037735372"&&original.badMulti==="6068146428"&&out.old===710037735372,"base CRT counts");
 demand(out.newBad===304060553532&&out.higherBad===7517901354624,"refinement totals");
 text({original,refinement:out,coverage:summarize(original,out)});
 if(process.argv.includes("--powers"))text(Array.from({length:504},(_,i)=>i+1).filter(x=>504%x===0).map(d=>compose(hist2,hist35,d)));
}


}
module.exports = {H, classify2, build5, universal, profiles, listAll};
