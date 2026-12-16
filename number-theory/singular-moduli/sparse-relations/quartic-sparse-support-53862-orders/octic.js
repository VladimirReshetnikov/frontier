// Exact supplementary certificate for all 208 class-number-eight orders.
"use strict";

function reduced(D){
 const forms=[];
 for(let a=1;3*a*a<=D;a++)for(let b=-a;b<=a;b++){
  if((b*b+D)%(4*a))continue;const c=(b*b+D)/(4*a);
  if(c<a||(b<0&&(a===c||b===-a)))continue;
  const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
  if(gcd(gcd(a,b),c)===1)forms.push([a,b,c]);
 }
 return forms;
}



const precision=4096n, unit=1n<<precision;
function need(ok,msg){if(!ok)throw Error(msg);}
function floorDiv(n,d){
 need(d>0n,"positive denominator");
 const q=n/d;return n<0n&&n%d!==0n?q-1n:q;
}
const ceilDiv=(n,d)=>-floorDiv(-n,d);
const I=n=>[BigInt(n)*unit,BigInt(n)*unit];
const frac=(n,d)=>[floorDiv(BigInt(n)*unit,BigInt(d)),ceilDiv(BigInt(n)*unit,BigInt(d))];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const neg=a=>[-a[1],-a[0]];
const sub=(a,b)=>add(a,neg(b));
const mulN=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n];
const divN=(a,n)=>[floorDiv(a[0],n),ceilDiv(a[1],n)];
function mul(a,b){
 const t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];
 let low=t[0],high=t[0];
 for(const v of t){if(v<low)low=v;if(v>high)high=v;}
 return [floorDiv(low,unit),ceilDiv(high,unit)];
}
function rec(a){
 need(a[0]>0n,"positive reciprocal");
 return [floorDiv(unit*unit,a[1]),ceilDiv(unit*unit,a[0])];
}
function ratio(a,b){
 need(a[0]>=0n&&b[0]>0n,"positive quotient");
 return [floorDiv(unit*a[0],b[1]),ceilDiv(unit*a[1],b[0])];
}
function widen(a,eps){need(eps[1]>=0n,"nonnegative error");return [a[0]-eps[1],a[1]+eps[1]];}
function sqrtInt(x){
 need(x>=0n,"nonnegative integer");
 if(x<2n)return x;
 let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));
 for(;;){const b=(a+x/a)/2n;if(b>=a)return a;a=b;}
}
function sqr(a){
 if(a[0]>=0n)return [floorDiv(a[0]*a[0],unit),ceilDiv(a[1]*a[1],unit)];
 if(a[1]<=0n)return sqr(neg(a));
 const n=-a[0]>a[1]?-a[0]:a[1];return [0n,ceilDiv(n*n,unit)];
}
function sqrt(a){return [sqrtInt(a[0]*unit),sqrtInt(a[1]*unit)+1n];}
const cadd=(z,w)=>[add(z[0],w[0]),add(z[1],w[1])];
const cneg=z=>[neg(z[0]),neg(z[1])];
const cconj=z=>[z[0],neg(z[1])];
const cmul=(z,w)=>[sub(mul(z[0],w[0]),mul(z[1],w[1])),add(mul(z[0],w[1]),mul(z[1],w[0]))];
const cscale=(z,a)=>[mul(z[0],a),mul(z[1],a)];
const cnorm=z=>sqrt(add(sqr(z[0]),sqr(z[1])));
const cexact=(x,y=0)=>[I(x),I(y)];
function atanInv(t){
 let sum=I(0),p=t;
 for(let k=0;k<720;k++,p*=t*t){
  const a=frac(1n,BigInt(2*k+1)*p);
  sum=add(sum,k%2?neg(a):a);
 }
 return widen(sum,frac(1n,1441n*p));
}
const pi=sub(mulN(atanInv(5n),16n),mulN(atanInv(239n),4n));
function realExp(x){
 const a=divN(x,8192n);need(a[0]>=0n&&a[1]<=unit,"exp series on [0,1]");
 let z=I(1),t=z;
 for(let k=1;k<=600;k++){t=divN(mul(t,a),BigInt(k));z=add(z,t);}
 t=divN(mul(t,a),601n);
 z=[z[0],z[1]+2n*t[1]];
 for(let j=0;j<13;j++)z=sqr(z);
 return z;
}
function phase(a,b){
 if(b===0)return cexact(1);
 if(b===a)return cexact(-1);
 const x=divN(mulN(pi,BigInt(b)),BigInt(a));
 need(x[0]>=0n&&x[1]<4n*unit,"phase series on [0,4]");
 let z=cexact(1),t=I(1);
 for(let k=1;k<=600;k++){
  t=divN(mul(t,x),BigInt(k));
  const i=k%2;
  z[i]=add(z[i],k%4>1?neg(t):t);
 }
 const eps=mulN(divN(mul(t,x),601n),2n);
 return z.map(w=>widen(w,eps));
}
function pow(a,k){
 let p=I(1);
 while(k){if(k%2)p=mul(p,a);a=sqr(a);k=Math.floor(k/2);}
 return p;
}
function cpow(a,k){
 let p=cexact(1);
 while(k){if(k%2)p=cmul(p,a);a=cmul(a,a);k=Math.floor(k/2);}
 return p;
}
function permutations(n){
 const all=[];
 function visit(p,inv){
  if(p.length===n){all.push({p,sign:inv%2?-1:1});return;}
  for(let i=0;i<n;i++)if(!p.includes(i))visit([...p,i],inv+p.filter(j=>j>i).length);
 }
 visit([],0);
 return all;
}
const permutations4=permutations(4);
function tail(m,gaps){
 let sum=I(0);
 for(const {p} of permutations4.slice(1)){
  let term=I(1);
  for(let k=0;k<3;k++){
   const first=p.slice(0,k+1).sort((a,b)=>a-b);
   for(let i=0;i<=k;i++)if(first[i]>i)term=mul(term,pow(ratio(m[i],m[first[i]]),gaps[k]));
  }
  sum=add(sum,term);
 }
 return sum;
}
function factors(n){
 const out=[];
 for(let p=2;p*p<=n;p++)if(n%p===0){
  let a=0;do{n/=p;a++;}while(n%p===0);
  out.push([p,a]);
 }
 if(n>1)out.push([n,1]);
 return out;
}
function modN(a,p){return (a%p+p)%p;}
function squarefree(n){return factors(n).every(([,a])=>a===1);}
function fundamental(D){
 return (modN(-D,4)===1&&squarefree(D))||
        (D%4===0&&[2,3].includes(modN(-D/4,4))&&squarefree(D/4));
}
function character(D,p){
 const residue=modN(D,p);if(residue===0)return 0;
 if(p===2)return [1,7].includes(modN(D,8))?1:-1;
 let k=(p-1)/2,x=residue,r=1;
 while(k){if(k%2)r=r*x%p;x=x*x%p;k=Math.floor(k/2);}
 return r===1?1:-1;
}
function divideComplex(z,w){
 const d=add(sqr(w[0]),sqr(w[1]));
 need(d[0]>0n,"nonzero complex denominator");
 return cmul(z,cconj(w)).map(a=>{
  const q=[floorDiv(unit*a[0],d[0]),floorDiv(unit*a[0],d[1])],
        r=[ceilDiv(unit*a[1],d[0]),ceilDiv(unit*a[1],d[1])];
  return [q[0]<q[1]?q[0]:q[1],r[0]>r[1]?r[0]:r[1]];
 });
}
const complexRec=z=>divideComplex(cexact(1),z);
function complexWiden(z,error){return z.map(t=>widen(t,error));}
function qProductJ(D,a,b){
 const x=divN(mul(pi,sqrt(I(D))),BigInt(a)),r=realExp(x),inverse=rec(r),u=phase(a,b);
 const q=cscale(u,inverse),N=384;
 let p=cexact(1),qn=p,e4=p;
 for(let n=1;n<=N;n++){
  qn=cmul(qn,q);
  let divsum=0;
  for(let d=1;d<=n;d++)if(n%d===0)divsum+=d**3;
  e4=cadd(e4,cscale(qn,I(240*divsum)));
  p=cmul(p,cadd(cexact(1),cneg(qn)));
 }
 e4=complexWiden(e4,mulN(pow(inverse,N+1),960n*BigInt(N+1)**3n));
 const pTail=complexWiden(cexact(1),mulN(pow(inverse,N+1),4n));
 p=cmul(p,pTail);
 return cmul(cscale(cconj(u),r),cmul(cpow(e4,3),complexRec(cpow(p,24))));
}

function realForm([a,b,c]){return b===0||a===b||a===c;}
function quartetData(D){
 const F=reduced(D).filter(a=>a[1]>=0),R=F.filter(realForm),C=F.filter(a=>!realForm(a));
 need(R.length===2,"two real roots "+D);
 return {R,C};
}


function allTargetOrders(targets){
 const B=Math.max(...targets.map(t=>t[1]));
 const fund=new Uint8Array(B+1),counts=new Uint32Array(B+1);
 for(let D=3;D<=B;D++)fund[D]=+fundamental(D);
 const gcd=(a,b)=>{while(b){const t=a%b;a=b;b=t;}return a;};
 for(let a=1;3*a*a<=B;a++)for(let b=0;b<=a;b++){
  const cap=Math.floor((B+b*b)/(4*a)),ab=gcd(a,b);
  for(let c=a;c<=cap;c++){
   const D=4*a*c-b*b;
   if(fund[D]&&gcd(ab,c)===1)counts[D]+=b===0||b===a||a===c?1:2;
  }
 }
 return targets.map(([h,baseBound,expected,expectedOrders])=>{
  const phiLimit=3*h,maxF=2*phiLimit**2,fs=[];
  for(let f=1;f<=maxF;f++){
   const F=factors(f),phi=F.reduce((a,[p,k])=>a*p**(k-1)*(p-1),1);
   if(phi<=phiLimit)fs.push({f,F});
  }
  const orders=[],baseCounts=Array(h+1).fill(0);
  for(let D=3;D<=baseBound;D++)if(fund[D]){
   const c=counts[D];need(c>0,"fundamental class count");
   if(c>h)continue;baseCounts[c]++;
   if(h%c)continue;
   for(const {f,F} of fs){
    const i=f===1?1:(D===3?3:D===4?2:1);
    const n=F.reduce((a,[p,k])=>a*p**(k-1)*(p-character(-D,p)),c);
    need(n%i===0,"ring class number integrality");
    if(n===h*i){
     const d=D*f*f;
     need(Number.isSafeInteger(d),"order discriminant exactly representable");
     orders.push(d);
    }
   }
  }
  orders.sort((a,b)=>a-b);
  need(new Set(orders).size===orders.length&&baseCounts[h]===expected,"complete unique order list");
  return {h,orders,baseCounts,conductors:fs.length,maxOrder:orders.at(-1)};
 });
}


function egcd(a,b){
 let x=1n,y=0n,z=0n,w=1n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[x,z]=[z,x-q*z];[y,w]=[w,y-q*w];}
 return [a,x,y];
}
const modBig=(n,m)=>(n%m+m)%m;
function canonicalForm(A,B,D){
 for(;;){
  const b=B-2n*A*floorDiv(B+A,2n*A);
  const C=(b*b+BigInt(D))/(4n*A);B=b;
  if(C<A){[A,B]=[C,-B];continue;}
  if(B<0n&&(B===-A||A===C))B=-B;
  return [A,B,C].map(Number);
 }
}
function oppositeForm(form,twist,D){
 const [a,b,c]=form.map(BigInt),[A,B]=twist.map(BigInt);
 const Q=(u,v)=>a*u*u+b*u*v+c*v*v;
 let u=0n,v=0n,m=1n;
 for(const [f] of factors(Number(A))){
  const p=BigInt(f),[x,y]=[[1n,0n],[0n,1n],[1n,1n]].find(([x,y])=>Q(x,y)%p!==0n);
  const inv=egcd(m,p)[1];
  u+=m*modBig((x-u)*inv,p);
  v+=m*modBig((y-v)*inv,p);
  m*=p;
 }
 if(u===0n&&v===0n)u=1n;
 let [g]=egcd(u,v);u/=g;v/=g;
 const [,t,w0]=egcd(u,v),w=-w0,a1=Q(u,v),b1=2n*a*u*w+b*(u*t+v*w)+2n*c*v*t;
 const [gcd,inv]=egcd(a1,A);
 need(gcd===1n&&(B-b1)%2n===0n,"coprime Gauss composition");
 const C0=a1*A,B0=b1+2n*a1*modBig(((B-b1)/2n)*inv,A);
 need((B0*B0+BigInt(D))%(4n*C0)===0n,"composed discriminant congruence");
 return canonicalForm(C0,B0,D);
}

function exactPoly20(D){
 let G=[I(1)];
 function step(f){
  const g=Array(G.length+f.length-1).fill(I(0));
  for(let i=0;i<G.length;i++)for(let j=0;j<f.length;j++)g[i+j]=add(g[i+j],mul(G[i],f[j]));
  G=g;
 }
 for(const F of reduced(D)){
  const [a,b]=F;
  if(b<0)continue;
  const z=qProductJ(D,a,b);
  if(realForm(F))step([neg(z[0]),I(1)]);
  else step([add(sqr(z[0]),sqr(z[1])),mulN(z[0],-2n),I(1)]);
 }
 return G.map(([l,u])=>{
  const p=ceilDiv(l,unit),q=floorDiv(u,unit);
  need(p===q,"class polynomial coefficient unique at "+D);
  return p;
 });
}
function valuation20(x,p){
 if(x===0n)return 1000000;
 let v=0;
 while(x%p===0n){x/=p;v++;}
 return v;
}
function shifted20(G,P,U){
 const H=Array(G.length).fill(0n),p=P;
 for(let i=0;i<G.length;i++){
  const b=G[i]*p**BigInt(i);let bin=1n;
  for(let j=0;j<=i;j++){
   H[j]+=b*bin*U**BigInt(i-j);
   if(j<i)bin=bin*BigInt(i-j)/BigInt(j+1);
  }
 }
 return H;
}


function classTable20(D,h){
 const F=reduced(D),ids=new Map(F.map((f,i)=>[f.join(","),i]));
 need(F.length===h,"reduced class size");
 function mul(i,j){
  const k=ids.get(oppositeForm(F[i],F[j],D).join(","));
  need(k!==undefined,"composition lands in reduced list");
  return k;
 }
 const seen=new Set([0]),queue=[0],parent=Array(h),step=Array(h),perms=[];
 while(queue.length<h){
  const g=F.findIndex((_,i)=>!seen.has(i)),p=F.map((_,i)=>mul(g,i));perms.push(p);
  need(new Set(p).size===h,"generator translation permutes reduced forms");
  for(let j=0;j<queue.length;j++)for(let n=0;n<perms.length;n++){
   const a=queue[j],b=perms[n][a];
   if(seen.has(b))continue;
   seen.add(b);queue.push(b);parent[b]=a;step[b]=n;
  }
 }
 const P=F.map((_,i)=>{
  const a=Array(h);a[0]=i;
  for(const b of queue.slice(1))a[b]=perms[step[b]][a[parent[b]]];
  return a;
 });
 const inverse=P.map(r=>r.indexOf(0));
 need(inverse.every(x=>x>=0)&&P.every((r,i)=>r.every((v,j)=>v===P[j][i])),
      "commutative group table");
 return {F,P,inverse,generators:perms.length};
}
function shapes20(P,inverse){
 const T=P[0].filter(i=>P[i][i]===0&&i),orbits=new Map();
 for(const t of T)for(let i=1;i<P.length;i++)if(i!==t){
  const W=[0,t,i,P[t][i]];
  let min=W.slice().sort((a,b)=>a-b).join(",");
  for(const a of W.slice(1)){
   const k=W.map(j=>P[inverse[a]][j]).sort((u,v)=>u-v).join(",");
   if(k<min)min=k;
  }
  orbits.set(min,min.split(",").map(Number));
 }
 return [...orbits.values()];
}

function disk20(D){
 for(const p of [7,13])if(D%(p*p)!==0&&character(-D,p)!==1)return p;
 return 0;
}


function signedRoots20(D,F){
 const cache=new Map();
 return F.map(([a,b])=>{
  const key=a+","+Math.abs(b);
  if(!cache.has(key))cache.set(key,qProductJ(D,a,Math.abs(b)));
  return b<0?cconj(cache.get(key)):cache.get(key);
 });
}


function intervalsForOrbit20(D,F){
 let G=[cexact(1)];
 for(const [a,b] of F){
  const w=qProductJ(D,a,Math.abs(b)),z=b<0?cconj(w):w,f=[cneg(z),cexact(1)];
  const C=Array.from({length:G.length+1},()=>cexact(0));
  for(let i=0;i<G.length;i++)for(let j=0;j<=1;j++)C[i+j]=cadd(C[i+j],cmul(G[i],f[j]));
  G=C;
 }
 need(G.every(z=>z[1][0]<=0n&&z[1][1]>=0n),"orbit has real coefficients");
 return G.map(z=>z[0]);
}
function exactQuadParts20(D,A,B,H){
 const x=intervalsForOrbit20(D,A),y=intervalsForOrbit20(D,B),possible=[];
 const Z=[0n,0n],U=[1n,0n],n=x.length-1;
 for(const d of [2,3,6]){
  const R=BigInt(d),S=sqrt(I(d)),Q=(u,v)=>[u[0]*v[0]+R*u[1]*v[1],u[0]*v[1]+u[1]*v[0]];
  function nearest(a){const l=ceilDiv(a[0],unit),r=floorDiv(a[1],unit);return l===r?l:null;}
  const p=x.map((a,i)=>[nearest(divN(add(a,y[i]),2n)),
      nearest(mul(divN(sub(a,y[i]),2n),rec(S)))]);
  if(p.some(c=>c.includes(null)))continue;
  const q=p.map(([a,b])=>[a,-b]),G=Array.from({length:2*n+1},()=>Array.from(Z));
  for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){
   const z=Q(p[i],q[j]);G[i+j][0]+=z[0];G[i+j][1]+=z[1];
  }
  if(G.every((c,i)=>c[0]===H[i]&&c[1]===0n))possible.push({d,p,q});
 }
 need(possible.length===1,"unique quadratic field for orbit");
 return possible[0];
}

function certifyQuadraticFactor20(D,W,J,P,d,p,rN,rD){
 const realsqrt=sqrt(I(d)),C=P.map(([a,b])=>[add(I(a),mulN(realsqrt,-b)),I(0)]);
 for(const i of W){
  let w=cexact(0);
  for(const c of C.slice().reverse())w=cadd(cmul(w,J[i]),c);
  need(w.some(q=>q[0]>0n||q[1]<0n),"complementary factor excludes chosen root "+D);
 }
 const rad=BigInt(d),addQ=(a,b)=>[a[0]+b[0],a[1]+b[1]],
   mulQ=(a,b)=>[a[0]*b[0]+rad*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],
   scale=(a,m)=>a.map(x=>m*x);
 const powQ=(a,n)=>{let z=[1n,0n];for(let i=0;i<n;i++)z=mulQ(z,a);return z;};
 const mean=scale(P[3],-1n),coeff=Array.from({length:5},()=>[0n,0n]);
 for(let i=0;i<5;i++){
  const x=scale(mulQ(P[i],powQ(mean,i)),4n**BigInt(4-i));let bin=1n;
  for(let j=0;j<=i;j++){
   coeff[j]=addQ(coeff[j],scale(x,bin));
   if(j<i)bin=bin*BigInt(i-j)/BigInt(j+1);
  }
 }
 const prime=BigInt(p),first=Array.from({length:p},(_,i)=>i).find(i=>(i*i-d)%p===0),s=BigInt(first);
 const inv=BigInt(Array.from({length:p},(_,i)=>i).find(i=>(2*i*first)%p===1));
 let a=s,pi=prime;
 for(let k=1;k<40;k++){a+=pi*modBig(((rad-a*a)/pi)*inv,prime);pi*=prime;}
 for(const x of [a,-a]){
  const V=q=>Math.min(40,valuation20(q[0]+x*q[1],prime)),v=V(mean),depths=coeff.slice(0,4).map(q=>V(q)-4*v);
  if(v<40&&depths.every((z,i)=>z*rD>=rN*(4-i)))return {d,p,sqrtResidue:Number(modBig(x,prime)),depths,r:[rN,rD]};
 }
 throw Error("no local split embedding yields a quartic disk for "+D);
}


const witnesses=[[248,2,6,5,5,2],[264,2,6,5,3,1],[272,17,0,8,1,2],[276,2,6,7,3,1],[360,2,6,5,7,2],[376,2,6,5,5,2],[612,2,6,3,3,1],[640,3,3,1,2,1],[712,2,6,5,5,2],[784,3,3,1,2,1],[880,3,3,1,2,1],[979,3,3,1,2,1],[1195,3,3,1,2,1],[1252,2,6,3,3,1],[1312,3,3,1,2,1],[1587,3,3,2,2,1],[1795,3,3,1,2,1],[2107,3,3,1,2,1],[2323,3,3,1,2,1],[3883,3,3,1,2,1]];
function h8(){
 const [{orders}]=allTargetOrders([[8,6307,131,208]]);
 need(orders.length===208,"all 208 octic orders");
 const leftover=orders.filter(D=>!disk20(D)),covered=witnesses.map(row=>row[0]).concat(768).sort((a,b)=>a-b);
 need(leftover.join(",")===covered.join(","),"local reduction leaves exactly these 21 orders");
 for(const [D,p,v,u,rN,rD] of witnesses){
  const H=exactPoly20(D),P=BigInt(p),G=shifted20(H,P**BigInt(v),BigInt(u));
  const kN=p===2?2:1,kD=p===2||p===3?1:p-3;
  need(rN*kD>kN*rD,"depth is above the factorial threshold");
  for(let i=0;i<8;i++)need((valuation20(G[i],P)-8*v)*rD>=rN*(8-i),"all octic roots in one disk");
  console.log(JSON.stringify({D,p,v,u,r:[rN,rD]}));
 }
 const D=768,H=exactPoly20(D),{F,P,inverse}=classTable20(D,8),J=signedRoots20(D,F),M=J.map(cnorm),left=[];
 for(const W of shapes20(P,inverse)){
  let found=false;
  for(let t=0;t<P.length;t++){
   const m=W.map(j=>M[P[t][j]]).sort((a,b)=>a[0]<b[0]?-1:1);
   if(m.some((x,i)=>i&&x[0]<=m[i-1][1]))continue;
   if(tail(m,[1,1,1])[1]<unit){found=true;break;}
  }
  if(!found)left.push(W.join(","));
 }
 need(left.join("|")==="0,2,3,4|0,2,6,7","three archimedean charts and two remaining octic orbits");
 const last=[];
 for(const [W,p,r] of [[[0,2,3,4],17,1],[[0,2,6,7],11,2]]){
  const A=W.map(i=>F[i]),B=F.filter((_,i)=>!W.includes(i));
  const Q=exactQuadParts20(D,A,B,H);
  last.push(certifyQuadraticFactor20(D,W,J,Q.p,Q.d,p,r,1));
 }
 console.log(JSON.stringify({orders:orders.length,global:187,extraDisks:20,
                             octic768:{archimedean:3,last}}));
}
h8();
