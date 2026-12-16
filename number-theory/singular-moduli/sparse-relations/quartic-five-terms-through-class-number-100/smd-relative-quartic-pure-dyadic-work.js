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



const precision=8192n, unit=1n<<precision;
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
 for(let k=0;k<1250;k++,p*=t*t){
  const a=frac(1n,BigInt(2*k+1)*p);
  sum=add(sum,k%2?neg(a):a);
 }
 return widen(sum,frac(1n,2501n*p));
}
const pi=sub(mulN(atanInv(5n),16n),mulN(atanInv(239n),4n));
function realExp(x){
 const a=divN(x,8192n);need(a[0]>=0n&&a[1]<=unit,"exp series on [0,1]");
 let z=I(1),t=z;
 for(let k=1;k<=940;k++){t=divN(mul(t,a),BigInt(k));z=add(z,t);}
 t=divN(mul(t,a),941n);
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
 for(let k=1;k<=940;k++){
  t=divN(mul(t,x),BigInt(k));
  const i=k%2;
  z[i]=add(z[i],k%4>1?neg(t):t);
 }
 const eps=mulN(divN(mul(t,x),941n),2n);
 return z.map(w=>widen(w,eps));
}
function jCoefficients(N){
 const f=Array(N+1).fill(0n);f[0]=1n;
 for(let d=1;d<=N;d++)for(let k=d;k<=N;k+=d)f[k]+=240n*BigInt(d)**3n;
 function mulSeries(a,b){
  const out=Array(N+1).fill(0n);
  for(let i=0;i<=N;i++)if(a[i])for(let j=0;i+j<=N;j++)if(b[j])out[i+j]+=a[i]*b[j];
  return out;
 }
 let q=mulSeries(f,mulSeries(f,f));
 for(let d=1;d<=N;d++){
  const factor=Array(N+1).fill(0n);factor[0]=1n;
  let c=1n;for(let k=1;d*k<=N;k++){c=c*BigInt(23+k)/BigInt(k);factor[d*k]=c;}
  q=mulSeries(q,factor);
 }
 need(q.slice(0,6).join(",")==="1,744,196884,21493760,864299970,20245856256","known q coefficients");
 return q;
}
const seriesDepth=96, series=jCoefficients(seriesDepth);
function intervalJ(D,a,b){
 const x=divN(mul(pi,sqrt(I(D))),BigInt(a));
 const r=realExp(x),mag=rec(r),u=phase(a,b);
 need(mag[1]*200n<unit,"q magnitude < 1/200");
 const q=cscale(u,mag),principal=cscale(cconj(u),r);
 let acc=cexact(series[seriesDepth]);
 for(let k=seriesDepth-1;k>=1;k--)acc=cadd(cmul(acc,q),cexact(series[k]));
 const err=frac(25600n,1n<<BigInt(seriesDepth));
 const j=cadd(principal,acc).map(t=>widen(t,err));
 return {j,abs:cnorm(j),a,b};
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
 const q=cscale(u,inverse),N=820;
 let p=cexact(1),qn=p,e4=p;
 for(let n=1;n<=N;n++){
  qn=cmul(qn,q);
  let divsum=0;
  for(let d=1;d<=n;d++)if(n%d===0)divsum+=d**3;
  e4=cadd(e4,cscale(qn,I(240*divsum)));
  p=cmul(p,cadd(cexact(1),cneg(qn)));
 }
 const geometric=mulN(inverse,16n);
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
function pAdicAll20(G){
 const primes=Array.from({length:250},(_,i)=>i+2).filter(p=>factors(p).length===1&&factors(p)[0][1]===1);
 let hits=[];
 for(const p of primes){
  const P=BigInt(p),n=G.length-1,v=valuation20(G[0],P)/n;
  if(!Number.isInteger(v))continue;
  const pV=P**BigInt(v),depth=p===2?[2,1]:p===3?[4,7]:[1,p-3];
  const q=p===2?32:p;
  for(let u=1;u<q;u++)if(u%p){
   const H=shifted20(G,pV,BigInt(u));
   let r=Infinity;
   for(let j=0;j<n;j++)r=Math.min(r,(valuation20(H[j],P)-v*n)/(n-j));
   if(r>depth[0]/depth[1]){hits.push({p,v,u,r,cut:depth});break;}
  }
 }
 return hits;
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
function shapes20(P,inverse,wantTall=false){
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
function allV2Two20(){
 return [[12,17803,206],[20,58507,350],[28,126043,457],[36,217627,668],[44,319867,691],
 [52,439147,770],[60,662803,1302],[68,819163,976],[76,1086187,1075],
 [84,1225387,1715],[92,1452067,1248],[100,1856563,1736]];
}


function orbitPoly20(indices,J){
 let P=[cexact(1)];
 for(const i of indices){
  const r=J[i],Q=Array.from({length:P.length+1},()=>cexact(0));
  for(let j=0;j<P.length;j++){Q[j]=cadd(Q[j],cmul(P[j],cneg(r)));Q[j+1]=cadd(Q[j+1],P[j]);}
  P=Q;
 }
 return P;
}
function cscaleN(z,n){return z.map(a=>mulN(a,BigInt(n)));}
function meanData20(W,J){
 const G=orbitPoly20(W,J),m=cneg(G[3]),rows=[];
 for(let j=0;j<=2;j++){
  let Q=cexact(0),bin=1;
  for(let i=j;i<=4;i++){
   Q=cadd(Q,cscaleN(cmul(G[i],cpow(m,i-j)),bin*4**(4-i)));
   bin=bin*(i+1)/(i+1-j);
  }
  rows.push([cneg(Q),cpow(m,4-j)]);
 }
 return rows;
}
function productFactors20(factors,D){
 let G=[cexact(1)];
 for(const [a,b] of factors){
  const Q=Array.from({length:G.length+1},()=>cexact(0));
  for(let j=0;j<G.length;j++){Q[j]=cadd(Q[j],cmul(a,G[j]));Q[j+1]=cadd(Q[j+1],cmul(b,G[j]));}
  G=Q;
 }
 return G.map(([a,b])=>{
  const l=ceilDiv(a[0],unit),u=floorDiv(a[1],unit);
  need(l===u&&b[0]<=0n&&b[1]>=0n,"integer norm coefficient in "+D);
  return l;
 });
}
function normPolys20(D,W,P,J){
 const charts=new Map();
 for(let i=0;i<P.length;i++){
  const w=W.map(j=>P[i][j]).sort((a,b)=>a-b),k=w.join(",");
  charts.set(k,w);
 }
 const all=[...charts.values()].map(w=>meanData20(w,J));
 return [0,1,2].map(j=>productFactors20(all.map(row=>row[j]),D));
}
function countBelow20(G,p,kN,kD) {
 const hull=[],n=G.length-1;
 for(let i=0;i<=n;i++)if(G[i]){
  const u=[i,valuation20(G[i],p)];
  while(hull.length>=2){
   const [a,b]=hull.slice(-2);
   if((b[1]-a[1])*(u[0]-b[0])<(u[1]-b[1])*(b[0]-a[0]))break;
   hull.pop();
  }
  hull.push(u);
 }
 need(hull.length>0&&hull.at(-1)[0]===n,"norm leading coefficient");
 let nBad=0;
 for(let i=1;i<hull.length;i++){
  const a=hull[i-1],b=hull[i],m=b[0]-a[0];
  if((a[1]-b[1])*kD<=kN*m)nBad+=m;
 }
 return nBad;
}
function inspectNorm20(G){
 const primes=Array.from({length:250},(_,i)=>i+2).filter(p=>factors(p).length===1&&factors(p)[0][1]===1);
 const n=G[0].length-1,best=[];
 for(const p of primes){
  const [a,b]=p===2?[2,1]:p===3?[4,7]:[1,p-3],N=BigInt(p);
  const bad=G.map((g,i)=>countBelow20(g,N,a*(4-i),b)),count=bad.reduce((x,y)=>x+y);
  if(count<n)return {p,charts:n,bad};
  if(count<2*n)best.push({p,charts:n,bad});
 }
 return {best};
}
function allRootIntervals20(D,F){
 const J=new Map();
 return F.map(([a,b])=>{
  const k=a+","+Math.abs(b);
  if(!J.has(k))J.set(k,qProductJ(D,a,Math.abs(b)));
  return b<0?cconj(J.get(k)):J.get(k);
 });
}


function jointPolynomial20(D,W,P,J){
 const charts=new Map();
 for(let i=0;i<P.length;i++){
  const w=W.map(j=>P[i][j]).sort((a,b)=>a-b);charts.set(w.join(","),w);
 }
 let M=[[cexact(1)]];
 for(const w of charts.values()){
  const data=meanData20(w,J),h=orbitPoly20(w,J),u=cneg(h[3]),A=cpow(u,4),
        terms=data.map(([c],j)=>cmul(c,cpow(u,j)));
  const N=Array.from({length:M.length+1},(_,i)=>Array.from({length:2*(M.length+1-i)+1},()=>cexact(0)));
  for(let i=0;i<M.length;i++)for(let j=0;j<M[i].length;j++){
   const y=M[i][j];N[i+1][j]=cadd(N[i+1][j],cmul(y,A));
   for(let q=0;q<3;q++)N[i][j+q]=cadd(N[i][j+q],cmul(y,terms[q]));
  }
  M=N;
 }
 return M.map(row=>row.map(([a,b])=>{
  const l=ceilDiv(a[0],unit),u=floorDiv(a[1],unit);
  need(l===u&&b[0]<=0n&&b[1]>=0n,"integer joint norm coefficient at "+D);
  return l;
 }));
}
function jointPrime20(M){
 const primes=Array.from({length:250},(_,i)=>i+2).filter(p=>factors(p).length===1&&factors(p)[0][1]===1);
 const n=M.length-1,notes=[];
 for(const p of primes){
  const [a,b]=p===2?[2,1]:p===3?[4,7]:[1,p-3],P=BigInt(p),v=[];
  for(let i=0;i<=n;i++){
   let m=Infinity;
   for(let j=0;j<M[i].length;j++)if(M[i][j])m=Math.min(m,b*valuation20(M[i][j],P)+a*j);
   v.push(m);
  }
  const hull=[];
  for(let i=0;i<=n;i++)if(v[i]!==Infinity){
   const u=[i,v[i]];
   while(hull.length>=2){
    const [a,b]=hull.slice(-2);
    if((b[1]-a[1])*(u[0]-b[0])<(u[1]-b[1])*(b[0]-a[0]))break;
    hull.pop();
   }
   hull.push(u);
  }
  need(hull.length>0&&hull.at(-1)[0]===n,"joint norm leading coefficient");
  let nBad=0;
  for(let i=1;i<hull.length;i++){
   const A=hull[i-1],B=hull[i],m=B[0]-A[0];
   if(A[1]-B[1]<=4*a*m)nBad+=m;
  }
  if(nBad<n)return {p,good:n-nBad,n,hull};
 }
 return null;
}

function firstCutoff(m,k,cap=2048){
 const pass=x=>{
  const g=[1,1,1];g[k]=x;return tail(m,g)[1]<unit;
 };
 let hi=2,lo=1;
 while(hi<=cap&&!pass(hi)){lo=hi;hi*=2;}
 if(hi>cap)return null;
 while(hi-lo>1){const x=(lo+hi)>>1;if(pass(x))hi=x;else lo=x;}
 return hi;
}
function smallRelative(a,b,c,A,B,threshold,audit=false){
 const quotient=divideComplex;
 const x=quotient(a,b),y=quotient(b,c),z=cmul(x,y),one=cexact(1);
 const diff=(s,t)=>cadd(s,cneg(t)),max=A+B;
 function powers(q){
  const out=[one,q];
  for(let i=2;i<=max;i++){
   const h=out[Math.floor(i/2)],square=cmul(h,h);
   out.push(i%2?cmul(square,q):square);
  }
  return out;
 }
 const X=powers(x),Y=powers(y),Z=powers(z);
 let n=0,min=unit,failed=[];
 for(let i=1;i<A;i++)for(let j=1;j<B;j++){
  const k=i+j;
  const d=audit?
   cadd(diff(diff(diff(one,X[i]),Y[j]),Z[k]),cmul(Y[j],cadd(Z[i],X[k]))):
   diff(cmul(diff(one,X[i]),diff(one,Z[k])),
        cmul(Y[j],cmul(diff(one,Z[i]),diff(one,X[k]))));
  const l=cnorm(d)[0];
  if(l<min)min=l;
  if(l<=threshold)failed.push([i,j,String(l)]);
  n++;
 }
 return {n,min,failed};
}

function normalized4Check20(z,a,b,c){
  let total=cexact(0);
  for(const {p,sign} of permutations4){
   let term=cexact(1);
   for(const [k,gap] of [[0,a],[1,b],[2,c]]){
    const chosen=p.slice(0,k+1).sort((x,y)=>x-y);
    for(let j=0;j<=k;j++)if(chosen[j]!==j)term=cmul(term,cpow(divideComplex(z[j],z[chosen[j]]),gap));
   }
   total=cadd(total,sign===1?term:cneg(term));
  }
  return cnorm(total)[0]>0n;
}
function invertRoots20(z){return z.map(complexRec).reverse();}
function archMixed20(D,V,F,P,audit){
 const cache=new Map(),J=F.map(([a,b])=>{
  const k=a+","+Math.abs(b);
  if(!cache.has(k))cache.set(k,audit?qProductJ(D,a,Math.abs(b)):intervalJ(D,a,Math.abs(b)).j);
  return b<0?cconj(cache.get(k)):cache.get(k);
 });
 const trades=[];
 for(let t=0;t<F.length;t++){
  let v=V.map(j=>P[t][j]).map(i=>({z:J[i],m:cnorm(J[i]),i})).sort((x,y)=>x.m[0]<y.m[0]?-1:1);
  if(v.some((x,i)=>i&&x.m[0]<=v[i-1].m[1]))continue;
  for(const rev of [false,true]){
   const z=rev?invertRoots20(v.map(x=>x.z)):v.map(x=>x.z),m=z.map(cnorm);
   if(tail(m,[1,1,1])[1]<unit)return {direct:true,t,rev};
   const A=firstCutoff(m,0,128),B=firstCutoff(m,1,128);
   if(A!==null&&B!==null)trades.push({z,m,A,B,t,rev,forms:v.map(y=>F[y.i])});
  }
 }
 trades.sort((u,v)=>(u.A-1)*(u.B-1)-(v.A-1)*(v.B-1));
 for(const {z,m,A,B,t,rev,forms} of trades){
  const small=smallRelative(...z.slice(0,3),A,B,0n,audit);
  if(small.failed.length)continue;
  const rho=ratio(m[2],m[3]),upper=mulN(rho,18n)[1];
  let R=upper,L=1;
  while(R>=small.min&&L<64){
   R=mul([R,R],rho)[1];L++;
  }
  if(R>=small.min)continue;
  let works=true,N=0;
  for(let a=1;a<A;a++)for(let b=1;b<B;b++)for(let c=1;c<L;c++){
   N++;if(!normalized4Check20(z,a,b,c))works=false;
  }
  if(works)return {A,B,L,N,t,rev,forms,threeMinors:small.n};
 }
 return null;
}


function edgeNorm20(D,P,J,g){
 const N=[];
 for(let i=0;i<J.length;i++){
  const j=P[i][g],x=J[i],y=J[j],d=cadd(x,cneg(y));
  N.push([cneg(cmul(d,d)),cmul(x,y)]);
 }
 return productFactors20(N,D);
}
function edgePrime20(D,P,J,W){
 const h=J.length,g=W.find(i=>i&&P[i][i]),a=P[g][g];
 need(g>0&&a>0&&P[a][a]===0,"cyclic chart");
 const M=edgeNorm20(D,P,J,g),T=edgeNorm20(D,P,J,a);
 const primes=Array.from({length:250},(_,i)=>i+2).filter(p=>factors(p).length===1&&factors(p)[0][1]===1);
 const near=[];
 for(const p of primes){
  const [a,b]=p===2?[2,1]:p===3?[4,7]:[1,p-3],N=BigInt(p);
  const x=countBelow20(M,N,2*a,b),y=countBelow20(T,N,2*a,b);
  if(x*2<h||4*x+2*y<3*h)return {p,x,y,h};
  if(x+Math.floor(y/2)<h)near.push({p,x,y});
 }
 return {near};
}


function fastDisks20(G){
 const primes=Array.from({length:250},(_,i)=>i+2).filter(p=>factors(p).length===1&&factors(p)[0][1]===1);
 const n=G.length-1,hits=[];
 for(const p of primes){
  const P=BigInt(p),v=valuation20(G[0],P)/n;
  if(!Number.isInteger(v))continue;
  const T=P**BigInt(v),C=[];
  let good=true;
  for(let i=0;i<=n;i++){
   const s=T**BigInt(n-i);
   if(G[i]%s){good=false;break;}
   C.push(G[i]/s);
  }
  if(!good)continue;
  const c=p===2?1:Array.from({length:p},(_,x)=>x).find(x=>modBig(C[n-1]+BigInt(n*x),P)===0n);
  if(!c)continue;
  const modshift=shifted20(C.map(x=>x%P),1n,BigInt(c));
  if(modshift.slice(0,n).some(x=>x%P))continue;
  let best=null;
  for(let k=0;k<(p===2?16:1);k++){
   const u=c+k*p,Q=shifted20(C,1n,BigInt(u));
   let left=[1000000,1];
   for(let i=0;i<n;i++){
    const pair=[valuation20(Q[i],P),n-i];
    if(pair[0]*left[1]<left[0]*pair[1])left=pair;
   }
   const right=p===2?[2,1]:p===3?[4,7]:[1,p-3];
   if(left[0]*right[1]>right[0]*left[1]){best={p,v,u,r:left};break;}
  }
  if(best){hits.push(best);if(hits.length===1)return hits;}
 }
 return hits;
}

