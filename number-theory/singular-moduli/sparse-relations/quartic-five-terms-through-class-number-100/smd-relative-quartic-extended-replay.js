// Relative degree-four certificates for the 20 additional non-power-of-two classes.
// Usage: node smd-relative-quartic-extended-replay.js [--audit] [--class-number H]
// See Watkins's Table 4 for fundamental counts and bounds.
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



const precision=512n, unit=1n<<precision;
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
 for(let k=0;k<96;k++,p*=t*t){
  const a=frac(1n,BigInt(2*k+1)*p);
  sum=add(sum,k%2?neg(a):a);
 }
 return widen(sum,frac(1n,193n*p));
}
const pi=sub(mulN(atanInv(5n),16n),mulN(atanInv(239n),4n));
function realExp(x){
 const a=divN(x,8192n);need(a[0]>=0n&&a[1]<=unit,"exp series on [0,1]");
 let z=I(1),t=z;
 for(let k=1;k<=96;k++){t=divN(mul(t,a),BigInt(k));z=add(z,t);}
 t=divN(mul(t,a),97n);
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
 for(let k=1;k<=96;k++){
  t=divN(mul(t,x),BigInt(k));
  const i=k%2;
  z[i]=add(z[i],k%4>1?neg(t):t);
 }
 const eps=mulN(divN(mul(t,x),97n),2n);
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
 const q=cscale(u,inverse),N=32;
 let p=cexact(1),qn=p,e4=p;
 for(let n=1;n<=N;n++){
  qn=cmul(qn,q);
  let divsum=0;
  for(let d=1;d<=n;d++)if(n%d===0)divsum+=d**3;
  e4=cadd(e4,cscale(qn,I(240*divsum)));
  p=cmul(p,cadd(cexact(1),cneg(qn)));
 }
 const geometric=mulN(inverse,16n);
 e4=complexWiden(e4,mulN(mul(ratio(inverse,sub(I(1),geometric)),pow(geometric,N)),240n));
 const pTail=complexWiden(cexact(1),mulN(pow(inverse,N+1),4n));
 p=cmul(p,pTail);
 return cmul(cscale(cconj(u),r),cmul(cpow(e4,3),complexRec(cpow(p,24))));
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
  need(new Set(orders).size===orders.length&&baseCounts[h]===expected&&orders.length===expectedOrders,"complete unique order list");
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

function disk20(D){
 for(const p of [7,13])if(D%(p*p)!==0&&character(-D,p)!==1)return p;
 return 0;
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


function exact20(data,audit=false){
 let local7=0,local13=0,roots=0,orbits=0,direct=0,translated=0,nComp=0;
 let unresolved=[];
 for(const D of data.orders){
  const pp=disk20(D);
  if(pp){if(pp===7)local7++;else local13++;continue;}
  const {F,P,inverse,generators}=classTable20(D,data.h),W=shapes20(P,inverse);
  const cache=new Map(),M=F.map(([a,b,c])=>{
   b=Math.abs(b);const k=a+","+b;
   if(!cache.has(k)){
    const x=audit?cnorm(qProductJ(D,a,b)):intervalJ(D,a,b).abs;
    need(x[0]>0n,"nonzero singular modulus");
    cache.set(k,x);roots++;
   }
   return cache.get(k);
  });
  nComp+=generators*F.length;
  for(const V of W){
   orbits++;
   let found=false;
   for(let t=0;t<P.length;t++){
    const m=V.map(i=>M[P[t][i]]).sort((a,b)=>a[0]<b[0]?-1:1);
    if(m.some((z,j)=>j&&z[0]<=m[j-1][1]))continue;
    if(tail(m,[1,1,1])[1]>=unit)continue;
    found=true;
    if(t===0)direct++;else translated++;
    break;
   }
   if(!found)unresolved.push([D,V.map(i=>F[i])]);
  }
 }
 return {h:data.h,orders:data.orders.length,maxOrder:data.maxOrder,
  local7,local13,roots,orbits,direct,translated,compositionChecks:nComp,
  unresolved:unresolved.length,examples:unresolved.slice(0,15)};
}

const targets=[
 [12,17803,206,379],
 [20,58507,350,502],
 [24,111763,511,1042],
 [28,126043,457,623],
 [36,217627,668,1306],
 [40,260947,912,1418],
 [44,319867,691,911],
 [48,335203,1365,2895],
 [52,439147,770,1006],
 [56,494323,1205,1812],
 [60,662803,1302,2361],
 [68,819163,976,1228],
 [72,947923,1930,4059],
 [76,1086187,1075,1384],
 [80,1165483,2277,3856],
 [84,1225387,1715,2998],
 [88,1265587,1905,2771],
 [92,1452067,1248,1591],
 [96,1684027,3283,7276],
 [100,1856563,1736,2311]
];
const watkinsBounds={"1":163,"2":427,"3":907,"4":1555,"5":2683,"6":3763,"7":5923,"8":6307,"9":10627,"10":13843,"11":15667,"12":17803,"13":20563,"14":30067,"15":34483,"16":31243,"17":37123,"18":48427,"19":38707,"20":58507,"21":61483,"22":85507,"23":90787,"24":111763,"25":93307,"26":103027,"28":126043,"30":134467,"32":164803,"34":189883,"36":217627,"38":289963,"40":260947,"42":280267,"44":319867,"46":462883,"48":335203,"50":389467,"52":439147,"56":494323,"60":662803,"68":819163,"72":947923,"76":1086187,"80":1165483,"84":1225387,"88":1265587,"92":1452067,"96":1684027,"100":1856563};


function main(){
 let selected=targets,audit=false,only=null;
 const args=process.argv.slice(2);
 for(let i=0;i<args.length;i++){
  if(args[i]==="--audit"&&!audit){audit=true;continue;}
  if(args[i]==="--class-number"&&only===null){
   only=Number(args[++i]);selected=targets.filter(row=>row[0]===only);
   need(selected.length===1,"class number must be one of the 20 listed");
   continue;
  }
  throw Error("Usage: node smd-relative-quartic-extended-replay.js [--audit] [--class-number H]");
 }
 for(const [h,b] of selected)for(let d=1;d<=h;d++)if(h%d===0)
  need(watkinsBounds[d]!==undefined&&watkinsBounds[d]<=b,"fundamental class number divisor bound");
 const totals={orders:0,local7:0,local13:0,roots:0,orbits:0,direct:0,translated:0,compositionChecks:0};
 for(const data of allTargetOrders(selected)){
  const row=exact20(data,audit);
  need(row.unresolved===0,"one or more unverified quartic orbits: "+JSON.stringify(row.examples));
  for(const k in totals)totals[k]+=row[k];
  console.log(JSON.stringify(row));
 }
 if(only===null)need(totals.orders===41729&&totals.orbits===279159,"complete certificate scope");
 console.log(JSON.stringify({totals}));
}
main();

