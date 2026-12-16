// Degree-four sparse support for CM class numbers 6, 10, ..., 98.
// Run with Node. The default checks all 24 class numbers. --audit uses
// the independent q-product evaluator and expanded determinant.
// To check one class number: --class-number 18 [--audit].
// Watkins, Class numbers of imaginary quadratic fields, Table 4:
// https://magma.maths.usyd.edu.au/~watkins/papers/smallcn.pdf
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
function qProductJ(D,a,b,N=32){
 const x=divN(mul(pi,sqrt(I(D))),BigInt(a)),r=realExp(x),inverse=rec(r),u=phase(a,b);
 const q=cscale(u,inverse);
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
function actualPairs(D,R,C){
 const labels=new Map(C.map((f,i)=>[f.join(","),i])),opp=[];
 need(oppositeForm(R[0],R[1],D).join(",")===R[1].join(",")&&
      oppositeForm(R[1],R[1],D).join(",")===R[0].join(","),"identify the two classes of order dividing two");
 for(let i=0;i<C.length;i++){
  const raw=oppositeForm(C[i],R[1],D);
  raw[1]=Math.abs(raw[1]);
  const j=labels.get(raw.join(","));
  need(j!==undefined&&j!==i,"nontrivial antipodal pairing");
  opp.push(j);
 }
 need(opp.every((j,i)=>opp[j]===i),"antipodal involution");
 return opp.map((j,i)=>[i+2,j+2]).filter(([a,b])=>a<b);
}


function absoluteFormKey(f){return [f[0],Math.abs(f[1]),f[2]].join(",");}
function translatedRows(D,forms,real,base,visit){
 const byAbs=new Map(forms.map((f,i)=>[absoluteFormKey(f),i]));
 const rep=f=>{const i=byAbs.get(absoluteFormKey(f));need(i!==undefined,"translated class representative");return i;};
 const translations=Array.from(forms);
 for(const f of forms)if(!realForm(f))translations.push([f[0],-f[1],f[2]]);
 for(const f of translations){
  if(f[0]===1)continue;
  const a=oppositeForm(f,base,D),t=oppositeForm(f,real,D),b=oppositeForm(a,real,D);
  const rows=[rep(f),rep(a),rep(t),rep(b)];
  if(new Set(rows).size===4&&visit(rows,[f,a,t,b]))return true;
 }
 return false;
}
function translateCertificate(D,forms,rows,i,audit){
 const candidates=[];
 const quick=translatedRows(D,forms,forms[1],forms[i],(ix,signed)=>{
  const rowsSigned=ix.map((k,j)=>{
   const z=rows[k];
   return signed[j][1]<0?{...z,j:cconj(z.j)}:z;
  }).sort((u,v)=>u.abs[0]<v.abs[0]?-1:1);
  const m=rowsSigned.map(z=>z.abs);
  if(m.some((z,k)=>z[0]<=0n||(k&&z[0]<=m[k-1][1])))return false;
  const error=tail(m,[1,1,1])[1];
  if(error<unit)return true;
  candidates.push({rowsSigned,m,error});return false;
 });
 if(quick)return {quick,minors:0};
 candidates.sort((u,v)=>u.error<v.error?-1:1);
 for(const {rowsSigned,m} of candidates){
  const A=firstCutoff(m,0,32),B=firstCutoff(m,1,32);
  if(A===null||B===null)continue;
  const upper=mulN(ratio(m[2],m[3]),18n)[1];
  const z=rowsSigned.slice(0,3).map(r=>r.j);
  const t=smallRelative(...z,A,B,upper,audit);
  if(!t.failed.length)return {quick:false,minors:t.n};
 }
 return {quick:false,minors:0};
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
function runHigher(data,audit=false){
 let checked=0,quick=0,translated=0,translatedFallbacks=0,translatedMinors=0,roots=0,small=0,min=unit,largest=[0,0],worst=0n,failures=[];
 const exceptions=[];
 for(const D of data.orders){
  const {R,C}=quartetData(D);
  const forms=[...R,...C],rows=forms.map(([a,b,c])=>{
   if(!audit)return {...intervalJ(D,a,b),c};
   const j=qProductJ(D,a,b),abs=cnorm(j);return {j,abs,a,b,c};
  });
  need(forms.length===(data.h+2)/2&&rows[0].a===1&&rows[0].abs[0]>rows.slice(1).reduce((m,z)=>z.abs[1]>m?z.abs[1]:m,0n),
       "class number and principal ordering "+D);
  roots+=rows.length;
  const pairs=actualPairs(D,R,C);
  need(pairs.length===C.length/2,"pair count");
  for(const [i,j] of pairs){
   const chosen=[rows[0],rows[1],rows[i],rows[j]].sort((u,v)=>u.abs[0]<v.abs[0]?-1:1);
   const m=chosen.map(z=>z.abs);
   need(m.every((z,k)=>z[0]>0n&&(!k||z[0]>m[k-1][1])),"separate all four selected moduli "+D);
   checked++;
   const R=tail(m,[1,1,1])[1];
   if(R<unit){
    quick++;
    if(R>worst)worst=R;
    continue;
   }
   const G=translateCertificate(D,forms,rows,i,audit);
   if(G.quick){translated++;continue;}
   if(G.minors){translatedFallbacks++;translatedMinors+=G.minors;continue;}
   const A=firstCutoff(m,0),B=firstCutoff(m,1),upper=mulN(ratio(m[2],m[3]),18n)[1];
   if(A===null||B===null){failures.push([D,chosen.map(q=>q.a),A,B]);continue;}
   largest=[Math.max(largest[0],A),Math.max(largest[1],B)];
   const rest=chosen.slice(0,3),p=rest.findIndex(q=>!realForm([q.a,q.b,q.c]));
   const ss=[];
   for(const sign of [1,-1]){
    const q=rest.map((z,k)=>sign<0&&k===p?cconj(z.j):z.j);
    const t=smallRelative(...q,A,B,upper,audit);
    small+=t.n;
    if(t.min<min)min=t.min;
    if(t.failed.length)failures.push([D,chosen.map(q=>[q.a,q.b]),sign,t.failed.slice(0,10)]);
    ss.push(t.n);
   }
   exceptions.push([D,A,B,...ss]);
  }
 }
 return {h:data.h,orders:data.orders.length,roots,checked,quick,translated,translatedFallbacks,translatedMinors,small,largest,exceptional:exceptions.length,
         minRatioTimesMillion:Number(1000000n*min/unit),worstTailCeilMillion:Number(ceilDiv(1000000n*worst,unit)),failures};
}


function bareiss(A){
 A=A.map(r=>r.slice());
 let sign=1n,prev=1n;
 for(let k=0;k<A.length-1;k++){
  if(A[k][k]===0n){
   const j=A.findIndex((r,i)=>i>k&&r[k]!==0n);
   if(j<0)return 0n;
   [A[k],A[j]]=[A[j],A[k]];sign=-sign;
  }
  const z=A[k][k];
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
   const t=z*A[i][j]-A[i][k]*A[k][j];
   need(t%prev===0n,"Bareiss exact division");
   A[i][j]=t/prev;
  }
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  prev=z;
 }
 return sign*A.at(-1).at(-1);
}
function polynomialMul(a,b){
 const p=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];
 return p;
}
function powerSums(f,N){
 const d=f.length-1,p=[BigInt(d)];
 for(let n=1;n<=N;n++){
  let a=n<=d?BigInt(n)*f[d-n]:0n;
  for(let i=1;i<=Math.min(n-1,d);i++)a+=f[d-i]*p[n-i];
  p.push(-a);
 }
 return p;
}
function fromSums(p){
 const co=[1n];
 for(let n=1;n<p.length;n++){
  let a=0n;
  for(let j=1;j<=n;j++)a+=co[n-j]*p[j];
  need(a%BigInt(n)===0n,"Newton identity exact division");
  co.push(-a/BigInt(n));
 }
 return co.reverse();
}
function gcdDegreeModTwo(a,b){
 function bits(s){return s.reduce((p,x,i)=>p|(Number(x&1n)<<i),0);}
 function mod(a,b){while(a&&Math.clz32(a)<=Math.clz32(b))a^=b<<(Math.clz32(b)-Math.clz32(a));return a;}
 let x=bits(a),y=bits(b);
 while(y)[x,y]=[y,mod(x,y)];
 return 31-Math.clz32(x);
}
function example119(){
 const f=[-1n,3n,-1n,0n,-1n,1n],P=powerSums(f,10),pairs=[10n];
 need(gcdDegreeModTwo(f,[0n,1n,0n,0n,1n])===0,"no irreducible factor of degree <=2 mod 2");
 for(let n=1;n<=10;n++){
  let sum=0n,bin=1n;
  for(let k=0;k<=n;k++){
   sum+=bin*P[k]*P[n-k];
   if(k<n)bin=(bin*BigInt(n-k))/BigInt(k+1);
  }
  const t=sum-(1n<<BigInt(n))*P[n];
  need(t%2n===0n,"pair power sum");
  pairs.push(t/2n);
 }
 const G=fromSums(pairs),A=[1n,-3n,5n,-1n,-2n,1n],B=[-7n,0n,-6n,3n,-2n,1n];
 need(G.join(",")===polynomialMul(A,B).join(",")&&gcdDegreeModTwo(G,G.slice(1).map((x,i)=>x*BigInt(i+1)))===0,
      "two invariant sets of five distinct pair sums");
 const disc=bareiss(Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>P[i+j])));
 need(disc===119n**2n&&reduced(7).length===1&&reduced(119).length===10,"quintic discriminant and class numbers");
 return {polynomial:f.map(Number),pairSumFactors:[A.map(Number),B.map(Number)],discriminant:String(disc)};
}

// Rows give class number, fundamental bound, fundamental count, order count.
const targets=[
 [6,3763,51,101],
 [10,13843,87,123],
 [14,30067,95,134],
 [18,48427,150,291],
 [22,85507,139,184],
 [26,103027,190,227],
 [30,134467,255,473],
 [34,189883,219,262],
 [38,289963,237,284],
 [42,280267,339,596],
 [46,462883,268,330],
 [50,389467,345,445],
 [54,532123,427,812],
 [58,586987,291,361],
 [62,647707,323,386],
 [66,958483,530,861],
 [70,811507,560,704],
 [74,951043,407,474],
 [78,1004347,561,925],
 [82,1446547,402,487],
 [86,1534723,472,555],
 [90,1548523,801,1516],
 [94,1587763,509,600],
 [98,2383747,580,710]
];


// Watkins's bounds for 2 and for odd class numbers through 49.
const divisorBounds=new Map([[2,427],
 [1,163],[3,907],[5,2683],[7,5923],[9,10627],[11,15667],[13,20563],
 [15,34483],[17,37123],[19,38707],[21,61483],[23,90787],[25,93307],
 [27,103387],[29,166147],[31,133387],[33,222643],[35,210907],[37,158923],
 [39,253507],[41,296587],[43,300787],[45,308323],[47,375523],[49,393187],
 ...targets.map(([h,bound])=>[h,bound])
]);
for(const [h,bound] of targets)for(let d=1;d<=h;d++)if(h%d===0)
 need(divisorBounds.has(d)&&divisorBounds.get(d)<=bound,"Watkins bound covers every base class number dividing "+h);

function example1356(){
 const D=1356,F=reduced(D),id=F[0],hist=Array(19).fill(0);
 for(const f of F){
  let v=id,k=0;
  do{v=oppositeForm(v,f,D);k++;}while(v.join(",")!==id.join(",")&&k<=18);
  need(k<=18,"class group order");
  hist[k]++;
 }
 need(hist[1]===1&&hist[2]===1&&hist[3]===8&&hist[6]===8,
      "C2 x C3 x C3 at discriminant -1356");
 return {discriminant:-D,classElementOrders:[1,2,3,6].map(k=>[k,hist[k]])};
}
function example16300(audit){
 const D=16300,t=[4,-2,1019],a=[25,10,164],real=[25,0,163];
 const ta=oppositeForm(t,a,D);
 const fours=[ta,oppositeForm(ta,real,D),oppositeForm(t,real,D),t];
 need(JSON.stringify(fours)==="[[61,-32,71],[53,36,83],[47,-44,97],[4,-2,1019]]",
      "explicitly translated quartet at discriminant -16300");
 const roots=fours.map(([u,v])=>{
  const z=audit?qProductJ(D,u,Math.abs(v)):intervalJ(D,u,Math.abs(v)).j;
  return v<0?cconj(z):z;
 });
 const m=roots.map(cnorm),R=mulN(ratio(m[2],m[3]),18n)[1];
 need(tail(m,[2,1,1])[1]<frac(656n,1000n)[0]&&tail(m,[1,2,1])[1]<frac(660n,1000n)[0]&&
      R<(unit>>128n),"outer gap and translated remainder bounds");
 const minor=smallRelative(...roots.slice(0,3),2,2,R,audit);
 need(minor.min===unit&&minor.failed.length===0,"translated small minor at -16300");
 return {discriminant:-D,forms:fours,oneMinor:true,remainderBelowTwoToMinus128:true};
}

function main(){
 const argv=process.argv.slice(2);
 let selected=targets,audit=false,one=0;
 for(let i=0;i<argv.length;i++){
  if(argv[i]==="--audit"){need(!audit,"at most one --audit");audit=true;continue;}
  if(argv[i]==="--class-number"&&!one){
   one=Number(argv[++i]);
   selected=targets.filter(t=>t[0]===one);
   need(selected.length===1,"expected a class number 6, 10, ..., 98");
   continue;
  }
  throw Error("Usage: node replay.js [--audit] [--class-number H]");
 }
 console.log(JSON.stringify({evaluator:audit?"q product":"q series",quintic:example119(),noncyclic:example1356(),translatedExample:example16300(audit)}));
 const totals={orders:0,roots:0,checked:0,quick:0,translated:0,translatedFallbacks:0,translatedMinors:0,exceptional:0,small:0};
 for(const data of allTargetOrders(selected)){
  const row=runHigher(data,audit);
  need(!row.failures.length,"unverified orbit in class number "+row.h+": "+JSON.stringify(row.failures));
  for(const k of Object.keys(totals))totals[k]+=row[k];
  console.log(JSON.stringify(row));
 }
 if(!one)need(totals.orders===11841&&totals.roots===395534&&totals.checked===185926,"complete theorem scope");
 console.log(JSON.stringify({totals}));
}


function witness119(){
 const F=[-1n,3n,-1n,0n,-1n,1n];
 const constant=a=>[a,0n,0n,0n,0n];
 const addK=(a,b)=>a.map((v,i)=>v+b[i]);
 function mulK(a,b){
  const d=polynomialMul(a,b);
  for(let i=d.length-1;i>=5;i--)for(let j=0;j<5;j++)d[i-5+j]-=d[i]*F[j];
  return d.slice(0,5);
 }
 function mulX(a,b){
  const d=Array.from({length:a.length+b.length-1},()=>constant(0n));
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)d[i+j]=addK(d[i+j],mulK(a[i],b[j]));
  return d;
 }
 const want=[-11669920442373800031513478208679663025064587635901689887n,346485626218561739292181172729923937711295004460654234n,-292223928830848711011022637790896567674102040378617n,29494022920507896313766601313371285654722780443n,12480611255809545689627144542329203076373873n,4794937071328670764609540039796857947016n,-52855712468679496581065487695942573n,585035810262130969538043606647n,-70241355662808988599n,764872171216961n,1n];
 const factors=[[[-32500586336368177n,13778593970479520n,2996373985242001n,7719213832233631n,-12615937774737206n],[936840835171166n,-397208661134103n,-86373708500261n,-222499756579373n,363678658383859n],[1n,0n,0n,0n,0n]],[[7843322536385707011288558n,-3231371692549554422671439n,-667526513775995010900581n,-1839077776237791799745581n,3023268848316057948158461n],[1545297421737096205497n,-3384464206481224376419n,-1773943154665895550519n,-1072465203260812707983n,1211753235465649598085n],[-428579643668657370n,658602202324043523n,857641934264326666n,739031654098647091n,52839709676294996n],[-218049046828217n,517112372384608n,141178901804486n,33530002750244n,-261082613054991n],[1n,0n,0n,0n,0n]],[[6437248883347716642130845560n,-20599255414361506274425574541n,7602874217531747890332200604n,10191273558098810883394045357n,-8040736311180503281028819141n],[-185616026031513966538185399n,594018210330071250938634238n,-219405748264404641345054012n,-293671708012435782937507327n,231778153157048245217655094n],[1823917451425072689160n,-7140194048946373011233n,7322091433510218305668n,-2601440096619346680243n,-147427882275220187459n],[46080382874012n,-119903711250505n,-54805193304225n,188969753829129n,-102596045328868n],[1n,0n,0n,0n,0n]]];
 const actual=factors.reduce(mulX,[constant(1n)]);
 need(actual.length===11&&actual.every((c,i)=>c[0]===want[i]&&c.slice(1).every(v=>v===0n)),
      "quadratic times two quartics in the quintic coefficient field");
 const forms=reduced(119).filter(([,b])=>b>=0);
 let H=[cexact(1)];
 for(const form of forms){
  const [a,b]=form,j=qProductJ(119,a,b,96);
  for(const z of realForm(form)?[j]:[j,cconj(j)]){
   const next=Array.from({length:H.length+1},()=>cexact(0));
   for(let i=0;i<H.length;i++){
    next[i]=cadd(next[i],cmul(H[i],cneg(z)));
    next[i+1]=cadd(next[i+1],H[i]);
   }
   H=next;
  }
 }
 need(H.length===11,"ten roots at -119");
 for(let k=0;k<H.length;k++){
  const [r,i]=H[k],v=want[k];
  need(floorDiv(r[1],unit)===v&&ceilDiv(r[0],unit)===v&&i[0]<=0n&&i[1]>=0n,
       "unique integer class-polynomial coefficient");
 }
 const alpha=qProductJ(119,...forms[0].slice(0,2),96);
 const centers=[
  ["388196851218403932439141","0"],
  ["-788006325735739555117681","1006756526422602861301612"],
  ["1093907900126537588898111","615936812921770550941270"]
 ];
 const den=10n**24n, radius=frac(1n,10n**21n);
 const cpoly=(p,x)=>p.reduceRight((v,a)=>cadd(cmul(v,x),a),cexact(0));
 const C=p=>p.map(v=>cexact(v));
 function binom(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n+1-i)/BigInt(i);return v;}
 const choices=centers.map(center=>{
  const z=center.map(v=>frac(BigInt(v),den));
  const T=F.map((_,k)=>cpoly(C(F.slice(k).map((c,i)=>c*binom(i+k,k))),z));
  const major=mul(cnorm(T[1]),radius);
  const rest=add(cnorm(T[0]),T.slice(2).reduce((s,t,i)=>add(s,mul(cnorm(t),pow(radius,i+2))),I(0)));
  need(major[0]>rest[1],"one root in isolating disk by Rouche");
  const box=z.map(v=>widen(v,radius));
  const surviving=factors.map(f=>cnorm(cpoly(f.map(p=>cpoly(C(p),box)),alpha))[0]===0n);
  const k=surviving.indexOf(true);
  need(k>=0&&surviving.filter(Boolean).length===1,"uniquely select the principal factor");
  return {center,denominator:String(den),radius:"1/10^21",factor:k,degree:factors[k].length-1};
 });
 need(choices.map(x=>x.degree).join(",")==="2,4,4","real/quartic assignments");
 return {factors:factors.map(f=>f.map(c=>c.map(String))),classPolynomial:want.map(String),choices};
}

if(process.argv.length===3&&process.argv[2]==="--example-witness")
 console.log(JSON.stringify(witness119(),null,2));
else main();
