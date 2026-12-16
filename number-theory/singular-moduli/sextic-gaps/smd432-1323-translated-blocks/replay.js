#!/usr/bin/env node
'use strict';
// Exact proof replay for fixed shapes of translated triples at -432 and -1323.
// Run with no argument for the complete width-128 replay. Use --local to skip the finite sweep.
// The width sweep reuses the delivered width-64 and span-768 certificates at -1323.
// Class polynomial pin: https://github.com/VladimirReshetnikov/ProveIt/blob/10802a6b360d5cdce48698261bc305e57a934b1f/Analysis/GeneralizedRiemannHypothesis/Research/grh_sparse_singular_moduli/checks/five_small_witnesses.json
'use strict';
// Replay the coefficientwise 3-adic determinant certificates for D=-432 and D=-1323.
// Ring elements a+b*pi are encoded as a+3^K*b, where pi^2=3.
// The BigInt audit uses an independent power basis and subset determinant.

const coeffs={"432":["42889619864187195342544128412237640625000000000000","3869372376492639837782614434923625000000000000","34904627315764077727184412247908187500000000","1007059405271040783775694468925000000000","280179539493990596285512318134750000","-22804995243537595825782822000","1"],"1323":["-72439556854674001987775810026867243692368764040380416000000000000000000","160646066542491131624777841902946733373266611306233856000000000000000","24790720034570729021150166040824934325726349537312768000000000000","4449399299679990355983977223021057142086975948324864000000000","-13649922805621928254271947049916308437038520074240000000","42320664238412524773562978234934635103614353408000","1"]};
function need(x,m){if(!x)throw Error(m)}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x}
function vp(x,p=3){if(!x)return 100;let v=0;while(x%p===0){x/=p;v++}return v}
function ring3(d,K){
 need(Number.isInteger(K)&&K>=2&&K<=9,'supported exact precision');
 const q=3**K,r=x=>(x%q+q)%q,a=x=>x%q,b=x=>Math.floor(x/q),enc=(x,y)=>r(x)+q*r(y),P=BigInt(q);
 const H=coeffs[d].map((x,i)=>{const k=3n**BigInt(6-i);need(BigInt(x)%k===0n,'normalizing H');return BigInt(x)/k;});
 const inv=[];
 for(let h=1;h<q;h++)if(h%3){let x=q,y=h,s=0,t=1;while(y){const d=Math.floor(x/y);[x,y]=[y,x-d*y];[s,t]=[t,s-d*t]}inv[h]=r(s)}
 const add=(x,y)=>enc(a(x)+a(y),b(x)+b(y)), neg=x=>enc(-a(x),-b(x));
 function mul(x,y){const u=a(x),v=b(x),w=a(y),z=b(y);return enc(u*w+3*v*z,u*z+v*w)}
 const ord=x=>Math.min(2*K,2*vp(a(x)),2*vp(b(x))+1);
 function divide(x,f){
  const k=3**(f>>1), A=a(x)/k,B=b(x)/k;
  return f&1?enc(B,A/3):enc(A,B);
 }
 function unitInv(x){const v=inv[r(a(x)**2-3*b(x)**2)];need(v!==undefined,"inverse of norm");return enc(a(x)*v,-b(x)*v)}
 const G=[],center=2;
 for(let i=0;i<6;i++){
  const c=H.reduce((s,x,j)=>j<i?s:s+x*BigInt(choose(j,i))*BigInt(center)**BigInt(j),0n),w=3n**BigInt(Math.ceil((6-i)/2));
  need(c%w===0n,"t integral");
  const s=Number(c/w%P)*inv[center**6%q];G.push(i%2?enc(0,s):enc(s,0));
 }
 need(G.every((z,i)=>a(z)%3===(i===0?2:0)),'G mod pi');
 function tmul(A,B){
  const U=Array(11).fill(0);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)U[i+j]=add(U[i+j],mul(A[i],B[j]));
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)U[j-6+i]=add(U[j-6+i],neg(mul(U[j],G[i])));
  return U.slice(0,6);
 }
 const cap=K+8, w=[0],S=[[1]],un=[1], DP=[[1,0,0,0,0,0]];
 const par=[[1,0,0,0,0,0],[1,q,0,0,0,0]];
 par.push(tmul(par[1],par[1]));
 for(let i=1;i<=cap;i++){
  const v=vp(i);w.push(w[i-1]+3-2*v);un.push(r(un[i-1]*(i/3**v)));
  S.push(Array.from({length:i+1},(_,j)=>r((S[i-1][j-1]??0)-(i-1)*(S[i-1][j]??0))));
  DP.push(tmul(DP[i-1],[0,1,q,1,0,0]));
 }
 const dirs=par.map(A=>DP.map(B=>tmul(A,B)));
 function cols(phase,rep){
  const h=Array(cap+1).fill(0);h[0]=1;
  return rep.map((x,j)=>{
   for(let i=1;i<=cap;i++)h[i]=r(h[i]+x*h[i-1]);
   const v=[0,0,0,0,0,0];
   for(let k=j;k<=cap;k++){
    const t=w[k]-w[j];need(t>=0,"factorial weight");if(t>=2*K)continue;
    let s=0;for(let i=j;i<=k;i++)s=r(s+r(S[k][i]*h[i-j]));
    s=r(r(s*un[j])*inv[un[k]]);s=r(s*3**(t>>1));if(t&1)s*=q;
    for(let i=0;i<6;i++)v[i]=add(v[i],mul(s,dirs[phase][k][i]));
   }
   return v;
  });
 }
 function det(V){
  const A=V.map(x=>x.slice());let prod=1,v=0;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,p=2*K;
   for(let i=j;i<6&&p;i++)for(let k=j;k<6;k++){
    const z=ord(A[i][k]);if(z<p){p=z;ii=i;jj=k;if(!p)break}
   }
   v+=p;if(v>=2*K)return 0;
   if(ii!==j){[A[ii],A[j]]=[A[j],A[ii]];prod=neg(prod)}
   if(jj!==j){for(const w of A)[w[j],w[jj]]=[w[jj],w[j]];prod=neg(prod)}
   const pivot=A[j][j],u=unitInv(divide(pivot,p));prod=mul(prod,pivot);
   for(let i=j+1;i<6;i++)if(A[i][j]){
    const f=mul(u,divide(A[i][j],p));
    need(add(A[i][j],neg(mul(f,pivot)))===0,"exact quotient elimination");
    for(let k=j+1;k<6;k++)A[i][k]=add(A[i][k],neg(mul(f,A[j][k])));
   }
  }
  return prod;
 }
 return {G,cols,det,ord,q,add,neg,enc,a,b,mul};
}

function evalF(R,key,x){
 const y=x.slice();
 return R.det([...key].flatMap((n,r)=>R.cols(r,y.splice(0,+n))));
}

function rmod(x,q){return (x%q+q)%q;}
function factorial(n){let a=1;for(let i=2;i<=n;i++)a*=i;return a;}
function reciprocal(n,q){
 let a=q,b=rmod(n,q),x=0,y=1;
 while(b){const d=Math.floor(a/b);[a,b]=[b,a-d*b];[x,y]=[y,x-d*y];}
 need(a===1,'inverse');return rmod(x,q);
}
function coeffsOrdinary(d,key,K,M){
 const R=ring3(d,K),D=K-1,q=3**K,m=3**M,bits=K,n=6,stride=Array.from({length:n},(_,i)=>16**i);
 need(D<16&&M<=K-vp(factorial(D)),'Newton interpolation precision');
 const nodes=[];
 function gen(t,left){if(t.length===n){nodes.push(t);return;}for(let j=0;j<=left;j++)gen([...t,j],left-j);}
 gen([],D);
 const idx=z=>z.reduce((s,a,i)=>s+a*stride[i],0),table=new Map();
 for(const t of nodes){const z=evalF(R,key,t);need(R.b(z)===0,'F descends to Q3');table.set(idx(t),R.a(z));}
 const descending=nodes.slice().reverse();
 for(let j=0;j<n;j++)for(let i=1;i<=D;i++)for(const x of descending)if(x[j]>=i){
  const k=idx(x);table.set(k,rmod(table.get(k)-table.get(k-stride[j]),q));
 }
 const out=new Map();
 const fall=[[1]];
 for(let i=1;i<=D;i++)fall.push(Array.from({length:i+1},(_,j)=>(fall[i-1][j-1]??0)-(i-1)*(fall[i-1][j]??0)));
 for(const t of nodes){
  const f=t.reduce((a,b)=>a*factorial(b),1),v=vp(f),z=table.get(idx(t)),p=3**v;
  need(z%p===0,'divisible Newton difference');const c=rmod((z/p %m)*reciprocal(f/p,m),m);if(!c)continue;
  function add(j,i,v){
   if(j===n){out.set(i,rmod((out.get(i)??0)+c*v,m));return;}
   for(let k=0;k<=t[j];k++)if(fall[t[j]][k])add(j+1,i+k*stride[j],v*fall[t[j]][k]);
  }
  add(0,0,1);
 }
 return nodes.map(t=>[t,out.get(idx(t))??0]).filter(([,x])=>x);
}
function directionsOrdinary(data,mask,m){
 const C=new Map();
 for(const [z,val] of data){
  function add(j,terms,power,v){
   if(j===6){
    const k=terms.join('')+':'+power;
    C.set(k,rmod((C.get(k)??0)+v,m));
    return;
   }
   if(!mask[j])return add(j+1,[...terms,z[j]],power,v);
   for(let k=0;k<=z[j];k++)add(j+1,[...terms,z[j]-k],power+k,v*choose(z[j],k));
  }
  add(0,[],0,val);
 }
 return [...C.entries()].filter(([,v])=>v).map(([s,v])=>{const [I,k]=s.split(':');return [[...I].map(Number),+k,v];});
}
function maskFor(key,j){
 const order=Array(6).fill(false);
 for(let i=0;i<j;i++)order[(key==="024"?0:4)+i]=true;
 for(let i=0;i<3-j;i++)order[(key==="024"?2:0)+i]=true;
 return order;
}

function caseForOffsets(a,b,c,d,r){
 const e=[0,a,b,r,r+c,r+d],pop=[0,0,0];
 for(const x of e)pop[x%3]++;
 const m=pop.indexOf(0),n=pop.indexOf(2);
 if(m<0||n<0||!pop.includes(4))return null;
 const minority=(n-m+3)%3;
 const low=[],high=[];let j=0;
 for(let i=0;i<6;i++){
  const x=e[i]-m,ph=rmod(x,3),q=Math.floor(x/3);
  if(ph===minority){low.push(q);if(i>=3)j++;}
  else high.push([q,i>=3]);
 }
 return {minority,low:low.reduce((a,b)=>a+b,0),high,j};
}
function mod9Fover27(d,z,u){
 const M=z.low+u*z.j,S=z.high.reduce((s,[a,t])=>s+a+(t?u:0),0),
       Q=z.high.reduce((s,[a,t])=>s+(a+(t?u:0))**2,0);
 const f=3*(M*M+2*M*S+Q);
 return rmod(z.minority===1?2*M+8*S+f+(d===1323?6:0):4*M+7*S+f+(d===1323?5:8),9);
}
function shapeCensus(d){
 const count={d,all:27**4,invalidLayout:0,firstDigit:0,secondDigit:0,eligibleLinear:0,quadraticDouble:0,quadraticSimple:0,stationaryCubic:0};
 for(let a=0;a<27;a++)for(let b=0;b<27;b++)for(let c=0;c<27;c++)for(let d0=0;d0<27;d0++){
  let shape;
  for(let r=0;r<3;r++){
   const z=caseForOffsets(a,b,c,d0,r);
   if(z){need(!shape,'at most one congruence class from block layouts');shape=z;}
  }
  if(!shape){count.invalidLayout++;continue;}
  const a0=mod9Fover27(d,shape,0);if(a0%3){count.firstDigit++;continue;}
  let z=+(a0===0);
  for(let u=1;u<3;u++)z+=+(mod9Fover27(d,shape,u)===0);
  if(!z){count.secondDigit++;continue;}
  if(shape.j===1){
   need(z===1||z===2,'quadratic mod3');
   if(z===1)count.quadraticDouble++;else count.quadraticSimple++;
  }else{
   need(z===1||z===3,'linear mod3');
   if(z===1)count.eligibleLinear++;else count.stationaryCubic++;
  }
 }
 const pass27=count.invalidLayout+count.firstDigit+count.secondDigit;
 const pass81=81*pass27+54*count.quadraticDouble+27*count.stationaryCubic;
 return {count,pass27,frac27:pass27/27**4,pass81,frac81:pass81/81**4};
}

const H=coeffs[1323].map(BigInt);
function zmod(p){return x=>(x%p+p)%p;}
function modTable(p,nMax){
 const r=x=>(x%p+p)%p,Q=BigInt(p),Z=H.slice(0,6).map(x=>r(Number(x%Q)));
 const A=new Uint32Array(5*(nMax+1)),v=[1,0,0,0,0,0];
 for(let e=0;e<=nMax;e++){
  for(let j=0;j<5;j++)A[5*e+j]=v[j+1];
  const z=v[5];
  for(let j=5;j>=0;j--)v[j]=r((v[j-1]??0)-Z[j]*z);
 }
 const M=new Int32Array(25);
 function detTest(e){
  for(let i=0;i<5;i++){
   const p=5*e[i+1],w=5*i;
   for(let j=0;j<5;j++)M[w+j]=A[p+j];
  }
  for(let i=0;i<5;i++){
   let k=i;while(k<5&&!M[5*k+i])k++;
   if(k===5)return false;
   for(let j=i;j<5;j++){const w=M[5*k+j];M[5*k+j]=M[5*i+j];M[5*i+j]=w;}
   const pivot=M[6*i];
   for(let k=i+1;k<5;k++){
    const d=M[5*k+i];
    if(d)for(let j=i+1;j<5;j++)M[5*k+j]=r(pivot*M[5*k+j]-d*M[5*i+j]);
   }
  }
  return true;
 }
 detTest.projection=(a,b)=>{
  const u=A.subarray(5*a,5*a+5),v=A.subarray(5*b,5*b+5);
  let i=-1,j=-1,uv=0;
  for(let x=0;x<5&&i<0;x++)for(let y=x+1;y<5;y++){
   const w=r(u[x]*v[y]-u[y]*v[x]);if(w){i=x;j=y;uv=w;break;}
  }
  need(i>=0,'fixed projected columns have rank two');
  const P=new Uint32Array(3*(nMax+1));
  for(let k=0,l=0;k<5;k++)if(k!==i&&k!==j){
   const ui=r(u[j]*v[k]-u[k]*v[j]),uj=r(u[k]*v[i]-u[i]*v[k]);
   for(let n=0;n<=nMax;n++){
    const o=5*n;
    P[3*n+l]=r(ui*A[o+i]+uj*A[o+j]+uv*A[o+k]);
   }
   l++;
  }
  return (n,b,c)=>{
   const x=3*n,y=3*b,z=3*c;
   const q0=(P[y+1]*P[z+2]-P[y+2]*P[z+1])%p,q1=(P[y+2]*P[z]-P[y]*P[z+2])%p,q2=(P[y]*P[z+1]-P[y+1]*P[z])%p;
   return (P[x]*q0+P[x+1]*q1+P[x+2]*q2)%p!==0;
  };
 };
 return detTest;
}
function tripleCutoff(a,b,c,d){
 const Eret=12+165*(b+d)+19*(2*a+b+c)+13*(c+d);
 const Edrop=12+330*b+19*(2*a+c+d)+13*(c+d);
 return Math.max(Math.ceil((Eret+5)/5),Math.ceil((Edrop+5)/151));
}
function referenceDet(poly,mod){
 const n=poly.length-1,r=zmod(mod),f=poly.slice(0,n).map(r);
 const one=Array(n).fill(0n),x=Array(n).fill(0n);one[0]=1n;x[1]=1n;
 function mul(A,B){
  const Z=Array(2*n-1).fill(0n);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)Z[i+j]=r(Z[i+j]+A[i]*B[j]);
  for(let k=2*n-2;k>=n;k--)for(let i=0;i<n;i++)Z[k-n+i]=r(Z[k-n+i]-Z[k]*f[i]);
  return Z.slice(0,n);
 }
 function pow(e){
  let a=one,b=x;e=BigInt(e);
  while(e){if(e&1n)a=mul(a,b);e>>=1n;if(e)b=mul(b,b);}
  return a;
 }
 return e=>{
  let w=Array(1<<n).fill(0n);w[0]=1n;
  for(const col of e.map(pow)){
   const z=Array(1<<n).fill(0n);
   for(let mask=0;mask<(1<<n);mask++)if(w[mask]){
    let sign=1n;
    for(let j=n-1;j>=0;j--)if(mask&(1<<j))sign=-sign;
    else{const m=mask|(1<<j);z[m]=r(z[m]+sign*w[mask]*col[j]);}
   }
   w=z;
  }
  return w.at(-1);
 };
}

function expectations(key,d,record){
 const A=new Map(record.map(([t,v])=>[t.join(''),v])),m=243,zero='000000',minor=x=>key==='024'?x<2:x>=4;
 const X=new Map(),at=i=>{const a=Array(6).fill(0);a[i]=1;return a;};
 const set=(p,v)=>X.set(p.join(''),rmod(27*v,m));
 X.set(zero,27*(key==='024'?(d===432?0:6):(d===432?8:5))%m);
 for(let i=0;i<6;i++){
  const a=at(i),b=at(i);b[i]++;
  set(a,key==='024'?(minor(i)?2:8):(minor(i)?4:7));set(b,3);
  for(let j=i+1;j<6;j++)if(minor(i)||minor(j)){const b=a.slice();b[j]=1;set(b,6);}
 }
 for(const p of new Set([...X.keys(),...A.keys()]))
  need((A.get(p)??0)%m===(X.get(p)??0),'quadratic formula for normalized determinant');
 for(const v of A.values())need(v%27===0,'integral F/27');
 let checked=A.size;
 for(let j=0;j<=2;j++){
  const mask=maskFor(key,j),C=directionsOrdinary(record,mask,729);
  const U=new Map(C.map(([t,k,v])=>[t.join('')+':'+k,v]));
  const E=new Map();
  const put=(r,k,a)=>E.set(r+':'+k,a);
  if(j===1){
   for(let i=0;i<6;i++)if(!minor(i))put(at(i).join(''),1,81*(mask[i]?1:2));
   put(zero,2,81);
  }else{
   const majoritySum=Array.from({length:6},(_,i)=>i).filter(i=>!minor(i)&&(j===0?mask[i]:!mask[i]));
   const slope=(key==='024'&&j===0)||(key==='042'&&j===2)?2:1;
   const slopeS=key==='024'?(j===0?2:1):(j===0?2:1);
   put(zero,1,slope*81);put(zero,2,243);put(zero,3,slope*243);
   for(const i of majoritySum){
    const a=at(i).join('');put(a,1,slopeS*81);put(a,2,(key==='024'?2:1)*243);
   }
  }
  for(const p of new Set([...U.keys(),...E.keys()])){
   const k=Number(p.split(':')[1]);if(!k)continue;
   const modulus=j===1||k===1?243:729;
   need((U.get(p)??0)%modulus===(E.get(p)??0)%modulus,'directional ordinary coefficient');
   checked++;
  }
 }
 return checked;
}
function invB(a,p){
 let x=p,y=(a%p+p)%p,s=0n,t=1n;
 while(y){const d=x/y;[x,y]=[y,x-d*y];[s,t]=[t,s-d*t];}
 need(x===1n,'frame basis unit');return (s%p+p)%p;
}
function rawNormalizedAudit(d){
 const D=3n**40n,reduce=x=>(x%D+D)%D;
 const H=coeffs[d].map((x,j)=>{
  const div=3n**BigInt(6-j);need(BigInt(x)%div===0n,'integral alpha/3 coefficients');
  return reduce(BigInt(x)/div*invB(2n**BigInt(6-j),D));
 });
 const raw=referenceDet(H,D),R=ring3(d,7);
 let seed=81736,count=0;
 const rng=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>9)%n;};
 for(const key of ['024','042'])for(let j=0;j<3;j++){
  const mask=maskFor(key,j);
  for(let i=0;i<40;){
   let u=rng(26),x=Array.from({length:6},(_,i)=>rng(67)+(mask[i]?u:0));
   const cut=+key[1],S=[x.slice(0,cut),x.slice(cut)];
   if(S.some(a=>new Set(a).size!==a.length))continue;
   const e=S.flatMap((a,r)=>a.map(q=>3*q+r+1));
   let d0=9n;
   for(const a of S)for(let k=0;k<a.length;k++)for(let j=0;j<k;j++)d0*=BigInt(a[k]-a[j]);
   let b=1n;while(d0%(3n*b)===0n)b*=3n;
   const C=raw(e),r=evalF(R,key,x);
   need(C%b===0n&&R.b(r)===0,'raw factor normalization');
   const f=4n*(C/b)*invB(d0/b,2187n)%2187n;
   need(f===BigInt(R.a(r)%2187),'independent signed power basis determinant');
   count++;i++;
  }
 }
 return count;
}
function witness(d){
 const x=d===432?[1,5,10,9,4,7]:[4,3,9,11,6,3],points=d===432?[2,0,6]:[1,5,8],mask=maskFor('024',0);
 const R=ring3(d,9),e=x.map((q,i)=>3*q+(i<2?1:2));
 const H=u=>{
  const F=evalF(R,'024',x.map((a,i)=>a+(mask[i]?u:0)));
  need(R.a(F)%243===0&&R.b(F)===0,'cubic branch is integral');
  return R.a(F)/243;
 };
 const values=points.map((u,i)=>{
  const h=H(u),difference=rmod(H(u+9)-h,81),k=difference/9;
  need(difference%9===0,'first derivative mod9');
  need(i===0?h%3===0&&k%3!==0:h%27===0&&k%3===0&&k%9!==0,'Hensel conditions');
  return {u,valueMod81:h%81,derivativeMod9:k};
 });
 need((points[0]-points[1])%3!==0&&(points[0]-points[2])%3!==0&&(points[1]-points[2])%9!==0,'disjoint Hensel root neighborhoods');
 return {low:e.filter((_,i)=>!mask[i]).sort((a,b)=>a-b),shifted:e.filter((_,i)=>mask[i]).sort((a,b)=>a-b),values};
}

function deepWitness(d){
 // The shape and first two root digits are verified with the independent chart above.
 const x=d===432?[1,5,10,9,4,7]:[4,3,9,11,6,3],i0=d===432?[2,0,6]:[1,5,8];
 const modulus=3n**85n,red=z=>(z%modulus+modulus)%modulus;
 const H=coeffs[d].map((a,j)=>red((BigInt(a)/3n**BigInt(6-j))*invB(2n**BigInt(6-j),modulus)));
 const raw=referenceDet(H,modulus),m=3n**22n;
 const value=u=>{
  const q=x.map((a,i)=>BigInt(a)+(i>=2&&i<=4?u:0n)),ex=q.map((a,i)=>3n*a+BigInt(i<2?1:2));
  let denom=3n**7n;
  for(const a of [q.slice(0,2),q.slice(2)])for(let i=1;i<a.length;i++)for(let j=0;j<i;j++)denom*=a[i]-a[j];
  need(denom!==0n,'distinct probe exponents');
  let c=1n;while(denom%(3n*c)===0n)c*=3n;
  need((modulus/c)%m===0n,'exact divided precision');
  const r=raw(ex);
  need(r%c===0n,'normalized raw determinant integral');
  return 4n*(r/c)*invB(denom/c,m)%m;
 };
 const roots=[];
 for(let i=0;i<3;i++){
  let q=BigInt(i0[i]);
  const start=i===0?1:2;
  for(let k=start+1;k<=20;k++){
   const step=3n**BigInt(k-1),prec=3n**BigInt(k+(i!==0?1:0));
   const hit=[q,q+step,q+2n*step].filter(u=>value(u)%prec===0n);
   need(hit.length===1,'unique deeper digit on Hensel ball');q=hit[0];
  }
  roots.push(q.toString());
 }
 return {digits:20,roots};
}
function ch(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return BigInt(a);}
function v3(x){let v=0;if(!x)return 1000;while(x%3n===0n){x/=3n;v++;}return v;}
function valuation(a){return Math.min(2*v3(a[0]),2*v3(a[1])+1);}
function model(H){
 const H0=H.map((x,i)=>{const m=3n**BigInt(6-i);need(x%m===0n,'alpha scaling');return x/m;});
 return H0.map((_,i)=>{
  const num=H0.reduce((s,h,j)=>j<i?s:s+h*ch(j,i)*2n**BigInt(j),0n),d=3n**BigInt(Math.ceil((6-i)/2));
  need(num%d===0n,'integral t');return i%2?[0n,num/d]:[num/d,0n];
 });
}
function quadratic432(N=100) {
 const H=coeffs[432].map(BigInt);
 const M=3n**BigInt(N),powers=Array.from({length:N+1},(_,i)=>3n**BigInt(i)),r=x=>(x%M+M)%M;
 const val=x=>(x%3n+3n)%3n,add=(a,b)=>[r(a[0]+b[0]),r(a[1]+b[1])],minus=(a,b)=>[r(a[0]-b[0]),r(a[1]-b[1])];
 const mul=(a,b)=>[r(a[0]*b[0]+3n*a[1]*b[1]),r(a[0]*b[1]+a[1]*b[0])];
 const raw=model(H),inv64=inv(64n,M),G=raw.map(a=>a.map(x=>r(x*inv64)));
 const zero=()=>[0n,0n],pi=[0n,1n],one=[1n,0n];
 const f=[[M-1n,0n],zero(),zero(),one],g=[one,zero(),zero(),one];
 function prod(a,b,kind=mul){
  const x=Array.from({length:a.length+b.length-1},zero);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]=add(x[i+j],kind(a[i],b[j]));
  return x;
 }
 for(let k=1;k<2*N;k++){
  const p=powers[k>>1],q=k&1,scale=x=>q?[0n,p*x]:[p*x,0n];
  const fg=prod(f,g),err=fg.slice(0,6).map((x,i)=>{
   const a=minus(G[i],x);need(valuation(a)>=k,'Hensel factor digit');
   return val(a[q]/p);
  });
  for(let i=0;i<3;i++){
   f[i]=add(f[i],scale(val(2n*(err[i]+err[i+3]))));
   g[i]=add(g[i],scale(val(err[i]-err[i+3])));
  }
 }
 const FG=prod(f,g);
 need(FG.every((z,i)=>z[0]===G[i][0]&&z[1]===G[i][1]),'full p-adic factor product');
 const chart=[1n,-1n].map(c=>G.map((_,i)=>{
  const a=G.reduce((v,h,j)=>j<i?v:add(v,h.map(z=>r(z*ch(j,i)*c**BigInt(j-i)))),zero());
  return valuation(a);
 }));
 need(chart.every(a=>a.join(',')==='2,2,2,0,2,2,0'),'shifted Newton and derivative data');
 const L=[[1n,0n]];for(let j=1;j<=3;j++)L.push(mul(L[j-1],[0n,6n]));
 function encode(a){
  const q=Array.from({length:4},zero);
  for(let j=0;j<=3;j++)for(let i=0;i<=j;i++){
   const c=ch(j,i)*(-6n)**BigInt(j-i);
   q[i]=add(q[i],mul(a[j],L[3-j]).map(z=>r(z*c)));
  }
  return q;
 }
 const center=x=>{const y=r(x);return y>M/2n?y-M:y;};
 const ex=a=>encode(a).map(([x,y])=>[center(2n*x),center(2n*y)]);
 const f1=ex(f),g1=ex(g);
 need(f1.every(([a,b],i)=>a===g1[i][0]&&b===-g1[i][1]),'quadratic conjugates');
 const ab=Array.from({length:7},zero);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  const [a,b]=f1[i],[c,d]=g1[j];ab[i+j][0]+=a*c+3n*b*d;ab[i+j][1]+=a*d+b*c;
 }
 need(ab.every(([x,y],i)=>x===4n*H[i]&&y===0n)&&f1[3][0]===2n&&f1[3][1]===0n,'exact algebraic cubic factorization');
 return {f1,g1,chart,digits:N};
}
function inv(x,p){
 let a=p,b=x,s=0n,t=1n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 need(a===1n,'inverse');return (s%p+p)%p;
}


function buildLiftTable(record){
 const keys=[],map=new Map();
 for(const [x,coefficient] of record){
  need(coefficient%27===0&&x.reduce((s,a)=>s+a,0)<7,'normalization for lift table');
  const a=x.slice(0,3),b=x.slice(3,6),k=b.join('');
  if(!map.has(k)){map.set(k,[]);keys.push(b);}
  map.get(k).push([a,coefficient/27]);
 }
 const W=keys.length,n=9**3,rows=new Uint8Array(n*W),ends=new Uint8Array(n*W),table=new Uint8Array(n*n);
 const funcs=keys.map(x=>map.get(x.join(''))),powers=Array.from({length:9},(_,i)=>{
  const a=[1];for(let j=1;j<8;j++)a.push(a[j-1]*i%81);return a;
 });
 for(let k=0;k<n;k++){
  const x=powers[k%9],y=powers[Math.floor(k/9)%9],z=powers[Math.floor(k/81)];
  for(let l=0;l<W;l++){
   const [i,j,h]=keys[l];ends[k*W+l]=x[i]*y[j]*z[h]%81;
   let s=0;
   for(const [[a,b,c],v] of funcs[l])s+=v*x[a]*y[b]*z[c];
   rows[k*W+l]=s%81;
  }
 }
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){
  let s=0;for(let k=0;k<W;k++)s+=rows[i*W+k]*ends[j*W+k];
  table[i+n*j]=s%81;
 }
 return table;
}
function getChart(a,b,c,d,r){
 const e=[0,a,b,r,r+c,r+d],pop=[0,0,0];
 for(const n of e)pop[n%3]++;
 const missing=pop.indexOf(0),minor=pop.indexOf(2);
 if(missing<0||minor<0||!pop.includes(4))return null;
 const x=[],j=[],phase=[];
 for(let k=1;k<=2;k++)for(let i=0;i<6;i++)if(rmod(e[i]-missing,3)===k){
  x.push(Math.floor((e[i]-missing)/3));j.push(i);phase.push(k);
 }
 return {x,j,minority:(minor-missing+3)%3,phase,r,missing};
}
function makeTables(d,record){
 const patches=new Array(27**4);
 let used=0;
 for(let a=0;a<27;a++)for(let b=0;b<27;b++)for(let c=0;c<27;c++)for(let d0=0;d0<27;d0++){
  for(let r=0;r<3;r++){
   const z=caseForOffsets(a,b,c,d0,r);if(!z)continue;
   const hit=[];
   for(let u=0;u<3;u++)if(mod9Fover27(d,z,u)===0)hit.push(u);
   if(!hit.length)break;
   const chart=getChart(a,b,c,d0,r);
   chart.hit=hit;chart.key=chart.minority===1?'024':'042';
   chart.ism=chart.phase.map(k=>k===chart.minority);
   chart.moving=chart.j.map(i=>i>=3);
   const o=a+27*b+729*c+19683*d0;
   patches[o]=chart;used++;
   break;
  }
 }
 return {table:[buildLiftTable(record["024"]),buildLiftTable(record["042"])],patches,used};
}
function evaluate81(tables,chart,exponents,u){
 const e=exponents,ph=chart.ism,p=chart.missing,seq=chart.j,moves=chart.moving,x=[],hi=[];
 let o=0,g=1,M=0,S=0;
 for(let i=0;i<6;i++){
  const q=Math.floor((e[seq[i]]-p)/3)+(moves[i]?u:0),d=rmod(q,9);
  x.push(d);hi.push((q-d)/9);o+=g*d;g*=9;
  if(ph[i])M+=d;else S+=d;
 }
 const a=chart.minority===1?2:4,b=chart.minority===1?8:7;
 let h=0;
 for(let i=0;i<6;i++)h+=hi[i]*(ph[i]?a+6*(M+S):b+6*(M+x[i]));
 return rmod(tables.table[chart.minority-1][o]+9*h,81);
}
function auditFast(d,tables){
 const R=ring3(d,8);let seed=319432;
 const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
 let tested=0;
 while(tested<240){
  const a=rng(1792),b=rng(1792),c=rng(1792),d0=rng(1792),r=rng(3),u=rng(9831),z=getChart(a,b,c,d0,r);
  if(!z)continue;
  z.ism=z.phase.map(k=>k===z.minority);z.moving=z.j.map(i=>i>=3);
  const e=[0,a,b,r,r+c,r+d0],x=z.x.map((q,i)=>q+(z.moving[i]?u:0)),y=evalF(R,z.minority===1?'024':'042',x);
  const value=R.a(y)/27%81;
  need(value===evaluate81(tables,z,e,u),'exact Taylor table');
  need(value===evaluate81(tables,z,e,u+27),'modulo-27 shift period');
  tested++;
 }
 return tested;
}
function expandedTriples(B,tables){
 need(Number.isInteger(B)&&B>=65&&B<=128,'sweep width in 65..128');
 const upper=tripleCutoff(B-1,B,B-1,B)-1+B,p=1000003,Q=modTable(p,upper);
 let retry;
 const result={width:B,nominal:0,checked:0,charts:0,withHigherDigit:0,projectionCount:0,fallback:[],samples:[]};
 const e=[0,0,0,0,0,0],Q0=tables.patches;
 const coarse=[0,3,6],fine=[0,9,18],res=Array.from({length:B+1},(_,i)=>i%27);
 for(let a=1;a<B;a++)for(let b=a+1;b<=B;b++){
  const prefix=res[a]+27*res[b],Pj=Q.projection(a,b);result.projectionCount++;
  e[1]=a;e[2]=b;
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   if(b<=64&&d<=64)continue;
   const lo=Math.max(b+1,769-d),hi=tripleCutoff(a,b,c,d)-1;
   if(lo>hi)continue;
   result.nominal+=hi-lo+1;
   const start=prefix+729*res[c]+19683*res[d],q=Q0[start];
   if(!q)continue;result.charts++;
   const r=q.r;e[3]=r;e[4]=r+c;e[5]=r+d;
   for(const hit of q.hit)for(const z of coarse){
    const u0=hit+z,v=evaluate81(tables,q,e,u0);
    if(v%27)continue;
    for(const h of fine){
     const u=u0+h,g=h===0?v:evaluate81(tables,q,e,u);
     if(g)continue;
     const k=r+3*u,first=lo+rmod(k-lo,81);
     if(first>hi)continue;
     result.withHigherDigit++;
     for(let T=first;T<=hi;T+=81){
      result.checked++;
      if(!Pj(T,T+c,T+d)){
       const ex=[0,a,b,T,T+c,T+d];result.fallback.push(ex);
       retry??=modTable(1000033,upper);need(retry(ex),'remaining modular fallback');
      }
      if(result.checked%5000053===1)result.samples.push([0,a,b,T,T+c,T+d]);
     }
    }
   }
  }
 }
 return result;
}

function independentNominal(width){
 function buckets(B){
  const groups=Array.from({length:5},()=>[]);
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   const x=32*c+183*d;groups[x%5].push(x);
  }
  return groups.map(v=>{
   v.sort((a,b)=>a-b);const prefix=[0];for(const x of v)prefix.push(prefix.at(-1)+x);
   return {v,prefix};
  });
 }
 const full=buckets(width),old=buckets(64);
 function count(tab,a,b){
  const C=38*a+184*b-3828;
  let s=0;
  for(let r=0;r<5;r++){
   const {v,prefix}=tab[r];let lo=0,hi=v.length;
   while(lo<hi){const mid=(lo+hi)>>1;if(v[mid]+C>0)hi=mid;else lo=mid+1;}
   const add=rmod(-C-r,5),n=v.length-lo;
   const z=prefix.at(-1)-prefix[lo]+(C+add)*n;
   need(z%5===0,'exact nominal count');
   s+=z/5;
  }
  return s;
 }
 let sum=0;
 for(let a=1;a<width;a++)for(let b=a+1;b<=width;b++)sum+=count(full,a,b)-(b<=64?count(old,a,b):0);
 return sum;
}


function baselineWork(B){
 const phase=new Int8Array(9**4).fill(-1);
 for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++){
  let found=-1;
  for(let r=0;r<3;r++){
   const s=caseForOffsets(a,b,c,d,r);if(!s||mod9Fover27(1323,s,0)%3)continue;
   need(found<0,'unique old mod-9 phase');found=r;
  }
  phase[a+9*b+81*c+729*d]=found;
 }
 let count=0;
 for(let a=1;a<B;a++)for(let b=a+1;b<=B;b++){
  const p=a%9+9*(b%9);
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   if(b<=64&&d<=64)continue;
   const r=phase[p+81*(c%9)+729*(d%9)];
   if(r<0)continue;
   const lo=769-d,hi=tripleCutoff(a,b,c,d)-1;
   const first=lo+rmod(r-lo,3);
   if(first<=hi)count+=Math.floor((hi-first)/3)+1;
  }
 }
 return count;
}

function auditFinite(result){
 const A=referenceDet(H,1000003n),B=referenceDet(H,1000033n);
 for(const e of result.fallback)need(A(e)===0n&&B(e)!==0n,'independent raw check of every fallback');
 for(const e of result.samples)need(A(e)!==0n||B(e)!==0n,'independent raw check of sample');
 need(result.nominal===independentNominal(result.width),'independent nominal case count');
 return {comparisons:2*result.fallback.length+result.samples.length};
}

function census243(d,tables){
 const p=tables.patches;let certified=(27**4-tables.used)*6561,rawImages=0;
 for(let n=0;n<p.length;n++){
  const q=p[n];if(!q)continue;
  const a=n%27,b=Math.floor(n/27)%27,c=Math.floor(n/729)%27,d0=Math.floor(n/19683);
  const r=q.r,e=[0,a,b,r,r+c,r+d0],images=[0,0,0];
  for(const u0 of q.hit)for(let u=u0;u<27;u+=3){
   const value=evaluate81(tables,q,e,u);need(value%9===0,'coarse residue root');
   for(let slope=0;slope<3;slope++)images[slope]|=1<<rmod(-value/9-3*slope*u,9);
  }
  let bad=0;for(const w of images)for(let z=w;z;z&=z-1)bad++;
  rawImages+=bad;certified+=(27-bad)*243;
 }
 const denominator=243**4,crt=10*denominator+6*certified;
 return {d,certified,denominator,rawImages,share:certified/denominator,
  ...(d===432?{parityCrt:crt,parityDenominator:16*denominator,parityShare:crt/(16*denominator)}:{})};
}

function auditShapeImages(tables){
 let state=83521,checked=0;
 const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>10)%n;};
 const slots=[1,2,4,5];
 for(let j=0;j<48;j++){
  let n;do{n=rand(27**4);}while(!tables.patches[n]);
  const q=tables.patches[n],r=q.r,e=[0,n%27,Math.floor(n/27)%27,r,r+Math.floor(n/729)%27,r+Math.floor(n/19683)];
  const A=[],B=[];
  function f(v){return evaluate81(tables,q,e,v);}
  const f0=f(0),f1=f(1);
  for(const i of slots){
   e[i]+=27;const a=rmod(f(0)-f0,81),b=rmod(f(1)-f1,81);e[i]-=27;
   need(a%9===0&&b%9===0,'shape-gradient offset');
   A.push(a/9);B.push(rmod((b-a)/9,9));
  }
  const hist=Array(27).fill(0);
  for(let n0=0;n0<6561;n0++){
   let k=n0,a=0,b=0;for(let i=0;i<4;i++){a+=A[i]*(k%9);b+=B[i]*(k%9);k=Math.floor(k/9);}
   need(b%3===0,'shape-gradient linear direction');hist[a%9+9*(b/3%3)]++;
  }
  need(hist.every(n=>n===243),'uniform Taylor image');
  const u=rand(27),p=f(u),hi=slots.map(()=>rand(9));
  let scalar=0;
  for(let i=0;i<4;i++){e[slots[i]]+=27*hi[i];scalar+=hi[i]*(A[i]+u*B[i]);}
  need(f(u)===rmod(p+9*scalar,81),'independent lifted-shape check');
  checked++;
 }
 return checked;
}

const F432=quadratic432();
console.log(JSON.stringify({quadraticField:3,monicCubicNumerator:F432.f1.map(v=>v.map(String)),shiftedChart:F432.chart}));
let table1323;
for(const d of [432,1323]){
 const records={},coefficientComparisons=[];
 for(const key of ['024','042']){
  const row=coeffsOrdinary(d,key,9,7);
  coefficientComparisons.push(expectations(key,d,row));
  records[key]=row;
 }
 const shape=shapeCensus(d),table=makeTables(d,records),shape243=census243(d,table);
 need(shape.pass27===484785&&shape.pass81===40054905&&shape243.certified===3254013243,'exact shape censuses');
 const imageAudit=auditShapeImages(table);
 if(d===1323)table1323=table;
 console.log(JSON.stringify({d,coefficientComparisons,rawNormalized:rawNormalizedAudit(d),
  proofOfThreeLocalRoots:witness(d),deepRootDigits:deepWitness(d),shape,shape243,imageAudit}));
}
let paritySafe=0;
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)for(let d=0;d<2;d++){
 const A=3-a-b,B=3-c-d,k=[A+B,A+3-B].filter(n=>n===1||n===5).length;
 need(k<=1,'parity phase uniqueness');if(!k)paritySafe++;
}
need(paritySafe===10&&paritySafe*81**4+(16-paritySafe)*40054905===670796640,'CRT shape count');
if(!process.argv.includes('--local')){
 const width=Number(process.argv[2]??128),tables=table1323;
 const fastAudit=auditFast(1323,tables);
 need(tables.used===46656,'coarse chart count');
 console.log(JSON.stringify({coarseCharts:tables.used,fastAudit}));
 const result=expandedTriples(width,tables);
 const audit=auditFinite(result),priorDigitCount=baselineWork(width);
 if(width===128)need(result.nominal===395193210918&&priorDigitCount===15957093302&&
  result.checked===591207360&&result.fallback.length===570&&audit.comparisons===1259,'width-128 exact counts');
 console.log(JSON.stringify({result,audit,priorDigitCount}));
}

