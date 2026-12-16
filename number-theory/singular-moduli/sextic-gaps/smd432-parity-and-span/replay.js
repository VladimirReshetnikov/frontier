// Node.js exact parity and valuation certificate at discriminant -432.
"use strict";

const H=["42889619864187195342544128412237640625000000000000","3869372376492639837782614434923625000000000000","34904627315764077727184412247908187500000000","1007059405271040783775694468925000000000","280179539493990596285512318134750000","-22804995243537595825782822000","1"].map(BigInt).map((v,j)=>v/4n**BigInt(6-j));
function ch(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
function need(x,m){if(!x)throw Error(m)}
function normalized(K){
 const q=2**K,mask=q-1;
 const msk=BigInt(mask), ni=Array(q);
 const enc=(a,b)=>(a&mask)+q*(b&mask),a=x=>x&mask,b=x=>x>>K;
 function add(x,y){return enc(a(x)+a(y),b(x)+b(y))}
 const neg=x=>enc(-a(x),-b(x));
 function mul(x,y){const A=a(x),B=b(x),C=a(y),D=b(y);return enc(A*C+3*B*D,A*D+B*C)}
 function sqinv(x){let v=1;for(let j=1;j<K;j*=2)v=(v*(2-x*v))&mask;return v}
 for(let i=1;i<q;i+=2)ni[i]=sqinv(i);
 const ctz=n=>31-Math.clz32(n&-n);
 function ord(x){
  const t=(a(x)*a(x)-3*b(x)*b(x))&(q*q-1);
  return t?ctz(t):2*K;
 }
 function divide(x,v){
  const j=v>>1,A=a(x)>>j,B=b(x)>>j;
  if(!(v&1))return enc(A,B);
  return enc((A+3*B)>>1,(A+B)>>1);
 }
 function unitInv(x){const v=ni[(a(x)*a(x)-3*b(x)*b(x))&mask];need(v!==undefined,"unit inverse");return enc(v*a(x),-v*b(x))}
 const poly=[];
 for(let i=0;i<6;i++){
  const c=[0n,0n],p=2n**BigInt(6-i);
  for(let j=i;j<=6;j++)c[j%2]+=3n**BigInt(Math.floor(j/2))*ch(j,i)*H[j];
  need(c.every(x=>x%p===0n),"integral shifted polynomial");
  poly.push(enc(...c.map(x=>Number((x/p)&msk)*ni[27&mask])));
 }
 function tmul(A,B){
  const t=Array(11).fill(0);
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)t[i+j]=add(t[i+j],mul(A[i],B[j]));
  for(let j=10;j>=6;j--)for(let k=0;k<6;k++)t[j-6+k]=add(t[j-6+k],neg(mul(t[j],poly[k])));
  return t.slice(0,6);
 }
 const cap=K+9, e=[0],u=[1],S=[[1]],D=[[1,0,0,0,0,0]];
 for(let h=1;h<=cap;h++){
  const v=ctz(h);e[h]=2*h-(2*(h-1)-e[h-1]+v);u[h]=u[h-1]*(h>>v)&mask;
  S.push(Array.from({length:h+1},(_,j)=>((S[h-1][j-1]??0)-(h-1)*(S[h-1][j]??0))&mask));
  D.push(tmul(D[h-1],[0,1,1,0,0,0]));
 }
 const parity=D.map(v=>tmul(v,[1,2,0,0,0,0]));
 function columns(r,n){
  const hs=Array(cap+1).fill(0);hs[0]=1;
  const pow=r?parity:D;
  const A=[];
  for(let j=0;j<n.length;j++){
   for(let k=1;k<=cap;k++)hs[k]=(hs[k]+n[j]*hs[k-1])&mask;
   const V=[0,0,0,0,0,0];
   for(let h=j;h<=cap;h++){
    const k=e[h]-e[j];if(k>=K)continue;need(k>=0,"column coefficient integral");
    let z=0;for(let i=j;i<=h;i++)z=(z+S[h][i]*hs[i-j])&mask;
    z=(z*u[j]*ni[u[h]]*2**k)&mask;
    for(let l=0;l<6;l++)V[l]=add(V[l],mul(z,pow[h][l]));
   }
   A.push(V);
  }
  return A;
 }
 function determinant(cols){
  const M=cols.map(x=>x.slice());let d=1,v=0;
  for(let j=0;j<6;j++){
   let bi=-1,bj=-1,bv=2*K;
   for(let a=j;a<6&&bv;a++)for(let b=j;b<6;b++){
    const h=ord(M[a][b]);if(h<bv){bi=a;bj=b;bv=h;if(!bv)break}
   }
   v+=bv;if(v>=2*K||bi<0)return 0;
   if(bi!==j){[M[j],M[bi]]=[M[bi],M[j]];d=neg(d)}
   if(bj!==j){for(const r of M)[r[j],r[bj]]=[r[bj],r[j]];d=neg(d)}
   const pivot=M[j][j],inv=unitInv(divide(pivot,bv));
   d=mul(d,pivot);
   for(let i=j+1;i<6;i++){
    if(M[i][j]===0)continue;
    const t=mul(inv,divide(M[i][j],bv));
    for(let k=j+1;k<6;k++)M[i][k]=add(M[i][k],neg(mul(t,M[j][k])));
    need(add(M[i][j],neg(mul(t,pivot)))===0,"ramified exact elimination");
   }
  }
  return d;
 }
 return {columns,determinant,ord,q,poly,tmul};
}
function sample(K,N){
 const C=normalized(K);let state=313;
 const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0; return state>>>(32-K)};
 return [1,2,3,4,5].map(n=>{
  let count=Array(2*K+1).fill(0),ex={};
  for(let i=0;i<N;i++){
   const A=Array.from({length:n},rand).sort((a,b)=>a-b),B=Array.from({length:6-n},rand).sort((a,b)=>a-b);
   const k=C.ord(C.determinant([...C.columns(0,A),...C.columns(1,B)]));count[k]++;ex[k]=[A,B];
  }
  return {n,count,ex};
 });
}

function multiList(m,R){
 const A=[];function run(x,v){if(v.length===m){A.push(v);return}for(let j=x;j<R;j++)run(j,[...v,j])}run(0,[]);return A;
}
function stencil432(K,goal,sizes,L){
 const F=normalized(K),q=F.q;
 const lattice=[];
 function add(t,z){
  if(z.length===6){lattice.push(z);return}
  for(let j=0;j<=t;j++)add(t-j,[...z,j]);
 }
 add(Math.floor((2*K-1)/(Math.log2(L)*2)),[]);
 const glob=[];
 function diff(x,y){return ((x%q-y%q+q)%q)+q*((Math.floor(x/q)-Math.floor(y/q)+q)%q)}
 for(const n of sizes){
  const result={n,L,total:0,byVal:{},patterns:[]},cache=[new Map(),new Map()];
  function col(r,rep){const k=rep.join(",");if(!cache[r].has(k))cache[r].set(k,F.columns(r,rep));return cache[r].get(k)}
  function det(A,B){return F.determinant([...col(0,A),...col(1,B)])}
  for(const A of multiList(n,L))for(const B of multiList(6-n,L)){
   const baseline=det(A,B), v=F.ord(baseline), precision=goal??Math.min(2*K,v+1);
   const stable=lattice.every(z=>F.ord(diff(det(A.map((a,i)=>a+L*z[i]),B.map((b,i)=>b+L*z[n+i])),baseline))>=precision);
   const label=stable?String(v):"vary";
   result.byVal[label]=(result.byVal[label]??0)+1;
   result.total++;result.patterns.push([A,B,v,stable]);
  }
  glob.push(result);
 }
 return glob;
}

function oddIsometry(){
 const C=normalized(8),D=[0,1,1,0,0,0],one=[1,0,0,0,0,0],y=[1,2,0,0,0,0];
 const extras=[y];for(let h=1;h<6;h++)extras.push(C.tmul(extras.at(-1),D));
 const seen=Array.from({length:6},()=>new Map()), K=[6,5,4,2,2,0], residues=[0,16,0,0,0,0];
 for(let h=0;h<=4;h++){
  function recurse(v,left){
   if(v.length===5){
    const P=C.determinant([...C.columns(0,v),extras[h]]);
    // The a component is the rational determinant; its radical component is exactly zero.
    need(P<C.q,"rational normalized determinant");
    need(((P-residues[h])&(2**K[h]-1))===0,"constant stencil of cofactor");
    seen[h].set(C.ord(P),(seen[h].get(C.ord(P))??0)+1);
    return;
   }
   for(let i=0;i<=left;i++)recurse([...v,i],left-i);
  }
  recurse([],K[h]);
 }
 return seen.map(M=>Object.fromEntries(M));
}

function fullFiveOne(){
 const C=normalized(11), R=128, prec=C.q;
 const keys=[];
 function grid(s,k){if(s.length===6){keys.push(s);return}for(let i=0;i<=k;i++)grid([...s,i],k-i)}
 grid([],7);
 const values=new Map();
 for(const x of keys){
  const d=C.determinant([...C.columns(0,x.slice(0,5)),...C.columns(1,[x[5]])]);
  need(d<prec,"rational normalized determinant");
  values.set(x.join(""),d);
 }
 const facts=Array.from({length:8},(_,i)=>Array.from({length:i},(_,j)=>j+1).reduce((a,b)=>a*b,1));
 const fall=[[1]];
 for(let h=1;h<=7;h++)fall[h]=Array.from({length:h+1},(_,j)=>((fall[h-1][j-1]??0)-(h-1)*(fall[h-1][j]??0))&127);
 const result=new Map();
 for(const x of keys){
  const d=x.reduce((s,k)=>s*facts[k],1);
  let a=0;
  function diff(y,i,w){
   if(i===6){a=(a+w*values.get(y.join("")))&(prec-1);return}
   for(let j=0;j<=x[i];j++)diff([...y,j],i+1,w*Number(ch(x[i],j))*((x[i]-j)%2?-1:1));
  }
  diff([],0,1);
  let pow=1, odd=d;while(!(odd&1)){odd>>=1;pow*=2}
  need(!(a%pow),"exact Newton factorial division");
  let k=1;while((k*odd&127)!==1)k+=2;
  const v=(a/pow*k)&127;
  function term(y,i,coef){
   if(!coef)return;
   if(i===6){const key=y.join("");result.set(key,((result.get(key)??0)+coef)&127);return}
   for(let j=0;j<fall[x[i]].length;j++)term([...y,j],i+1,(coef*fall[x[i]][j])&127);
  }
  term([],0,v);
 }
 const data=[...result].filter(([,v])=>v).sort();
 const expected=["000000",...Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i===j?"1":"0").join(""))].sort();
 need(data.map(([s,v])=>s).join(",")===expected.join(",")&&data.every(([,v])=>v===64),"simple analytic linear reduction");
 return {nodes:values.size,coefficients:data};
}

const rawH=["42889619864187195342544128412237640625000000000000","3869372376492639837782614434923625000000000000","34904627315764077727184412247908187500000000","1007059405271040783775694468925000000000","280179539493990596285512318134750000","-22804995243537595825782822000","1"].map(BigInt);
function cofactors(M){
 const out=[];
 function det(M0){let A=M0.map(x=>x.slice()),d=1n,p=1n;for(let i=0;i<A.length-1;i++){
  let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;
  if(j!==i){[A[i],A[j]]=[A[j],A[i]];d=-d}
  const q=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++){
   const v=q*A[j][k]-A[j][i]*A[i][k];need(v%p===0n,"Bareiss exact");A[j][k]=v/p;
  }
  for(let j=i+1;j<A.length;j++)A[j][i]=0n;p=q;
 }return d*A.at(-1).at(-1)}
 for(let i=0;i<6;i++){const A=Array.from({length:6},(_,j)=>j).filter(j=>j!==i).map(j=>M.map(x=>x[j]));const d=det(A);out.push((i+5)%2?-d:d)}
 return out;
}
function rawDetQ(modulus){
 const mod=x=>(x%modulus+modulus)%modulus;
 const prod=(a,b)=>{
  const P=Array(11).fill(0n);for(let i=0;i<6;i++)for(let j=0;j<6;j++)P[i+j]+=a[i]*b[j];
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)P[j-6+i]-=P[j]*(H[i]%modulus);
  return P.slice(0,6).map(mod);
 };
 const one=[1n,0n,0n,0n,0n,0n],x=[0n,1n,0n,0n,0n,0n],square=prod(x,x);
 const W=[one];for(let i=1;i<=4;i++)W.push(prod(W[i-1],square));
 const row=cofactors(W).map(mod);
 return q=>{
  let a=x,b=square;while(q){if(q&1n)a=prod(a,b);b=prod(b,b);q>>=1n}
  return mod(a.reduce((x,t,i)=>x+t*row[i],0n));
 };
}
function explicit432(){
 const bound=R=>rawH.map((x,i)=>(x<0n?-x:x)*R**BigInt(i)), sum=a=>a.reduce((s,t)=>s+t,0n);
 for(const [j,R] of [[5,2n**50n],[6,2n**100n]]){const s=bound(R);need(s[j]*2n>sum(s),"root circle "+j)}
 need(-rawH[5]-5n*2n**50n>2n**90n,"principal root lower bound");
 const Fs=[1000003n,67108859n].map(rawDetQ);let cross=0;
 for(let q=0;q<=150;q++){const v=Fs[0](BigInt(q));if(!v){cross++;need(Fs[1](BigInt(q)),"finite rational nonvanishing")}}
 const det=rawDetQ(1n<<85n);let r=0n;
 for(let k=1;k<=64;k++){
  const step=1n<<BigInt(k-1),mask=(1n<<BigInt(11+k))-1n;
  const u=det(r)&mask,v=det(r+step)&mask;
  need(Number(!u)+Number(!v)===1,"unique root digit");
  if(u)r+=step;
 }
 let v=det(r),ord=0;while(v&&!(v&1n)){ord++;v>>=1n}
 return {q:String(r),exponent:String(2n*r+1n),rawDetVal:ord,cross};
}

function auditVal432(){
 const q=1n<<96n, mask=q-1n, C=normalized(11);
 const p=[[1n,0n,0n,0n,0n,0n]];
 for(let n=1;n<=510;n++){
  const u=p[n-1];p.push(u.map((_,i)=>((u[i-1]??0n)-u[5]*H[i])&mask))
 }
 function val(x){if(!x)return 96;let v=0;while(!(x&1n)){v++;x>>=1n}return v}
 function raw(E){
  const c=cofactors(E.slice(0,5).map(n=>p[n]));
  return val(p[E[5]].reduce((z,x,i)=>z+x*c[i],0n)&mask);
 }
 function vd(X){let r=0;for(let j=0;j<X.length;j++)for(let i=0;i<j;i++)r+=val(BigInt(X[j]-X[i]));return r}
 const pure=raw([0,2,4,6,8,10]);need(pure===20,"raw even reference determinant");
 function polyCoefSquare(){
  const S=[6n];
  for(let k=1;k<=12;k++){
   let s=0n;for(let j=1;j<=Math.min(k,6);j++)s-=H[6-j]*(j===k?BigInt(j):S[k-j]);
   S.push(s);
  }
  const c=[1n];
  for(let k=1;k<=6;k++){
   let s=0n;for(let j=1;j<=k;j++)s-=c[k-j]*S[2*j];need(s%BigInt(k)===0n,"Newton identity");c.push(s/BigInt(k));
  }
  const Hsquare=c.reverse();
  return Hsquare.map((_,i)=>val(Hsquare.reduce((v,h,j)=>j<i?v:v+h*ch(j,i)*3n**BigInt(j-i),0n))-2*(6-i));
 }
 const ds=polyCoefSquare();need(ds.join(",")==="2,3,4,2,1,1,0","square logarithm depth strictly greater than two");
 let seed=784493;
 function take(n){
  const S=new Set();while(S.size<n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;S.add(seed%251)}
  return [...S].sort((a,b)=>a-b);
 }
 let tests=0;
 for(let m=0;m<=6;m++)for(let t=0;t<60;t++){
  const A=take(m),B=take(6-m),E=[...A.map(x=>2*x),...B.map(x=>2*x+1)];
  const V=vd(A)+vd(B),v=raw(E);
  if(m===0||m===6)need(v===12+V,"pure parity valuation");
  else if(m===2||m===4)need(v===V,"four plus two valuation");
  else if(m===3)need(v===V-2,"three plus three valuation");
  else{
   const d=C.ord(C.determinant([...C.columns(0,A),...C.columns(1,B)]))/2;
   need(d===Math.min(11,v-V),"five plus one valuation transfer");
  }
  tests++;
 }
 return {pureReferenceValuation:pure,squareTranslationV:ds,rawComparisons:tests};
}

const balanced=stencil432(4,7,[2,3,4],2).map(({n,total,byVal})=>({n,total,byVal}));
need(balanced.map(x=>`${x.total}:${x.byVal[6]}`).join(",")==="15:15,16:16,15:15","all balanced residue families");
const skew=stencil432(7,13,[1,5],2);
for(const {n,patterns} of skew)for(const [A,B,v,stable] of patterns){
 const sum=[...A,...B].reduce((x,y)=>x+y,0)&1;
 need(stable&&(v===12)===(sum===(n===1?1:0)),"closed mod-four rule");
}
const proof=fullFiveOne(), exact=explicit432();
need(exact.q==="4075552929921684049"&&exact.rawDetVal===77&&exact.cross===0,"canonical example");
const valuations=auditVal432(), derivativeChecks=oddIsometry();
console.log(JSON.stringify({balanced,skew:skew.map(({n,total,byVal})=>({n,total,byVal})),proof,exact,valuations,derivativeChecks}));

