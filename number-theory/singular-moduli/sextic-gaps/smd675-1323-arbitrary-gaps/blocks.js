#!/usr/bin/env node
'use strict';
// Exact local and finite-gap replay at discriminant -1323.
// Uses the delivered span-768 theorem and the necessary 4-2 residue obstruction modulo 9.
// Class polynomial republished in ProveIt revision 10802a6b360d5cdce48698261bc305e57a934b1f.

const H=["-72439556854674001987775810026867243692368764040380416000000000000000000","160646066542491131624777841902946733373266611306233856000000000000000","24790720034570729021150166040824934325726349537312768000000000000","4449399299679990355983977223021057142086975948324864000000000","-13649922805621928254271947049916308437038520074240000000","42320664238412524773562978234934635103614353408000","1"].map(BigInt);
function need(x,why){if(!x)throw Error(why);}
function v(x,p,k){let a=0;if(!x)return k;while(x%p===0n){x/=p;a++;}return a;}
function zmod(p){return x=>(x%p+p)%p;}
function factor(p,m,shift,K){
 const P=BigInt(p),M=P**BigInt(K),N=6-m,extra=3*m;
 const Hs=H.map((x,j)=>{
  const q=P**BigInt(shift*(6-j));need(x%q===0n,'integral Newton chart');return x/q;
 });
 const rp=zmod(P),F=Array(m).fill(0n).concat(1n),G=Hs.slice(m).map(rp);
 need(Hs.slice(0,m).every(x=>x%P===0n)&&G[0]!==0n,'coprime factorization at first digit');
 let inv=1n;while(inv*G[0]%P!==1n)inv++;
 const multiply=(a,b)=>{
  const x=Array(a.length+b.length-1).fill(0n);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]+=a[i]*b[j];return x;
 };
 const mod=rp,power=K+extra;
 let q=P;
 for(let k=1;k<power;k++,q*=P){
  const product=multiply(F,G);
  const Err=Hs.slice(0,6).map((x,j)=>{need((x-product[j])%q===0n,'Hensel lift agreement');return rp((x-product[j])/q);});
  const D=Array(m).fill(0n);
  for(let i=0;i<m;i++){
   let a=Err[i];
   for(let j=1;j<=i&&j<=N;j++)a-=G[j]*D[i-j];
   D[i]=rp(a*inv);
  }
  const C=multiply(D,G),E=Array(N).fill(0n);
  for(let j=0;j<N;j++)E[j]=rp(Err[m+j]-(C[m+j]??0n));
  for(let j=0;j<m;j++)F[j]+=q*D[j];
  for(let j=0;j<N;j++)G[j]+=q*E[j];
 }
 need(multiply(F,G).every((x,j)=>(x-Hs[j])%q===0n),'complete factor lift');
 const Fn=F.map((x,j)=>{
  const a=P**BigInt(3*(m-j));need(x%a===0n,'scale upper slope');return (x/a)%M;
 });
 const all=G.map(x=>x%M);
 need(Fn[0]%P!==0n&&all[0]%P!==0n,'unit slopes');
 return {Fn,G:all,modulus:M,p:P,K};
}
function discVal(f,p,K){
 const n=f.length-1,M=p**BigInt(K),r=zmod(M),s=[BigInt(n)];
 for(let i=1;i<=2*(n-1);i++){
  let q=i<=n?BigInt(i)*f[n-i]:0n;
  for(let j=1;j<=Math.min(i-1,n);j++)q+=f[n-j]*s[i-j];
  s.push(r(-q));
 }
 let a=Array(1<<n).fill(0n);a[0]=1n;
 for(let i=0;i<n;i++){
  const b=Array(1<<n).fill(0n);
  for(let mask=0;mask<(1<<n);mask++)if(a[mask]){
   let eps=1n;
   for(let j=n-1;j>=0;j--)if(mask&(1<<j))eps=-eps;
   else{const key=mask|(1<<j);b[key]=r(b[key]+eps*a[mask]*s[i+j]);}
  }
  a=b;
 }
 return v(a.at(-1),p,K);
}
function powerBasis(f,B,mod){
 const n=f.length-1,r=zmod(mod),a=[Array(n).fill(0n)];a[0][0]=1n;
 for(let k=1;k<=B;k++){const z=a[k-1];a.push(Array.from({length:n},(_,i)=>r((z[i-1]??0n)-f[i]*z[n-1])));}
 return a;
}function ch(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return BigInt(a);}
function v3(x){let v=0;if(!x)return 1000;while(x%3n===0n){x/=3n;v++;}return v;}
function valuation(a){return Math.min(2*v3(a[0]),2*v3(a[1])+1);}
function model(){
 const H0=H.map((x,i)=>{const m=3n**BigInt(6-i);need(x%m===0n,'alpha scaling');return x/m;});
 return H0.map((_,i)=>{
  const num=H0.reduce((s,h,j)=>j<i?s:s+h*ch(j,i)*2n**BigInt(j),0n),d=3n**BigInt(Math.ceil((6-i)/2));
  need(num%d===0n,'integral t');return i%2?[0n,num/d]:[num/d,0n];
 });
}
function algebraicCubic(N=165) {
 const M=3n**BigInt(N),powers=Array.from({length:N+1},(_,i)=>3n**BigInt(i)),r=x=>(x%M+M)%M;
 const val=x=>(x%3n+3n)%3n,add=(a,b)=>[r(a[0]+b[0]),r(a[1]+b[1])],minus=(a,b)=>[r(a[0]-b[0]),r(a[1]-b[1])];
 const mul=(a,b)=>[r(a[0]*b[0]+3n*a[1]*b[1]),r(a[0]*b[1]+a[1]*b[0])];
 const raw=model(),inv64=inv(64n,M),G=raw.map(a=>a.map(x=>r(x*inv64)));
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
 let b=1n;
 for(let n=1;n<N;n++){
  const p=powers[n];b=[b,b+p,b+2n*p].find(x=>(x*x-7n)%(3n*p)===0n);need(b!==undefined,'Hensel sqrt-seven');
 }
 const bi=inv(b,M),center=x=>{const y=r(x);return y>M/2n?y-M:y;};
 const ex=a=>encode(a).map(([x,y])=>[center(2n*x),center(2n*y*bi)]);
 const f1=ex(f),g1=ex(g);
 need(f1.every(([a,b],i)=>a===g1[i][0]&&b===-g1[i][1]),'quadratic conjugates');
 const ab=Array.from({length:7},zero);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  const [a,b]=f1[i],[c,d]=g1[j];ab[i+j][0]+=a*c+21n*b*d;ab[i+j][1]+=a*d+b*c;
 }
 need(ab.every(([x,y],i)=>x===4n*H[i]&&y===0n)&&f1[3][0]===2n&&f1[3][1]===0n,'exact algebraic cubic factorization');
 return {f1,g1,chart,digits:N};
}
function inv(x,p){
 let a=p,b=x,s=0n,t=1n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 need(a===1n,'inverse');return (s%p+p)%p;
}

function quadraticOps(){
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sc=(a,b)=>a.map(x=>x*b);
 const mul=(a,b)=>[a[0]*b[0]+21n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
 const sign=([a,b])=>{
  if(a>=0n&&b>=0n)return a||b?1:0;
  if(a<=0n&&b<=0n)return -1;
  return (a*a>21n*b*b?1:-1)*(a>0n?1:-1);
 };
 const abs=a=>sign(a)>=0?a:sc(a,-1n);
 const ev=(f,x)=>f.reduce((s,c,i)=>add(s,sc(c,x**BigInt(i))),[0n,0n]);
 const discriminant=f=>{
  const [d,c,b,a]=f,b2=mul(b,b),c2=mul(c,c),a2=mul(a,a),d2=mul(d,d);
  return [mul(b2,c2),sc(mul(mul(a,c),c2),-4n),sc(mul(mul(b,b2),d),-4n),
   sc(mul(a2,d2),-27n),sc(mul(mul(a,b),mul(d,c)),18n)].reduce(add);
 };
 return {add,sc,mul,sign,abs,ev,discriminant};
}
function tripleBounds(){
 const F=algebraicCubic(),{f1:f,g1:g}=F,Q=quadraticOps();
 const cmp=(x,n)=>Q.sign(Q.add(x,[-n,0n]));
 need(Q.sign(Q.discriminant(f))<0&&Q.sign(Q.discriminant(g))<0,'complex conjugate pair in each cubic');
 const R=2n**14n,tail=g.slice(0,3).reduce((z,c,i)=>Q.add(z,Q.sc(Q.abs(c),R**BigInt(i))),[0n,0n]);
 need(cmp(tail,2n*R**3n)<0,'small cubic inside radius 2^14');
 need(Q.sign(Q.ev(g,2n**8n))<0&&Q.sign(Q.ev(g,450n))>0,'small cubic real zero in (2^8,450)');
 need(cmp(Q.abs(g[0]),2n**35n)<0,'small cubic constant bound');
 need(cmp(Q.abs(f[0]),2n**202n)>0&&cmp(Q.abs(f[0]),2n**203n)<0,'large cubic constant bounds');
 const C=2n**20n,U=2n**165n,abs=x=>x<0n?-x:x;
 need(abs(H[5])*C**5n>C**6n+H.slice(0,5).reduce((z,x,j)=>z+abs(x)*C**BigInt(j),0n),'five roots below 2^20');
 need(U**6n>H.slice(0,6).reduce((z,x,j)=>z+abs(x)*U**BigInt(j),0n),'all roots below 2^165');
 need(abs(H[5])-5n*C>2n**164n,'principal root above 2^164');
 return F;
}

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
function allowed1323(e){
 const c=[0,0,0];let S=0;for(const n of e){c[n%3]++;S+=n;}
 const m=c.indexOf(0),b=c.indexOf(2);
 return m>=0&&b>=0&&c.includes(4)&&(S-6*m-(b-m+3)%3)%9===0;
}
function closeGaps(p,m,shift,B,K){
 const R=factor(p,m,shift,K),D1=discVal(R.Fn,R.p,K),D2=discVal(R.G,R.p,K),D=D1+D2;
 need(D1<K&&D2<K,'local discriminant');
 const f2=m===2?R.Fn:R.G,f4=m===2?R.G:R.Fn;
 const X=powerBasis(f2,B,R.modulus),Y=powerBasis(f4,B,R.modulus);
 const pair=[],quartetCount=Math.round(B*(B-1)*(B-2)/6);
 let pairMax=0,fourMax=0;
 for(let a=1;a<=B;a++){
  const value=v(X[a][1],R.p,K);need(value<K,'nonzero pair');
  pair.push({a,value,weight:6*a+2*value});pairMax=Math.max(pairMax,value);
 }
 pair.sort((x,y)=>x.weight-y.weight);
 const counts={p,m,B,K,pairs:B,quartets:quartetCount,pairMax,fourMax:0,maxSixSpan:0,withinOldSpan:0,above768Cases:0,mod9Cases:0,fallback:[]};
 const max=Math.max((m*B)+Math.ceil((4*(K-1)+D)/6),768);
 const Q1=modTable(1000003,max);
 let Q2;
 for(let a=1;a<=B-2;a++){
  const [,x,y,z]=Y[a];
  for(let b=a+1;b<=B-1;b++){
   const [,u,v0,w]=Y[b],A=y*w-z*v0,B0=z*u-x*w,C=x*v0-y*u;
   for(let c=b+1;c<=B;c++){
    const [,l,n,o]=Y[c],raw=(A*l+B0*n+C*o)%R.modulus;
    const value=v(raw,R.p,K);need(value<K,'nonzero quartet');
    fourMax=Math.max(fourMax,value);
    const fourWeight=6*(m===2?c:a+b+c)+2*value,min=6*769-D-fourWeight;
    const maxSpan=Math.floor((D+fourWeight+pair.at(-1).weight)/6);
    counts.maxSixSpan=Math.max(counts.maxSixSpan,maxSpan);
    if(maxSpan<=768){counts.withinOldSpan++;continue;}
    let j=pair.length-1;
    for(;j>=0&&pair[j].weight>=min;j--){
     const s=pair[j].a,Tmax=(m===2?s:a+b+c)+Math.floor((D+2*(value+pair[j].value))/6);
     const Tmin=Math.max((m===2?s:c)+1,769-(m===2?c:s));
     counts.above768Cases+=Math.max(0,Tmax-Tmin+1);
     for(let T=Tmin;T<=Tmax;T++){
      const e=m===2?[0,s,T,T+a,T+b,T+c]:[0,a,b,c,T,T+s];
      if(!allowed1323(e))continue;
      counts.mod9Cases++;
      if(!Q1(e)){
       counts.fallback.push(e);Q2??=modTable(1000033,max);
       need(Q2(e),'pair quartet fallback');
      }
     }
    }
   }
  }
 }
 counts.fourMax=fourMax;counts.discs=[D1,D2];return counts;
}

function tripleCutoff(a,b,c,d){
 const Eret=12+165*(b+d)+19*(2*a+b+c)+13*(c+d);
 const Edrop=12+330*b+19*(2*a+c+d)+13*(c+d);
 return Math.max(Math.ceil((Eret+5)/5),Math.ceil((Edrop+5)/151));
}
function projectedTriples(B){
 const largestS=tripleCutoff(B-1,B,B-1,B)-1+B,M=modTable(1000003,largestS);
 let N;
 const stat={B,blockShapes:0,Tcut:largestS-B+1,totalSpanBound:largestS,candidateGaps:0,mod9Gaps:0,eligibleCharts:0,fallback:[]};
 const samples=[];
 for(let a=1;a<B;a++)for(let b=a+1;b<=B;b++){
  const loFirst=b+1,projected=M.projection(a,b);
  for(let c=1;c<B;c++)for(let d=c+1;d<=B;d++){
   stat.blockShapes++;
   const lo=Math.max(loFirst,769-d),hi=tripleCutoff(a,b,c,d)-1;
   stat.candidateGaps+=Math.max(0,hi-lo+1);
   if(lo>hi)continue;
   const e=[0,a,b,0,c,d];
   for(let r=0;r<3;r++){
    e[3]=r;e[4]=r+c;e[5]=r+d;
    if(!allowed1323(e))continue;
    stat.eligibleCharts++;
    for(let T=lo+(r-lo%3+3)%3;T<=hi;T+=3){
     e[3]=T;e[4]=T+c;e[5]=T+d;stat.mod9Gaps++;
     if(!projected(T,T+c,T+d)){
      stat.fallback.push(e.slice());N??=modTable(1000033,largestS);
      need(N(e),'three-three fallback unresolved');
     }
     if(stat.mod9Gaps%1000081===1){
      need(M(e)||N?.(e),'direct modular comparator');
      samples.push(e.slice());
     }
    }
   }
  }
 }
 return {stat,samples};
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
  let a=one,b=x;
  while(e){if(e&1)a=mul(a,b);e>>=1;if(e)b=mul(b,b);}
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
function auditPair(p,m,shift,B,K){
 const Z=factor(p,m,shift,K),R=Z.p,D=discVal(Z.Fn,R,K)+discVal(Z.G,R,K);
 const A=referenceDet(Z.Fn,Z.modulus),C=referenceDet(Z.G,Z.modulus),
       X=referenceDet(H,1000003n),Y=referenceDet(H,1000033n);
 let seed=63136,checked=0,locals=0;
 function rand(k){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%k;}
 const F=powerBasis(Z.Fn,B,Z.modulus),G=powerBasis(Z.G,B,Z.modulus);
 function smallV(e,w){
  if(e.length===2)return v(w[e[1]][1],R,K);
  const [,a,b,c]=w[e[1]],[,x,y,z]=w[e[2]],[,s,t,u]=w[e[3]];
  const d=a*(y*u-z*t)+b*(z*s-x*u)+c*(x*t-y*s);
  return v(d%Z.modulus,R,K);
 }
 for(let i=0;i<132;i++){
  const pair=[0,B-rand(m===2?4:7)],set=new Set([B-rand(4)]);
  while(set.size<3)set.add(B-rand(m===2?38:12));
  const quart=[0,...[...set].sort((a,b)=>a-b)],
   e=m===2?pair:quart,f=m===2?quart:pair;
  const u=v(A(e),R,K),w=v(C(f),R,K);locals+=2;
  need(u===smallV(e,F)&&w===smallV(f,G),'independent local minor');
  const sum=e.reduce((a,b)=>a+b,0),hi=sum+Math.floor((2*(u+w)+D)/6),lo=Math.max(e.at(-1)+1,769-f.at(-1));
  for(let T=lo;T<=hi;T++){
   const raw=[...e,...f.map(x=>T+x)];
   if(allowed1323(raw)){need(X(raw)!==0n||Y(raw)!==0n,'independent pair/quartet modular audit');checked++;}
  }
 }
 return {locals,checked};
}
function auditTriples(result){
 const X=referenceDet(H,1000003n),Y=referenceDet(H,1000033n),P=modTable(1000003,800);
 let audited=0;
 for(const e of result.stat.fallback){
  need(X(e)===0n&&Y(e)!==0n,'independent triple fallback');audited+=2;
 }
 for(const e of result.samples){
  need(X(e)!==0n||Y(e)!==0n,'independent finite gap witness');audited++;
 }
 let t=71;
 function rand(x){t=(Math.imul(t,1664525)+1013904223)>>>0;return t%x;}
 for(let i=0;i<100;i++){
  const a=1+rand(63),b=a+1+rand(64-a),f=P.projection(a,b);
  for(let j=0;j<32;j++){
   const T=650+rand(70),c=1+rand(63),d=c+1+rand(64-c);
   need(P([0,a,b,T,T+c,T+d])===f(T,T+c,T+d),'compare projection against direct elimination');
   audited++;
  }
 }
 return {audited};
}

const B=Number(process.argv[2]??64);
need(Number.isInteger(B)&&B>=4&&B<=64,'triple width in 4..64');
const F=tripleBounds();
console.log(JSON.stringify({quadraticCubic:F.f1.map(a=>a.map(String)),shiftedValuations:F.chart}));
for(const x of [[2,2,15,384,70],[11,4,0,200,28]]){
 const st=closeGaps(...x),audit=auditPair(...x),expected=x[0]===2?[4699598,236821]:[53955,1660];
 need(st.above768Cases===expected[0]&&st.mod9Cases===expected[1]&&st.fallback.length===0,'pair-quartet expected count');
 console.log(JSON.stringify({counts:st,audit}));
}
const result=projectedTriples(B),audit=auditTriples(result);
if(B===64)need(result.stat.candidateGaps===11050381582&&result.stat.mod9Gaps===445135593&&result.stat.fallback.length===448,'triple expected count');
console.log(JSON.stringify({counts:result.stat,audit}));

