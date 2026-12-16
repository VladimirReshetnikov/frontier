#!/usr/bin/env node
'use strict';
// Exact all-lift certificates for singular moduli of discriminants -339 and -348.
// Pinned class polynomial entries:
// https://github.com/VladimirReshetnikov/ProveIt/blob/10802a6b360d5cdce48698261bc305e57a934b1f/Analysis/GeneralizedRiemannHypothesis/Research/grh_sparse_singular_moduli/checks/five_small_witnesses.json#L211-L241

const P={"339":["419198194184232019280311537075670994855640493457408","114053138969457254141239955759498317338331054080","33494559320437814886965525300815718579699712","-527926973475401681480399895797881110528","3119834163056249586908843992940544","13207870721923966705729536","1"],"348":["692471208858544440424465339478399814605712890625","-557628723010969157792086142065436920166015625","175290702692535339653340200368891845703125","-29003873161616986468921515894234375000","8632839017824414061478365881968750","-28321147554737698717243875","1"]};
function need(b,m){if(!b)throw Error(m)}
function vp(x){let v=0;if(!x)return 100;while(x%3===0){v++;x/=3}return v;}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x}
function U(K){
 need(Number.isInteger(K)&&K>=1&&K<=10,'exact Number arithmetic in unramified ring');
 const q=3**K,r=x=>(x%q+q)%q,a=x=>x%q,b=x=>Math.floor(x/q),e=(x=0,y=0)=>r(x)+q*r(y);
 let tr=2,step=3;
 for(let i=1;i<K;i++){tr=[tr,tr+step,tr+2*step].find(x=>(x*x+2)%(3*step)===0);step*=3;}
 const add=(x,y)=>e(a(x)+a(y),b(x)+b(y)),neg=x=>e(-a(x),-b(x));
 const scale=(x,c)=>e(a(x)*c,b(x)*c);
 function mul(x,y){const A=a(x),B=b(x),C=a(y),D=b(y);return e(A*C+B*D,A*D+B*C+tr*r(B*D))}
 const ord=x=>Math.min(K,vp(a(x)),vp(b(x)));
 const div=(x,k)=>{const d=3**k;need(a(x)%d===0&&b(x)%d===0,"unramified divide");return e(a(x)/d,b(x)/d);};
 function uu(z){let x=q,y=z,s=0,t=1;while(y){const d=Math.floor(x/y);[x,y]=[y,x-d*y];[s,t]=[t,s-d*t]}need(x===1,'unit');return r(s);}
 function inv(x){const A=a(x),B=b(x),t=uu(r(A*A+tr*r(A*B)-B*B));return e((A+tr*B)*t,-B*t);}
 const w=[1];for(let i=1;i<12;i++)w.push(mul(w[i-1],q));
 return {q,r,a,b,e,tr,add,neg,scale,mul,ord,div,inv,uu,w};
}
function factor(d,K){
 const R=U(K+3),{q,e,r,a,b,add,neg,scale,mul,div,inv,w}=R,Q=BigInt(q);
 const H=P[d].map((x,i)=>{const s=27n**BigInt(6-i);need(BigInt(x)%s===0n,'normalize y');return e(Number(BigInt(x)/s%Q));});
 const f=[neg(w[3]),0,0,1].map(z=>e(a(z)%3,b(z)%3));
 const g=[neg(w[1]),0,0,1].map(z=>e(a(z)%3,b(z)%3));
 const invFG=inv(add(neg(f[0]),g[0])), invGF=neg(invFG);
 function residue(v,x){
  const y=v.slice(0,3);
  for(let i=3;i<6;i++)y[i-3]=add(y[i-3],neg(mul(v[i],x)));
  return y;
 }
 for(let k=1;k<K+3;k++){
  const p=H.slice(0,6);
  for(let j=0;j<=3;j++)for(let i=0;i<=3;i++)if(i+j<6)p[i+j]=add(p[i+j],neg(mul(f[i],g[j])));
  const h=p.map(z=>div(z,k));
  const df=residue(h,f[0]),dg=residue(h,g[0]);
  const digit=(x,t)=>{const y=mul(x,t);return e(a(y)%3,b(y)%3);};
  for(let i=0;i<3;i++){
   f[i]=add(f[i],scale(digit(df[i],invFG),3**k));
   g[i]=add(g[i],scale(digit(dg[i],invGF),3**k));
  }
 }
 for(let k=0;k<=6;k++){
  let x=0;for(let j=0;j<=3;j++)if(k-j>=0&&k-j<=3)x=add(x,mul(f[j],g[k-j]));
  need(x===H[k],'exact Hensel product at working precision');
 }
 const S=U(K);
 function transform(c,z){
  const out=[];
  for(let i=0;i<3;i++){
   let x=0;for(let j=i;j<=3;j++)x=add(x,scale(mul(c[j],w[z*j%8]),choose(j,i)));
   const y=mul(div(x,3-i),w[(8-z*3%8)%8]);out.push(S.e(a(y),b(y)));
  }
  return out;
 }
 return [transform(f,1),transform(g,3)];
}
function make(d,K){
 const R=U(K),{q,r,e,a,b,add,neg,scale,mul,ord,div,inv,uu,w}=R,G=factor(d,K);
 function prod(A,B,g){
  const t=Array(5).fill(0);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]=add(t[i+j],mul(A[i],B[j]));
  for(let i=4;i>=3;i--)for(let j=0;j<3;j++)t[i-3+j]=add(t[i-3+j],neg(mul(t[i],g[j])));
  return t.slice(0,3);
 }
 const cap=2*K+12,weights=[0],units=[1],S=[[1]],dirs=[];
 for(let h=1;h<=cap;h++){
  const v=vp(h);weights.push(weights[h-1]+1-v);units.push(r(units[h-1]*(h/3**v)));
  S.push(Array.from({length:h+1},(_,j)=>r((S[h-1][j-1]??0)-(h-1)*(S[h-1][j]??0))));
 }
 const inverse=units.map(uu);
 for(let b=0;b<2;b++){
  const g=G[b],p=(x,y)=>prod(x,y,g),one=[1,0,0],T=[0,1,0],T2=p(T,T),T3=p(T2,T),T4=p(T3,T);
  const D=T.map((z,j)=>add(add(scale(z,4),scale(T2[j],18)),add(scale(T3[j],36),scale(T4[j],27))));
  const Y=[w[1+2*b],scale(w[1+2*b],3),0],Yp=[one],Dpow=[one];
  for(let i=1;i<4;i++)Yp.push(p(Yp[i-1],Y));
  for(let h=1;h<=cap;h++)Dpow.push(p(Dpow[h-1],D));
  dirs.push(Yp.map(A=>Dpow.map(B=>p(A,B))));
 }
 function cols(phase,rep){
  const m=Array(cap+1).fill(0);m[0]=1;
  return rep.map((x,j)=>{
   for(let i=1;i<=cap;i++)m[i]=r(m[i]+x*m[i-1]);
   const v=[0,0,0,0,0,0];
   for(let k=j;k<=cap;k++){
    const t=weights[k]-weights[j];need(t>=0,'weight');if(t>=K)continue;
    let s=0;for(let i=j;i<=k;i++)s=r(s+S[k][i]*m[i-j]);
    s=r(r(r(s*units[j])*inverse[k])*3**t);
    for(let b=0;b<2;b++)for(let l=0;l<3;l++)v[3*b+l]=add(v[3*b+l],scale(dirs[b][phase][k][l],s));
   }
   return v;
  });
 }
 function det(V){
  const A=V.map(x=>x.slice());let product=1,ordTotal=0;
  for(let j=0;j<6;j++){
   let ii=-1,jj=-1,p=K;
   for(let i=j;i<6&&p;i++)for(let k=j;k<6;k++){
    const o=ord(A[i][k]);if(o<p){p=o;ii=i;jj=k;if(!p)break;}
   }
   ordTotal+=p;if(ordTotal>=K)return 0;
   if(ii!==j){[A[ii],A[j]]=[A[j],A[ii]];product=neg(product);}
   if(jj!==j){for(const w of A)[w[j],w[jj]]=[w[jj],w[j]];product=neg(product);}
   const pivot=A[j][j],u=inv(div(pivot,p));product=mul(product,pivot);
   for(let i=j+1;i<6;i++)if(A[i][j]){
    const f=mul(u,div(A[i][j],p));need(add(A[i][j],neg(mul(f,pivot)))===0,'pivotal factor');
    for(let k=j+1;k<6;k++)A[i][k]=add(A[i][k],neg(mul(f,A[j][k])));
   }
  }
  return product;
 }
 return {...R,G,cols,det};
}
const profiles=[];
for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++)for(let c=0;c<=6-a-b;c++){
 const m=[a,b,c,6-a-b-c],key=m.join('');
 if(key===m.map((_,i)=>[...m.slice(i),...m.slice(0,i)].join('')).sort()[0])profiles.push(key);
}
const minima={
339:{"1113":3,"1122":4,"1212":4,"0006":0,"0015":1,"0024":1,"0033":0,"0042":1,"0051":1,"0105":1,"0114":2,"0123":2,"0132":2,"0141":2,"0204":1,"0213":2,"0222":3,"0231":2,"0303":0,"0312":2,"0321":2,"0411":2},
348:{"1113":3,"1122":4,"1212":4,"0006":0,"0015":2,"0024":2,"0033":0,"0042":2,"0051":2,"0105":2,"0114":3,"0123":2,"0132":2,"0141":3,"0204":2,"0213":2,"0222":3,"0231":2,"0303":0,"0312":2,"0321":2,"0411":3}};
function check(d,key){
 const m=[...key].map(Number),v=minima[d][key],R=make(d,v+1);
 const f=x=>{const y=[0,...x];return R.det(m.flatMap((n,i)=>R.cols(i,y.splice(0,n))));};
 const base=Array.from({length:243},(_,a)=>f(Array.from({length:5},(_,i)=>Math.floor(a/3**i)%3)));
 const counts=base.reduce((a,x)=>{a[R.ord(x)]??=0;a[R.ord(x)]++;return a;},[]);
 const def=m.reduce((s,k)=>s+[0,0,0,1,1,2,4][k],0);
 let maxd=0;
 if(counts.slice(0,v).some(x=>x))throw Error('incorrect minimum');
 const b=base.map(x=>R.div(x,v)).map(x=>U(1).e(R.a(x),R.b(x))),Q=U(1);
 const c=b.slice();
 for(let j=0;j<5;j++){
  const p=3**j;
  for(let i=0;i<243;i++)if(Math.floor(i/p)%3===0){
   const [A,B,C]=[c[i],c[i+p],c[i+2*p]];
   c[i+p]=Q.add(B,Q.neg(A));c[i+2*p]=Q.neg(Q.add(A,Q.add(B,C))); 
  }
 }
 for(let i=0;i<243;i++)if(c[i])maxd=Math.max(maxd,Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3).reduce((a,b)=>a+b,0));
 const D=Math.max(maxd,2*v+def);
 let checked=0,bad=0,example;
 const idx=x=>x.reduce((n,t,i)=>n+t%3*3**i,0);
 function run(x,left){
  if(x.length===5){checked++;const y=f(x);if(y!==base[idx(x)]){bad++;if(!example)example=[x,y,base[idx(x)]];}return;}
  for(let i=0;i<=left;i++)run([...x,i],left-i);
 }
 run([],D);
 return {key,v,D,maxd,c:counts,checked,bad,example,table:base.map(Boolean),poly:c.map((x,i)=>[i,x]).filter(([,x])=>x)};
}

function certificate(d,e,cache){
 const m=[0,0,0,0];
 for(const n of e)m[n%4]++;
 const shifts=m.map((_,s)=>Array.from({length:4},(_,i)=>m[(i+s)%4]).join(""));
 const k=shifts.slice().sort()[0],s=shifts.indexOf(k);
 const group=[[],[],[],[]];
 for(const n of e){const q=(n-s+12)%12;group[q%4].push(Math.floor(q/4));}
 const q=group.flat(),v=cache[k],idx=q.slice(1).reduce((n,x,i)=>n+((x-q[0]+3)%3)*3**i,0);return v[idx];
}
function monic(H,m){
 const M=BigInt(m),r=x=>(x%M+M)%M, f=H.map(x=>r(BigInt(x))).slice(0,6),one=[1n,0n,0n,0n,0n,0n],Y=[0n,1n,0n,0n,0n,0n];
 function mul(A,B){const z=Array(11).fill(0n);for(let i=0;i<6;i++)for(let j=0;j<6;j++)z[i+j]=r(z[i+j]+A[i]*B[j]);
  for(let j=10;j>=6;j--)for(let i=0;i<6;i++)z[j-6+i]=r(z[j-6+i]-z[j]*f[i]);return z.slice(0,6);}
 function pow(A,n){let B=one;while(n){if(n&1)B=mul(B,A);n>>=1;if(n)A=mul(A,A);}return B;}
 return {mul,pow,Y,one};
}

function val3(n){let v=0;if(!n)return 40;while(n%3n===0n){n/=3n;v++;}return v;}
function determinantBig(X,mod){
 const norm=x=>(x%mod+mod)%mod;
 let T=Array(64).fill(0n);T[0]=1n;
 for(let i=0;i<6;i++){
  const S=Array(64).fill(0n);
  for(let mask=0;mask<64;mask++)if(T[mask]){
   let sign=1n;
   for(let j=5;j>=0;j--)if(mask&(1<<j))sign=-sign;
   else{const m=mask|(1<<j);S[m]=norm(S[m]+sign*T[mask]*X[i][j]);}
  }
  T=S;
 }
 return T[63];
}
function raw3audit(d){
 const mod=3n**40n,H=P[d].map((x,i)=>BigInt(x)/27n**BigInt(6-i)),R=monic(H,mod),C=make(d,7);
 const powers=[R.one];for(let i=1;i<=520;i++)powers.push(R.mul(powers[i-1],R.Y));
 let seed=21721,count=0,deep=0;
 const rng=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%127;};
 for(const key of profiles)for(let j=0;j<30;j++){
  const m=[...key].map(Number),q=m.map(n=>{const u=new Set();while(u.size<n)u.add(rng());return [...u];});
  let adjustment=-6;
  for(const g of q)for(let h=0;h<g.length;h++){
   adjustment+=h;for(let k=1;k<=h;k++)adjustment-=vp(k);
   for(let k=0;k<h;k++)adjustment+=vp(Math.abs(g[h]-g[k]));
  }
  const a=val3(determinantBig(q.flatMap((g,r)=>g.map(x=>powers[4*x+r])),mod));
  const b=C.ord(C.det(q.flatMap((g,r)=>C.cols(r,g))));
  need(b===7?a>=b+adjustment:a===b+adjustment,'raw 3-adic valuation audit');
  count++;if(b===7)deep++;
 }
 return {count,deep};
}

function raw2audit(){
 const H=P[348].map(BigInt),W=monic(H,2048n),h=W.pow(W.Y,63);
 const S=h.map((x,i)=>((-(x+W.one[i]))/16n%128n+128n)%128n),A=monic(H,128n),S2=A.mul(S,S);
 const delta=S.map((x,i)=>(x-8n*S2[i]+1024n)%128n);
 const pv=[1,1,1,2,2,4,4],v2=(n)=>{let z=0;if(!n)return 130;while(n%2n===0n){n/=2n;z++;}return z};
 const mod=2n**130n,B=monic(H,mod),b=[B.one];
 for(let i=1;i<=1050;i++)b.push(B.mul(b.at(-1),B.Y));
 let seed=1172217,num=0;
 function rng(x){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return ((seed>>>8)%x);}
 const shapes=[[1,1,1,1,1,1],[2,2,1,1],[3,2,1],[4,2],[5,1],[6]];
 for(const m of shapes)for(let rep=0;rep<48;rep++){
  const phase=new Set([0]);while(phase.size<m.length)phase.add(rng(63));
  const groups=[...phase].map((r,i)=>{const q=new Set(i?[rng(16)]:[0]);while(q.size<m[i])q.add(rng(16));return {r,q:[...q]};});
  const w=m[0],k=w===1?7:w<=3?6:5,L=2n**BigInt(k);
  let offset=0;
  const base=[],test=[],terminal=[];
  for(const {r,q} of groups){
   const y=A.pow(A.Y,r);
   for(let i=0;i<q.length;i++){
    for(let j=0;j<i;j++)offset+=v2(BigInt(q[i]-q[j]));
    offset+=4*i;for(let j=1;j<=i;j++)offset-=v2(BigInt(j));
    base.push(A.mul(y,A.pow(delta,i)));test.push(b[63*q[i]+r]);
   }
   terminal.push([base.length-1,q.length,q.reduce((s,t)=>s+t,0),A.mul(y,A.pow(delta,q.length))]);
  }
  let f=determinantBig(base,L);
  for(const [i,m,sum,x] of terminal){
   const shift=v2(BigInt(m)),odd=BigInt(m)>>BigInt(shift);let inv=1n;
   while(odd*inv%L!==1n)inv+=2n;
   const save=base[i];base[i]=x;
   f=(f+(16n>>BigInt(shift))*inv*BigInt(sum)*determinantBig(base,L))%L;base[i]=save;
  }
  const exact=v2(determinantBig(test,mod)),pred=v2(f);
  need(pred>=k?exact>=k+offset:exact===pred+offset,'raw 2-adic audit');
  num++;
 }
 return num;
}

function multibit348(){
 const H=P[348].map(BigInt),M=monic(H,256n),raw=M.pow(M.Y,63);
 const S=raw.map((x,i)=>((-(x+M.one[i]))/16n%16n+16n)%16n);
 for(let i=0;i<6;i++)need((raw[i]+M.one[i])%16n===0n,'depth four');
 const A=monic(H,16n),S2=A.mul(S,S),delta=S.map((x,i)=>(x-8n*S2[i]+128n)%16n);
 const D=Array.from({length:6},(_,i)=>A.pow(delta,i));
 const cols=Array.from({length:63},(_,i)=>D.map(c=>Int8Array.from(A.mul(c,A.pow(A.Y,i)).map(Number))));
 const matrix=new Int8Array(36);
 function nonzero(k,selected){
  for(let i=0;i<6;i++)matrix.set(selected[i],6*i);
  for(let i=0;i<6;i++){
   let a=-1,b=-1;
   for(let j=i;j<6&&a<0;j++)for(let t=i;t<6;t++)if(matrix[6*j+t]&1){a=j;b=t;break;}
   if(a<0){
    k-=6-i;if(k<=0)return false;
    for(let j=i;j<6;j++)for(let t=i;t<6;t++)matrix[6*j+t]=(matrix[6*j+t]&15)>>1;
    i--;continue;
   }
   if(a!==i)for(let j=i;j<6;j++){const t=matrix[6*i+j];matrix[6*i+j]=matrix[6*a+j];matrix[6*a+j]=t;}
   if(b!==i)for(let j=i;j<6;j++){const t=matrix[6*j+i];matrix[6*j+i]=matrix[6*j+b];matrix[6*j+b]=t;}
   const u=matrix[7*i]&15; // The group of odd residues modulo 16 has exponent four.
   const ui=(u*u*u)&15;
   for(let j=i+1;j<6;j++){
    const c=(matrix[6*j+i]*ui)&15;if(!c)continue;
    for(let t=i+1;t<6;t++)matrix[6*j+t]=(matrix[6*j+t]-c*matrix[6*i+t])&15;
   }
  }
  return true;
 }
 const positions=Array(63).fill(0);positions[0]=1;
 const selected=[cols[0][0]],mod3=[0,0,0],patterns={};
 const precision=[4,4,3,3,2,2,2];
 let accepted=0,examined=0,acceptMultiset=0;
 function rec(start,j,denominator,max){
  if(j===5){
   examined++;
   if(nonzero(precision[max],selected)){
    acceptMultiset++;const count=120/denominator,key=mod3.join('');accepted+=count;patterns[key]=(patterns[key]??0)+count;
   }
   return;
  }
  for(let t=start;t<63;t++){
   selected[j+1]=cols[t][positions[t]];
   positions[t]++;mod3[t%3]++;
   rec(t,j+1,denominator*(positions[t]-+(t===0)),Math.max(max,positions[t]));
   positions[t]--;mod3[t%3]--;
  }
 }
 rec(0,0,1,1);return {accepted,examined,acceptMultiset,patterns,delta:delta.map(Number)};
}

function affine348(crt){
 const H=P[348].map(BigInt),M=monic(H,2048n),raw=M.pow(M.Y,63);
 const S=raw.map((x,i)=>((-(x+M.one[i]))/16n%128n+128n)%128n);
 for(let i=0;i<6;i++)need((raw[i]+M.one[i])%16n===0n,'depth four');
 const A=monic(H,128n),S2=A.mul(S,S),delta=S.map((x,i)=>(x-8n*S2[i]+1024n)%128n);
 const D=Array.from({length:7},(_,i)=>A.pow(delta,i));
 const cols=Array.from({length:63},(_,i)=>D.map(c=>Int16Array.from(A.mul(c,A.pow(A.Y,i)).map(Number))));
 const matrix=new Int16Array(36);
 function det(k,selected){
  const mod=1<<k,mask=mod-1;
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)matrix[6*i+j]=selected[i][j]&mask;
  let acc=1,shift=0;
  for(let i=0;i<6;i++){
   let a=-1,b=-1;
   for(let j=i;j<6&&a<0;j++)for(let t=i;t<6;t++)if(matrix[6*j+t]&1){a=j;b=t;break;}
   if(a<0){
    shift+=6-i;if(shift>=k)return 0;
    for(let j=i;j<6;j++)for(let t=i;t<6;t++)matrix[6*j+t]>>=1;
    i--;continue;
   }
   if(a!==i){acc=-acc;for(let j=i;j<6;j++){const t=matrix[6*i+j];matrix[6*i+j]=matrix[6*a+j];matrix[6*a+j]=t;}}
   if(b!==i){acc=-acc;for(let j=i;j<6;j++){const t=matrix[6*j+i];matrix[6*j+i]=matrix[6*j+b];matrix[6*j+b]=t;}}
   const u=matrix[7*i]&mask;acc=(acc*u)&mask;
   let inverse=(u*u*u)&mask;inverse=(inverse*(2-u*inverse))&mask;
   for(let j=i+1;j<6;j++){
    const c=(matrix[6*j+i]*inverse)&mask;if(!c)continue;
    for(let t=i+1;t<6;t++)matrix[6*j+t]=(matrix[6*j+t]-c*matrix[6*i+t])&mask;
   }
  }
  return (acc<<shift)&mask;
 }
 const positions=Array(63).fill(0);positions[0]=1;
 const selected=[cols[0][0]],phases=[0],weights=[0,4,3,4,2,4,3],mainK=[4,4,3,3,2,2,2],extendedK=[7,7,6,6,5,5,5];
 const zeroByDigit=[0,0,0,0],v2=x=>31-Math.clz32(x&-x);
 let examined=0,baseOrdered=0,always=0,fail8=0,badCrt=0;
 function rec(start,j,denom,max){
  if(j===5){
   examined++;const k=extendedK[max],total=120/denom;
   const f=det(k,selected),v=f?v2(f):k;
   if(v<mainK[max]){baseOrdered+=total;always+=total;return;}
   let w=k;
   const coefficients=[0,0,0,0,0];
   for(let i=1;i<6;i++){
    const a=phases[i];if(i<5&&phases[i+1]===a)continue;
    const m=positions[a],shift=weights[m],mask=(1<<(k-shift))-1,x=selected[i];
    selected[i]=cols[a][m];const y=det(k-shift,selected);selected[i]=x;
    if(!y)continue;
    w=Math.min(w,shift+v2(y));
    let unit=m>>(4-shift),inverse=unit;
    while((inverse*unit&mask)!==1)inverse+=2;
    const coefficient=(inverse*y&mask)<<shift;
    for(let j=Math.max(1,i-m+1);j<=i;j++)coefficients[j-1]=coefficient;
   }
   if(v<w){always+=total;return;}
   const n=k-w;
   need(n<=3,'digit cap');zeroByDigit[n]+=total;fail8+=total*(8>>n);
   if(crt){
    const c=coefficients.map(x=>x>>w);
    let target=f>>w,resIndex=0;
    for(let j=0;j<5;j++){target+=c[j]*phases[j+1];resIndex+=(phases[j+1]%3)*3**j;}
    badCrt+=total*crt.lookup(n,target&((1<<n)-1),c,resIndex);
   }
   return;
  }
  for(let t=start;t<63;t++){
   selected[j+1]=cols[t][positions[t]];phases[j+1]=t;
   positions[t]++;rec(t,j+1,denom*(positions[t]-+(t===0)),Math.max(max,positions[t]));positions[t]--;
  }
 }
 rec(0,0,1,1);return {examined,baseOrdered,always,fail8,zeroByDigit,badCrt,denom:8*63**5,checkSum:always+zeroByDigit.reduce((a,b)=>a+b,0)};
}

function normFive348(classes=4){
 const G=P[348].map((x,i)=>{const q=125n**BigInt(6-i);need(BigInt(x)%q===0n,'integral 5-adic normalization');return BigInt(x)/q;}),M=monic(G,25n),zz=M.pow(M.Y,40);
 const S=zz.map((x,i)=>{const t=x-M.one[i];need(t%5n===0n,'5 depth');return (t/5n+5n)%5n;});
 const A=monic(G,5n),D=Array.from({length:4},(_,i)=>A.pow(S,i));
 const cols=Array.from({length:40},(_,i)=>D.map(z=>A.mul(z,A.pow(A.Y,i)).map(Number)));
 const weights=[1,1,2,6,24,120],Q=Array(6).fill(null),counts={},key4=Array(classes).fill(0),pos=Array(40).fill(0);
 function ad(x){
  const a=x.slice();
  for(let j=5;j>=0;j--)if(a[j]){
   if(!Q[j]){const inv=[0,1,3,2,4][a[j]];return [j,a.map(x=>x*inv%5)];}
   const c=a[j];for(let k=0;k<=j;k++)a[k]=(a[k]-c*Q[j][k]+25)%5;
  }
  return null;
 }
 const p=ad(cols[0][0]);Q[p[0]]=p[1];pos[0]=1;
 let multisets=0,orderedTotal=0;
 function rec(s,j,denom){
  if(j===5){const x=120/denom,k=key4.join('');counts[k]=(counts[k]??0)+x;multisets++;orderedTotal+=x;return;}
  for(let t=s;t<40;t++){
   if(pos[t]>=4)continue;const u=ad(cols[t][pos[t]]);if(!u)continue;
   Q[u[0]]=u[1];pos[t]++;key4[t%classes]++;
   rec(t,j+1,denom*(pos[t]-+(t===0)));key4[t%classes]--;pos[t]--;Q[u[0]]=null;
  }
 }
 rec(0,0,1);
 const ordered={};
 for(const [k,n] of Object.entries(counts)){const c=120/[...k].reduce((p,x)=>p*weights[+x],1);need(n%c===0,'conditional 5-adic counts');ordered[k]=n/c;}
 return {ordered,anchored:multisets,orderedTotal,D:S.map(Number)};
}
function combined(cache,R2,R5){
 const totals=[0n,0n,0n,0n],A=21n**5n,B=10n**5n;
 let bad=0n;
 for(let i=0;i<12**5;i++){
  const u=Array.from({length:5},(_,j)=>Math.floor(i/12**j)%12);
  const c2=[0,0,0],c5=[0,0,0,0];
  for(const x of u){c2[x%3]++;c5[x%4]++;}
  const x=BigInt(R2.ordered[c2.join('')]??0),y=BigInt(R5.ordered[c5.join('')]??0);
  const a=certificate(348,[0,...u],cache);
  totals[0]+=a?1n:0n;
  totals[1]+=a?A:x;
  totals[2]+=a?B:y;
  totals[3]+=a?A*B:A*B-(A-x)*(B-y);
 }
 const den=[12n**5n,252n**5n,120n**5n,2520n**5n];
 return {numerators:totals.map(String),denominators:den.map(String),fractions:totals.map((x,i)=>Number(x)/Number(den[i])),counts:[R2.anchored,R5.anchored]};
}


function crtLookupAffine(cache,p5){
 const N=1024,R=243;
 const lanes=Array.from({length:N},(_,i)=>Array.from({length:5},(_,j)=>(i>>(2*j))&3));
 const residues=Array.from({length:R},(_,i)=>Array.from({length:5},(_,j)=>Math.floor(i/3**j)%3));
 const parity=Array.from({length:32},(_,i)=>[0,1,2,3,4].reduce((s,j)=>s^((i>>j)&1),0));
 const odds=lanes.map(u=>u.reduce((s,x,i)=>s+((x&1)<<i),0));
 const fail3=new Uint8Array(R*N);
 for(let b=0;b<R;b++)for(let u=0;u<N;u++){
  const e=lanes[u].map((x,j)=>x+4*((residues[b][j]-x+6)%3));
  fail3[b*N+u]=+(!certificate(348,[0,...e],cache));
 }
 const fail5=(u,h)=>{
  const count=Array(8).fill(0);
  for(let i=0;i<5;i++)count[lanes[u][i]+4*((h>>i)&1)]++;
  return 3125-(p5.ordered[count.join('')]??0);
 };
 const P0=new Uint32Array(N*32),P1=new Uint32Array(N*32);
 for(let u=0;u<N;u++){
  const f=Array.from({length:32},(_,h)=>fail5(u,h));
  for(let j=1;j<32;j*=2)for(let i=0;i<32;i+=2*j)for(let k=0;k<j;k++){
   const z=f[i+k],t=f[i+k+j];f[i+k]=z+t;f[i+k+j]=z-t;
  }
  for(let i=0;i<32;i++){
   P0[32*u+i]=(f[0]+f[i])/2;P1[32*u+i]=(f[0]-f[i])/2;
  }
 }
 const dots=new Uint8Array(N*N),groups=Array.from({length:4*N},()=>[]);
 for(let c=0;c<N;c++){
  const [a,b,d,e,f]=lanes[c];
  for(let u=0;u<N;u++){
   const [i,j,k,l,m]=lanes[u],dot=a*i+b*j+d*k+e*l+f*m;
   dots[c*N+u]=dot%8;groups[4*c+(dot&3)].push(u);
  }
 }
 const lookup=(n,t,c,b)=>{
  const small=n===1?c.map(a=>2*(a&1)):c.map(a=>a&3);
  const residue=n===1?2*(t&1):t&3;
  const low=small.reduce((s,x,i)=>s+(x<<(2*i)),0),range=groups[4*low+residue],index=b*N;
  let fail=0;
  if(n<3){
   for(let v=0;v<range.length;v++){
    const u=range[v];if(fail3[index+u])fail+=P0[32*u];
   }
  }else{
   let top=0,odd=0;
   for(let i=0;i<5;i++){if(c[i]&4)top|=1<<i;if(c[i]&1)odd|=1<<i;}
   for(let v=0;v<range.length;v++){
    const u=range[v];if(!fail3[index+u])continue;
    const d=dots[low*N+u]+4*parity[top&odds[u]];
    fail+=((t-d)&4?P1:P0)[32*u+odd];
   }
  }
  return fail;
 };
 let seed=372553,checked=0;
 const rng=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>7)%n;};
 for(let n=0;n<=3;n++)for(let z=0;z<8;z++){
  const m=(1<<n)-1,c=Array.from({length:5},()=>rng(m+1)),t=rng(m+1),b=rng(R);
  let direct=0;
  for(let u=0;u<N;u++)if(fail3[b*N+u])for(let h=0;h<32;h++){
   let sum=0;for(let j=0;j<5;j++)sum+=c[j]*(lanes[u][j]+4*((h>>j)&1));
   if((sum&m)===t)direct+=fail5(u,h);
  }
  need(direct===lookup(n,t,c,b),'direct CRT projection audit');checked++;
 }
 return {lookup,checked};
}


function raw5audit(){
 const H=P[348].map((x,i)=>BigInt(x)/125n**BigInt(6-i)),mod=5n**28n,A=monic(H,mod);
 const b=[A.one];for(let i=1;i<=665;i++)b.push(A.mul(b.at(-1),A.Y));
 const M=monic(H,25n),raw=M.pow(M.Y,40),S=raw.map((x,i)=>(x-M.one[i])/5n);
 const Z=monic(H,5n),D=[Z.one];for(let i=1;i<4;i++)D.push(Z.mul(D.at(-1),S));
 const C=Array.from({length:40},(_,r)=>D.map(d=>Z.mul(d,Z.pow(Z.Y,r))));
 let seed=190721,num=0;
 function rng(x){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return ((seed>>>8)%x);}
 const val=x=>{let n=0;if(!x)return 28;while(x%5n===0n){n++;x/=5n;}return n;};
 for(const m of [[1,1,1,1,1,1],[2,2,1,1],[3,2,1],[4,2],[4,1,1]])for(let rep=0;rep<40;rep++){
  const phase=new Set([0]);while(phase.size<m.length)phase.add(rng(40));
  let offset=0;const X=[],Y=[];
  for(const [i,r] of [...phase].entries()){
   const u=new Set(i?[rng(16)]:[0]);while(u.size<m[i])u.add(rng(16));const q=[...u];
   for(let j=0;j<q.length;j++){
    for(let k=0;k<j;k++)offset+=val(BigInt(q[j]-q[k]));
    offset+=j;X.push(C[r][j]);Y.push(b[40*q[j]+r]);
   }
  }
  const a=val(determinantBig(Y,mod)),d=determinantBig(X,5n);
  need(d?a===offset:a>offset,'raw 5-adic audit');
  num++;
 }
 return num;
}

function pure63audit(){
 const H=P[348].map(BigInt),A=monic(H,2n),B=monic(H,32n);
 const eq=(a,b)=>a.every((x,i)=>x===b[i]);
 need(eq(A.pow(A.Y,63),A.one)&&!eq(A.pow(A.Y,21),A.one)&&!eq(A.pow(A.Y,9),A.one),'order 63');
 const p=B.pow(B.Y,63);
 need(p.every((x,i)=>(x+B.one[i])%16n===0n),'power lies in depth-four disk');
 const L=p.map((x,i)=>((-(x+B.one[i]))/16n+2n)%2n);
 need(eq(L,A.pow(A.Y,43)),'log coordinate generates the residue field');
 return L.map(Number);
}

function tables(d){
 const detail=profiles.map(key=>check(d,key)),cache={};
 let checked=0;
 for(const row of detail){need(row.bad===0,'all-lift stencil'); if((d===339&&[...row.key].filter(c=>c!=='0').length<=2)||(d===348&&['0006','0033','0303'].includes(row.key))) need(row.table.every(Boolean),'claimed uniform profile');checked+=row.checked;cache[row.key]=row.table;}
 let count=0;
 for(let i=0;i<12**5;i++){
  const rest=Array.from({length:5},(_,j)=>Math.floor(i/12**j)%12);
  if(certificate(d,[0,...rest],cache))count++;
 }
 return {d,checked,count,cache,detail:detail.map(({table,poly,example,...x})=>x)};
}
function conditional(multi){
 const fact=[1,1,2,6,24,120],ordered={};
 for(const [key,n] of Object.entries(multi.patterns)){
  const m=120/[...key].reduce((a,b)=>a*fact[+b],1);
  need(n%m===0,'conditional ordered tuple count');ordered[key]=n/m;
 }
 return {ordered,anchored:multi.acceptMultiset};
}
const T339=tables(339),T348=tables(348);
need(T339.checked===6810&&T348.checked===10026&&T339.count===113022&&T348.count===104706,'mod-12 census');
for(const {d,checked,count,detail} of [T339,T348]){
 console.log(JSON.stringify({d,checked,count,detail,rawAudit:raw3audit(d)}));
}
const raw2=raw2audit(),raw5=raw5audit(),pure63=pure63audit(),M=multibit348(),R5=normFive348();
need(M.accepted===876765245&&R5.orderedTotal===40050000,'local tuple counts');
const result=combined(T348.cache,conditional(M),R5);
need(result.numerators[3]==='97737489788100000','CRT count');
console.log(JSON.stringify({raw2,raw5,pure63,logMod16:M.delta,mod63:M,mod40:R5,combined:result}));
const crt=crtLookupAffine(T348.cache,normFive348(8));
const affine=affine348(crt);
need(affine.baseOrdered===M.accepted&&affine.checkSum===63**5,'affine census agrees with constant tests');
need(affine.fail8===131646613&&affine.badCrt===560978448825000,'refined CRT totals');
console.log(JSON.stringify({affine,lookupAudit:crt.checked,affineCombinedPass:String(2520n**5n-BigInt(affine.badCrt)),affineCombinedDenominator:String(2520n**5n)}));

