// Exact class-number-six sparse support census. Node.js only.
// Relies on Watkins for completeness of the fundamental class-number list.
// --polynomials emits the rigorously rounded coefficients used in the nontrivial cases.
"use strict";

function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function classForms(D){
 const arr=[];
 for(let a=1;3*a*a<=D;a++)for(let b=-a;b<=a;b++){
  if((b*b+D)%(4*a))continue;const c=(b*b+D)/(4*a);
  if(c<a||(b<0&&(a===c||-b===a))||gcd(gcd(a,b),c)!==1)continue;
  arr.push([a,b,c]);
 }
 return arr;
}
function isSquareFree(D){for(let p=2;p*p<=D;p++)if(D%(p*p)===0)return false;return true}
function fundamental(D){
 if(D%4===3)return isSquareFree(D);
 if(D%4!==0)return false;
 const n=D/4;return (n%4===1||n%4===2)&&isSquareFree(n);
}
function mod(a,p){return (a%p+p)%p}
function symbol(n,p){
 if(p===2)return n%2===0?0:mod(n,8)===1||mod(n,8)===7?1:-1;
 if(n%p===0)return 0;
 for(let i=1;i<p;i++)if(i*i%p===mod(n,p))return 1;
 return -1;
}
function factors(n){
 const q=[];
 for(let p=2;p<=n;p++)if(n%p===0){q.push(p);while(n%p===0)n/=p}
 return q;
}
function sextics(){
 const X=[],Y={1:0,2:0,3:0,6:0};
 for(let D=3;D<=3763;D++)if(fundamental(D)){
  const h=classForms(D).length;
  if(![1,2,3,6].includes(h))continue;Y[h]++;
  for(let f=1;f<=648;f++){
   let degree=h*f;for(const p of factors(f))degree=(degree/p)*(p-symbol(-D,p));
   if(f>1&&D===3)degree/=3;if(f>1&&D===4)degree/=2;
   if(degree!==6)continue;
   const d=D*f*f,forms=classForms(d);
   if(forms.length!==6)throw Error("order formula");
   const prime=[7,13].find(p=>f%p!==0&&symbol(-D,p)!==1)??0;
   X.push({D,f,d,forms,prime});
  }
 }
 return {X:X.sort((a,b)=>a.d-b.d),Y};
}
function fixed(P){
 const Q=1n<<BigInt(P), Z=[0n,0n], I=[Q,Q];
 function fl(a,b){if(b<0n){a=-a;b=-b}return a>=0n?a/b:-((-a+b-1n)/b)}
 const ce=(a,b)=>-fl(-a,b), num=n=>[BigInt(n)*Q,BigInt(n)*Q];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]];
 const sub=(a,b)=>add(a,neg(b));
 function mul(a,b){let lo=null,hi=null;for(const x of a)for(const y of b){const z=x*y;if(lo===null||z<lo)lo=z;if(hi===null||z>hi)hi=z}return [fl(lo,Q),ce(hi,Q)]}
 function scale(a,b){b=BigInt(b);return b>=0n?[a[0]*b,a[1]*b]:[a[1]*b,a[0]*b]}
 const divide=(a,b)=>[fl(a[0],BigInt(b)),ce(a[1],BigInt(b))];
 function inv(a){if(a[0]<=0n&&a[1]>=0n)throw Error("interval inverse at zero");return [fl(Q*Q,a[1]),ce(Q*Q,a[0])]}
 const inflate=(a,k)=>[a[0]-k,a[1]+k];
 function twosqrt(v){let r=1n<<BigInt(Math.ceil(v.toString(2).length/2));while(true){const z=(r+v/r)>>1n;if(z>=r)return r;r=z}}
 function sqrt(n){const t=twosqrt(BigInt(n)*Q*Q);return [t,t+1n]}
 function arctan(q){
  q=BigInt(q);let d=q,s=Z,k=0;
  while(true){
   const c=d*BigInt(2*k+1);if(c>Q)break;
   const t=[fl(Q,c),ce(Q,c)];
   s=add(s,k%2?neg(t):t);d*=q*q;k++;
  }
  return inflate(s,1n);
 }
 const pi=sub(scale(arctan(5),16),scale(arctan(239),4));
 function exp(x){
  let term=I,sum=I,j=0;
  for(let n=1;n<=P+20;n++){term=divide(mul(term,x),n);sum=add(sum,term);j=n}
  const next=divide(mul(term,x),j+1);
  if(x[1]*2n>=BigInt(j+2)*Q||x[0]<0n)throw Error("exp tail");
  return [sum[0],sum[1]+2n*next[1]];
 }
 function cis(x){
  const x2=mul(x,x);let a=I,b=x,u=I,v=x;
  for(let n=1;n<=300;n++){
   a=neg(divide(mul(a,x2),(2*n-1)*(2*n)));
   b=neg(divide(mul(b,x2),(2*n)*(2*n+1)));
   u=add(u,a);v=add(v,b);
  }
  function tail(t,n){const q=divide(mul(t,x2),n);return 2n*(q[1]>-q[0]?q[1]:-q[0])}
  if(x[0]<-4n*Q||x[1]>4n*Q)throw Error("cis range");
  return [inflate(u,tail(a,601*602)),inflate(v,tail(b,602*603))];
 }
 const cmul=(x,y)=>[sub(mul(x[0],y[0]),mul(x[1],y[1])),add(mul(x[0],y[1]),mul(x[1],y[0]))];
 const cadd=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])], cneg=x=>[neg(x[0]),neg(x[1])];
 const cI=[I,Z],cZ=[Z,Z], cscale=(a,b)=>[scale(a[0],b),scale(a[1],b)];
 function cpow(a,n){let v=cI;while(n){if(n&1)v=cmul(v,a);a=cmul(a,a);n>>=1}return v}
 function cfrac(a,b){const s=inv(add(mul(b[0],b[0]),mul(b[1],b[1]))),z=cmul(a,[b[0],neg(b[1])]);return z.map(x=>mul(x,s))}
 return {Q,Z,I,pi,fl,ce,num,add,neg,sub,mul,scale,divide,inv,inflate,sqrt,exp,cis,cmul,cadd,cneg,cI,cZ,cscale,cpow,cfrac};
}
function exactClass(D,forms,P=1550,N=650){
 const A=fixed(P), {Q,Z,I,pi,mul,scale,divide,neg,sqrt,exp,cis,inv,cmul,cadd,cneg,cI,cZ,cscale,cpow,cfrac,num,ce,fl}=A;
 const sigma=Array(N+1).fill(0n);
 for(let k=1;k<=N;k++){const x=BigInt(k)**3n;for(let j=k;j<=N;j+=k)sigma[j]+=x}
 const ell=mul(pi,sqrt(D));
 const bounds=forms.map(([a,b])=>{
  const rho=inv(exp(divide(ell,a)));
  if(rho[1]*8n>=Q)throw Error("q modulus proof");
  const q=cis(divide(scale(pi,-b),a)).map(x=>mul(x,rho));
  let E=cI,T=cI,p=cI;
  for(let n=1;n<=N;n++){
   p=cmul(p,q);E=cadd(E,cscale(p,240n*sigma[n]));T=cmul(T,cadd(cI,cneg(p)));
  }
  const den=8n**BigInt(N+1), Ee=ce(Q*480n*BigInt(N+1)**4n,den), Te=ce(Q*4n,den);
  E=E.map(x=>A.inflate(x,Ee));T=cmul(T,[A.inflate(I,Te),A.inflate(Z,Te)]);
  return cfrac(cpow(E,3),cmul(q,cpow(T,24)));
 });
 let C=[cI];
 for(const z of bounds){
  const D=Array(C.length+1).fill(cZ);
  C.forEach((u,i)=>{D[i]=cadd(D[i],cneg(cmul(z,u)));D[i+1]=cadd(D[i+1],u)});
  C=D;
 }
 return C.map(([r,s])=>{
  const a=ce(r[0],Q),b=fl(r[1],Q);
  if(a!==b||s[0]>0n||s[1]<0n)throw Error("class coefficient interval failed");
  return a;
 });
}

function choose(n,k){let u=1n;for(let i=1;i<=k;i++)u=u*BigInt(n-i+1)/BigInt(i);return u}
function translate(H,a){return H.map((_,i)=>H.reduce((t,h,j)=>j<i?t:t+h*choose(j,i)*a**BigInt(j-i),0n))}
function pval(x,p){if(x===0n)return 999;let n=0;while(x%p===0n){x/=p;n++}return n}
function powerPoly(H,m){
 const S=[6n];
 for(let k=1;k<=6*m;k++){
  let s=0n;
  for(let j=1;j<=Math.min(k,6);j++)s-=H[6-j]*(j===k?BigInt(j):S[k-j]);
  S[k]=s;
 }
 const C=[1n];
 for(let k=1;k<=6;k++){
  let s=0n;for(let j=1;j<=k;j++)s-=C[k-j]*S[j*m];
  if(s%BigInt(k))throw Error("Newton identity divisibility");C[k]=s/BigInt(k);
 }
 return C.reverse();
}
function powered(rows){
 const out=[];
 for(const [disc,h] of rows){
  const H=h.map(BigInt), states=[];
  for(const p0 of [2,3,5,7,11,17]){
   const p=BigInt(p0),w=pval(H[0],p)/6;
   if(!Number.isInteger(w)||H.some((x,i)=>pval(x,p)<w*(6-i)))continue;
   const G=H.map((x,i)=>x/p**BigInt(w*(6-i)));let best=null;
   const depth=p0===2?2:1;
   for(let m=1;m<=24;m++){
    const K=powerPoly(G,m);
    for(let a=1;a<p0**depth;a++)if(a%p0){
     const V=translate(K,BigInt(a)).map(x=>pval(x,p));
     if(V.some((x,i)=>x<depth*(6-i)))continue;
     if(p0===3&&V[5]<2)continue;
     best={m,a,V,depth,p:p0,w};break;
    }
    if(best)break;
   }
   if(best)states.push(best);
  }
  out.push({disc,states});
 }
 return out;
}

const PUBLISHED={"87":["549806430204864490157810211181640625","432181202257616392838287353515625","497577733884372638735595703125","28321090578679361484375000","85585228375218750","5321761711875","1"],"152":["472390748138731280269312000000000000000000","-1380504171426125758791680000000000000000","2783058624787093614292992000000000000","6854544294799483688960000000000","17024071380555203520000000","-66246265919280000","1"],"244":["-9815190670232173018201554731440614047465078784","-24417475317780070950649666808040757791817728","-31292753080096691789898512325924416913408","-2691275293785918359227938328726732800","-92973717558373200586964869091328","-2052295773725248986240","1"],"300":["66661978554978958501295319312489107870472732672000","62082816308629282586712746552975312469884928000","21122955530832902270001123584504233628467200","-233405320133674124312518469774131200","32278855882815402576742692253440","-428244362959801779810720","1"],"339":["419198194184232019280311537075670994855640493457408","114053138969457254141239955759498317338331054080","33494559320437814886965525300815718579699712","-527926973475401681480399895797881110528","3119834163056249586908843992940544","13207870721923966705729536","1"],"348":["692471208858544440424465339478399814605712890625","-557628723010969157792086142065436920166015625","175290702692535339653340200368891845703125","-29003873161616986468921515894234375000","8632839017824414061478365881968750","-28321147554737698717243875","1"],"432":["42889619864187195342544128412237640625000000000000","3869372376492639837782614434923625000000000000","34904627315764077727184412247908187500000000","1007059405271040783775694468925000000000","280179539493990596285512318134750000","-22804995243537595825782822000","1"],"451":["248738232385414940352605447987918942762879391105024","6538354632239239965706431356575791482338510110720","584470709556329910881460450936625902429143040","37281139264035594329231801543794366611456","37732368326837192349624395555143680","94391735188170044104985346048","1"],"472":["609118140629014547427739243406522843136000000000000000000","7782762847555792408664371720856640749568000000000000000","89663269021650272593765224657345386704896000000000000","-6621978932864958986465185964976874629120000000000","290243510038159955925726906822209766336000000","-438370860938320369278668592000","1"],"588":["2320214404236209026697667252031829533741926076992000000000000000000","-6126070918172001115197989066875857222316541112384000000000000000","4515181954964345872129019514813523000853053374960000000000000","-42689249963097095301009077305839336539616000000000","129566015701225407418600263236982900444000000","-1214418339247561600451288629572000","1"],"628":["-193480668290139827978551941260794168997079416832000000000000000000","2244973573297457770564792736595644257458378178560000000000000000","-11306325980421358690756668239288149306045473558528000000000000","-62749081242237832118702516655452609031428167680000000000","-1935352780955944330159655079539039563020333120000000","-15530070499668424480113373087440000","1"],"675":["-518934241375857119324489861138068922472670611351011328000","365545010929303872566806343360090400895165551083520000","-40403338809853991973278867579964893049937251532800","3283548433378494044784212121590732589681868800","36741609284830353098825275576161864253440","280244748103684391377172529765089280","1"],"867":["54198575106762219309306750175869557905848927491457024000000000000000000","106110003377820534797452421571371781575278631527120896000000000000000","110435906540395590439728400091584740929517223963262976000000000000","-363299799803406415238234259440206899137613209272320000000000","367424180219313125835753436424699754428334342144000000","14923676060461817600380995991658397696000","1"],"1083":["59183470775890623102362273565816658249475908317552333929054208000000000000000000","-29032393492809658592660308950281662196513701107834190854881280000000000000000","4966800676267052203103265355580743304785480055171066621853696000000000000","-855891373824131277999924218491939447670368650852072161280000000000","736126059004298167617725833874006982356590699109941248000000","794720003370771809323025500213738023874560000","1"],"1147":["-4910240074893223291872087070464491467225807856861184000000000000000000","3425558159620577161079728245075966370657307832877056000000000000000","-554591662444162124799867520121911920095650803351552000000000000","257441396385104084140166784710633455033579349213184000000000","-116130636998144683505156435708506246624239943680000000","16138529448137876452423420675052001395564544000","1"],"1323":["-72439556854674001987775810026867243692368764040380416000000000000000000","160646066542491131624777841902946733373266611306233856000000000000000","24790720034570729021150166040824934325726349537312768000000000000","4449399299679990355983977223021057142086975948324864000000000","-13649922805621928254271947049916308437038520074240000000","42320664238412524773562978234934635103614353408000","1"]};
function check(ok,label){if(!ok)throw Error(label)}
const ram=[140,1603,2443], previously=[152,244,300,451,472,588,628,867,1083,1147], unsettled=[87,339,348,432,675,1323];
const source=sextics(), polys=new Map(), values7={};
const easy=source.X.filter(({D,f})=>(f%7!==0&&symbol(-D,7)===-1)||(f%13!==0&&symbol(-D,13)!==1));
const rest=source.X.filter(x=>!easy.some(y=>y.d===x.d)).map(x=>x.d);
check(source.X.length===101&&easy.length===82,"complete class-number-six census");
check(rest.join(",")===[...ram,...previously,...unsettled].sort((a,b)=>a-b).join(","),"complete disjoint cover");
check(JSON.stringify(source.Y)==='{"1":9,"2":18,"3":16,"6":51}',"Watkins class counts reproduced");
for(const {d,forms} of source.X.filter(x=>rest.includes(x.d))){
 const H=exactClass(d,forms), rep=H.map(String);
 if(PUBLISHED[d])check(rep.join(",")===PUBLISHED[d].join(","),"published class polynomial "+d);
 else check(rep.join(",")===exactClass(d,forms,1740,720).map(String).join(","),"independent interval parameters "+d);
 polys.set(d,rep);
 if(ram.includes(d)){
  const v=translate(H,1728n).map(x=>pval(x,7n));
  check(v.every((x,i)=>x>=6-i),"ramified prime 7 disk "+d);
  values7[d]=v;
 }
}
const small=powered(unsettled.map(d=>[d,polys.get(d)]));
check(small.map(r=>Math.min(...r.states.map(x=>x.m))).join(",")==="4,4,4,2,3,3","small powered support certs");
console.log(JSON.stringify({orders:source.X.length,easy:easy.length,ramifiedSeven:values7,existing:previously,covered:95,unsettled,powered:small}));
if(process.argv.includes("--polynomials"))console.log(JSON.stringify(Object.fromEntries(polys)));

