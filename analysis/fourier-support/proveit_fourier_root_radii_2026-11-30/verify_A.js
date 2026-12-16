// Run with Node. All arithmetic for the proof is outward-rounded BigInt arithmetic.
console.log((()=>{
const N=10n**24n;
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const ceil=(a,b)=>-floor(-a,b);
function sqrtint(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function chk(b,msg){if(!b)throw Error(msg??"failed");}
class B{
 constructor(a,b){this.a=a;this.b=b}
 add(v){v=iv(v);return new B(this.a+v.a,this.b+v.b)}
 neg(){return new B(-this.b,-this.a)}
 sub(v){return this.add(iv(v).neg())}
 mul(v){v=iv(v);const t=[this.a*v.a,this.a*v.b,this.b*v.a,this.b*v.b];return new B(floor(t.reduce((a,b)=>a<b?a:b),N),ceil(t.reduce((a,b)=>a>b?a:b),N))}
 div(v){v=iv(v);if(v.b<0n)return this.neg().div(v.neg());chk(v.a>0n,"division");return this.mul(new B(floor(N*N,v.b),ceil(N*N,v.a)))}
 sq(){if(this.a>=0n||this.b<=0n)return this.mul(this);return new B(0n,ceil(this.a*this.a>this.b*this.b?this.a*this.a:this.b*this.b,N))}
 sqrt(){chk(this.a>=0n,"sqrt");return new B(sqrtint(this.a*N),sqrtint(this.b*N)+1n)}
 pos(){return this.a>0n}
}
const iv=x=>x instanceof B?x:new B(BigInt(x)*N,BigInt(x)*N);
const ratio=(a,b)=>new B(floor(BigInt(a)*N,BigInt(b)),ceil(BigInt(a)*N,BigInt(b)));
const fact=[1n];for(let i=1;i<=33;i++)fact.push(fact.at(-1)*BigInt(i));
function trig(x,j){const v=x.sq();let y=ratio(1,fact[28+j]);for(let k=13;k>=0;k--)y=y.mul(v).add(ratio(k%2===0?1:-1,fact[2*k+j]));if(j)y=x.mul(y);const e=ratio(4n**BigInt(30+j),fact[30+j]).b;chk(x.a>=-4n*N&&x.b<=4n*N,"trig bound");return y.add(new B(-e,e));}
const cos=x=>trig(x,0),sin=x=>trig(x,1);
function atanInv(q){let s=iv(0);q=BigInt(q);for(let j=0;j<20;j++)s=s.add(ratio(j%2===0?1:-1,BigInt(2*j+1)*q**BigInt(2*j+1)));return s.add(new B(0n,ratio(1,41n*q**41n).b))}
const pi=atanInv(5).mul(16).sub(atanInv(239).mul(4)),theta=pi.div(2);
function acos(x){let lo=0n,hi=2n*N;for(let i=0;i<64;i++){const m=(lo+hi)/2n,c=cos(new B(m,m));if(c.sub(x).pos())lo=m;else if(x.sub(c).pos())hi=m;else {chk(hi-lo<N/10n**12n,"acos precision");break;}}return new B(lo,hi)}
const ak=d=>acos(iv(1).div(iv(d).sqrt()));
function slack(d){const a=ak(d),k=sin(a).div(a.mul(2)),D=k.mul(theta.div(iv(d-1).sqrt()).sub(a.sq().div(d)));
 chk(theta.div(2).mul(iv(d).sqrt()).sub(a.sq()).pos(),"slack monotonic")
 const Db=d===5?ratio(219,1000):ratio(64186,1000000),phi=d===5?ratio(45,100):ratio(136,1000);
 chk(Db.sub(D).pos(),"defect");chk(iv(1).sub(Db.div(iv(d).sqrt())).sub(cos(phi)).pos(),"arg");
 if(d===49){const t=ratio(83,100),u=t.sub(phi),G=cos(t).sub(iv(1).div(iv(d).sqrt())).add(k.mul(t.sq().sub(a.sq())));chk(a.sub(t).pos()&&G.sub(Db).pos(),"gap0");chk(sin(u).sub(t.mul(cos(u))).pos(),"atan margin");}
 else{const t=ratio(24,10);chk(cos(t).add(t.sq().sub(theta.sq()).div(pi)).sub(Db).pos()&&pi.sub(t).sub(phi).pos(),"gap1");}
}
slack(5);slack(49);
function evalB(d,p,q,E,r,ord){
 const K=iv(q).add(r.sq()).sub(r.add(q).sq().div(d));if(K.a<=0n)return null;
 const w=E.div(K).sqrt();if(w.b>4n*N)return null;
 const kp=r.mul(2).sub(r.add(q).mul(2).div(d)),j=kp.neg().div(K.mul(2));
 const a=[w,r.mul(w),iv(1).sub(r).mul(w)],c=[2*p*q,2*p,2*q];
 if(ord===0)return a.reduce((s,x,i)=>s.add(cos(x).mul(c[i])),iv(p*p+q*q+1-d));
 const wp=w.mul(j),b=[wp,w.mul(iv(1).add(r.mul(j))),w.mul(iv(1).sub(r).mul(j).sub(1))];
 if(ord===1)return a.reduce((s,x,i)=>s.sub(sin(x).mul(b[i]).mul(c[i])),iv(0));
 const wpp=w.mul(j.sq().mul(3).sub(iv(2).sub(ratio(2,d)).div(K.mul(2))));
 const bb=[wpp,wp.mul(2).add(r.mul(wpp)),wp.mul(-2).add(iv(1).sub(r).mul(wpp))];
 return a.reduce((s,x,i)=>s.sub(cos(x).mul(b[i].sq()).add(sin(x).mul(bb[i])).mul(c[i])),iv(0));
}
let count=0,maxdepth=0,branches=0;const T=2n**31n;
for(let d=3;d<49;d+=2){
 const E=d===3?acos(iv(3).sqrt().sub(1).div(2)).sq().mul(2):d===5?pi.sq().mul(ratio(16,25)):ak(d+1).sq().mul(ratio(d*d-1,d));
 for(let p=1;p<=(d-1)/2;p++){
  const q=d-1-p,h=q-p-1;
  if(h>0&&h*h>d)continue;
  branches++;
  chk(pi.sq().sub(E.mul(ratio(d-1,p*q))).pos(),"width");
  const roots=d<=5?(p===q?[T/2n]:[]):(p===q?[0n,T]:q===p+2?[0n]:[]);
  const stack=[[0n,T/2n,1],[T/2n,T,1]];
  while(stack.length){const [lo,hi,dep]=stack.pop(),mid=(lo+hi)/2n;const x=new B(ratio(lo,T).a,ratio(hi,T).b);
   let ok;
   if(roots.includes(lo)||roots.includes(hi))ok=evalB(d,p,q,E,x,2)?.pos();
   else{ok=evalB(d,p,q,E,x,0)?.pos();if(!ok){const slope=evalB(d,p,q,E,x,1);if(slope){const v=evalB(d,p,q,E,ratio(mid,T),0);ok=v.add(slope.mul(new B(ratio(lo-mid,T).a,ratio(hi-mid,T).b))).pos()}}}
   if(ok){count++;maxdepth=Math.max(maxdepth,dep);}else{chk(dep<30,[d,p,lo,hi,dep].join(","));stack.push([lo,mid,dep+1],[mid,hi,dep+1]);}
  }
 }
}
return {count,maxdepth,branches};

})());

