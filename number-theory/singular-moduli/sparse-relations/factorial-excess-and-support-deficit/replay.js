"use strict";
const assert = require("node:assert/strict");
function weights(p,u,v,limit) {
  const w=[0];
  for(let n=1;n<=limit;n++){
    let m=n, a=0;
    while(m%p===0){m/=p; a++;}
    w.push(w[n-1]+u-v*a);
  }
  return w;
}
function layer(p,u,v,a) {
  const target=a*v-u, values=new Map();
  if(target<0) return values;
  const w=weights(p,u,v,Math.floor(target*(p-1)/(u*(p-1)-v)));
  let radius=w.length-1;
  while(w[radius]>target) radius--;
  assert(2n*BigInt(radius)<BigInt(p)**BigInt(a));
  let maxRight=-1;
  for(let x=-radius;x<=radius;x++){
    if(x<=0){
      for(let j=radius;j>maxRight;j--){
        if(w[-x]+w[j]<=target){maxRight=j; break;}
      }
    }
    if(maxRight>=0 && x<=maxRight) values.set(x,maxRight+1-x);
  }
  return values;
}
function index(n,p,layers,reflect) {
  let best=0, q=1;
  for(const values of layers){
    q*=p;
    if(q>=2*n) break;
    const j=Math.floor((n+Math.floor(q/2))/q)*q;
    if(j>0) best=Math.max(best, values.get(reflect ? j-n : n-j) ?? 0);
  }
  return best;
}
function audit(p,u,v,count) {
  const layers=Array.from({length:22},(_,a)=>layer(p,u,v,a+1));
  const cap=2*count+100,w=weights(p,u,v,cap),floor=w.slice();
  for(let n=cap-1;n>=0;n--) floor[n]=Math.min(floor[n],floor[n+1]);
  let prefix=0, j=0, i=0;
  for(let n=1;n<=count;n++){
    prefix=Math.max(prefix,w[n-1]);
    assert(prefix*(p-1)<(u*(p-1)-v)*cap);
    while(j<cap && floor[j+1]<=prefix) j++;
    while(w[i]<floor[n]) i++;
    assert.equal(j-n+1,index(n,p,layers,false));
    assert.equal(n-i,index(n,p,layers,true));
  }
}
function mod(n,q){return (n%q+q)%q;}
function labels(p){
  const phases=new Map();
  let x=1,k=0,q=1;
  while(!phases.has(x)){
    phases.set(x,k%3);
    x=2*x%p; q=2*q%(p*p); k++;
  }
  assert(k%3===0 && q!==1);
  return [phases,k];
}
function census(p,u,v,h,count,dyadic,reflected) {
  const P=BigInt(p), covered=[], powers=[], rows=[];
  const [phases,order]=dyadic?labels(p):[null,1];
  let total=dyadic?[0n,0n,0n]:[0n], q=1n;
  for(let a=1;a<=count;a++){
    q*=P;
    const residues=new Set();
    for(const [x,value] of layer(p,u,v,a)){
      if(value<h) continue;
      const r=mod(BigInt(reflected?-x:x),q);
      if(dyadic){
        for(const scale of [1n,2n,3n]){
          let adjusted=r;
          while(adjusted%scale!==0n) adjusted+=q;
          const t=adjusted/scale;
          if(phases.has(Number(t%P))) residues.add(t);
        }
      }else residues.add(r);
    }
    const newResidues=new Set(), bins=total.map(()=>0n);
    for(const r of residues){
      if(covered.some((set,i)=>set.has(r%powers[i]))) continue;
      newResidues.add(r);
      bins[dyadic?phases.get(Number(r%P)):0]++;
    }
    total=total.map((old,i)=>P*old+bins[i]);
    covered.push(newResidues); powers.push(q); rows.push(bins.map(Number));
  }
  const denominator=dyadic?BigInt(order/3)*q/P:q;
  // Raw ordinary offset count <= 4va+1. Dyadic lifting uses at most three scales.
  const tailNumerator=BigInt((4*v*count+1)*(p-1)+4*v*p)*(dyadic?3n:1n);
  const factor=BigInt((p-1)**2);
  return {total:total.map(x=>x*factor),den:denominator*factor,tail:tailNumerator,rows};
}
function directPeriod(p,h,a){
  const q=p**a, limit=2*a, [,order]=labels(p), period=order*p**(a-1);
  const val=n=>{let j=0;while(j<a&&n%p===0){j++;n/=p;}return j;};
  function yes(d){
    const back=[0], forward=[0];
    for(let i=0;i<limit;i++){
      back.push(back[i]+1-val(d-i));
      forward.push(forward[i]+1-val(d+i+1));
    }
    for(let i=h;i<=limit;i++) for(let j=0;j<=limit-i;j++)
      if(back[i]+forward[j]<=0) return true;
    return false;
  }
  let power=1, bins=[0n,0n,0n];
  for(let k=0;k<period;k++){
    if([1,2,3].some(s=>yes(q+s*power%q))) bins[k%3]++;
    power=2*power%q;
  }
  return bins;
}
function decimal(n,d,places=25){
  const scale=10n**BigInt(places), value=n*scale/d;
  return String(value/scale)+"."+String(value%scale).padStart(places,"0");
}
function enclosed(lo,hi,d){
  const s=decimal(lo,d);
  assert.equal(s,decimal(hi,d));
  return s;
}
function actual(d,p){
  const P=BigInt(p);
  let best=0;
  for(let a=1,q=P;q<2n*d;a++,q*=P){
    const j=(d+q/2n)/q*q, x=j-d, cap=2n*BigInt(a);
    if(j>0n&&x>=-cap&&x<=cap) best=Math.max(best,layer(p,1,1,a).get(Number(x))??0);
  }
  return best;
}
function main(print){
  for(const c of [[7,1,1],[13,1,1],[7,1,2],[3,1,1],[5,1,2],[7,1,3]]) audit(...c,100000);
  print("600000 independent prefix/suffix checks per statistic");
  for(const p of [7,13]) for(let h=1;h<=4;h++){
    const {total,den}=census(p,1,1,h,3,true,true);
    const [,order]=labels(p), period=BigInt(order/3*p**2);
    assert.deepEqual(total.map(x=>x*period/den),directPeriod(p,h,3));
  }
  print("Direct interval audits for both cubic bases through three valuation layers");
  for(const [p,u,v] of [[7,1,1],[13,1,1],[7,1,2]]) for(let h=1;h<=10;h++){
    const {total,den,tail,rows}=census(p,u,v,h,70,false,false);
    assert.deepEqual(rows,census(p,u,v,h,70,false,true).rows);
    print(["ordinary",p,u+"/"+v,h,enclosed(total[0],total[0]+tail,den)].join(","));
  }
  for(let h=1;h<=10;h++){
    const x=census(7,1,1,h,70,true,true), y=census(13,1,1,h,70,true,true);
    const lo=x.total.reduce((s,v,i)=>s+v*y.total[i],0n);
    const hi=x.total.reduce((s,v,i)=>s+(v+x.tail)*(y.total[i]+y.tail),0n);
    const den=3n*x.den*y.den;
    print(["better-base guarantee deficit below",h,enclosed(den-hi,den-lo,den)].join(","));
  }
  for(const k of [4,188,256,1024]) for(const p of [7,13])
    print(["example",k,p,...[1n,2n,3n].map(s=>actual(s*2n**BigInt(k),p))].join(","));
}
main(console.log);

