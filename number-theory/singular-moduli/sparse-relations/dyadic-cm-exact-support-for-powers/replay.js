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
function decimal(n,d,places=25){
  const scale=10n**BigInt(places), value=n*scale/d;
  return String(value/scale)+"."+String(value%scale).padStart(places,"0");
}
function enclosed(lo,hi,d){
  const s=decimal(lo,d);
  assert.equal(s,decimal(hi,d));
  return s;
}
function independentBands(p,r,A){
  const values=[];
  for(let a=1;a<=A;a++){
    const q=p**a, target=a-r, offsets=new Set();
    let radius=-1;
    for(let j=0;j<=Math.max(0,Math.floor(target*(p-1)/(r*(p-1)-1)));j++){
      let m=j,v=0;
      while(m>0){m=Math.floor(m/p);v+=m;}
      if(r*j-v<=target) radius=j;
    }
    for(let x=-radius;x<=radius;x++) offsets.add(x);
    let inverses=[1,0,0];
    for(let s=2;s<=3;s++){
      let n=1;while(n%s!==0)n+=q;
      inverses[s-1]=n/s;
    }
    const residues=new Set();
    for(const x of offsets){
      for(const inv of inverses){
        // |x| is small, but x*inv can be larger than 2^53 for larger moduli.
        let sign=x<0?-1:1;
        let n=Math.abs(x)*inv;
        assert(Number.isSafeInteger(n));
        residues.add((q+sign*(n%q))%q);
      }
    }
    values.push([q,residues]);
  }
  return values;
}
function point(p,r,k){
  const P=BigInt(p), d0=2n**BigInt(k);
  for(const s of [1n,2n,3n]){
    const d=s*d0;
    for(let a=1,q=P;q<2n*d;a++,q*=P){
      const j=(d+q/2n)/q*q,x=j-d,cap=2n*BigInt(a);
      if(j>0n&&x>=-cap&&x<=cap&&layer(p,r,1,a).has(Number(x))) return true;
    }
  }
  return false;
}
function powerTwo(k,modulus){
  let x=2n,result=1n;
  for(let n=k;n>0;n=Math.floor(n/2)){
    if(n%2===1) result=result*x%modulus;
    x=x*x%modulus;
  }
  return result;
}
function highLayer(p,r,k,A){
  const P=BigInt(p), bound=2n*BigInt(k+2);
  for(let a=A+1,q=P**BigInt(a);a<=k+2;a++,q*=P){
    const power=powerTwo(k,q);
    const offsets=[1n,2n,3n].map(s=>{
      const z=s*power%q;
      return z<q-z?z:z-q;
    }).filter(x=>-bound<=x&&x<=bound);
    if(!offsets.length) return false;
    const values=layer(p,r,1,a);
    if(offsets.some(x=>values.has(Number(-x)))) return true;
  }
  return false;
}
function finite(limit,depth,levels=[13,11]) {
  const primes=[7,13], recs=[];
  for(let i=0;i<2;i++){
    const p=primes[i],A=levels[i],q=p**A;
    assert(Number.isSafeInteger(2*q));
    const active=Array.from({length:depth},(_,j)=>independentBands(p,j+1,A));
    const need=new Uint8Array(limit+1);
    let power=1,high=0;
    for(let k=0;k<=limit;k++){
      const small=k<=20;
      const fallback=!small&&[1,2,3].some(s=>{
        const z=(s*power)%q;
        return Math.min(z,q-z)<=2*(k+2);
      });
      // For large k all finite-layer tests have positive centers. A center
      // at any later level would also be within 2(k+2) of a multiple of p^A.
      if(fallback) high++;
      for(let j=0;j<depth;j++){
        const bad=small?point(p,j+1,k):
          active[j].some(([m,rs])=>rs.has(power%m)) || (fallback&&highLayer(p,j+1,k,A));
        if(!bad) break;
        need[k]++;
      }
      power=2*power%q;
    }
    for(let k=0;k<=Math.min(limit,500);k++)for(let r=1;r<=depth;r++)assert.equal(need[k]>=r,point(p,r,k));
    recs.push(need);
    console.log("high-layer fallbacks",p,high);
  }
  console.log("finite index range",0,limit,"layers",...levels);
  const rows=new Map();
  for(let r7=1;r7<=depth;r7++)for(let r13=1;r13<=depth;r13++){
    let first=-1,count=0;
    for(let k=0;k<=limit;k++)if(recs[0][k]>=r7&&recs[1][k]>=r13){
      if(first<0)first=k;
      count++;
    }
    console.log("finite",r7,r13,first,count);
    rows.set(r7+','+r13,[first,count]);
    if(first>=0) console.log("first failure degrees",first, ...primes.map((p,i)=>{
      const r=i===0?r7:r13;
      const bad=[];
      for(const scale of [1n,2n,3n]){
        const d=scale*2n**BigInt(first);
        // Scan only until every later centre is excluded by the coarse offset bound.
        const bound=2n*BigInt(first+2);
        for(let a=1,q=BigInt(p);a<=first+2;q*=BigInt(p),a++){
          if(q>=2n*d) break;
          const x=d%q, offset=x*2n<q?x:x-q;
          if(offset>bound||offset< -bound) break;
          if(d-offset>0n && layer(p,r,1,a).has(Number(-offset))){
            bad.push([Number(scale),a,String(offset)]);
            break;
          }
        }
      }
      return JSON.stringify(bad);
    }));
  }
  return rows;
}
function main(){
  for(let r=1;r<=4;r++){
    for(const p of [7,13]){
      const [phases,order]=labels(p);
      const {rows}=census(p,r,1,1,3*r,true,true);
      const bins=rows[2*r-1];
      assert.deepEqual(bins,p===7?[1,1,1]:[2,0,4]);
      for(let i=0;i<3*r-1;i++)if(i!==2*r-1)assert.deepEqual(rows[i],[0,0,0]);
      assert.equal(order,p===7?3:12);
      assert.equal(phases.size,order);
    }
  }
  for(let r7=1;r7<=4;r7++)for(let r13=1;r13<=4;r13++){
    const x=census(7,r7,1,1,70,true,true), y=census(13,r13,1,1,70,true,true);
    const lo=x.total.reduce((s,v,i)=>s+v*y.total[i],0n);
    const hi=x.total.reduce((s,v,i)=>s+(v+x.tail)*(y.total[i]+y.tail),0n);
    const den=3n*x.den*y.den;
    console.log("density",r7,r13,enclosed(den-hi,den-lo,den));
  }
  const limit=Number(process.argv[2] ?? 3688964);
  assert(Number.isSafeInteger(limit) && limit>=0 && limit<=10000000);
  const rows=finite(limit,4);
  if(limit===3688964){
    assert.deepEqual(rows.get("2,2"),[3688964,1]);
    for(const [key,first] of [["1,1",188],["1,2",90278],["2,1",23666],["3,1",50420]])
      assert.equal(rows.get(key)[0],first);
    assert.deepEqual(rows.get("1,3"),[-1,0]);
    const independent=finite(limit,2,[14,12]);
    for(const [key,result] of independent) assert.deepEqual(result,rows.get(key));
  }
}
main();

