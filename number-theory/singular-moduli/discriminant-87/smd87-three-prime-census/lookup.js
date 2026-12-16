"use strict";
// Verify one support by the same finite residue tests and optionally higher raw precision.
const {H, classify2, build5, universal, profiles, listAll}=require("./replay.js");
const args=process.argv.slice(2), opt=args.findIndex(x=>x.startsWith("--bits="));
const bits=opt<0?8:Number(args.splice(opt,1)[0].slice(7));
if(!Number.isInteger(bits)||bits<7||bits>30||args.length!==6||args.some(x=>!/^[-+]?\d+$/.test(x))){
 console.error("Usage: node lookup.js [--bits=8] n0 n1 n2 n3 n4 n5 (integer bits 7..30)");
 process.exit(2);
}
const ns=args.map(BigInt);
if(new Set(ns).size!==6){console.error("Exponents must be distinct.");process.exit(2);}
const e=ns.map(x=>x-ns[0]), mod=(n,m)=>(n%m+m)%m;
const packet=m=>e.map(x=>Number(mod(x,BigInt(m)))).sort((a,b)=>a-b);
const test2=classify2()(packet(63))[0];
const test3=new Set(listAll(universal(5,profiles())).map(({u})=>u.join(","))).has(packet(12).join(","));
const test5=build5().has(packet(8).join(","));
const period=63n*(1n<<BigInt(bits-4)), M=1n<<BigInt(bits);
const one=[1n,0n,0n,0n,0n,0n], x=[0n,1n,0n,0n,0n,0n];
function mul(a,b) {
 const c=Array(11).fill(0n);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)c[i+j]+=a[i]*b[j];
 for(let i=10;i>=6;i--){
  const v=mod(c[i],M);
  for(let j=0;j<6;j++)c[i+j-6]-=v*H[j];
 }
 return c.slice(0,6).map(v=>mod(v,M));
}
function pow(n){
 let a=one,b=x;
 while(n){if(n&1n)a=mul(a,b);n>>=1n;if(n)b=mul(b,b);}
 return a;
}
if(pow(period).some((v,i)=>v!==one[i]))throw Error("exponent period check failed");
const cols=e.map(n=>pow(mod(n,period)));
function det(j,idx,sign){
 if(!idx.length)return BigInt(sign);
 let v=0n;
 for(let i=0;i<idx.length;i++)v+=cols[j][idx[i]]*det(j+1,idx.filter((_,k)=>k!==i),i%2?-sign:sign);
 return mod(v,M);
}
const raw=det(0,[0,1,2,3,4,5],1);
console.log(JSON.stringify({certified:test2||test3||test5||raw!==0n,
 mod63:test2,mod12:test3,mod8:test5,raw2:{bits,period:String(period),determinant:String(raw)}},null,2));
