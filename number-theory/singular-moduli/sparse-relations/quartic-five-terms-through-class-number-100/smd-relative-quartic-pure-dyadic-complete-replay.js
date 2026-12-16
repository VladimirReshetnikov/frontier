"use strict";
const fs = require("node:fs");
const path = require("node:path");

// Keep the exact arithmetic and class group implementations from the prior packets.
const extended = fs.readFileSync(path.join(__dirname,"smd-relative-quartic-extended-replay.js"),"utf8");
const work = fs.readFileSync(path.join(__dirname,"smd-relative-quartic-pure-dyadic-work.js"),"utf8");
const theBaseline = extended.slice(0,extended.indexOf("const targets=["))
  .replace("unresolved.push([D,V.map(i=>F[i])])","unresolved.push([D,V])")
  .replace("examples:unresolved.slice(0,15)","examples:unresolved");
const baseline = new Function("target",theBaseline+`
 const data=allTargetOrders([target])[0];
 for(const [d,expected] of [[1,9],[2,18],[4,54],[8,131],[16,322],[32,708],[64,1672]])
   if(d<=data.h) need(data.baseCounts[d]===expected,"Watkins count at class number "+d);
 return exact20(data);
`);

const cases = [
  {target:[16,31243,322,531], baseRows:[372,106,527,554,438,59,2192,57], finish:[36,19,1,1]},
  {target:[32,164803,708,1231], baseRows:[860,238,2430,3559,3132,386,11424,41], finish:[14,26,1,0]},
  {target:[64,693067,1672,2919], baseRows:[2050,541,11345,21243,19707,1526,59520,10], finish:[2,8,0,0]},
];
const fullDisks = {
  "16": [
    [
      740,
      2,
      6,
      3
    ],
    [
      1140,
      2,
      6,
      7
    ],
    [
      1504,
      3,
      3,
      1
    ],
    [
      1608,
      2,
      6,
      5
    ],
    [
      1764,
      2,
      6,
      3
    ],
    [
      1860,
      2,
      6,
      3
    ],
    [
      2040,
      2,
      6,
      5
    ],
    [
      2232,
      2,
      6,
      5
    ],
    [
      2292,
      2,
      6,
      7
    ],
    [
      2560,
      3,
      3,
      1
    ],
    [
      2848,
      3,
      3,
      1
    ],
    [
      2952,
      2,
      6,
      5
    ],
    [
      2980,
      2,
      6,
      3
    ],
    [
      3072,
      3,
      3,
      2
    ],
    [
      3136,
      3,
      3,
      1
    ],
    [
      3160,
      2,
      6,
      5
    ],
    [
      3520,
      3,
      3,
      1
    ],
    [
      4312,
      2,
      6,
      5
    ],
    [
      4900,
      2,
      6,
      3
    ],
    [
      7843,
      3,
      3,
      1
    ],
    [
      8308,
      2,
      6,
      7
    ],
    [
      8683,
      3,
      3,
      1
    ],
    [
      11515,
      3,
      3,
      1
    ]
  ],
  "32": [
    [
      4884,
      2,
      6,
      7
    ],
    [
      4980,
      2,
      6,
      7
    ],
    [
      5880,
      2,
      6,
      5
    ],
    [
      6600,
      2,
      6,
      5
    ],
    [
      6660,
      2,
      6,
      3
    ],
    [
      7752,
      2,
      6,
      5
    ],
    [
      9348,
      2,
      6,
      3
    ],
    [
      9460,
      2,
      6,
      7
    ],
    [
      12640,
      3,
      3,
      1
    ],
    [
      14080,
      3,
      3,
      1
    ],
    [
      14388,
      2,
      6,
      7
    ],
    [
      17248,
      3,
      3,
      1
    ],
    [
      32395,
      3,
      3,
      1
    ],
    [
      33232,
      3,
      3,
      1
    ]
  ],
  "64": [
    [
      25080,
      2,
      6,
      5
    ],
    [
      32340,
      2,
      6,
      7
    ]
  ]
};
const mixed = {"992":"0,4,5,7","20907":"0,5,11,12"};
const chosenPrecision = {
  "4224": 5632,
  "4416": 5632,
  "4560": 5632,
  "6432": 6144,
  "7440": 6656,
  "7920": 6144,
  "8160": 6656,
  "8928": 6144,
  "9435": 6144,
  "9792": 6144,
  "11808": 6656,
  "14355": 6656,
  "16995": 7680,
  "18240": 7168,
  "19995": 8192,
  "20907": 7680,
  "22515": 8192,
  "23520": 7680,
  "26400": 8192,
  "27195": 8192,
  "28083": 8704,
  "29760": 8704,
  "30723": 8192,
  "31008": 8704,
  "31680": 8192,
  "32640": 7680,
  "64515": 10752
};

function makeWork(bits){
  const terms = Math.ceil(bits/7);
  const atanTerms = Math.ceil(bits/4.4);
  return work.replace("precision=8192n","precision="+bits+"n")
    .replaceAll("1250",String(atanTerms)).replaceAll("2501n",String(2*atanTerms+1)+"n")
    .replaceAll("940",String(terms)).replaceAll("941n",String(terms+1)+"n")
    .replace("const q=cscale(u,inverse),N=820;",`const q=cscale(u,inverse);
 const bits=Math.max(1,Number(precision)-inverse[1].toString(2).length);
 const N=Math.ceil((Number(precision)+24)/bits);
 const sums=Array(N+1).fill(0n);
 for(let d=1;d<=N;d++)for(let m=d;m<=N;m+=d)sums[m]+=BigInt(d)**3n;`)
    .replace("let divsum=0;\n  for(let d=1;d<=n;d++)if(n%d===0)divsum+=d**3;","const divsum=sums[n];")
    .replaceAll("I(240*divsum)","I(240n*divsum)");
}

const checkWhole = new Function("D","p","v","u",makeWork(5120)+`
 need(u%p!==0,"unit center after scaling");
 const G=exactPoly20(D),P=BigInt(p);
 const H=shifted20(G,P**BigInt(v),BigInt(u)),n=G.length-1;
 const [a,b]=p===2?[2,1]:p===3?[4,7]:[1,p-3];
 for(let i=0;i<n;i++) need(b*(valuation20(H[i],P)-v*n)>a*(n-i),"strict whole disk witness "+D);
 return H.map(x=>valuation20(x,P));
`);

const boundaryChecks = "\nfunction auditTie1595(Q){\n const n=Q.length-1;\n need(n===4,\"four translated quartic charts\");\n const twice=Q.map(row=>Math.min(...row.map((c,i)=>c===0n?Infinity:2*valuation20(c,5n)+i)));\n need(twice.join(\",\")===\"64,60,56,52,48\",\"single slope at depth 1/2\");\n const scalar=Q.map((row,i)=>row[2*(n-i)]);\n const valuations=scalar.map(x=>valuation20(x,5n));\n need(valuations.join(\",\")===\"28,27,26,25,24\",\"centered quadratic coefficient valuations\");\n const red=scalar.map((x,i)=>Number(modBig(x/5n**BigInt(28-i),5n)));\n need(red.join(\",\")===\"4,4,2,3,1\",\"centered quadratic coefficient residue polynomial\");\n return {prime:5,twice,valuations,red};\n}\n\nfunction auditSchurKernel(){\n const mul=(a,b)=>[a[0]*b[0]+5n*a[1]*b[1],a[0]*b[1]+a[1]*b[0]];\n const pow=(x,e)=>{\n  let y=[1n,0n];\n  for(let n=e;n>0;n>>=1n){\n   if(n&1n)y=mul(y,x);\n   x=mul(x,x);\n  }\n  return y;\n };\n const vand=z=>{\n  let d=1n;\n  for(let i=0;i<z.length;i++)for(let j=0;j<i;j++)d*=z[i]-z[j];\n  return d;\n };\n const h2=z=>z.reduce((sum,a,i)=>sum+z.slice(i).reduce((v,b)=>v+a*b,0n),0n);\n let count=0,zero=0;\n for(const rows of [[-1,0,2,7],[-3,2,7,12],[-7,-2,1,3],[0,1,2,3]].map(row=>row.map(BigInt))){\n  const powers=rows.map(x=>Array.from({length:28},(_,i)=>pow([1n,x],BigInt(i))));\n  for(let a=1;a<=7;a++)for(let b=1;b<=8;b++)for(let c=1;c<=9;c++){\n   const e=[0,a,a+b,a+b+c],expo=e.map(BigInt);\n   let det=[0n,0n];\n   for(const {p,sign} of permutations4){\n    let u=[1n,0n];\n    for(let i=0;i<4;i++)u=mul(u,powers[i][e[p[i]]]);\n    det[0]+=BigInt(sign)*u[0];det[1]+=BigInt(sign)*u[1];\n   }\n   const denominator=125n*vand(rows)*vand(expo);\n   const v=valuation20(denominator,5n),scale=5n**BigInt(v);\n   need(det.every(x=>x%scale===0n),\"integral double Vandermonde quotient\");\n   const lhs=modBig(12n*(det[0]/scale),5n), invDen=modBig(denominator/scale,5n);\n   const rhs=modBig(1n+4n*h2(rows)*h2(expo),5n);\n   need(lhs===modBig(rhs*invDen,5n),\"boundary formula versus literal determinant\");\n   count++; if(rhs===0n)zero++;\n  }\n }\n return {count,zero};\n}\n";
const checkCharts = (D,h,shapes) => new Function("D","h","shapes","tieNorm",makeWork(chosenPrecision[D]??5120)+boundaryChecks+`
 const {F,P}=classTable20(D,h),J=allRootIntervals20(D,F);
 const values=[];
 for(const W of shapes){
   const norm=jointPolynomial20(D,W,P,J);
   if(D===1595){
     need(JSON.stringify(norm.map(row=>row.map(String)))===JSON.stringify(tieNorm),"joint norm matches packaged exact integers");
     const tie=auditTie1595(norm);
     const audit=auditSchurKernel();
     need(audit.count===2016&&audit.zero===150,"boundary determinant audit");
     values.push({W,tie,audit});
   }else{
     const disk=jointPrime20(norm);
     need(disk!==null,"unclosed chart "+D+" "+W);
     values.push({W,disk});
   }
 }
 return values;
`)(D,h,shapes,D===1595 ? JSON.parse(fs.readFileSync(path.join(__dirname,"smd-relative-quartic-1595-joint.json"),"utf8")) : null);

const checkMixed = new Function("D","h","W",work+`
 const {F,P}=classTable20(D,h);
 const v=archMixed20(D,W,F,P,false),w=archMixed20(D,W,F,P,true);
 need(v!==null&&w!==null,"mixed determinant witness "+D);
 return [v,w];
`);

function same(a,b){return JSON.stringify(a)===JSON.stringify(b);}
function runCase(h,onlyLocal){
  const {target,baseRows,finish} = cases.find(c=>c.target[0]===h);
  const census=onlyLocal ? JSON.parse(fs.readFileSync(path.join(__dirname,"smd-relative-quartic-pure-dyadic-baseline.json"),"utf8")).find(row=>row.h===h) : baseline(target);
  const rows=[census.local7,census.local13,census.roots,census.orbits,census.direct,census.translated,census.compositionChecks,census.unresolved];
  if(!same(rows,baseRows)||census.orders!==target[3]) throw Error("baseline mismatch for "+h);
  const committed = JSON.parse(fs.readFileSync(path.join(__dirname,"smd-relative-quartic-pure-dyadic-baseline.json"),"utf8")).find(row=>row.h===h);
  if(!same(census.examples,committed.examples)) throw Error("baseline charts mismatch for "+h);

  const disks = new Map(fullDisks[h].map(([D,...params])=>[D,params]));
  const used = new Set();
  const remaining = new Map();
  const totals = [0,0,0,0];
  for(const [D,W] of census.examples){
    if(disks.has(D)){
      if(!used.has(D)){
        const params=disks.get(D);
        console.log(JSON.stringify({h,D,whole:params,valuations:checkWhole(D,...params)}));
        used.add(D);
      }
      totals[0]++;
    }else if(mixed[D]===W.join(",")){
      console.log(JSON.stringify({h,D,W,mixed:checkMixed(D,h,W)}));
      totals[2]++;
    }else{
      if(!remaining.has(D)) remaining.set(D,[]);
      remaining.get(D).push(W);
    }
  }
  if(used.size!==disks.size) throw Error("unused whole-disk witness");
  for(const [D,charts] of remaining){
    for(const verdict of checkCharts(D,h,charts)){
      totals[D===1595?3:1]++;
      console.log(JSON.stringify({h,D,...verdict}));
    }
  }
  if(!same(totals,finish)) throw Error("final chart count mismatch for "+h);
  console.log(JSON.stringify({h,orders:census.orders,baseRows,closures:totals}));
}

const args=process.argv.slice(2);
const h=args.find(x=>/^\d+$/.test(x));
for(const arg of args) if(arg!==h&&arg!=="--local-only") throw Error("unknown option "+arg);
if(h!==undefined&&![16,32,64].includes(Number(h))) throw Error("choose class number 16, 32, or 64");
for(const a of h===undefined?[16,32,64]:[Number(h)]) runCase(a,args.includes("--local-only"));

