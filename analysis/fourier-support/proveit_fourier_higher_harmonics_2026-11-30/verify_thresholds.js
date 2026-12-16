function four(n) {
 const L=(n+2n)/3n,U=n/2n;
 if(2n*n<5n*L||2n*n>5n*U)return false;
 const A=(2n*n-5n*L)*(5n*U-2n*n),T=14n*A-8n*n;
 return T>=0n&&T*T>=180n*A*A;
}
function five(n) {
 if(n%3n!==0n)return false;
 const L=(n+5n)/6n,U=4n*n/9n,mu=n/3n;
 return L<=mu&&mu<=U&&3n*(mu-L)*(U-mu)>=2n*n;
}
const thresholds4=[84,97,92,93,94,95];
for(const n of thresholds4)if(!four(BigInt(n))||four(BigInt(n-6)))throw Error("m=4");
const thresholds5=[36,57,42,45,48,51];
for(const n of thresholds5)if(!five(BigInt(n))||five(BigInt(n-18)))throw Error("m=5");
for(let n=1;n<=1000;n++) {
 if(four(BigInt(n))!==(n===84||n===90||n>=92))throw Error("m=4 scan");
 if(five(BigInt(n))!==(n===36||(n>=42&&n%3===0)))throw Error("m=5 scan");
}
console.log("All exact threshold checks passed.");

