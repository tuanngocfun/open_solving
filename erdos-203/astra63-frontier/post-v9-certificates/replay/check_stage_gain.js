"use strict";
/*
 * Paired eight-anchor geometry experiment: only genuine orders e <= 4M.
 * At q<=61 each row in the subset also occurs in the locked finite table:
 * the old ceiling minus new ceiling is a safe credit there. Unenumerated
 * finite terms and analytic exterior are unchanged. At q>61 no credit is
 * applied, and the floor is only of the majorant, not of the true charge.
 * Use positive pair terms, fixed caps, exact BigInt arithmetic and rounding.
 * Multiplications in the prime tests are < 8,000,002^2 < 2^53.
 */
const fs=require("node:fs"), path=require("node:path");

const run=(D,qs)=>{
if (D!==4_000_000) throw Error("this floor is certified for e≤4,000,000");
const sc=new Map(fs.readFileSync(path.join(__dirname,"schedule.tsv"), "utf8").trim().split(/\r?\n/).map(line=>line.trim().split(/\s+/).map(Number)));
const bp=[2,3,...sc.keys()];
let prime=new Uint8Array(2*D+2); prime.fill(1,2);
for(let i=2;i*i<prime.length;i++)if(prime[i])for(let j=i*i;j<prime.length;j+=i)prime[j]=0;
const pm=(v,k,p)=>{let t=1;
if (p>8_000_001) throw Error("outside certified safe-integer multiplication range");
while(k){if(k%2)t=t*v%p;v=v*v%p;k=Math.floor(k/2);}return t;};
const cls=(p,e,f,out)=>{
if(p===23||p===47||p===71||!prime[p]||pm(2,e,p)!==1||pm(3,e,p)!==1)return;
const ds=[];
for(let [r,v] of f){let a=pm(2,e/r,p),b=pm(3,e/r,p);if(a===1&&b===1)return;
let d=r;if(a!==1){let z=1; for(d=0;d<r&&z!==b;d++)z=z*a%p; if(d===r)throw Error("bad log");}
ds.push([r,v,d]);}
out.push({p,e,ds,cf:{}});
};

const AP=[5,7,13,17,19,37,73,97];
const AM=AP.map(p=>new Map([...new Set(Array.from({length:p-1},(_,i)=>pm(i+1,p===73||p===97?6:3,p)))].map((x,i)=>[x,i])));
const code=AP.map((p,i)=>Array.from({length:144},(_,x)=>Array.from({length:144},(_,y)=>AM[i].get(pm(2,x,p)*pm(3,y,p)%p)??-1)));
const L2=new Map(),L3=new Map(),CC=new Map();
function form(T,r,d){
  let a=pm(2,T.e/d,T.p),b=pm(3,T.e/d,T.p);
  if(pm(a,d/r,T.p)!==1){ for(let i=0;i<d;i++)if(pm(a,i,T.p)===b)return [d,1,i]; }
  if(pm(b,d/r,T.p)!==1){ for(let i=0;i<d;i++)if(pm(b,i,T.p)===a)return [d,i,1]; }
  throw Error("nonprimitive form");
}
function baseXY(a,b,r,q){
 let g=a.ds.find(t=>t[0]===r),h=b.ds.find(t=>t[0]===r);
 const tr=g&&h&&g[2]!==h[2]; if(r===3&&tr)return null;
 const N=r===2?16:9;
 const pick=(T,z)=>T.cf[r]??(T.cf[r]=form(T,r,Math.min(N,z[1])));
 let forms=tr?[pick(a,g),pick(b,h)].sort():[!h||g&&g[1]>=h[1]?pick(a,g):pick(b,h)];
 let key=forms.join(";"), tab=r===2?L2:L3;
 if(!tab.has(key)) {
  let pts=[];
  for(let x=0;x<N;x++)for(let y=0;y<N;y++){
   if(r===3&&x%3===0&&y%3===0)continue;
   if(forms.every(([d,u,v])=>(u*x+v*y)%d===0))pts.push([x,y]);
  }
  if(!pts.length)throw Error("unexpected empty domain");
  tab.set(key,pts);
 }
 return [key,tab.get(key),tr,g,h];
}
const crt=Array.from({length:16},(_,a)=>Array.from({length:9},(_,b)=>a+16*((4*(b-a)+90)%9))); // 16^{-1}=4 mod 9
const np=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
function pop(z){let k=0; for(const c of z.toString(16))k+=np[parseInt(c,16)];return k;}
function cut(x,y) {
 const key=x[0]+"|"+y[0]; if(CC.has(key))return CC.get(key);
 const ms=AM.map(M=>Array(M.size).fill(0n)); let n=0, bit=1n;
 for(const [a,b] of x[1])for(const[c,d] of y[1]){
  for(let i=0;i<8;i++){
   const t=code[i][crt[a][c]][crt[b][d]];if(t>=0)ms[i][t]|=bit;
  }
  n++;bit<<=1n;
 }
 const groups=ms.filter(row=>!row.includes(0n)).map(row=>[...new Set(row)].filter((a,_,opts)=>!opts.some(b=>a!==b&&(a|b)===a))).sort((a,b)=>a.length-b.length);
 let best=n+1;
 function search(j,u){const cost=pop(u);if(cost>=best)return;if(j===groups.length){best=cost;return;}for(let v of groups[j])search(j+1,u|v);}
 search(0,0n);
 if(best>n)throw Error("search failed");
 const w=[BigInt(n-best),BigInt(n)]; CC.set(key,w);return w;
}
const results=[];
for(let q of qs){
const [old,ex]=[[],[]]; const scp=bp.filter(r=>r<q);
function visit(i,e,ds){if(i===scp.length){if(e%2===0)cls(e+1,e,ds,old);else if(e%12===11)cls(2*e+1,e,ds,old);if(e%12===0)cls(2*e+1,e,ds,ex);return;}
let r=scp[i]; visit(i+1,e,ds);for(let v=r;v*e<=D;v*=r){ds.push([r,v]);visit(i+1,e*v,ds);ds.pop();}}
for(let v=q;v<=D;v*=q)visit(0,v,[[q,v]]);
const S=10n**16n, dQ=sc.get(q);
// Lower-directed rounding of the same positive pair-score terms as q61.
const local=(a,b,K=1)=>{let i=0,j=0,n=BigInt(K)*S,d=1n;let nn=2500n,nd=BigInt(dQ*(100-dQ));let z5=false,z7=false; let oldN=1n,oldD=1n;
while(i<a.ds.length||j<b.ds.length){let ar=a.ds[i]||[Infinity,1,-1],br=b.ds[j]||[Infinity,1,-1];
let r=Math.min(ar[0],br[0]), both=ar[0]===br[0];let va=ar[0]===r?ar[1]:1,vb=br[0]===r?br[1]:1;const tr= both&&ar[2]!==br[2]&&r!==q;
if(r===3&&tr)return [0n,0n,0n];if(ar[0]===r)i++;if(br[0]===r)j++;
d*=BigInt(r===q||tr?va*vb:Math.max(va,vb));
if(r===2&&!tr){let m=(ar[0]===r&&ar[2]===1)||(br[0]===r&&br[2]===1);oldN=m?15n:3n;oldD=m?16n:4n;}
if(r===3){n*=3n;d*=4n;}
if(r>=5&&r<q){
  if(r<=61){n*=100n;d*=BigInt(100-sc.get(r));if(r===11||r===23){n*=BigInt(r);d*=BigInt(r-1);}}
  else {nn*=100n;nd*=BigInt(100-sc.get(r));}
}
if(r===5)z5=true;if(r===7)z7=true;
}
if(q===7){n*=z5?49n:157n;d*=z5?36n:144n;}
else if(z7){n*=z5?7n:25n;d*=z5?6n:24n;}
if(q===11||q===23){n*=BigInt(q*q);d*=BigInt((q-1)*(q-1));}
n*=nn; d*=nd;
const [c,t]=cut(baseXY(a,b,2,q),baseXY(a,b,3,q));
const num=n*c, den=d*t, on=n*oldN, od=d*oldD;
if(num*od>on*den)throw Error("new exceeds old");
return [(on+od-1n)/od,(num+den-1n)/den,num/den];
};
let o=0n,u=0n,l=0n; const add=([a,b,c])=>{o+=a;u+=b;l+=c;};
for(let i=0;i<ex.length;i++){
  for(let B of old)add(local(ex[i],B,2));
  for(let j=0;j<i;j++)add(local(ex[i],ex[j],2));
  add(local(ex[i],ex[i]));
}
let res={q,D,old:old.length,ex:ex.length,old_ceil:o.toString(),new_ceil:u.toString(),new_floor:l.toString(),types:CC.size};
results.push(res);
}
return results;
};
const qs=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
let rows=run(4_000_000,qs);
let cols=["old_ceil","new_ceil","new_floor"];
for(let e of rows) console.log(JSON.stringify(e));
console.log(Object.fromEntries(cols.map(k=>[k,rows.reduce((s,e)=>s+BigInt(e[k]),0n).toString()])));

const credit=rows.filter(e=>e.q<=61).reduce((z,e)=>z+BigInt(e.old_ceil)-BigInt(e.new_ceil),0n);
const tail=rows.filter(e=>e.q>61).reduce((z,e)=>z+BigInt(e.new_floor),0n);

const assert=require("node:assert/strict");
assert.equal(credit,34235810655723n);
assert.equal(tail,12941154899066n);
console.log("q5-through61_credit="+credit.toString()+"/10000000000000000");
console.log("q67-through127_stronger_finite_subledger_floor="+tail.toString()+"/10000000000000000");
