"use strict";
/*
 * A lower bound on the unchanged Cube-61 pair-score majorant, NOT a lower
 * bound on actual coverage or on the exact BBMST charges.  Only genuine
 * orders e <= 4,000,000 are included.  No analytic exterior is charged.
 * Sieve primality and order-first census replicate the q61 finite convention;
 * all products in modular powers/logs are < 8,000,002^2 < 2^53.
 * Compare with prime-first Python census as an independent method.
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
if(!prime[p]||pm(2,e,p)!==1||pm(3,e,p)!==1)return;
const ds=[];
for(let [r,v] of f){let a=pm(2,e/r,p),b=pm(3,e/r,p);if(a===1&&b===1)return;
let d=r;if(a!==1){let z=1; for(d=0;d<r&&z!==b;d++)z=z*a%p; if(d===r)throw Error("bad log");}
ds.push([r,v,d]);}
out.push({p,e,ds});
};
const results=[];
for(let q of qs){
const [old,ex]=[[],[]]; const scp=bp.filter(r=>r<q);
function visit(i,e,ds){if(i===scp.length){if(e%2===0)cls(e+1,e,ds,old);else if(e%12===11)cls(2*e+1,e,ds,old);if(e%12===0)cls(2*e+1,e,ds,ex);return;}
let r=scp[i]; visit(i+1,e,ds);for(let v=r;v*e<=D;v*=r){ds.push([r,v]);visit(i+1,e*v,ds);ds.pop();}}
for(let v=q;v<=D;v*=q)visit(0,v,[[q,v]]);
const S=10n**16n, dQ=sc.get(q);
// Lower-directed rounding of the same positive pair-score terms as q61.
const local=(a,b,K=1)=>{let i=0,j=0,n=BigInt(K)*S,d=1n;let nn=2500n,nd=BigInt(dQ*(100-dQ));let z5=false,z7=false;
while(i<a.ds.length||j<b.ds.length){let ar=a.ds[i]||[Infinity,1,-1],br=b.ds[j]||[Infinity,1,-1];
let r=Math.min(ar[0],br[0]), both=ar[0]===br[0];let va=ar[0]===r?ar[1]:1,vb=br[0]===r?br[1]:1;const tr= both&&ar[2]!==br[2]&&r!==q;
if(r===3&&tr)return [0n,0n];if(ar[0]===r)i++;if(br[0]===r)j++;
d*=BigInt(r===q||tr?va*vb:Math.max(va,vb));
if(r===2&&!tr){let m=(ar[0]===r&&ar[2]===1)||(br[0]===r&&br[2]===1);n*=m?15n:3n;d*=m?16n:4n;}
if(r===3){n*=3n;d*=4n;}
if(r>=5&&r<q){
  if(r<=61){n*=100n;d*=BigInt(100-sc.get(r));if(r===11||r===23){n*=BigInt(r);d*=BigInt(r-1);}}
  else {nn*=100n;nd*=BigInt(100-sc.get(r));}
}
if(r===5)z5=true;if(r===7)z7=true;
}
if(z7){n*=z5?7n:25n; d*=z5?6n:24n;}return [n*nn/(d*nd),n/d];
};
let x=0n,y=0n,diag=0n,x1=0n,y1=0n,diag1=0n;
for(let i=0;i<ex.length;i++){
 for(let B of old){const [lo,relaxed]=local(ex[i],B,2);x+=lo;x1+=relaxed;}
 for(let j=0;j<i;j++){const [lo,relaxed]=local(ex[i],ex[j],2);y+=lo;y1+=relaxed;}
 const [lo,relaxed]=local(ex[i],ex[i]);diag+=lo;diag1+=relaxed;
}
let res={q,D,old:old.length,ex:ex.length,mixed:x.toString(),newnew:y.toString(),diag:diag.toString(),
 lower:(x+y+diag).toString(),relaxed_mixed:x1.toString(),relaxed_newnew:y1.toString(),relaxed_diag:diag1.toString(),
 relaxed_lower:(x1+y1+diag1).toString()};
results.push(res);
}
return results;
};
const rows=run(4_000_000,[67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167]);
const sum=(q,key='lower')=>rows.filter(row=>row.q<=q).reduce((s,row)=>s+BigInt(row[key]),0n);
const scale=10n**16n;
const reserveNumerator=2766551232800473339363n;
const reserveDenominator=2834352000000000000000000n;
for(const row of rows) console.log(JSON.stringify(row));
const floorCases=[["through97_floor",sum(97),10324591066637n],["through127_floor",sum(127),13771057252124n],
["through127_mixed_only_floor",sum(127,"mixed"),9919584261890n],
["through151_relaxed_floor",sum(151,"relaxed_lower"),9766178307441n],
["through167_relaxed_floor",sum(167,"relaxed_lower"),10197203706570n]];
for(const [label,x,expected] of floorCases){
 if(x!==expected || x*reserveDenominator<=reserveNumerator*scale) throw Error(label+" failed exact regression");
 console.log(label+"="+x+"/"+scale);
}
console.log("reserve="+reserveNumerator+"/"+reserveDenominator);
console.log("Unchanged pair majorant with the Q61 reserve held fixed cannot close even with zero new exteriors.");
console.log("The relaxed floor replaces only future-stage multipliers 1/[4δ_q(1−δ_q)] and λ_r (r>61) by the lower limit 1.");
console.log("It does NOT rule out a new ledger with a better old-family charge, base, or pair/kernel majorant.");

