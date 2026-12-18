"use strict";
const fs=require('node:fs'), assert=require('node:assert/strict');
const S=new Map(fs.readFileSync('schedule.tsv','utf8').trim().split('\n').map(l=>l.trim().split(/\s+/).map(Number)));
const primes=[2,3,5,7,11,13,17,19,23,29],D=32000000,B=10n**16n;
const A=[5,7,13,17,19,37,73,97];
function mp(a,n,p){let b=1;while(n){if(n%2)b=b*a%p;a=a*a%p;n=Math.floor(n/2);}return b;}
function powv(e,r){let j=1;while(e%r===0){e/=r;j*=r;}return j;}
function slope(p,e,r){if(e%r)return null;const a=mp(2,e/r,p),b=mp(3,e/r,p);if(a===1){assert(b!==1);return r;}let v=1;for(let k=0;k<r;k++,v=v*a%p)if(v===b)return k;assert.fail('slope');}
function cf(p,e,d,r){const a=mp(2,e/d,p),b=mp(3,e/d,p);if(mp(a,d/r,p)!==1){let v=1;for(let j=0;j<d;j++,v=v*a%p)if(v===b)return [1,j];}else{assert(mp(b,d/r,p)!==1);let v=1;for(let j=0;j<d;j++,v=v*b%p)if(v===a)return [j,1];}assert.fail('projection');}
const P=A.map(p=>({p,T:new Set(Array.from({length:p-1},(_,i)=>mp(i+1,p>=73?6:3,p))),X:Array.from({length:144},(_,x)=>mp(2,x,p)),Y:Array.from({length:144},(_,x)=>mp(3,x,p))}));
function pop(v){let n=0;while(v){v&=v-1n;n++;}return n;}
const memo=new Map();
function cut(d2,U,d22,V,d3,W){const[a,b]=U,[c,d]=V??[0,0],[f,g]=W;const key=[d2,a,b,d22,c,d,d3,f,g].join(',');if(memo.has(key))return memo.get(key);const ms=P.map(o=>new Map([...o.T].map(t=>[t,0n])));let n=0;
 for(let x=0;x<144;x++)for(let y=0;y<144;y++){if((x%3===0&&y%3===0)||(a*x+b*y)%d2||(c*x+d*y)%d22||(f*x+g*y)%d3)continue;const bit=1n<<BigInt(n++);for(let j=0;j<P.length;j++){const o=P[j],t=o.X[x]*o.Y[y]%o.p;if(ms[j].has(t))ms[j].set(t,ms[j].get(t)|bit);}}
 const gs=ms.map(r=>[...new Set(r.values())]).filter(xs=>!xs.includes(0n)).map(xs=>xs.filter(x=>!xs.some(y=>x!==y&&(x|y)===x))).sort((x,y)=>x.length-y.length);let best=n+1;
 function search(i,u){const s=pop(u);if(s>=best)return;if(i===gs.length){best=s;return;}for(const z of gs[i])search(i+1,u|z);}
 search(0,0n);assert(n===256*54/(d2*d22*d3)&&0<=best&&best<=n);const z=[BigInt(n-best),BigInt(n)];memo.set(key,z);return z;
}
function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true;}
assert((2*D)**2<Number.MAX_SAFE_INTEGER);const oldLog=new Map([...fs.readFileSync('baseline_q5_29.log','utf8').matchAll(/^q=(\d+) old=(\d+) new=(\d+) ordered_pairs=(\d+) finite_upper_scaled=(\d+)$/gm)].map(m=>[Number(m[1]),m.slice(2).map(BigInt)]));let credit=0n;
for(const Q of primes.slice(2)){
 const ps=primes.filter(r=>r<=Q),rs=[[],[]];
 function enumerate(i,e){if(i<ps.length-1){for(let f=e;f<=D;f*=ps[i])enumerate(i+1,f);return;}
  const v=ps.map(r=>powv(e,r));for(const [tag,p,ok] of [[0,e+1,e%2===0],[0,2*e+1,e%12===11],[1,2*e+1,e%12===0]]){if(!ok||[23,47,71].includes(p)||!prime(p)||mp(2,e,p)!==1||mp(3,e,p)!==1||ps.some((r,j)=>v[j]>1&&mp(2,e/r,p)===1&&mp(3,e/r,p)===1))continue;
   const sl=ps.map(r=>slope(p,e,r)),d2=Math.min(v[0],16),d3=Math.min(v[1],9);rs[tag].push({p,e,v,sl,d2,d3,a:d2>1?cf(p,e,d2,2):null,b:d3>1?cf(p,e,d3,3):null});}}
 for(let v=Q;v<=D;v*=Q)enumerate(0,v);let old=0n,revised=0n;
 function charge(a,b,pm){const tr=i=>a.v[i]>1&&b.v[i]>1&&a.sl[i]!==b.sl[i],sf=i=>a.v[i]>1||b.v[i]>1;if(tr(1))return;
  const a2=a.v[0]>=b.v[0]?a:b,a3=a.v[1]>=b.v[1]?a:b;
  let num=2500n*B*BigInt(pm),den=BigInt(S.get(Q)*(100-S.get(Q)))*BigInt(a.v.at(-1)*b.v.at(-1));
  for(let i=0;i<ps.length-1;i++){if(!sf(i))continue;const r=ps[i];den*=BigInt(tr(i)?a.v[i]*b.v[i]:Math.max(a.v[i],b.v[i]));if(i===1){num*=3n;den*=4n;}if(i>=2){num*=100n;den*=BigInt(100-S.get(r));if(r===11||r===23){num*=BigInt(r);den*=BigInt(r-1);}}}
  if(Q===7){num*=BigInt(sf(2)?49:157);den*=BigInt(sf(2)?36:144);}if(Q>7&&sf(3)){num*=BigInt(sf(2)?7:25);den*=BigInt(sf(2)?6:24);}if(Q===11||Q===23){num*=BigInt(Q*Q);den*=BigInt((Q-1)**2);}
  const C=tr(0)?[1n,1n]:a.sl[0]===1||b.sl[0]===1?[15n,16n]:[3n,4n];const J=tr(0)?cut(a.d2,a.a,b.d2,b.a,a3.d3,a3.b):cut(a2.d2,a2.a,1,null,a3.d3,a3.b);assert(J[0]*C[1]<=C[0]*J[1]);
  const round=([u,v])=>(num*u+den*v-1n)/(den*v);old+=round(C);revised+=round(J);
 }
 for(let i=0;i<rs[1].length;i++){for(const b of rs[0])charge(rs[1][i],b,2);for(let j=0;j<=i;j++)charge(rs[1][i],rs[1][j],i===j?1:2);}
 const [oa,ob,op,oo]=oldLog.get(Q),n0=BigInt(rs[0].length),n1=BigInt(rs[1].length);assert(n0===oa&&n1===ob&&n1*n1+2n*n0*n1===op&&old===oo);credit+=old-revised;
 console.log(Q,String(old),String(revised),String(old-revised));
}
assert(credit===32489507793984n);console.log('credit',String(credit));
