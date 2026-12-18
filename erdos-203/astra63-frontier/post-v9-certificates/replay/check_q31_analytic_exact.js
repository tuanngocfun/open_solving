'use strict';
const fs=require('fs'), crypto=require('crypto');
const raw=fs.readFileSync(process.argv[2]||'schedule.tsv');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='e0636ee069cdf00b524070c428704df273aa3ef32dd6ae46d7c56a6212e8bd3f')throw Error('schedule');
const sch=new Map(raw.toString().trim().split('\n').map(s=>s.split(/\s+/).map(Number)));
const D=64_000_000, Q=31, K=10n**18n, SAFE_P=94_906_266;
function powm(a,n,p){
 if(p<=SAFE_P){let b=1;for(;n;n>>=1,a=a*a%p)if(n&1)b=b*a%p;return b}
 let x=BigInt(a),b=1n,m=BigInt(p);
 for(;n;n>>=1,x=x*x%m)if(n&1)b=b*x%m;
 return Number(b);
}
function assert(b,why){if(!b)throw Error(why)}
assert(BigInt(SAFE_P-1)**2n<=BigInt(Number.MAX_SAFE_INTEGER)&&BigInt(SAFE_P)**2n>BigInt(Number.MAX_SAFE_INTEGER),'safe threshold');
const de=q=>BigInt(sch.get(q)||30);
const L=q=>q===7?[700n,6n*(100n-de(q))]:q===11||q===23?[100n*BigInt(q),(100n-de(q))*BigInt(q-1)]:[100n,100n-de(q)];
const sieve=new Uint8Array(2*D+2).fill(1);sieve[0]=sieve[1]=0;
for(let i=2;i*i<sieve.length;i++)if(sieve[i])for(let j=i*i;j<sieve.length;j+=i)sieve[j]=0;
const [se,sp]=[54835404,109670809], sf=[2,3,13,17,23,29,31];
assert(sieve[sp]&&sp===2*se+1&&powm(2,se,sp)===1&&powm(3,se,sp)===1&&sf.every(r=>powm(2,se/r,sp)!==1||powm(3,se/r,sp)!==1),'high-prime sentinel');
const up=(a,b)=>(a+b-1n)/b, mul=([a,b],[c,d])=>[a*c,b*d], add=([a,b],[c,d])=>[a*d+b*c,b*d];
const powsum=(r,x,lo,hi)=>{const b=Math.min(x,hi),R=BigInt(r);let a=b>=lo?[BigInt(b-lo+1),R**BigInt(x)]:[0n,1n],m=Math.max(lo,x+1);
if(hi>=m){let t=[1n,(R-1n)*R**BigInt(m-1)];if(hi<1000)t=[R**BigInt(hi-m+1)-1n,(R-1n)*R**BigInt(hi)];a=add(a,t)}return a};
const hs=10**9;
const base=(a,b,t)=>t?mul(powsum(2,a,2,hs),powsum(3,b,1,hs)):add(mul(powsum(2,a,1,2),powsum(3,b,0,hs)),add(mul(powsum(2,a,3,hs),powsum(3,b,0,0)),mul(powsum(2,a,0,0),powsum(3,b,0,0))));
let primes=[];for(let q=2;q<=Q;q++)if(sieve[q])primes.push(q);
let prefix=[1n,1n];
const q=Q,iq=primes.length-1,q1=BigInt(q-1),tree=new Map();
assert(primes[iq]===Q,'q prime');
let ff=[],bad=[0n,0n,0n],alive=[0,0],sentinelSeen=false;
let solo=[1n,1n],ss=new Map();
for(let j=2;j<iq;j++){const r=primes[j],[x,y]=L(r),t=BigInt(r-1),h=[y*t+x,y*t];ss.set(r,h);solo=mul(solo,h);prefix=mul(prefix,[y*t*t+x*BigInt(3*r-1),y*t*t]);}
function classify(e,u){
 const a=ff[0]?.[0]===2?ff[0][1]:0,b=ff[+(a!==0)]?.[0]===3?ff[+(a!==0)][1]:0;
 const old=(a>=1&&(a<=2||b===0))||(a===0&&b===0),new_=a>=2&&b>=1;
 if(!old&&!new_)return;
 const test=k=>{const p=k*e+1;return sieve[p]&&![23,47,71].includes(p)&&powm(2,e,p)===1&&powm(3,e,p)===1&&(powm(2,e/q,p)!==1||powm(3,e/q,p)!==1)&&ff.every(([r])=>powm(2,e/r,p)!==1||powm(3,e/r,p)!==1)};
 const o=old&&test(a===0?2:1),n=new_&&test(2);if(o)alive[0]++;if(n)alive[1]++;
 if(e===se){assert(new_&&n,'sentinel lost in typed census');sentinelSeen=true}
 let val=[solo[0],solo[1]*BigInt(u)*q1],W=[K,BigInt(e)];
 for(let [r,z] of ff)if(r>=5){const [x,y]=L(r),t=BigInt(r-1),[A,B]=ss.get(r),rr=BigInt(r);val=mul(val,[B*x*(BigInt(z+1)*t+1n),A*y*t*rr**BigInt(z)]);W=mul(W,[x,y])}
 if(old&&!o){const [x,y]=mul(base(a,b,1),val);bad[0]+=K*x/y;}
 if(new_&&!n){const [x,y]=mul(base(a,b,0),val);bad[1]+=K*x/y;const [v,w]=mul(base(a,b,1),val);bad[2]+=K*v/w}
 const w=W[0]/W[1],h=up(W[0],W[1]);
 function go(i,d,A,B){
   if(i===ff.length){let v=tree.get(d);if(!v){v=[0n,0n,0n,0n,A,B];tree.set(d,v)}if(old){if(o)v[0]+=w;else v[2]+=h}if(new_){if(n)v[1]+=w;else v[3]+=h}return}
   let [r,z]=ff[i],rrr=BigInt(r),[x,y]=r>=5?L(r):[1n,1n];go(i+1,d,A,B);
   for(let j=1,m=r;j<=z;j++,m*=r)go(i+1,d*m,A*(j===1?rrr*y-x:BigInt(m-m/r)*y),B*x)
 }
 go(0,1,1n,1n)
}
function each(i,e,u){if(i===iq){classify(e,u);return}const r=primes[i];each(i+1,e,u);for(let p=r,z=1;p*e<=D;p*=r,z++){ff.push([r,z]);each(i+1,e*p,u);ff.pop()}}
for(let e=q;e<=D;e*=q)each(0,e,e);
assert(sentinelSeen,'sentinel not enumerated');
let both01=0n,both11=0n,act01=0n,act11=0n;
for(const [a,b,c,d,A,B] of tree.values()){both01+=up(A*c*d,B*K);both11+=up(A*d*d,B*K);act01+=A*a*b/(B*K);act11+=A*b*b/(B*K)}
const full01=up(K*9n*prefix[0],4n*q1*q1*prefix[1]),full11=up(K*3n*prefix[0],2n*q1*q1*prefix[1]);
const gap=2n*(full01-bad[0]-bad[1]+both01-act01)+full11-2n*bad[2]+both11-act11,d=de(q);
const charged=up(gap*45n*2500n,64n*d*(100n-d));
console.log(JSON.stringify({D,q,alive,sentinelSeen,charged:String(charged),scale:String(K),buckets:tree.size}));
