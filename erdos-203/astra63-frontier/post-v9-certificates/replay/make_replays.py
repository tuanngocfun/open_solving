from pathlib import Path
import sys
output = Path(sys.argv[1])
output.mkdir(parents=True, exist_ok=True)
f=Path("check_q31_finite.cpp").read_text()
a=Path("check_q31_analytic_exact.js").read_text()
for q in (5,7,11,13,17,19,23,29):
    ps=[p for p in range(2,q+1) if all(p%d for d in range(2,p))]
    x=f.replace("N=64000000,K=31,SZ=11",f"N=32000000,K={q},SZ={len(ps)}").replace("2,3,5,7,11,13,17,19,23,29,31",",".join(map(str,ps))).replace("ds[31]","ds[K]").replace("if(slab(3))rat(n,d,slab(2)?7:25,slab(2)?6:24);","""if(K==7)rat(n,d,(a.e%5==0||b.e%5==0)?49:157,(a.e%5==0||b.e%5==0)?36:144);
 if(K>7&&(a.e%7==0||b.e%7==0))rat(n,d,(a.e%5==0||b.e%5==0)?7:25,(a.e%5==0||b.e%5==0)?6:24);
 if(K==11||K==23)rat(n,d,K*K,(K-1)*(K-1));""").replace("if(!primes[p]","if(p==23||p==47||p==71||!primes[p]").replace("assert(primes[109670809]);","").replace("assert(sentinel);","").replace("assert(pairs==5800968&&total==5056113406113ULL);","").replace("for(v.back()=31;v.back()<=N;v.back()*=31)","for(v.back()=K;v.back()<=N;v.back()*=K)")
    y=a.replace("D=64_000_000, Q=31",f"D=32_000_000, Q={q}").replace("||'erdos203-cube-swarm/schedule.tsv'","||'schedule.tsv'")
    y="\n".join(l for l in y.splitlines() if not l.lstrip().startswith(("assert(sieve[sp]","assert(sentinelSeen","if(e===se)")))
    y=y.replace(",sentinelSeen=false", "").replace(",sentinelSeen,", ",")
    y=y.replace("const charged=up(gap*45n*2500n,64n*d*(100n-d));","""const [cn,cd]=q===7?[49n,36n]:q===11||q===23?[BigInt(q*q),q1*q1]:[1n,1n];
const charged=up(gap*45n*2500n*cn,64n*d*(100n-d)*cd);""")
    (output / f"baseline_q{q}_finite.cpp").write_text(x)
    (output / f"baseline_q{q}_analytic.js").write_text(y)
