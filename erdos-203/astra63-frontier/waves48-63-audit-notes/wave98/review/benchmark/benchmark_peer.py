import sys, pathlib, math, itertools, json, subprocess, tempfile, time
source=pathlib.Path(sys.argv[1]).resolve()
sys.path.insert(0,str(source))
import w98_compact_amo_binder as b

def exact_primes(L):
    g=math.gcd(2**L-1,3**L-1)
    ps=[]; d=2
    while d*d<=g:
        if g%d==0:
            ps.append(d)
            while g%d==0:g//=d
        d+=1
    if g>1: ps.append(g)
    return ps

def independent_oracle(L,pts):
    full=(1<<len(pts))-1
    covered={0}
    for p in exact_primes(L):
        bins={}
        for i,(a,c) in enumerate(pts):
            r=(-pow(pow(2,a,p)*pow(3,c,p)%p,-1,p))%p
            bins[r]=bins.get(r,0)|(1<<i)
        covered={x|y for x in covered for y in [0,*bins.values()]}
    return 'SAT' if full in covered else 'UNSAT'

cases=[]
for L,core in b.VERIFIED_MINIMAL_UNSAT_CORES.items():
    cases.append((f'{L}_core',L,core))
    cases.append((f'{L}_drop',L,core[:-1]))
for L,core in list(b.VERIFIED_MINIMAL_UNSAT_CORES.items())[:4]:
    extra=next((x,y) for x in range(L) for y in range(L) if (x,y) not in core)
    cases.append((f'{L}_super',L,core+[extra]))
cases.extend([('L12_pair',12,[(0,0),(0,1)]),('L36_single',36,[(0,0)])])
cases=[(n,L,pts,independent_oracle(L,pts)) for n,L,pts in cases]
with tempfile.TemporaryDirectory() as d:
    cpp=str(pathlib.Path(d)/'check')
    subprocess.run(['g++','-O2','-std=c++17','-Wall','-Wextra',str(source/'w98_rup_lrat_checker.cpp'),'-o',cpp],check=True)
    results=[]
    for n,L,pts,expected in cases:
        for enc in b.ENCODINGS:
            t=time.perf_counter(); c=b.build_signed_bundle(L,pts,enc); construct_ms=(time.perf_counter()-t)*1000
            t=time.perf_counter(); v=b.verify_bound_bundle(c,cpp_checker_bin=cpp); verify_ms=(time.perf_counter()-t)*1000
            if v['status']!='PASS' or v['result']!=expected: raise RuntimeError((n,enc,expected,v))
            if expected=='SAT':
                m=v['crt_m'];
                if not all(any((m*pow(2,a,p)*pow(3,k,p)+1)%p==0 for p in exact_primes(L)) for a,k in pts): raise RuntimeError('bad CRT')
            results.append(dict(case=n,period=L,points=pts,encoding=enc,expected=expected,result=v['result'],vars=c['num_vars'],clauses=c['num_clauses'],proof_steps=v.get('rup',{}).get('proof_steps',0),construct_ms=round(construct_ms,3),verify_ms=round(verify_ms,3)))
summary={}
for enc in b.ENCODINGS:
    rows=[r for r in results if r['encoding']==enc]
    summary[enc]={s:dict(cases=len(rs),steps=sum(r['proof_steps'] for r in rs),construct_ms=round(sum(r['construct_ms'] for r in rs),3),verify_ms=round(sum(r['verify_ms'] for r in rs),3)) for s in ['SAT','UNSAT'] if (rs:=[r for r in rows if r['expected']==s])}
print(json.dumps({'status':'PASS','cases':len(cases),'runs':len(results),'summary':summary,'results':results},indent=2))
