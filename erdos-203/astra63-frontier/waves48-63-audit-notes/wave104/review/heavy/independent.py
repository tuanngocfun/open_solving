import itertools, collections, json, math, subprocess, time, sys
from pathlib import Path
OUT=Path(__file__).resolve().parent
SOURCE=OUT.parent.parent/'source'
# Derive signed difference by direct subtraction of corner lifts.
def diffs(a,b):
    for i,j in itertools.product(range(-(a-1),a),range(-(b-1),b)):
        if i<0 or (i==0 and j<=0): continue
        d=abs(2**max(i,0)*3**max(j,0)-2**max(-i,0)*3**max(-j,0))
        v=d
        for p in [2,3]:
            while v%p==0: v//=p
        yield i,j,d,v
def factor(nums):
    nums=sorted(set(nums)); found={}
    proc=subprocess.run(['factor'],input='\n'.join(map(str,nums))+'\n',capture_output=True,text=True,check=True,timeout=300)
    for line in proc.stdout.splitlines():
        a,b=line.split(':')
        n=int(a); fs=collections.Counter(map(int,b.split()))
        if math.prod(p**e for p,e in fs.items())!=n or n in found: raise RuntimeError((n,fs))
        found[n]=dict(fs)
    if set(found)!=set(nums): raise RuntimeError('factor set mismatch')
    return found
D=list(diffs(40,50))
F=factor(v for _,_,_,v in D)
H=sorted({p for fs in F.values() for p in fs})
print('factor',len(D),len(F),len(H), 'big primes',sum(p>=2**64 for p in H),flush=True)
(OUT/'factorization.json').write_text(json.dumps({'classes':[[i,j,str(d),str(v)] for i,j,d,v in D], 'factors':{str(n):{str(p):e for p,e in fs.items()} for n,fs in F.items()}},sort_keys=True,separators=(',',':'))+'\n')
# Prove recursively via Lucas full-factorization n-1 certificate for each prime.
# Factor all large p-1 in batches; use known deterministic strong MR theorem for n<2^64.
def mr64(n):
    if n<2: return False
    if n%2==0: return n==2
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=n
        if not a: continue
        x=pow(a,d,n)
        if x==1 or x==n-1:continue
        for _ in range(1,s):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True
certs={}
def prove(n):
    if n in certs:return
    if n<2**64:
        if not mr64(n): raise RuntimeError(('MR64',n))
        certs[n]={'method':'MR64'}
        return
    fac=factor([n-1])[n-1]
    for p in fac: prove(p)
    for a in range(2,10000):
        if pow(a,n-1,n)==1 and all(math.gcd(pow(a,(n-1)//p,n)-1,n)==1 for p in fac):
            certs[n]={'method':'Lucas','a':a,'factors':{str(p):e for p,e in fac.items()}}
            return
    raise RuntimeError(('no witness',n))
for i,n in enumerate(H):
    prove(n)
    if n>=2**64: print('Lucas',i,n,flush=True)
(OUT/'primality.json').write_text(json.dumps(certs,sort_keys=True,separators=(',',':'))+'\n')
def ilog(n,q):
    k=0
    while n>=q: n//=q;k+=1
    return k
report=json.loads((SOURCE/'track2_diff40x50_report.json').read_text())
summary={}
for a,b,target in [(40,50,report['target_grid'])]+[(r['side_a'],r['side_b'],r) for r in report['benchmarks']]:
    d=list(diffs(a,b)); hits=collections.Counter(p for _,_,_,v in d for p in F[v]); points=[2**i*3**j for i,j in itertools.product(range(a),range(b))]
    weights={p:max(collections.Counter(x%p for x in points).values()) for p in hits}
    if min(weights.values())<2:raise RuntimeError('bad heavy fibre')
    if any(hits[p]<2 for p,w in weights.items() if w>=3):raise RuntimeError('bad triple')
    actual={'canonical_diff_classes':len(d),'d_star_equal_one_classes':sum(v==1 for _,_,_,v in d),'certified_total_heavy_primes':len(weights),'certified_total_triple_primes':sum(w>=3 for w in weights.values()),'certified_total_heavy_excess':sum(w-1 for w in weights.values()),'max_w_overall':max(weights.values()),'q_max_certified_heavy':max(weights),'q_max_certified_triple':max(p for p,w in weights.items() if w>=3),'cutoffs':{}}
    for k,v in actual.items():
        if k!='cutoffs' and target[k]!=v: raise RuntimeError((a,b,k,v,target[k]))
    for q in [50000,200000,1000000]:
        sub={p:w for p,w in weights.items() if p>q}
        row={'certified_H2_count_gt_Q':len(sub),'certified_H3_count_gt_Q':sum(w>=3 for w in sub.values()),'certified_max_w_gt_Q':max(sub.values(),default=1),'certified_excess_gt_Q':sum(w-1 for w in sub.values()),'analytic_log_D_star_bound':sum(ilog(v,q) for _,_,_,v in d),'analytic_log_D_bound':sum(ilog(v,q) for _,_,v,_ in d)}
        for k,v in row.items():
            if target['cutoffs'][str(q)][k]!=v:raise RuntimeError((a,b,q,k,v,target['cutoffs'][str(q)][k]))
        actual['cutoffs'][str(q)]=row
    summary[f'{a}x{b}']=actual
    print('grid',a,b,actual,flush=True)
    if a==40 and b==50:(OUT/'heavy_weights.tsv').write_text('prime\tweight\tdiff_class_hits\n'+''.join(f'{p}\t{weights[p]}\t{hits[p]}\n' for p in sorted(weights)))
(OUT/'receipt.json').write_text(json.dumps({'summary':summary,'large_heavy_primes':sum(p>=2**64 for p in H),'cert_methods':dict(collections.Counter(x['method'] for x in certs.values()))},indent=2,sort_keys=True)+'\n')
