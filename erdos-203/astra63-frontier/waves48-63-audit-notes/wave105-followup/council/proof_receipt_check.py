"""Independent random finite-cover oracle and negative receipt tests."""
import itertools, json, math, random, subprocess, sys, tempfile, copy
from pathlib import Path

src = Path(__file__).resolve().parent.parent/'proof_receipt'
sys.path.insert(0,str(src))
import proof_receipt as target

def factor(n):
    ans=[]
    d=2
    while d*d <= n:
        if n%d==0:
            k=0
            while n%d==0:
                n//=d; k+=1
            ans.append([d,k])
        d+=1
    if n>1: ans.append([n,1])
    return ans

def ord_direct(b,p):
    v=b%p;k=1
    while v!=1:
        v=v*b%p;k+=1
    return k

def brute(L,M,lo,x,y,C):
    base=factor(math.gcd(2**L-1,3**L-1))
    census=[{'e':i,'factors':factor(math.gcd(2**i-1,3**i-1))} for i in range(1,M+1)]
    P={p for p,_ in base}
    support={p for r in census for p,_ in r['factors']}
    for p in support:
        e=math.lcm(ord_direct(2,p),ord_direct(3,p))
        if e>M or (p in P)!=(L%e==0):raise RuntimeError('order support')
    E=(support-P)&{p for p in support if p>lo}
    # mask of all points; residue classes from literal integer values
    pts=[(2**a)*(3**b) for a in range(x) for b in range(y)]
    full=(1<<len(pts))-1
    F={p:tuple(sum(1<<i for i,t in enumerate(pts) if t%p==r) for r in range(p)) for p in sorted(P|E)}
    sizes=math.prod(map(len,F.values()))
    if sizes>30000:return None
    def max_union(groups):
        reach={0}
        for g in groups:
            reach={r|m for r in reach for m in g}
        return max(map(int.bit_count,reach))
    exact=max_union(F.values())
    # independent exhaustive center states and every leaf residue choice;
    # fan bound counts overlap between leaves as multiplicity.
    mx=0
    for cc in itertools.product(*(F[p] for p in C)):
        u=0
        for m in cc:u|=m
        scores=[max((m&~u).bit_count() for m in F[p]) for p in F if p not in C]
        mx=max(mx,u.bit_count()+sum(scores))
    r={'schema':target.SCHEMA,'period':L,'base_factors':base,'order_cap':M,'order_census':census,'external_min_exclusive':lo,'centers':C,'grid':[x,y],'K':len(E),'claimed_bound':mx}
    a=target.verify(r)
    if a['bound']!=mx or exact>mx or a['center_states']!=math.prod(C) or a['external_primes']!=sorted(E) or not a['K_proved_by_complete_census']:raise RuntimeError('bad receipt')
    if (a['status']=='STRICT_EXCLUSION')!=(mx<len(pts)) or (a['status']=='STRICT_EXCLUSION' and exact==len(pts)):raise RuntimeError('false exclusion')
    return r,exact,mx

def main():
    rng=random.Random(5106)
    stats={'random_oracle':0,'strict':0,'inconclusive':0,'max_gap':0}
    for _ in range(600):
        L=rng.randint(1,22); M=rng.randint(1,12); lo=rng.choice([0,5,7,9,13,20])
        P=[p for p,_ in factor(math.gcd(2**L-1,3**L-1))]
        C=sorted(rng.sample(P,rng.randint(0,min(2,len(P)))))
        result=brute(L,M,lo,rng.randint(1,5),rng.randint(1,5),C)
        if result is None:continue
        r,g,b=result; stats['random_oracle']+=1; stats['strict' if b<math.prod(r['grid']) else 'inconclusive']+=1; stats['max_gap']=max(stats['max_gap'],b-g)
    # Full native CLI malformed receipts, including duplicate keys/no work / unsupported resource ranges.
    fixture=json.loads((src/'fixture.json').read_text())
    variations={
      'negative_K':lambda f:f.update(K=-1),
      'fractional_bound':lambda f:f.update(claimed_bound=1.5),
      'unsupported_order':lambda f:f.update(order_cap=301),
      'duplicate_centers':lambda f:f.update(centers=[5,5]),
      'zero_grid':lambda f:f.update(grid=[0,4]),
      'wrong_order_count':lambda f:f.update(order_census=f['order_census'][1:]),
      'false_order_valuation':lambda f:f['order_census'][3]['factors'][0].__setitem__(1,2),
      'wrong_period':lambda f:f.update(period=1),
      'claimed_positive_proof':lambda f:f.update(global_erdos203_proof=True),
      'untrusted_prime_bound':lambda f:f['base_factors'].append([100000001,1]),
    }
    rejects={}
    with tempfile.TemporaryDirectory() as td:
        fn=Path(td)/'test.json'
        def cli(data):
            fn.write_text(data)
            flag='-BO' if sys.flags.optimize else '-B'
            p=subprocess.run([sys.executable,flag,str(src/'proof_receipt.py'),str(fn)],capture_output=True,text=True)
            return p.returncode,json.loads(p.stdout)
        good=cli(json.dumps(fixture))
        if good[0]!=0:raise RuntimeError('positive CLI')
        for nm,f in variations.items():
            r=copy.deepcopy(fixture);f(r)
            rc,ans=cli(json.dumps(r))
            if rc!=1 or ans['status']!='REJECT':raise RuntimeError(nm)
            rejects[nm]=ans['reason']
        for nm,raw in [('nested_duplicate',json.dumps(fixture).replace('"e": 1,','"e": 1, "e": 1,',1)),('oversize',' '*2000001),('NaN_K',json.dumps(dict(fixture,K=float('nan'))))]:
            rc,ans=cli(raw)
            if rc!=1 or ans['status']!='REJECT':raise RuntimeError(nm)
            rejects[nm]=ans['reason']
    stats['cli_rejections']=rejects
    print(json.dumps(stats,indent=2,sort_keys=True))
if __name__=='__main__':main()
