"""Independent exact verification of the 13 GE100 finite-period certificates."""
from pathlib import Path
from itertools import product
from math import gcd,lcm,prod,isqrt
from fractions import Fraction as F
from functools import lru_cache
import argparse,json

def need(ok,message):
    if not ok: raise ValueError(message)

@lru_cache(None)
def trial_prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

@lru_cache(None)
def elementary_order(x,p):
    # Order from Euler/Fermat and scanning divisors ascending.
    d=p-1
    ds=set()
    for v in range(1,isqrt(d)+1):
        if d%v==0: ds.update((v,d//v))
    return next(v for v in sorted(ds) if pow(x,v,p)==1)

def subgroup_cardinality(p,q):
    # Enumerate the full rectangular set of pairs of powers of 2 and of 3.
    # This differs from the lattice-minors checker used by the first reviewer.
    a=lcm(elementary_order(2,p),elementary_order(2,q))
    b=lcm(elementary_order(3,p),elementary_order(3,q))
    v={(u1*v1%p,u2*v2%q) for (u1,u2),(v1,v2) in product(
        [(pow(2,i,p),pow(2,i,q)) for i in range(a)],
        [(pow(3,j,p),pow(3,j,q)) for j in range(b)])}
    return len(v)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--repo',type=Path,required=True)
    p.add_argument('--review',type=Path,required=True)
    p.add_argument('--gcd-file',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    d=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
    shard={}
    for s in (17,18,19):
        raw=[int(x) for x in (d/f's{s}_ge100.txt').read_text().split()]
        need(len(raw)==len(set(raw)),'duplicate within shard')
        for L in raw:
            need(L not in shard,'duplicate between shards')
            shard[L]=s
    need(len(shard)==557,'public count')
    peer=json.loads((a.review/'ge100/independent.json').read_text())
    t01=json.loads((a.review/'preflight.json').read_text())['unified_gate']['tracks']['T01']
    p1=t01['w82_pilot_reverification']
    source={r['L']:r for r in t01['batch10_results']+p1}
    fresh={int(L):int(g,16) for L,g in (line.split() for line in a.gcd_file.read_text().splitlines())}
    rows=peer['periods']; ids={r['L'] for r in rows}
    need(len(ids)==len(rows)==13 and ids==set(source)==set(fresh),'ID set mismatch')
    results=[]
    for row in rows:
        L=row['L']; s=source[L]
        need(shard[L]==row['shard'],'wrong public shard')
        G=int(row['gcd_hex'],16)
        need(G==fresh[L]==int(s['gcd_hex'],16),'GCD disagreement')
        vals=row['factors']; primes=[p for p,e,v in vals]
        need(len(primes)==len(set(primes)),'duplicate prime')
        for p,e,v in vals:
            need(trial_prime(p) and v>0,'uncertified factor')
            need(e==lcm(elementary_order(2,p),elementary_order(3,p)) and L%e==0,'joint order')
        need(prod(p**v for p,e,v in vals)==G,'full GCD factorization')
        es={p:e for p,e,v in vals}
        used=set(); ov=F()
        for p,e,q,f in row['matched_pairs']:
            need(p!=q and p not in used and q not in used and es[p]==e and es[q]==f,'invalid matching')
            need(subgroup_cardinality(p,q)==e*f,'not full product')
            used.update((p,q)); ov+=F(1,e*f)
        mass=sum(F(1,e) for p,e,v in vals)
        U=mass-ov
        need(U==F(row['full_upper_bound'])==F(s['full_net_upper_bound']['fraction']) and U<1,'full upper bound')
        results.append({'L':L,'shard':shard[L],'num_factors':len(vals),'matched_pairs':len(row['matched_pairs']),
                        'full_mass':str(mass),'overlap':str(ov),'full_upper_bound':str(U),
                        'residual_factors':[x for x in vals if x[0]>22000000]})
    a.out.write_text(json.dumps({'status':'PASS','public_count':len(shard),'checked':len(results),'results':results},indent=2)+'\n')
if __name__=='__main__':main()
