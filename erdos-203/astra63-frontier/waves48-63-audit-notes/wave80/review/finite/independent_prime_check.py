"""Independent exact Pocklington/Lucas verification against pinned public ledger."""
import json, math, os
from pathlib import Path
import sympy
base=Path(os.environ['ERDOS_REPO_DIR'])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
d=json.loads((base/'wave79/source/w79_t07_residual_certs.json').read_text())
ledger={r['row']:int(r['residual']) for line in (base/'wave77/review/residual/residual-independent.log').read_text().splitlines() if line.startswith('{') for r in [json.loads(line)]}
def check(c,msg):
    if not c: raise RuntimeError(msg)
def certify(n,v):
    check(int(v['n'])==n,'node value')
    if n < 2**64:
        check(v['method']=='det_mr_64' and sympy.isprime(n),'deterministic leaf')
        return 1
    check(v['method']=='pocklington_n_minus_1','node method')
    f=v['nm1_factors']
    check(math.prod(int(q)**e for q,e in f.items())==n-1,'complete n-1')
    # For each prime r | n, each q's witness has exact q-adic order valuation:
    # gcd(a^((n-1)/q)-1,n)=1 means nonidentity mod r;
    # a^(n-1)=1 forces ord_r(a) | n-1. Hence q^e | r-1 for every q.
    # Thus n-1 | r-1 and r=n, proving primality.
    nodes=1
    for q,e in f.items():
        Q=int(q)
        a=v['witnesses'][q]
        check(Q<n and Q>=2 and e>=1,'strict descent')
        check(pow(a,n-1,n)==1 and math.gcd(pow(a,(n-1)//Q,n)-1,n)==1,'Lucas witness')
        nodes+=certify(Q,v['sub_certs'][q])
    return nodes
P=set(); rows=set()
for r in d['row_factorizations']:
    check(r['row'] not in rows,'unique row')
    rows.add(r['row'])
    fs={int(p):e for p,e in r['factors'].items()}; P|=fs.keys()
    check(math.prod(p**e for p,e in fs.items())==ledger[r['row']], 'row product')
check(rows=={k for k,v in ledger.items() if v>1},'row completeness')
large={p for p in P if p>=2**64}
check(large==set(map(int,d['pocklington_certs_gt64'])),'certificate keyset')
small=P-large
check(all(sympy.isprime(p) for p in small),'deterministic 64-bit tests')
nodes=sum(certify(p,d['pocklington_certs_gt64'][str(p)]) for p in large)
print(json.dumps({'rows':len(rows),'distinct_primes':len(P),'small':len(small),'large':len(large),'recursive_nodes':nodes,'status':'PASS'}))
