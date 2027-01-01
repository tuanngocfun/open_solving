from pathlib import Path
import json,csv,itertools,collections
R=Path(__file__).resolve().parent
f=json.loads((R/'../source/w104_track1_fixtures.json').read_text())
stock=json.loads((R/'../source/track1_per_center_topk_report.json').read_text())
bounded=json.loads((R/'topk/receipt.json').read_text())
cut=json.loads((R/'cutoff_free/results.json').read_text())
W=json.loads((R/'cutoff_free/witnesses.json').read_text())
H=[int(r['prime']) for r in csv.DictReader((R/'heavy/heavy_weights.tsv').open(),delimiter='\t')]
V=[pow(2,i)*pow(3,j) for i in range(40) for j in range(50)]
def count_weight(p,T):
    rs=sorted(v%p for v in T)
    return max((sum(1 for _ in g) for _,g in itertools.groupby(rs)),default=0)
checks=[]
for w in W:
    row=next(c for c in f['hybrid_cases'] if (c['L'],c['q_min'])==(w['L'],w['q_min']))
    pin=f['pinned_pools'][str(w['L'])]
    C=pin['core_primes']; P=set(pin['pool_primes'])|set(row['w101_omitted_primes'])
    assert len(C)==len(set(C)) and set(C)<=P
    q=[p for p in H if p not in P and p>w['q_min'] and (w['q_cap']=='all' or p<=200000)]
    T=[v for v in V if not any(v%p==r for p,r in zip(C,w['residues']))]
    a=len(V)-len(T); b=sum(count_weight(p,T) for p in P-set(C))
    excesses=sorted((count_weight(p,T)-1 for p in q),reverse=True)
    c=w['K']+sum(excesses[:w['K']]) if T else 0
    if len(q)!=w['candidate_heavy_count'] or [a,b,c]!=w['parts'] or a+b+c != w['B']:
        raise ValueError((w,a,b,c,len(q)))
    checks.append((w['L'],w['q_min'],w['q_cap'],w['kind'],w['K'],a+b+c))
for r in bounded['rows']:
    s=next(x for x in stock['cases'] if x['L']==r['L'] and x['q_min']==r['q_min'])
    if any(s[k]!=v for k,v in r.items() if k!='centers'):
        raise ValueError(r)
print(json.dumps(dict(witnesses_passed=len(checks),rows_match=len(bounded['rows']),checks=checks),indent=2))
