import csv, json, hashlib, math, sys
from fractions import Fraction
from pathlib import Path
def need(ok, msg):
 if not ok: raise ValueError(msg)
r=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parents[2]/'input'
p=r/'track8_census_100k'
rows=[tuple(map(int,(x['d'],x['p'],x['multiplicity']))) for x in csv.DictReader((p/'track8_census_100k.tsv').open(),delimiter='\t')]
s=json.loads((p/'track8_census_summary_100k.json').read_text())
for k,v in s['sha256'].items():
 if hashlib.sha256((p/k).read_bytes()).hexdigest()!=v: raise ValueError(k)
for k,sec in s['d36_tail_profile'].items():
 x=[(d,q) for d,q,_ in rows if sec['lo']<d<=sec['hi']]
 h=[(d,q)for d,q in x if (d%36 or 36) in (12,18,36)]
 need(len(x)==sec['count'] and len(h)==sec['heavy_count'], k)
 for g in (12,18,36): need(sum((d%36 or 36)==g for d,q in x)==sec['heavy_count_breakdown'][str(g)], (k,g))
 for name,f in [('unweighted',lambda d,q:1),('inv_d',lambda d,q:1/d),('inv_p',lambda d,q:1/q),('inv_pm1',lambda d,q:1/(q-1))]:
  z=100*math.fsum(f(d,q) for d,q in h)/math.fsum(f(d,q)for d,q in x)
  need(abs(z-sec[name+'_heavy_pct'])<1e-8,(k,name,z))
 print(k,len(x),len(h), 'PASS')
for t in ('track6_mod36_cap60000/order60000_pool.txt','track7_cardinality1506/data/order60000_pool.txt','track7_cardinality1506/data/order35000_pool.txt'):
 q=[tuple(map(int,x.split()))for x in (r/t).read_text().splitlines()]
 cap=35000 if '35000' in t else 60000
 expected={(p,d)for d,p,m in rows if d<=cap}
 need(len(q)==len(expected) and set(q)==expected,t)
 print(t,len(q),'exact')
print('primes',len(rows),'total order rows',len({p for d,p,m in rows}))

for x in csv.DictReader((p/'track8_big_cofactors_100k.tsv').open(),delimiter='\t'):
 d=int(x['d']); n=int(x['value']); factors=list(map(int,x['factors'].split(',')))
 need(x['factored']=='1' and x['used_prob_prime']=='0',x)
 need(n.bit_length()==int(x['bits']) and math.prod(factors)==n,x)
 expected=[q for dd,q,m in rows if dd==d for _ in range(m)]
 need(sorted(factors)==sorted(expected),x)
 print('cofactor',d,n.bit_length(),'bits',factors,'exact')
