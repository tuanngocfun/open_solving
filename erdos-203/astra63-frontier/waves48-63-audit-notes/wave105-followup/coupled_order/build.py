import argparse,json
from pathlib import Path
here=Path(__file__).parent
p=argparse.ArgumentParser();p.add_argument('--ledger',type=Path,default=here.parent/'k_order/exact_joint_order.json');p.add_argument('--base',type=Path,default=here/'basepool_prior.txt');a=p.parse_args()
bs=[]
for line in a.base.read_text().splitlines():
 L,n,*pr=map(int,line.split())
 if n!=len(set(pr)) or n!=len(pr):raise ValueError('base support')
 bs.append((L,set(pr)))
if [L for L,_ in bs]!=[10004400,10208880,10462320]:raise ValueError('base periods')
d=json.loads(a.ledger.read_text());support=dict(d['support'])
if len(support)!=262 or d['cap']!=1100:raise ValueError('ledger')
for L,s in bs:
 for p,e in support.items():
  if (e and L%e==0)!=(p in s):raise ValueError('inconsistent base memberships')
allp=sorted(set(support).union(*(s for _,s in bs)))
print(len(allp),d['cap'])
for p in allp:
 groups={}
 for i in range(2000):
  key=pow(2,i//50,p)*pow(3,i%50,p)%p
  groups.setdefault(key,[]).append(i)
 base=sum(1<<j for j,(_,s) in enumerate(bs) if p in s)
 # singleton rows omitted only if no collision, retain a representative
 gs=[g for g in groups.values() if len(g)>1]
 if not gs:gs=[next(iter(groups.values()))]
 print(p,support.get(p,0),base,len(gs))
 for g in gs:print(len(g),*g)
