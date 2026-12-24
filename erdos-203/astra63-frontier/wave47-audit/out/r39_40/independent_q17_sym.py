from itertools import combinations
import json
from pathlib import Path
def esym(S,q):
    e=[1]+[0]*len(S)
    for x in S:
        for j in range(len(S),0,-1): e[j]=(e[j]+x*e[j-1])%q
    return e
def census(q,k):
    pool=[]
    for S in combinations(range(q),k):
        e=esym(S,q)
        if all(e[j]==0 for j in (1,3,5) if j<=k):
            pool.append(S)
    asym=[S for S in pool if set(S)!={-x%q for x in S}]
    return pool,asym
rows=[]
for a,b,c,d,m in [(5,6,5,4,11),(6,8,7,5,6)]:
    q=17
    Aa,As=census(q,a);Bb,Bs=census(q,b);Cc,Cs=census(q,c);Dd,Ds=census(q,d)
    n=0;found=None
    for A in Aa:
      for C in Cc:
        C=set(C)
        for D in Dd:
          D=set(D);n+=1
          avail=[y for y in range(q) if all((x+y)%q in C or (x+m*y)%q in D for x in A)]
          if len(avail)>=b:
            found=[A,avail,sorted(C),sorted(D)];break
        if found: break
      if found:break
    rows.append(dict(sizes=[a,b,c,d],m=m,pools=[len(Aa),len(Bb),len(Cc),len(Dd)],asym=[len(As),len(Bs),len(Cs),len(Ds)],cases=n,cover=found))
print(json.dumps(rows,indent=2))
if any(r['cover'] is not None or any(r['asym']) for r in rows):raise RuntimeError('unexpected')
Path('q17_results.json').write_text(json.dumps(rows,indent=2)+'\n')
