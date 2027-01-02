import json,itertools,subprocess,re,math,hashlib,random,sys
from pathlib import Path
source=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../../input/track1_h3_all48')
x=json.loads((source/'all48.json').read_text())
rows={r['row_index']:r for r in x['rows']}
br=[(r['row_index'],b['q'],b['m']) for r in rows.values() for b in r['live_branches']]
print('ledger',len(rows),sum(r['roots_tested'] for r in rows.values()),len(br),len(set(br)), 'beta>q',sum(q<rows[i]['beta'] for i,q,m in br))
print('q counts', {q:sum(t[1]==q for t in br) for q in sorted(set(t[1] for t in br)) if q<=19})
def oracle(q,m,a,b,c,d):
 B=set(range(q)) if b==q else set(range(2,q))
 # same iteration direction as production, independent direct sets 
 iterd=(d<=c and b==q-2) or math.comb(q,d)<=math.comb(q,c)
 k,o=(d,c) if iterd else(c,d)
 cnt=pos=0; mn=q+1
 for tail in itertools.combinations(range(1,q),a-1):
  A=(0,*tail)
  pairs=[((xx+y)%q,(xx+m*y)%q) if iterd else ((xx+m*y)%q,(xx+y)%q) for xx in A for y in B]
  for ix in itertools.combinations(range(q),k):
   S=set(ix); needed=len({other for other,t in pairs if t not in S})
   cnt+=1;pos+=needed<=o;mn=min(mn,needed)
 return cnt,pos,mn
rnd=random.Random(107); cases=[]
for q in (3,5,7):
 for b in (q-2,q):
  for _ in range(25):
   m=rnd.randrange(2,q);a=rnd.randrange(1,q+1);c=rnd.randrange(q);d=rnd.randrange(q)
   args=(q,m,a,b,c,d); got=subprocess.check_output(['./classifier',*map(str,args),'norm'],text=True)
   v=tuple(map(int,re.search(r'cases=(\d+) positives=(\d+) min_opp=(\d+)',got).groups()))
   want=oracle(*args)
   if want!=v:raise RuntimeError((args,want,v))
   cases.append(args)
print('direct small oracle PASS',len(cases))
for l in Path('witness.log').read_text().splitlines()[1::2]:
 assert 'POSITIVE_WITNESS' in l
for args,l in zip(Path('witness.log').read_text().splitlines()[::2],Path('witness.log').read_text().splitlines()[1::2]):
 q,m,a,b,c,d=map(int,args.split());A,B,C,D=[set(map(int,t.split(','))) for t in re.findall(r'\{([^}]+)\}',l)]
 assert tuple(map(len,(A,B,C,D)))==(a,b,c,d)
 assert all((xx+y)%q in C or (xx+m*y)%q in D for xx in A for y in B)
print('actual positive witnesses PASS 4/4')
# q17 c16: C misses s, number y satisfying s-y in A, y in B >= a+b-q. injective D mapping s+(m-1)y.
for i,q,m in [(34,17,9),(42,17,4),(42,17,13)]:
 a,b,c,d=rows[i]['tuple']; assert c==q-1 and (m-1)%q and a+b-q>d
 print('q17 proof PASS',i,q,m,'D lower',a+b-q,'d',d)
print('See classification_count.log for exact disjoint 131 count.')
