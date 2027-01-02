from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import json
root=Path(__file__).resolve().parent
raw=dict(map(int,l.split()) for l in (root.parent/'census/pool.txt').read_text().splitlines())
anchors={int(k):v for k,v in json.loads((root/'data/order35000_mod36.json').read_text())['anchors'].items()}
weights=json.loads((root/'data/smooth53_mod36.json').read_text())['weights']
pts=list(product(range(36),repeat=2))
fixed={5:(4,1,3),7:(6,2,1),13:(12,1,4),19:(18,1,13)}
def need(x,msg):
 if not x: raise ValueError(msg)
def factor(n):
 out={}; t=2
 while t*t<=n:
  while n%t==0: out[t]=out.get(t,0)+1;n//=t
  t+=1
 if n>1: out[n]=1
 return out
def stem(q): return 5 if q==2 else 3 if q==3 else 1
def trim(rows):
 alive=set(rows)
 factors={p:factor(e) for p,e in rows.items()}
 steps=[]
 while True:
  counts=Counter((q,j) for p in alive for q,a in factors[p].items() for j in range(stem(q),a+1))
  levels={}
  for (q,j),v in sorted(counts.items()):
   if 0<v<q: levels[q]=max(levels.get(q,0),j)
  if not levels:return alive,steps
  steps.append(len(levels))
  alive={p for p in alive if not any(factors[p].get(q,0)>=j for q,j in levels.items())}
def dir(p,e,q):
 a,b=pow(2,e//q,p),pow(3,e//q,p)
 need((a,b)!=(1,1) and pow(a,q,p)==pow(b,q,p)==1,'bad direction')
 if a==1:return (0,1)
 return (1,next(j for j in range(q) if pow(a,j,p)==b))
def residue_labels(p,e,d):
 a,b=pow(2,e//d,p),pow(3,e//d,p)
 ap=[pow(a,x,p) for x in range(36)];bp=[pow(b,y,p) for y in range(36)]
 labels={}; vals=[]
 for x,y in pts:
  z=ap[x]*bp[y]%p
  vals.append(labels.setdefault(z,len(labels)))
 need(len(labels)==d,'image size')
 return tuple(vals)
def declared(t,xy):return (t[1]*xy[0]+t[2]*xy[1])%t[0]
shifts=[tuple(declared(t,xy) for t in fixed.values()) for xy in pts]
need(len(set(x[:2] for x in shifts))==24,'bad first shift')
H={s[2:] for s in shifts if s[:2]==(0,0)}
todo=set(product(range(12),range(18)));reps=[]
while todo:
 a,b=min(todo);orbit={((a+c)%12,(b+d)%18) for c,d in H}
 need(len(orbit)==18 and orbit<=todo,'orbit overlap')
 todo-=orbit;reps.append((0,0,a,b))
need(len(reps)==len(weights)==12,'orbit count')
for cap in [50000,51000]:
 rows={p:e for p,e in raw.items() if e<=cap}; live,rounds=trim(rows)
 killed=set(fixed)
 for p,t in fixed.items():
  need(p in live and rows[p]==t[0],'fixed missing')
  seen={}
  for xy in pts: need(seen.setdefault(declared(t,xy),pow(2,xy[0],p)*pow(3,xy[1],p)%p)==pow(2,xy[0],p)*pow(3,xy[1],p)%p,'bad fixed label')
  need(len(set(seen.values()))==t[0],'fixed not bijective')
 for q,ps in anchors.items():
  need(1<=len(ps)<q and all(p in live and rows[p]%q==0 and rows[p]%(q*q)!=0 for p in ps),'anchor not eligible')
  need(len(set(dir(p,rows[p],q) for p in ps))==len(ps),'duplicate direction')
  need(not killed.intersection(ps),'duplicate anchor')
  killed.update(ps)
 groups=[defaultdict(Fraction) for _ in range(3)]
 for p in live-killed:
  e=rows[p];d=gcd(e,36);coef=Fraction(d,e)
  for q,ps in anchors.items():
   if e%q==0 and (len(ps)>1 or dir(p,e,q)==dir(ps[0],rows[ps[0]],q)):
    coef*=Fraction(q,q-len(ps)+1 if len(ps)>1 else q-1)
  z=e
  for q in [2,3]:
   while z%q==0:z//=q
  k=0 if z==1 else 1 if gcd(e,6)==1 else 2
  groups[k][residue_labels(p,e,d)]+=coef
 bounds=[]
 for rep,w in zip(reps,weights):
  need(len(w)==1296 and all(type(x)==int and x>=0 for x in w) and sum(w)==10**9,'bad weights')
  need(all(not v or all(declared(t,xy)!=code for t,code in zip(fixed.values(),rep)) for xy,v in zip(pts,w)),'forbidden weight')
  vals=[]
  for group in groups:
   val=Fraction(0)
   for labels,coef in group.items():
    sums=Counter()
    for lab,v in zip(labels,w):sums[lab]+=v
    val+=coef*Fraction(max(sums.values()),10**9)
   vals.append(val)
  a,b,c=vals
  need(a<=1 and b<=1,'bad blocks')
  bounds.append(a+b+c-a*b)
 print(json.dumps(dict(cap=cap,pool=len(rows),core=len(live),rounds=rounds,anchors=len(killed)-4,coordinate_count=len(anchors),bounds=list(map(str,bounds)),worst=str(max(bounds)),strict=max(bounds)<1),sort_keys=True))
