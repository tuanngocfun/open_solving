"""Independent read-only registry source binding and exact arithmetic."""
import json,csv,hashlib
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
O=Path(__file__).resolve().parents[2]
R=O/'registry'
def req(x,msg):
 if not x: raise RuntimeError(msg)
def lines(p):
 return [json.loads(l) for l in p.read_text().splitlines() if l.startswith('{')]
sources={}
def add(L,method,u,src):
 req(L not in sources,('duplicate',L))
 req(Q(0)<=u<Q(1),('nonpositive deficit',L))
 sources[L]=(method,u,str(src.relative_to(O)))
p=O/'fibre/replay.jsonl'
for j in lines(p):
 req(j['excluded'] is True and j['augment'],('coupled',j['L']))
 L=j['L']; add(L,'coupled-fibre',1-Q(1,L**2),p)
p=O/'gcd/replay.jsonl'
for j in lines(p):
 if 'L' in j:
  req(j['steps'] and j['remaining']==[],('peel',j['L']))
  L=j['L'];add(L,'maximal-depth peel',1-Q(1,L**2),p)
p=R/'density.jsonl'
for j in lines(p):
 # independent exact sum, primality/completeness checked by prior verified density producer.
 u=sum(Q(1,e) for _,e in j['rows'])
 req(u==Q(j['upper']) and 1-u==Q(j['deficit']),('density',j['L']))
 add(j['L'],'density',u,p)
p=O/'overlap/hunter.log'
for j in lines(p):
 u=Q(j['total'])-Q(j['extended_loss'])
 req(j['excluded'] is True and u==Q(j['extended_upper']),('overlap',j['L']))
 add(j['L'],'core/Hunter',u,p)
for n in ('pilot1000.jsonl','pilot_extra.jsonl'):
 p=O/'factorfree'/n
 for j in lines(p):
  L=j['L']
  residual=sum(Q(v['upper']) for v in j['residual'])
  req(Q(j['known_upper'])+residual==Q(j['upper']),('residual arithmetic',L))
  if L==7207200:
   t=O/'target_core/repair7207200.json';k=json.loads(t.read_text())
   req(j['excluded'] is False and len(j['known_rows'])==54 and Q(k['residual_upper'])==residual,'repair source')
   u=Q(k['known_upper'])+residual
   req(u==Q(k['combined_upper'])==Q(803581,858000),'repair exact')
   add(L,'factor-free + target-core',u,t)
  else:
   req(j['excluded'] is True,'factorfree status')
   add(L,'factor-free',Q(j['upper']),p)
reg=json.loads((R/'registry.json').read_text())
rows=reg['rows']
csvrows=list(csv.DictReader((R/'registry.csv').open()))
req(len(rows)==len(csvrows)==len(sources)==57,'count')
req({j['L'] for j in rows}==set(sources),'ids')
req([j['L'] for j in rows]==sorted(sources),'ascending unique rows')
for j,c in zip(rows,csvrows):
 L=j['L'];method,u,src=sources[L]
 req(j['method']==method and j['source']==src and Q(j['upper'])==u and Q(j['deficit'])==1-u,('registry arithmetic',L))
 req(j['scope']=='all-index finite pure; period divides L',('scope',L))
 req(j['source_sha256']==hashlib.sha256((O/src).read_bytes()).hexdigest(),('hash',L))
 req(all(str(v)==c[k] for k,v in j.items()),('csv parity',L))
counter=Counter(x[0] for x in sources.values())
req(dict(counter)==reg['categories'],'category map')
print('PASS 57 explicit IDs;',dict(counter))
print('Largest',max(sources),'repair',sources[7207200][1])
print('Scope: finite pure period divides each listed L; no interval claim, no unlisted periods.')
