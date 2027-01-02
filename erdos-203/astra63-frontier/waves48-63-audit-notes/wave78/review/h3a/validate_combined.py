"""Validate exact review result summaries; not a substitute for replaying producers."""
from pathlib import Path
import json
p=Path(__file__).parent
def read(n):return json.load(open(p/n))
def require(x,msg):
    if not x:raise ValueError(msg)
u=read('unreduced.json')
require(u['rows']==48 and u['pairs']==440 and len(u['records'])==440 and all(x[-1]==1 for x in u['records']),'unreduced')
a=read('all-k0.json')
require(a['counts']=={'unit':566,'generic':0,'nonunit':6,'total':572},'all K0')
r=read('k0-roots.json')
require(len(r)==6 and sum(len(x['roots']) for x in r)==5,'root census')
require(read('exception-primes.json')['status']=='PASS','prime proof')
f=read('k0-subbranch-finite.json')
require(len(f['large'])==5 and all(x['homogeneous_obstruction']==8 and x['survivors_normalized']==0 for x in f['large']),'large finite')
require(len(f['small'])==9 and sum(x['tested'] for x in f['small'])==152 and not any(x['survivors'] for x in f['small']),'small finite')
m=read('m-neg1.json')
require(m['total']==572 and len(m['exceptions'])==4,'m=-1 census')
g=read('neg1-w8.json')
require(len(g)==3 and all(x['rank4']==3 and x['rank4_guard']==x['aug8_gcd_stripped']==1 for x in g),'m=-1 generic')
n=read('neg1-finite.json')
require(len(n['large'])==1 and n['large'][0]['homogeneous_obstruction']==12 and n['large'][0]['survivors_normalized']==0,'m=-1 q67')
require(len(n['small'])==7 and sum(x['tested'] for x in n['small'])==130 and not any(x['survivors'] for x in n['small']),'m=-1 small')
print('PASS: all scoped summary requirements')
