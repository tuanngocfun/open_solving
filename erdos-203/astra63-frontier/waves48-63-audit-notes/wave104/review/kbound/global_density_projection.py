from math import gcd
from collections import defaultdict
import itertools,json
from fractions import Fraction
import sys
from pathlib import Path

L=1057002999212160000
M=60
CENTERS={5,7,11,13}
rows=[tuple(map(int,l.split())) for l in Path(sys.argv[1]).read_text().splitlines()[1:]]
FULL=(1<<(M*M))-1
def fibres(p,e,d):
    # The image quotient of size d is obtained by raising to e/d.
    a=pow(2,e//d,p);b=pow(3,e//d,p)
    # Since a,b jointly generate cyclic group of order d and d|M, fibre masks periodic.
    A=[pow(a,j,p) for j in range(M)]
    B=[pow(b,j,p) for j in range(M)]
    f=defaultdict(int)
    for i,j in itertools.product(range(M),repeat=2):
        f[A[i]*B[j]%p]|=1<<(M*i+j)
    if len(f)!=d:raise ValueError((p,e,d,len(f)))
    return tuple(sorted(f.values()))
# Reuse small d projection partitions via canonical masks (computed with independent residue operation).
# For most primes d=1, trivial mask; group by exact partition and sum d/e with integer scaling by L.
groups=defaultdict(int)
center_parts=[]
for p,_,_,e in rows:
    d=gcd(M,e)
    f=(FULL,) if d==1 else fibres(p,e,d)
    if p in CENTERS:
        center_parts.append(f)
    else:
        groups[f]+=d*(L//e)
print('groups',len(groups),'distinct d distribution',[(d,sum(len(f)==d for f in groups)) for d in (1,2,3,4,5,6,10,12,15,20,30,60)],flush=True)
worst=None
count=0
for fs in itertools.product(*(f+(0,) for f in center_parts)):
    u=0
    for f in fs:u|=f
    r=FULL^u
    numerator=u.bit_count()*L+sum(weight*max((b&r).bit_count() for b in masks) for masks,weight in groups.items())
    count+=1
    if worst is None or numerator>worst[0]:
        worst=(numerator,u.bit_count())
D=M*M*L
result={'M':M,'centers':sorted(CENTERS),'population':len(rows),'groups':len(groups),'center_states':count,'bound':str(Fraction(worst[0],D)),'bound_float':worst[0]/D,'worst_U_size':worst[1],'strict_excluded':worst[0]<D}
print(json.dumps(result,indent=2))
Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
