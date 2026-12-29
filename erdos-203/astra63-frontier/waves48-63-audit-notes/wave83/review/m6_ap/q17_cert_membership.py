from pathlib import Path
import json,sys
from itertools import product
b=Path(sys.argv[1])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
data=json.loads((b/'wave79/review/q17/independent_q17.json').read_text())
rows=0;bad=[];covers=0;key_count=0
for s in data:
    m=s['m']; seen=set()
    for e in s['entries']:
        A,B,C,D=map(set,e['cover']); covers+=1
        key=(tuple(sorted(A)),tuple(sorted(B)),tuple(sorted(C)),tuple(sorted(D)))
        if key in seen:bad.append(('duplicate_cover',s['shape'],key))
        seen.add(key)
        forced={(x,y,(x+y)%17) for x,y in product(A,B) if (x+m*y)%17 not in D}
        cert=e['certificate']
        r=cert['rows']; terms=set()
        for x,y,z,c in r:
            rows+=1
            if (x,y,z) not in forced or z not in C or not (0<=x<17 and 0<=y<17 and 0<=z<17) or c%17==0:
                bad.append(('ineligible',s['shape'],m,(x,y,z,c)))
            if (x,y,z) in terms:bad.append(('duplicate_row',s['shape'],m,(x,y,z,c)))
            terms.add((x,y,z))
        # Independently recompute contradiction via explicit coefficients
        sums={}
        for x,y,z,c in r:
            for label,coeff in ((('A',x),c),(('B',y),c),(('C',z),-c)):
                sums[label]=(sums.get(label,0)+coeff)%17
        rhs=sum(-c*((x+y-z)//17) for x,y,z,c in r)%17
        if any(sums.values()) or rhs!=cert['rhs_mod17'] or not rhs:bad.append(('no_contradiction',s['shape'],m,key))
    key_count+=len(seen)
result={'covers':covers,'distinct_within_shape':key_count,'cert_terms':rows,'bad':bad}
print(json.dumps(result,indent=2))
if bad or covers!=224:raise ValueError('invalid certificate membership')
