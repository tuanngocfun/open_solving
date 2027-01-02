"""Deduplicate W75 T04's q=max(shape) boundary incidences; check CD nonempty sets."""
from collections import Counter
from math import isqrt
def prime(q):
    return q>=2 and all(q%p for p in range(2,isqrt(q)+1))
counts=Counter()
overlaps=[]
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        c=a+9-d;b=11
        shape=(a,b,c,d);q=max(shape)
        if not prime(q):continue
        counts['boundary_pairs']+=1
        counts['variable_incidences']+=sum(n==q for n in shape)
        if c==q:
            counts['trivial_full_diagonal']+=1
            if a==q or b==q: overlaps.append((shape,q))
        else:
            if not (d<q and c<q and (a==q or b==q)):
                raise ValueError((shape,q))
            lower=min(q,q-c+q-d-1)
            if a==q and b+lower<=q or b==q and a+lower<=q:
                raise ValueError((shape,q,lower))
            counts['CD_nonempty_exclusions']+=1
print(dict(counts))
print('OVERLAP: FULL DIAGONAL with q=a or q=b, CD sumset EMPTY',overlaps)
