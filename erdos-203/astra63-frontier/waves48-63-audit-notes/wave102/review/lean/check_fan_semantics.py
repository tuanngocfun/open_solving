"""Exhaustive tiny-Boolean-relation regression for generic finite fan inequality.
No W102 producer/verifier imports. 2 and 3 residue values, 3 witness points.
"""
from itertools import product
n=3
allmask=(1<<n)-1
relation_count=assignment_count=0
for a,b,c,d,e in product(range(1<<n),repeat=5):
    center_masks=(a,b)
    fan_masks=(c,d,e)
    bound=max(m.bit_count()+max((v & (~m & allmask)).bit_count() for v in fan_masks)
              for m in center_masks)
    for m,v in product(center_masks,fan_masks):
        if (m|v).bit_count()>bound:
            raise RuntimeError((center_masks,fan_masks,bound,m,v))
        if bound<n and (m|v)==allmask:
            raise RuntimeError("false strict certificate")
        assignment_count+=1
    relation_count+=1
print(f"PASS {relation_count} relations, {assignment_count} assignments; generic inequality")
