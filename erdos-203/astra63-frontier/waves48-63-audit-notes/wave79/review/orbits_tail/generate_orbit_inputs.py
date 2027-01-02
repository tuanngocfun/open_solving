"""Read the pinned geometry log and generate the two lexicographic orbit representatives."""
from pathlib import Path
import os
from collections import defaultdict
root=Path(os.environ.get('ERDOS_REPO_DIR','/tmp/repo_w79'))
p=root/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/review/derived-h3/small_geometry.log'
groups=defaultdict(set)
for line in p.read_text().splitlines():
    if line.startswith('cover '):
        q,m,a,b,c,d,*bits=map(int,line.split()[1:])
        groups[(q,m,a,b,c,d)].add(tuple(tuple(j for j in range(q) if (z>>j)&1) for z in bits))
for key,K in [((17,9,6,11,9,6),20),((19,10,8,11,9,8),22)]:
    q,m,a,b,c,d=key
    rem=set(groups[key])
    ordered=[]
    while rem:
        S=min(rem)
        orb={tuple(tuple(sorted(u*z%q for z in t)) for t in S) for u in range(1,q)}
        if not orb<=rem:raise ValueError('incomplete orbit')
        ordered.append(S)
        rem-=orb
    A,B,_,_=ordered[5]
    print(q,m,K,len(A),len(B),*A,*B)
