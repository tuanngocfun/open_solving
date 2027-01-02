#!/usr/bin/env python3
"""Remove the C/D projection-retention hypothesis entirely, with fixed A/B projections; exact check."""
from check_projection_relaxed import S,q,m,Q,cov,project,search,need
from collections import Counter
from itertools import combinations_with_replacement
A,B=S[:2]; qmask=(1<<q)-1
# For each residue c, graph neighbors d of every A×B pair with x+y=c, x+my=d.
nei=[0]*q
for x in A:
    for y in B:nei[(x+y)%q]|=1<<((x+m*y)%q)
minimals=[]
for cmask in range(1<<q):
    dmask=0
    for j,n in enumerate(nei):
        if not (cmask>>j&1):dmask|=n
    # Every c must have a neighbor not selected in D; all d necessary by construction.
    if any(cmask>>j&1 and not n&(~dmask&qmask) for j,n in enumerate(nei)):continue
    C=tuple(j for j in range(q) if cmask>>j&1); D=tuple(j for j in range(q) if dmask>>j&1);need(cov(A,B,C,D,m,q),'graph cover mismatch')
    minimals.append((len(C)+len(D),C,D))
minimals.sort(); counts=Counter(n for n,*_ in minimals)
print('Inclusion-minimal projected C/D supports:',sorted(counts.items()),'total',len(minimals),flush=True)
slots=[(j,z) for j in (2,3) for z in range(q)]
for K in range(min(counts),17):
    tested=0
    for n,C,D in minimals:
        if n>K:break
        e=K-n
        for ex in combinations_with_replacement(slots,e):
            tested+=1
            got=search(ex,(A,B,C,D))
            if got is not None:
                mm,Y=got
                need(project(Y)[:2]==S[:2] and cov(*Y,mm,Q),'witness')
                print('FOUND arbitrary C/D lift',K,'tested',tested,'base',C,D,'extras',ex,'m_prime',mm,'lifted sets',Y,'sizes',tuple(map(len,Y)),'projections',project(Y),flush=True)
                raise SystemExit(0)
    print('PASS projected-minimal support enumeration K=',K,'tested=',tested,flush=True)
print('No lift with total C/D <=16, even without retaining any C/D base class',flush=True)
