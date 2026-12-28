#!/usr/bin/env python3
"""Compare W67 explicit interval witnesses with prior Wave44/47/59/62 shapes.
No claim of priority against other constructions or mathematical literature.
"""
def need(ok,msg):
    if not ok: raise RuntimeError(msg)

def is_ap(S,q):
    return any({(a+i*d)%q for i in range(len(S))}==S
               for a in range(q) for d in range(1,q))

for q in (17,19):
    s=(q-1)//2
    t=5
    A={x%q for i in range(1,s-t+2) for x in (i,-i)}
    B={x%q for x in range(-t,t+1)}
    C={x%q for x in range(-t+1,t)}|{s,(-s)%q}
    D={x%q for i in range(t//2+1,s-(t+1)//2+1) for x in (i,-i)}
    full=[set(range(q))-A,set(range(q))-B,C,D]
    sizes=tuple(sorted(map(len,full)))
    r1,r2=s-t+1,s-t
    parity=tuple(sorted((q-2*r1,q-2*r2,r1+r2-1,r1+r2-1)))
    APs=tuple(is_ap(S,q) for S in full)
    need(sizes==parity and APs==(False,True,False,True),'unexpected comparison')
    w47=[r for r in range(2,(q-3)//4+1,2)
         if tuple(sorted((q-2*r,q-2*r-3,3*r+1,r)))==sizes]
    w59=[r for r in range(1,(q-1)//8+1)
         if tuple(sorted((q-4*r,6*r+1,q-4*r-3,2*r)))==sizes]
    w62_match=tuple(sorted((q-4,2,7,q-7)))==sizes
    need(not w47 and not w59 and not w62_match,'unexpected prior size match')
    print(f'q={q} t={t}: unordered full-line counts={sizes}; W44 parity same count, AP flags={APs}; no W47 even-r, W59 E, W62 O1 size match')
