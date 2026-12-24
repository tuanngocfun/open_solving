import json
from pathlib import Path
p=Path(__file__).resolve().parent
def read(f):return json.loads(f.read_text())
old=read(p.parent/'x_q31/census.json');p1=read(p.parent/'x_q31/moment31_results.json');p2=read(p.parent/'x_q31_full/full31_results.json');cyc=read(p.parent/'x_q31_full/cycle_witnesses.json');p3=read(p/'finals31_results.json')
def req(c,s):
    if not c:raise ValueError(s)
U=set(map(tuple,old['H_blind'])); P=set(map(tuple,old['parity']))
A={tuple(r['canon']):r['status'] for r in p1};B={tuple(r['canon']):r['status'] for r in p2};C={tuple(r['canon']):r['status'] for r in p3}
D={tuple(w['canon']) for w in cyc}
req(len(U)==734 and len(P)==113,'census size')
req(len(A)==len(p1)==175 and len(B)==len(p2)==446 and len(C)==len(p3)==55,'duplicate profiles')
req(not(set(A)&set(B) or set(A)&set(C)),'overlap')
req(set(C)<=set(B) and all(B[t]==C[t] for t in C),'continuation disagreement')
req(P|set(A)|set(B)|set(C)==U and not P&(set(A)|set(B)|set(C)),'unaccounted')
req(all(s=='ELIM' for s in C.values()),'final unresolved')
req({t for t,s in B.items() if s=='TIMEOUT'}<=D,'unrescued timeouts')
req(set(D)<=set(B),'cycle outside continuation')
E={t for T in (A,B,C) for t,s in T.items() if s=='ELIM'}
W=P|D|{t for T in (A,B,C) for t,s in T.items() if s=='LIVE'}
req(not E&W and E|W==U,'bad terminal partition')
req(len(E)==499 and len(W)==235,'unexpected count')
result={'H_blind':len(U),'excluded':len(E),'covered':len(W),'unresolved':0,'final_excluded':len(C),'final_timeout':0,'excluded_profiles':sorted(E),'covered_profiles':sorted(W)}
(p/'final_classification.json').write_text(json.dumps(result,indent=2))
print('Exact terminal disjoint accounting: 734 = 499 excluded + 235 direct-covered; no unresolved profile.')
