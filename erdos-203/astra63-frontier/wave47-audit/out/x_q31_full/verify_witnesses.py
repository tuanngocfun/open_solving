import itertools as I,json
from pathlib import Path
p=Path(__file__).resolve().parent
R=json.loads((p/'full31_results.json').read_text());Q=31
W=[]
for r in R:
    if r['status']!='LIVE':continue
    a,b,c,d,m=r['canon'];sz=[Q-a,Q-b,c,d]
    sets=[]
    for E,n in zip(r['example'],sz):
        S=[]
        for z in range(Q):
            v=1
            for j in range(1,n+1):v=(v*z+(-1)**j*E[j])%Q
            if v==0:S.append(z)
        if len(S)!=n:raise ValueError('not split')
        sets.append(S)
    A,B,C,D=sets;Ac=sorted(set(range(Q))-set(A));Bc=sorted(set(range(Q))-set(B))
    if len(Ac)+len(Bc)+len(C)+len(D)!=60:raise ValueError('wrong count')
    if not all(x in Ac or y in Bc or (x+y)%Q in C or (x+m*y)%Q in D for x,y in I.product(range(Q),repeat=2)):
        raise ValueError('uncovered')
    W.append({'canon':r['canon'],'A_c':Ac,'B_c':Bc,'C':C,'D':D})
if len(W)!=sum(r['status']=='LIVE' for r in R):raise ValueError('wrong witness count')
(p/'new_witnesses.json').write_text(json.dumps(W,indent=2))
print(len(W),'independent direct 961-point covers, exactly 60 distinct lines each.')
