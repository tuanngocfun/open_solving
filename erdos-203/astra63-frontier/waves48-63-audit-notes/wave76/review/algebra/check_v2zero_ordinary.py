"""Independent ordinary polynomial remainder check, not reciprocal moments.
Reuses the already-pinned W67 polynomial-remainder primitives (not its
classifier), and compares all ten proper K0=0 cases listed in the W73 ledger.
"""
import ast,json,sys
from pathlib import Path

def need(ok,msg):
    if not ok:raise RuntimeError(msg)

def load(p):
    # Define oracle helpers only, don't run unrelated existing trailing demos.
    a=ast.parse(p.read_text())
    a.body=[n for n in a.body if isinstance(n, (ast.Expr,ast.ImportFrom,ast.FunctionDef))]
    env={}
    exec(compile(a,str(p),'exec'),env)
    return env

def main(base):
    W67=load(base/'wave67/review/derived-h3/check_large_q_remainders.py')
    calc,solve,get_M,extend=[W67[f] for f in ('calc','solve','get_M','extend')]
    ledger=base/'wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl'
    n=0;counts={}
    for rec in map(json.loads,ledger.read_text().splitlines()):
        t=tuple(rec['tup'])
        for sq,roots in rec['roots'].items():
            q=int(sq)
            if q<=max(t):continue
            for m in roots:
                E=[[1] for _ in t]
                if any(calc(t,m,q,0,E)):continue
                n+=1
                E=[[1,0,0] for _ in t]
                M1,act1=get_M(t,m,q,1)
                p,b=solve([[r[2],r[3]] for r in M1],[0]*len(M1),q)
                need(p==[0,0] and not b,'centering failure')
                M3,act3=get_M(t,m,q,3)
                p,b=solve(M3,[0]*len(M3),q)
                need(p is not None and len(b)==1,'wrong rank')
                v=[0]*4
                for j,x in zip(act3,b[0]):v[j]=x
                E=extend(E,3,v,t)
                need(not any(calc(t,m,q,3,E)),'M3 residual inconsistent')
                # Since centered weights 1 and 2 are zero, weights 4 and 5
                # cannot enter weight-6 residual (they would need weights 2 and 1).
                # Set them to zero, harmless for this *necessary* W6 test.
                for w in (4,5):E=extend(E,w,[0]*4,t)
                M6,act6=get_M(t,m,q,6)
                residual=calc(t,m,q,6,E)
                sol,b=solve(M6,[-r%q for r in residual],q)
                s='W6_ELIM' if sol is None else 'W6_SURV'
                if sol is not None:
                    vv=[0]*4
                    for j,x in zip(act6,sol):vv[j]=x
                    need(not any(calc(t,m,q,6,extend(E,6,vv,t))),'wrong ordinary solution')
                counts[s]=counts.get(s,0)+1
                print(rec['row'],t,q,m,s)
    need(n==10 and counts=={'W6_ELIM':5,'W6_SURV':5},f'mismatch {counts}')
    print('PASS all 10 proper K0 roots, independent ordinary coefficient oracle',counts)

if __name__=='__main__':main(Path(sys.argv[1]))
