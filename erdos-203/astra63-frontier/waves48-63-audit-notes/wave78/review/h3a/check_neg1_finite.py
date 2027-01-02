#!/usr/bin/env python3
"""Independent all-K0 residual roots: test first nonzero weight w>=4.
Large-prime proof uses homogeneity only when every other weight has full column rank,
and tests the unique normalized leading generator; later obstruction at weight 2w or 3w
is proportional to its nonzero scalar squared or cubed.
"""
import ast,json,time,io,contextlib,runpy,os
from pathlib import Path
from itertools import product
from sympy import isprime
base=Path(os.environ.get('ERDOS_REPO_DIR','/tmp/repo_w78'))/'erdos-203/astra63-frontier/waves48-63-audit-notes'
p=base/'wave67/review/derived-h3/check_large_q_remainders.py'
tree=ast.parse(p.read_text())
tree.body=[n for n in tree.body if isinstance(n,(ast.ImportFrom,ast.FunctionDef))]
scope={};exec(compile(tree,str(p),'exec'),scope)
calc,solve,get_M,extend=[scope[k] for k in ('calc','solve','get_M','extend')]
with contextlib.redirect_stdout(io.StringIO()):
    h=runpy.run_path(str(Path(__file__).with_name('check_unreduced.py')))
coef=h['coef']
def require(v,msg):
    if not v:raise ValueError(msg)
def evaluate(pol,x,q):
    y=0
    for c in pol:y=(y*x+c)%q
    return y
def roots_count(pol,q):
    return sum(evaluate(pol,x,q)==0 for x in range(q))
def steps(shape,q,m):
    mats={w:get_M(shape,m,q,w) for w in range(4,max(shape)+1)}
    ns={w:solve(mat,[0]*len(mat),q)[1] for w,(mat,act) in mats.items()}
    return mats,ns
def trial(shape,q,m,w0,mats,ns,lead,small):
    act=mats[w0][1];v=[0]*4
    for j,k in enumerate(act):v[k]=lead[j]
    state=extend([[1]+[0]*min(w0-1,n) for n in shape],w0,v,shape)
    require(not any(calc(shape,m,q,w0,state)),'leading kernel verification failed')
    states=[state]
    for w in range(w0+1,max(shape)+1):
        mat,act=mats[w]; next_states=[]
        for s in states:
            p,b=solve(mat,[-r%q for r in calc(shape,m,q,w,s)],q)
            if p is None:continue
            for coeff in product(range(q),repeat=len(b)):
                v=[0]*4
                for j,k in enumerate(act):v[k]=(p[j]+sum(x*y[j] for x,y in zip(coeff,b)))%q
                e=extend(s,w,v,shape)
                require(not any(calc(shape,m,q,w,e)),'incorrect solved state')
                if small and any(len(pol)==n+1 and roots_count(pol,q)!=n for pol,n in zip(e,shape)):continue
                next_states.append(e)
        states=next_states
        if not states:return w,0
        require(len(states)<=100000,'finite cap')
    return None,len(states)

large=[]
for rec in [{'q':67,'shape':[11,11,13,7],'w':6,'roots':[66]}]:
    q=rec['q'];shape=tuple(rec['shape']);require(isprime(q),'not prime')
    for m in rec['roots']:
        mats,ns=steps(shape,q,m)
        nul={w:len(b) for w,b in ns.items()}
        w0=rec['w'];res={'shape':shape,'q':q,'m':m,'nullities':nul}
        if nul[w0]==1 and sum(v for k,v in nul.items() if k>=w0)==1:
            w,n=trial(shape,q,m,w0,mats,ns,ns[w0][0],False)
            res.update({'homogeneous_obstruction':w,'survivors_normalized':n})
        else:res['unresolved']=True
        large.append(res)

small=[]
for a in range(3,12):
    for d in range(2,(a+9)//2+1):
        shape=(a,11,a+9-d,d);pol=coef(shape[2],d,a-1,10)
        for q in (13,17,19):
            if q<=max(shape):continue
            for m in (q-1,):
                if evaluate(pol,m,q):continue
                mats,ns=steps(shape,q,m)
                nul={w:len(b) for w,b in ns.items()}
                if not any(nul.values()):
                    continue
                res={'shape':shape,'q':q,'m':m,'nullities':nul,'tested':0,'survivors':0,'elimination_weights':{}}
                for w0,basis in ns.items():
                    if not basis:continue
                    require(q**len(basis)<=100000,'too many initial states')
                    for coeff in product(range(q),repeat=len(basis)):
                        if not any(coeff):continue
                        lead=[sum(x*y[j] for x,y in zip(coeff,basis))%q for j in range(len(basis[0]))]
                        w,n=trial(shape,q,m,w0,mats,ns,lead,True)
                        res['tested']+=1;res['survivors']+=n
                        if w is not None:res['elimination_weights'][w]=res['elimination_weights'].get(w,0)+1
                small.append(res)
print(json.dumps({'large':large,'small':small},sort_keys=True))
