"""Independent q23 dual replay using direct group maps on Z/144 × Z/144."""
from fractions import Fraction as F
from itertools import product
from math import prod,isqrt
from pathlib import Path
import json
HERE=Path(__file__).resolve().parents[1]
cert=json.loads((HERE/'best_certificate.json').read_text())
ROWS=[(47,23),(139,138),(277,276),(829,828),(1657,828),(3313,1656)]
ANCHORS=[(5,4),(7,6),(13,12),(17,16),(19,18),(37,36),(73,36),(97,48)]
ETA=F(2257,5184); DELTA=F(3,20); S=10**24
def need(cond,msg):
    if not cond:raise RuntimeError(msg)
def mapgroup(p,n,h):
    a=[pow(2,h*k,p) for k in range(n)]; b=[pow(3,h*l,p) for l in range(n)]
    return tuple(i*j%p for i in a for j in b)
def check_order(p,e):
    need(all(p%i for i in range(2,isqrt(p)+1)),'not prime')
    need(pow(2,e,p)==pow(3,e,p)==1,'order upper')
    need(all(pow(2,e//i,p)!=1 or pow(3,e//i,p)!=1 for i in range(2,e+1) if e%i==0 and all(i%j for j in range(2,isqrt(i)+1))),'order lower')
for p,e in ROWS+ANCHORS:check_order(p,e)
# h=11 eliminates the q-primary component, h=e//11 eliminates base.
base=[mapgroup(p,144,23) for p,e in ROWS[1:]]
anchor=[(p,e,mapgroup(p,144,1)) for p,e in ANCHORS]
qmaps=[mapgroup(p,23,e//23) for p,e in ROWS]
qmasks=[]
for arr in qmaps:
    qmasks.append({z:sum(1<<i for i,x in enumerate(arr) if z==x) for z in set(arr)})
# Orbit representatives of common translation, but directly use group products
# instead of sequential linear CRT gradient equations.
def cap(H):
    N=len(H)
    maps=[]
    for p,e,v in anchor:
        vals=tuple(v[i] for i in H)
        group=set(vals)
        if len(group)==e:
            maps.append((p,vals,group))
    # different anchor ordering deliberately used
    maps.sort(key=lambda x:(-len(x[2]),x[0]))
    stable=set(range(N)); options=[]
    for p,v,G in maps:
        images={v[i] for i in stable}
        reps=[]
        while G:
            z=min(G);reps.append(z)
            G-={z*im%p for im in images}
        stable={i for i in stable if v[i]==1}
        hist={z:0 for z in reps}
        for i,x in enumerate(v):
            if x in hist:hist[x]|=1<<i
        options.append(tuple(hist.values()))
    best=N
    def dfs(j,cover):
        nonlocal best
        if cover.bit_count()>=best:return
        if j==len(options):best=cover.bit_count();return
        for m in options[j]:dfs(j+1,cover|m)
    dfs(0,0)
    return F(N-best,N)
# q line union maxima via direct group translation fix: choose pair with
# full 121 joint possibilities if present, otherwise fix first.
qmax=[]
for m in range(32):
    inds=[0]+[j+1 for j in range(5) if m>>j&1]
    fixed={0}
    for j in inds[1:]:
        if len(set(zip(qmaps[0],qmaps[j])))==529:fixed.add(j);break
    u=0
    for j in fixed:u|=qmasks[j][1]
    opts=[tuple(qmasks[j].values()) for j in inds if j not in fixed]
    qmax.append(F(max((u|combine).bit_count() for combine in __import__('functools').reduce(lambda x,opts:[a|b for a in x for b in opts],opts,[0])),529))
need(qmax==list(map(F,cert['alpha'])),'qmax')
eq=[('uncond',0,F(1)),('cond',0,ETA)]; ub=[]
for m in range(1,32):
    ids=[i for i in range(5) if m>>i&1]
    H=[i for i in range(144**2) if all(base[j][i]==1 for j in ids)]
    mu=F(len(H),144**2); a=cap(H)
    independent=mu==prod(F(23,ROWS[j+1][1]) for j in ids)
    ref=cert['moments'][m-1]
    need((mu,a,independent)==(F(ref['uncond']),F(ref['alpha']),ref['independent']),('moment',m,mu,a,independent,ref))
    (eq if independent else ub).append(('uncond',m,mu))
    ub.append(('cond',m,mu*a))
    print('moment',m,'mu',mu,'alpha',a,flush=True)
constraints=eq+ub
def col(kind,m,j):return int((j%32&m)==m and (kind=='uncond' or j<32))
y=list(map(F,cert['dual']));need(len(y)==len(constraints),'dual length')
need(all(x>=0 for x in y[len(eq):]),'sign')
cost=[max(F(0),a-F(57,100)*DELTA)/(1-DELTA)/ETA for a in qmax]+[F(0)]*32
slacks=[sum(z*col(kind,m,j) for z,(kind,m,rhs) in zip(y,constraints))-cost[j] for j in range(64)]
need(min(slacks)>=0,'dual feasibility')
value=sum(z*rhs for z,(kind,m,rhs) in zip(y,constraints))
need(value==F(cert['core_exact']),'value')
ceil=-(-S*value.numerator//value.denominator)
# Exact residual hinge charge independently derived.
m1=F(cert['m1_S'],S); m2=F(cert['m2_S'],S)
t=F(43,100)*DELTA
v=min(m1/m2,1/(2*t))
need(0<=v<=1/(2*t),'v range')
bound=(t*v*v*m2+(1-2*t*v)*m1)/(1-DELTA)
resceil=-(-S*bound.numerator//bound.denominator)
need(ceil==cert['core_S'] and resceil==cert['residual_S'],'ceil')
need(52950476108273832068330-ceil-resceil==cert['saving_S'],'saving')
print('exact',value,'ceil',ceil,'residual',resceil,'saving',cert['saving_S'],'min_slack',min(slacks),'rows',len(eq),len(ub))
# independent numerical primal check; not proof, optional
try:
    import numpy as np
    from scipy.optimize import linprog
    a=lambda rows:np.array([[col(k,m,j) for j in range(64)] for k,m,rhs in rows])
    b=lambda rows:np.array([float(rhs) for k,m,rhs in rows])
    r=linprog(-np.array(list(map(float,cost))),A_ub=a(ub),b_ub=b(ub),A_eq=a(eq),b_eq=b(eq),bounds=(0,None),method='highs')
    need(r.success,'numerical LP')
    print('numerical primal',-r.fun,'dual',float(value),'gap',float(value)+r.fun)
except ImportError: pass
print('PASS independent direct group-map replay')
