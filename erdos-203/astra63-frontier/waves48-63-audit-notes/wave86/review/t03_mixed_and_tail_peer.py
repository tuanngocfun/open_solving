"""Independent exact finite-cell tests; no imported W86 code."""
import itertools, math, random, json
from fractions import Fraction as F
from collections import Counter
def order(p):
    cur={1}; front=[1]
    while front:
        x=front.pop()
        for b in (2,3):
            y=x*b%p
            if y not in cur:cur.add(y);front.append(y)
    return len(cur)
def mixed():
    out=[]
    for q,background,p in ((3,(23,),7),(3,(5,17),7),(5,(23,),31)):
        L0=math.lcm(*(order(b) for b in background));e=order(p)
        L=math.lcm(e,q,L0)
        vals={b:([pow(2,x,b) for x in range(L)],[pow(3,x,b) for x in range(L)]) for b in (*background,p)}
        C=Counter(); un=Counter();hit=Counter()
        for x,y in itertools.product(range(L),repeat=2):
            key=(x%q,y%q);C[key]+=1
            if not any(vals[b][0][x]*vals[b][1][y]%b==1 for b in background):
                un[key]+=1
                if vals[p][0][x]*vals[p][1][y]%p==1:hit[key]+=1
        U={1-F(un[k],C[k]) for k in C}; cv={F(hit[k],un[k]) for k in hit}
        if len(U)!=1:raise ValueError('U nonuniform')
        u=next(iter(U)); k=e//q;bnd=min(F(1),F(1,k)/(1-u))
        if not all(v<=bnd for v in cv):raise ValueError('bound')
        if math.gcd(k,L0)==1 and cv!={F(1,k)}:raise ValueError('independence')
        out.append(dict(q=q,background=background,p=p,L=L,U=str(u),conditional=sorted(map(str,cv)),bound=str(bnd)))
    return out
def tail():
    rng=random.Random(8675309); checks=0
    for q in (2,3,5,7):
        norms=[(0,1)]+[(1,i) for i in range(q)]
        for k in range(1,q):
            for _ in range(100):
                d=rng.choice(norms)
                # k selected lines + remaining known parallel, orthogonal, unprojected and arbitrary residual.
                sels=[(d,rng.randrange(q),F(1,rng.randrange(1,10)*q)) for i in range(k)]
                other=[(rng.choice(norms),rng.randrange(q),F(1,rng.randrange(1,10)*q)) for i in range(7)]
                residual=[(rng.choice(norms),rng.randrange(q),F(1,rng.randrange(1,10)*q)) for i in range(4)]
                constant=F(1,13);res_constant=F(1,11)
                cells=list(itertools.product(range(q),repeat=2))
                def on(r,x,y):
                    n,c,w=r;return (n[0]*x+n[1]*y)%q==c
                remain=[(x,y) for x,y in cells if not any(on(r,x,y) for r in sels)]
                avg=sum((sum((q*w for n,c,w in other+residual if on((n,c,w),x,y)),F(0))+constant+res_constant for x,y in remain),F(0))/len(remain)
                bnd=constant+res_constant+sum((w if n!=d else q*w/(q-k) for n,c,w in other),F(0))+sum((q*w/(q-k) for n,c,w in residual),F(0))
                if not avg<=bnd:raise ValueError((q,k,avg,bnd))
                checks+=1
    return checks
if __name__=='__main__':print(json.dumps({'mixed':mixed(),'direction_tail_random_exact':tail()},indent=2))
