"""Independently validate optimized remainder arithmetic and RREF operators on all pinned keys."""
import argparse, hashlib, importlib.util, itertools, json, os, random, sys
from pathlib import Path
from math import comb

src = Path(os.environ.get("W79_SOURCE", "/tmp/w79/source"))
repo = Path(os.environ.get("ERDOS_REPO_DIR", "/tmp/repo_w79"))
sp = importlib.util.spec_from_file_location("t03",src/"w79_t03_fast_m2_1234_and_ap_rigidity.py")
t03 = importlib.util.module_from_spec(sp); sp.loader.exec_module(t03)
led = json.loads((repo/"erdos-203/astra63-frontier/waves48-63-audit-notes/wave77/review/m2/cover-counts-and-digests.json").read_text())["keys"]
rng=random.Random(79123)
def require(cond, msg):
    if not cond: raise ValueError(msg)

def direct(t,m,q,w,E):
    # Expand both polynomials into literal bivariate monomials and reduce by
    # explicit leading-term cancellation, with no packed multiplication.
    a,b,c,d=t
    P={}
    for j,u in enumerate(E[2]):
        for k,v in enumerate(E[3]):
            if not u or not v: continue
            h=c-j;l=d-k
            for i in range(h+1):
                for z in range(l+1):
                    key=(h+l-i-z,i+z)
                    P[key]=(P.get(key,0)+u*v*comb(h,i)*comb(l,z)*pow(m,z,q))%q
    for axis in (0,1):
        n=t[axis]; Q=E[axis]
        # Initially each axis exponent <= c+d; replacing x^n by the
        # lower monic coefficients strictly decreases that exponent.
        for deg in range(c+d,n-1,-1):
            for other in range(c+d+1):
                key=(deg,other) if axis==0 else (other,deg)
                v=P.pop(key,0)
                if not v: continue
                for j,u in enumerate(Q[1:],1):
                    target=(deg-j,other) if axis==0 else (other,deg-j)
                    P[target]=(P.get(target,0)-v*u)%q
    return [P.get((x,c+d-w-x),0) for x in range(a) if 0<=c+d-w-x<b]

def solve_ref(M,r,q):
    """Independent reverse-pivot forward elimination consistency check."""
    n=len(M[0]); H=[list(row)+[(-v)%q] for row,v in zip(M,r)]; rank=0
    for col in reversed(range(n)):
        i=next((i for i in range(rank,len(H)) if H[i][col]%q),None)
        if i is None: continue
        H[i],H[rank]=H[rank],H[i]
        v=H[rank]; s=pow(v[col]%q,-1,q); v[:]=[x*s%q for x in v]
        for j in range(rank+1,len(H)):
            s=H[j][col]; H[j]=[(x-s*y)%q for x,y in zip(H[j],v)]
        rank+=1
    return not any(not any(row[:-1]) and row[-1] for row in H),n-rank

checks=dict(keys=0,remainder_cases=0,solver_cases=0,ray_cases=0,linear_lookahead_cases=0,max_packed_coefficient_bound=0)
for key in led:
    t=tuple(key["shape"]);q=key["q"];m=key["m"]; fc=t03.make_fast_calc(t,m,q)
    # Each coordinate coefficient receives at most #(monomials in smaller
    # factor) contributions. Every factor digit is <= q-1.
    bound=min((t[2]+1)*(t[2]+2)//2,(t[3]+1)*(t[3]+2)//2)*(q-1)**2
    require(bound<2**24,"packed carries possible")
    checks["max_packed_coefficient_bound"]=max(checks["max_packed_coefficient_bound"],bound)
    for w in range(2,max(t)+1):
        M,act=t03.get_M(fc,t,q,w)
        solver,bs,ln,_=t03.make_precomputed_solver(M,q)
        vectors=[[[1,0]+[rng.randrange(q) for k in range(2,min(w,n)+1)] for n in t] for j in range(3)]
        for E in vectors:
            r=direct(t,m,q,w,E)
            require(fc(w,E)==r,("remainder",t,q,m,w,E,r,fc(w,E)))
            checks["remainder_cases"]+=1
            ok,nul=solve_ref(M,r,q);p=solver(r)
            require((p is not None)==ok and len(bs)==nul,("solver consistency",t,q,m,w))
            for v in bs:
                require(all(sum(x*y for x,y in zip(row,v))%q==0 for row in M),"basis invalid")
            if p is not None:
                require(all((sum(x*y for x,y in zip(row,p))+v)%q==0 for row,v in zip(M,r)),"particular invalid")
            checks["solver_cases"]+=1
        # Homogeneous weight rules imply next-weight residual affine in each
        # weight-w coefficient when w>=2: 2w > w+1. Check on arbitrary prefixes.
        if w>=3 and w+1<=max(t) and len(bs)==1:
            E=[[1,0]+[rng.randrange(q) for k in range(2,min(w-1,n)+1)] for n in t]
            def E_s(s):
                v=[0]*4
                for c,bv in zip(act,bs[0]): v[c]=s*bv%q
                return t03.extend_state(E,w,v,t)
            r0=fc(w+1,E_s(0));r1=fc(w+1,E_s(1))
            for s in range(q):
                require(fc(w+1,E_s(s))==[(x+s*(y-x))%q for x,y in zip(r0,r1)],"lookahead not affine")
                checks["linear_lookahead_cases"]+=1
    M2,act2=t03.get_M(fc,t,q,2); _,b2,_,_=t03.make_precomputed_solver(M2,q)
    M3,act3=t03.get_M(fc,t,q,3); s3,b3,_,_=t03.make_precomputed_solver(M3,q)
    M4,act4=t03.get_M(fc,t,q,4); s4,b4,ln4,_=t03.make_precomputed_solver(M4,q)
    require(len(b2)==2,"unexpected M2 rank")
    def R4(u,v):
        z=[0]*4
        for i,c in enumerate(act2):z[c]=(u*b2[0][i]+v*b2[1][i])%q
        E=t03.extend_state([[1,0]]*4,2,z,t)
        r3=direct(t,m,q,3,E); require(not any(r3),"weight3 depends on weight2"); p=s3(r3); require(p is not None,"weight3 obstruction")
        z=[0]*4
        for c,x in zip(act3,p):z[c]=x
        r=direct(t,m,q,4,t03.extend_state(E,3,z,t))
        if b3:
            for a in b3:
                z1=z[:]
                for c,bv in zip(act3,a):z1[c]=(z1[c]+bv)%q
                require(direct(t,m,q,4,t03.extend_state(E,3,z1,t))==r,"weight3 influences weight4")
        return r
    g10,g01,g11=R4(1,0),R4(0,1),R4(1,1)
    for u,v in [(x,1) for x in range(q)]+[(1,0)]:
        r=R4(u,v)
        target=[(a*u*u+b*v*v+(c-a-b)*u*v)%q for a,b,c in zip(g10,g01,g11)]
        require(r==target,("quadratic ray",t,q,m,u,v))
        checks["ray_cases"]+=1
    checks["keys"]+=1
print(json.dumps(checks,sort_keys=True))
