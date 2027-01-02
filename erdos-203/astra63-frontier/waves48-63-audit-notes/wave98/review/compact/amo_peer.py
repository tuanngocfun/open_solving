"""Independent mathematical AMO projection, propagation and sizing oracle."""
import sys, math, json, random, itertools
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import w98_compact_amo_binder as subject
import w98_m1_arithmetic_freeze as m1

def unit(cls, init):
    a = dict(init)
    while True:
        units = []
        for cl in cls:
            if any(a.get(abs(lit)) == (lit > 0) for lit in cl): continue
            remains = [lit for lit in cl if abs(lit) not in a]
            if not remains: return None
            if len(remains)==1: units.append(remains[0])
        if not units: return a
        for lit in units:
            v, val = abs(lit),lit > 0
            if v in a and a[v] != val: return None
            a[v]=val

def exists(cls, init):
    a=unit(cls, init)
    if a is None: return False
    cl=next((cl for cl in cls if not any(a.get(abs(lit)) == (lit > 0) for lit in cl)),None)
    if cl is None: return True
    v=next(abs(lit) for lit in cl if abs(lit) not in a)
    return exists(cls,{**a,v:False}) or exists(cls,{**a,v:True})

def check(k,enc, exhaustive=True):
    prim=list(range(2,2*k+1,2)) # sparse IDs to detect namespace misuse
    start=2*k+11
    cls, stop=subject.encode_amo(prim,start,enc)
    seen={abs(x) for cl in cls for x in cl}
    if not seen.issubset(set(prim)|set(range(start,stop))): raise ValueError("namespace")
    masks=range(1<<k) if exhaustive else [0]+[1<<i for i in range(k)]+[(1<<i)|(1<<j) for i,j in itertools.combinations(range(k),2)]
    for mask in masks:
        result=exists(cls,{v:bool(mask&(1<<i)) for i,v in enumerate(prim)})
        if result!=(mask.bit_count()<=1): raise ValueError((k,enc,mask))
    for x in prim:
        a=unit(cls,{x:True})
        if a is None or any(a.get(y) is not False for y in prim if y!=x): raise ValueError(("UP1",k,enc,x))
    for x,y in itertools.combinations(prim,2):
        if unit(cls,{x:True,y:True}) is not None: raise ValueError(("UP2",k,enc,x,y))
    return len(masks),len(prim),math.comb(k,2)

def size(k, enc):
    if enc=="pairwise":return 0,math.comb(k,2)
    if enc=="sinz":return (0,math.comb(k,2)) if k<=2 else (k-1,3*k-4)
    if enc=="binary":
        b=max(0,(k-1).bit_length()) if k else 0
        return b,k*b
    if enc=="block8":
        if k<=8:return 0,math.comb(k,2)
        groups=[8]*(k//8)+([k%8] if k%8 else [])
        a=sum(g>1 for g in groups); c=sum(math.comb(g,2)+(g if g>1 else 0) for g in groups)
        aa,cc=size(len(groups),"sinz")
        return a+aa,c+cc
    fan=int(enc[-1]); a=c=0
    while k>fan:
        groups=[fan]*(k//fan)+([k%fan] if k%fan else [])
        a+=sum(g>1 for g in groups)
        c+=sum(math.comb(g,2)+(g if g>1 else 0) for g in groups)
        k=len(groups)
    return a,c+math.comb(k,2)

projection={}
for enc in subject.ENCODINGS:
    totals=[0,0,0]
    for k in range(0,13):
        for i,x in enumerate(check(k,enc)):totals[i]+=x
    for k in [17,33,65]:
        # larger hierarchies: independent UP, all zero and individual positives
        prim=list(range(1,k+1)); cls,end=subject.encode_amo(prim,k+1,enc)
        if (end-k-1,len(cls))!=size(k,enc):raise ValueError("size")
        if not exists(cls,{x:False for x in prim}):raise ValueError("hidden ALO")
        for x in prim:
            a=unit(cls,{x:True})
            if a is None or any(a.get(y) is not False for y in prim if y!=x):raise ValueError("large UP")
    projection[enc]={"including_empty_assignments":totals[0],"up_single":totals[1],"up_pair":totals[2],"larger_k_checked":[17,33,65]}
sizing={}
for L,factors in m1.KNOWN_LARGE_FACTORS.items():
    g=math.gcd((1<<L)-1,3**L-1)
    if math.prod(p**e for p,e in factors)!=g or any(any(p%i==0 for i in range(2,math.isqrt(p)+1)) for p,e in factors):raise ValueError("factor completeness")
    for n in [144 if L==55440 else 145,400,500,600,800]:
        rng=random.Random(2026098+L)
        pts=set()
        while len(pts)<n:pts.add((rng.randrange(L),rng.randrange(L)))
        ks=[len({(-pow(pow(2,a,p)*pow(3,b,p)%p,-1,p))%p for a,b in pts}) for p,e in factors]
        by_enc={}
        for enc in subject.ENCODINGS:
            aux,clauses=map(sum,zip(*(size(k,enc) for k in ks)))
            # independently count formula and compare actual encoder per block, without huge CNF
            starts=sum(ks)+1
            for k in ks:
                cls,end=subject.encode_amo(list(range(1,k+1)),starts,enc)
                if (end-starts,len(cls))!=size(k,enc):raise ValueError((L,n,k,enc))
                starts=end
            by_enc[enc]={"primary":sum(ks),"aux":aux,"vars":sum(ks)+aux,"clauses":n+clauses,"fits":sum(ks)+aux<=20000 and n+clauses<=200000}
        # compare actual binder once per target size 500 (not counting formulas only)
        if n==500:
            built=subject.build_bound_cnf(L,sorted(pts),"commander4")
            if (built["num_vars"],built["num_clauses"])!=(by_enc["commander4"]["vars"],by_enc["commander4"]["clauses"]):raise ValueError("binder sizing")
        sizing[f"{L}/{n}"]=by_enc
print(json.dumps({"projection":projection,"sizing":sizing},indent=2))
