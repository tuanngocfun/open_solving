"""Recompute Pool A peeling from W72 independently generated H records."""
import collections, functools, json, sys
from decimal import Decimal, localcontext
from fractions import Fraction
@functools.lru_cache(maxsize=None)
def factor(n):
    ans=[]; r=2
    while r*r<=n:
        s=0
        while n%r==0:
            n//=r; s+=1
        if s: ans.append((r,s))
        r=3 if r==2 else r+2
    if n>1: ans.append((n,1))
    return ans
@functools.lru_cache(maxsize=None)
def slope(p,e,r):
    a=pow(2,e//r,p); b=pow(3,e//r,p)
    if a==1:
        if b==1: raise ValueError("nonprimitive")
        return None
    v=1
    for i in range(r):
        if v==b:return i
        v=v*a%p
    raise ValueError("no slope")
def peel(nums,exact):
    nums=dict(nums); rounds=[]
    while nums:
        val=collections.defaultdict(lambda: (0,[]))
        for p,e in nums.items():
            for r,s in factor(e):
                v,H=val[r]
                if s>v: val[r]=(s,[p])
                elif s==v:H.append(p)
        removed=set(); count=normal=0
        for r,(v,H) in val.items():
            if len(H)<r:
                count+=1;removed.update(H)
            elif exact and len(H)==r:
                a=slope(H[0],nums[H[0]],r)
                if any(slope(p,nums[p],r)!=a for p in H[1:]):
                    normal+=1;removed.update(H)
        if not removed:break
        for p in removed: del nums[p]
        rounds.append((count,normal,len(removed),len(nums)))
    return nums,rounds
def main():
    data=collections.defaultdict(dict)
    for ln in open(sys.argv[1]):
        row=ln.split()
        if row[0]=='H':
            q,p,e,m=map(int,row[1:])
            if p in data[q] or (p-1)%e or e%(q*q) or m%q not in (0,1): raise ValueError(row)
            data[q][p]=e
    reference=json.load(open(sys.argv[2]))["primes_q"]
    for q,nums in sorted(data.items()):
        baseline,r1=peel(nums,False)
        exact,r2=peel(nums,True)
        # The summary labels quantity as D2 charge, i.e. q²/e.
        with localcontext() as c:
            c.prec=45
            charge=sum((Decimal(q*q)/Decimal(e) for e in exact.values()),Decimal(0))
        S=10**18
        lo=sum(q*q*S//e for e in exact.values())
        hi=sum((q*q*S+e-1)//e for e in exact.values())
        floor=lo//10**9
        if floor!=hi//10**9:raise ValueError("undecided exact floor; raise scale")
        r=reference[str(q)]
        if floor!=r["pool_a_exact_d2_charge_floor_1e9"]:raise ValueError("charge mismatch")
        result=(len(nums),len(baseline),len(r1),len(exact),len(r2))
        expected=tuple(r[k] for k in ('init_g12','pool_a_count_surv','pool_a_count_rounds','pool_a_exact_surv','pool_a_exact_rounds'))
        print(q,result, 'EXPECTED',expected,'ROUNDS',r2, 'D2_CHARGE',charge,'EXACT_FLOOR',floor, flush=True)
        if result!=expected:raise ValueError("counts mismatch")
if __name__=='__main__':main()
