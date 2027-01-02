"""Additional finite peeling using a rigorous parallel-class multiplicity test.
Input: H q p e ratio rows from the pinned Wave72 census.
No intercept assumptions. Applies only to this restricted candidate pool.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache

@lru_cache(None)
def factors(e):
    out=[]
    r=2
    while r*r<=e:
        v=0
        while e%r==0:
            e//=r
            v+=1
        if v:
            out.append((r,v))
        r=3 if r==2 else r+2
    if e>1:
        out.append((e,1))
    return out

@lru_cache(None)
def direction(p,e,r):
    a,b=pow(2,e//r,p),pow(3,e//r,p)
    if a==1:
        if b==1:
            raise ValueError("non-primitive joint order")
        return None
    w=1
    for k in range(r):
        if w==b:
            return k
        w=w*a%p
    raise ValueError("log direction not found")

def peel(rows):
    rows=dict(rows)
    rounds=[]
    while rows:
        top={}
        for p,e in rows.items():
            for r,v in factors(e):
                s,H=top.setdefault(r,(0,[]))
                if v>s:
                    top[r]=(v,[p])
                elif v==s:
                    H.append(p)
        removed=set()
        count_only=0
        directional=0
        for r,(_,H) in top.items():
            n=len(H)
            if n<r:
                removed.update(H)
                count_only+=1
            elif n<2*r-1:
                t=max(Counter(direction(p,rows[p],r) for p in H).values())
                if t<r and n<r+t:
                    removed.update(H)
                    directional+=1
        if not removed:
            break
        for p in removed:
            del rows[p]
        rounds.append((count_only,directional,len(removed),len(rows)))
    return rows,rounds

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("hits")
    args=ap.parse_args()
    data=defaultdict(dict)
    with open(args.hits) as f:
        for line in f:
            row=line.split()
            if row[0]!="H":
                continue
            q,p,e,m=map(int,row[1:])
            if p in data[q] or (p-1)%e or e%(q*q) or m%q not in (0,1):
                raise ValueError("invalid/duplicate record")
            data[q][p]=e
    for q,rows in sorted(data.items()):
        survivors,rounds=peel(rows)
        S=10**18
        lo=sum(q*q*S//e for e in survivors.values())
        hi=sum((q*q*S+e-1)//e for e in survivors.values())
        if lo//10**9!=hi//10**9:
            raise RuntimeError("floor not isolated")
        print("Q",q,"INPUT",len(rows),"SURVIVORS",len(survivors),"ROUNDS",len(rounds),"CHARGE_FLOOR_1E9",lo//10**9,"TRACE",rounds,flush=True)
if __name__=="__main__":
    main()
