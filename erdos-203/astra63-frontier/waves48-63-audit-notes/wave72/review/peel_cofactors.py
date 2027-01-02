"""Finite candidate support: maximal-prime-power peeling, no intercept assumptions."""
import argparse, collections, math
from pathlib import Path
def factors(n):
    out={}
    for d in range(2,math.isqrt(n)+1):
        if d*d>n: break
        if n%d: continue
        v=0
        while n%d==0:n//=d;v+=1
        out[d]=v
    if n>1:out[n]=1
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument("hits",type=Path);args=ap.parse_args()
    by=collections.defaultdict(dict)
    for line in args.hits.read_text().splitlines():
        x=line.split()
        if x[0]!='H':continue
        q,p,e,s=map(int,x[1:])
        if p in by[q]:raise ValueError("duplicate")
        by[q][p]=factors(e)
    for q,rows in sorted(by.items()):
        active=set(rows); layers=collections.defaultdict(lambda:collections.defaultdict(set))
        for p,fs in rows.items():
            for r,v in fs.items():layers[r][v].add(p)
        rounds=0; witness_count=0
        while active:
            remove=set()
            for r,vs in layers.items():
                for v,ps in sorted(vs.items(),reverse=True):
                    ps=ps&active
                    if not ps:continue
                    if len(ps)<r:remove.update(ps);witness_count+=1
                    break
            if not remove:break
            active.difference_update(remove);rounds+=1
        print(f"q={q} candidates={len(rows)} removed={len(rows)-len(active)} remain={len(active)} rounds={rounds} deficient_groups={witness_count}")
if __name__=="__main__":main()
