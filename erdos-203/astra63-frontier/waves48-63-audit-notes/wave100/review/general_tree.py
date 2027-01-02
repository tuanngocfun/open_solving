"""Independent direct enumeration of non-fan mathematical junction trees.
Usage: python -B general_tree.py /path/to/w100_jtree_w4_engine.cpp
"""
import itertools, json, random, subprocess, sys, tempfile
from pathlib import Path

def need(b, msg):
    if not b:
        raise ValueError(msg)

def mask_union(vals):
    out=0
    for v in vals:out|=v
    return out

def domains(points,ps):
    allbins=[]
    for p in ps:
        bins={0:0}
        for i,(a,b) in enumerate(points):
            r=(-pow(pow(2,a,p)*pow(3,b,p),-1,p))%p
            bins[r]=bins.get(r,0)|(1<<i)
        allbins.append(bins)
    return allbins

def oracle(points,ps,bags,edges):
    bins=domains(points,ps)
    h=sum(max(map(int.bit_count,d.values())) for d in bins)
    index={p:i for i,p in enumerate(ps)}
    bs=[[index[p] for p in b] for b in bags]
    seps=[list(set(bs[i])&set(bs[j])) for i,j in edges]
    best=-1; maxactual=-1; count=0
    for selected in itertools.product(*[tuple(set(d.values())) for d in bins]):
        upper=sum(mask_union(selected[i] for i in b).bit_count() for b in bs)-sum(mask_union(selected[i] for i in s).bit_count() for s in seps)
        actual=mask_union(selected).bit_count()
        need(actual<=upper,"invalid independent tree formula")
        best=max(best,upper); maxactual=max(maxactual,actual);count+=1
    return bins,h,h-best,maxactual,count

def call(bin,path,points,ps,bags,edges):
    lines=[f"{len(points)} {len(ps)} {len(bags)} {len(edges)}"]
    lines+=["%d %d"%p for p in points]
    lines+=[" ".join(map(str,ps))]
    lines+=[" ".join(map(str,[len(b),*b])) for b in bags]
    lines+=["%d %d"%e for e in edges]
    path.write_text("\n".join(lines)+"\n")
    r=subprocess.run([str(bin),"--file",str(path)],capture_output=True,text=True,check=True)
    return json.loads(r.stdout)

def main():
    src=Path(sys.argv[1]);rng=random.Random(350923)
    # Trees: path with varying overlaps, 4-node changing separators,
    # disconnected components, width 4 with overlapping five-prime bags,
    # duplicate bag where separator size remains legal.
    ts=[
        ([[5,7,11],[7,11,13],[11,13,17],[13,17,19]],[(0,1),(1,2),(2,3)]),
        ([[5,7,11,13],[5,7,17],[11,13,19],[5,11,23]],[(0,1),(0,2),(0,3)]),
        ([[5,7,11],[7,13],[17,19],[19,23]],[(0,1),(2,3)]),
        ([[5,7,11,13,17],[7,11,13,17,19],[11,13,17,19,23]],[(0,1),(1,2)]),
        ([[5,7,11,13],[5,7,11,13],[11,13,17],[13,19]],[(0,1),(1,2),(2,3)]),
        ([[5,7],[11,13,17],[19]],[(0,1),(1,2)]),
    ]
    rows=[]; count=0; strict=0; assignments=0
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);bin=td/"engine"; data=td/"input"
        subprocess.run(["g++","-O3","-std=c++17","-Wall","-Wextra","-Werror",str(src),"-o",str(bin)],check=True)
        for k,(bags0,edges0) in enumerate(ts):
            for t in range(15):
                n=t%4+2 if t else 0
                pts=[(rng.randrange(5),rng.randrange(5)) for _ in range(n)]
                if t%5==0 and n>1:pts[-1]=pts[0]
                # Permute bag order, edge direction, prime order. Preserve tree.
                order=list(range(len(bags0)));rng.shuffle(order)
                inv={old:new for new,old in enumerate(order)}
                bags=[list(bags0[i]) for i in order]
                for b in bags:rng.shuffle(b)
                edges=[(inv[i],inv[j]) if rng.randrange(2) else (inv[j],inv[i]) for i,j in edges0]
                rng.shuffle(edges)
                ps=sorted({p for b in bags for p in b});rng.shuffle(ps)
                bins,H,cost,actual,N=oracle(pts,ps,bags,edges)
                r=call(bin,data,pts,ps,bags,edges)
                need(r["ok"] and r["direct_witness_ok"] and r["validation"]["rip_ok"],"invalid receipt")
                need((r["H"],r["min_cost"],r["union_upper_bound"],r["strict_unsat"])==(H,cost,H-cost,cost>H-n),f"bound mismatch {k}/{t}: {r} {H} {cost}")
                witness={int(p):v for p,v in r["witness_r"].items()}
                need(set(witness)==set(ps),"witness pool")
                selected={p:b.get(witness[p],0) for p,b in zip(ps,bins)}
                v=sum(mask_union(selected[p] for p in b).bit_count() for b in bags)-sum(mask_union(selected[p] for p in set(bags[i])&set(bags[j])).bit_count() for i,j in edges)
                need(H-v==cost,"independent witness evaluation")
                need(not r["strict_unsat"] or actual<n,"strict contradiction")
                rows.append([k,t,n,H,cost,actual,N,r["strict_unsat"]]);count+=1;assignments+=N;strict+=bool(r["strict_unsat"])
    print(json.dumps({"cases":count,"assignments":assignments,"strict":strict,"templates":len(ts),"rows":rows},indent=2,sort_keys=True))
if __name__=="__main__":main()
