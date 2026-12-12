"""Exact closing layer over three fresh pinned wheel replays."""
import csv
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path

BASE_PRIMES = (5,7,13,17,19,37,109,163,257,487,1459,2917,39367,65537)
ANCHORS = BASE_PRIMES[:6]
P = Path(__file__).resolve().parent
OLD = P.parent / "combined-screen/data/primitive_two_exception_pass.csv"
SCHEDULE = P.parent / "combined-screen/data/primitive_weighted_schedule.tsv"

def check(condition, label):
    if not condition:
        raise ValueError(label)

def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))

def direction(p,r):
    a,b=(pow(g,(p-1)//r,p) for g in (2,3))
    return next(j for j in range(r) if pow(a,j,p)==b) if a!=1 else r

def verify_forest():
    # Rebuild the old 4,000,000 cutoff and its fixed-point base constant.
    scale=10**15
    orders=sorted({2**a*3**b for a in range(1,23) for b in range(15)
                   if 2**a*3**b<=4_000_000})
    base=[e+1 for e in orders if e>2 and prime(e+1) and all(
        any(pow(g,e//r,e+1)!=1 for g in (2,3)) for r in (2,3) if e%r==0)]
    check(tuple(base)==BASE_PRIMES,"pinned base census")
    edges=[]
    for p,r in combinations(BASE_PRIMES,2):
        shared=[q for q in (2,3) if (p-1)%(q)==0 and (r-1)%(q)==0]
        if all(direction(p,q)!=direction(r,q) for q in shared):
            edges.append((F(1,(p-1)*(r-1)),p,r))
    comps={p:p for p in BASE_PRIMES}
    tree=[]
    floor=lambda w: int(w*scale)
    for w,p,r in sorted(edges,key=lambda z:floor(z[0]),reverse=True):
        if comps[p]==comps[r]:
            continue
        old,new=comps[r],comps[p]
        comps={q:new if k==old else k for q,k in comps.items()}
        tree.append((w,p,r))
    internal=[w for w,p,r in tree if p in ANCHORS and r in ANCHORS]
    check(len(internal)==5 and len(tree)==13,"guaranteed tree")
    fixed=3*scale//2-sum(scale//e for e in orders)
    fixed+=sum((scale+p-2)//(p-1) for p in base)-sum(floor(w) for w,_,_ in tree)
    check(fixed==569444984779096,"exact old rounded base cap")
    check(sum(F(1,p-1) for p in ANCHORS)-sum(internal)==F(953,1728),
          "internal forest upper")
    check(min(map(floor,internal))>max(floor(w) for w,p,r in edges if p not in ANCHORS or r not in ANCHORS),
          "must contract all anchors before external attachments")

def masks(p,N):
    out={}
    images=[pow(2,i,p) for i in range(N)]
    imgs=[pow(3,j,p) for j in range(N)]
    for i,a in enumerate(images):
        for j,b in enumerate(imgs):
            u=a*b%p
            out[u]=out.get(u,0)|(1<<(i*N+j))
    return out

def exact_anchor_saving():
    verify_forest()
    N=144
    a,b,c,d,e,f=(masks(p,N) for p in ANCHORS)
    # This is the size of the simultaneous translation image on 5 and 7.
    check(sum(bool(x&y) for x,y in product(a.values(),b.values()))==24,"orbit gate")
    check(tuple(map(len,(a,b,c,d,e,f)))==(4,6,12,16,18,36),"anchor order")
    lhs=[a[1]|b[1]|x|y for x,y in product(c.values(),d.values())]
    rhs=[x|y for x,y in product(e.values(),f.values())]
    check(len(lhs)*len(rhs)==124416,"exhaustion size")
    maximum=max((x|y).bit_count() for x,y in product(lhs,rhs))
    check(maximum==11080,"maximum anchor union")
    return F(953,1728)-F(maximum,N*N)

def min_overlap(align_mutation=False):
    a,b=masks(5,12),masks(7,12)
    parity=[sum(1<<(12*i+j) for i,j in product(range(12),repeat=2)
                if (i+(j if align_mutation else 0))%2==t) for t in range(2)]
    num=min((z&(x|y)).bit_count()
            for x,y,z in product(a.values(),b.values(),parity))
    return F(num,144)

def exact_stage5_saving():
    # e_11=10, with 2-primary character k mod 2 and depth one at 5.
    check(prime(11) and pow(2,5,11)==10 and pow(2,2,11)!=1 and
          pow(3,5,11)==1 and direction(11,2)==0,"p11 projection")
    overlap=min_overlap()
    check(overlap==F(1,6) and min_overlap(True)<overlap,"overlap and direction mutation")
    delta=F(dict((int(p),int(a)) for p,a in
                 (line.split() for line in SCHEDULE.read_text().splitlines()
                  if line.strip() and not line.startswith("#")))[5],100)
    check(delta==F(29,100),"stage-five threshold")
    return overlap/(25*4*delta*(1-delta))

def main(raw, conditional_log, dest):
    check(Path(raw).read_bytes()==OLD.read_bytes(),"generated old replay must match pinned ledger")
    transcript=Path(conditional_log).read_text()
    check("conditional 71 upper bound: 9933157370969393/10000000000000000" in transcript
          and "candidate pairs after necessary mass tests: 309" in transcript,
          "conditional 71 replay incomplete")
    base=exact_anchor_saving()
    five=exact_stage5_saving()
    check((base,five)==(F(89,5184),F(50,6177)),"saving regression")
    holdout={
        (23,71):"conditional 5-to-7 for 71, project 11 for 23",
        (23,73):"uniform projections: 11,0 + base-forest leaves",
    }
    header=["p1","p2","e1","e2","original_upper","base_saving","stage5_saving","exact_upper","method"]
    new=[]
    without_base=0
    without_five=[]
    with open(raw,newline="") as f:
        old=list(csv.DictReader(f))
    check(len(old)==309 and len({(r["p1"],r["p2"]) for r in old})==309,"pair count")
    for row in old:
        pair=(int(row["p1"]),int(row["p2"]))
        bound=F(row["exact_upper"])
        without_base += bound>=1
        if bound-base>=1:
            without_five.append(pair)
        if pair in holdout:
            check(row["method"]==holdout[pair],"unexpected stage-five reference")
        z=five if pair in holdout else F(0)
        new.append((*pair,int(row["e1"]),int(row["e2"]),bound,base,z,bound-base-z,row["method"]))
    check(without_base==64 and set(without_five)==set(holdout),"saving mutation did not reopen cases")
    worst=max(new,key=lambda r:r[7])
    check(worst[:2]==(23,71) and worst[7]==F(333243038461954816120199,333558000000000000000000)<1,
          "expected strict worst-case inequality")
    with open(dest,"w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(new)
    with localcontext() as ctx:
        ctx.prec=18
        print("Six-anchor maximum 11080/20736 in 124416 cases; base saving",base)
        print("Minimum stage-five overlap 1/6 in 48 cases; diagonal saving",five)
        print("Verified baseline 309 with 64 unresolved; base alone leaves two; neither survives combined.")
        print("Worst",worst[:2],str(worst[7]),Decimal(worst[7].numerator)/Decimal(worst[7].denominator))
        print("Positive reserve",1-worst[7])

if __name__=="__main__":
    if len(sys.argv)!=4:
        raise SystemExit("usage: verify_three_nonfull.py ORIGINAL_REPLAY_CSV CONDITIONAL71_LOG NEW_CSV")
    main(*sys.argv[1:])
