#!/usr/bin/env python3
import copy
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
from proof_receipt import verify,Reject,SCHEMA

def insist(x, msg):
    if not x:
        raise RuntimeError(msg)

def independent_factors(e):
    g=math.gcd(2**e-1,3**e-1)
    pairs=[]
    p=2
    while p*p<=g:
        v=0
        while g%p==0:
            v+=1
            g//=p
        if v:
            pairs.append([p,v])
        p+=1
    if g>1:
        pairs.append([g,1])
    return pairs

def fixture(L,M,lo,grid,centers):
    census=[{"e":e,"factors":independent_factors(e)} for e in range(1,M+1)]
    base=independent_factors(L)
    P={p for p,v in base}
    E={p for row in census for p,v in row["factors"] if p>lo and p not in P}
    S=[2**a*3**b for a in range(grid[0]) for b in range(grid[1])]
    fibers={p:[{i for i,v in enumerate(S) if v%p==r} for r in range(p)]
              for p in sorted(P|E)}
    upper=max((len(U:=set().union(*(fibers[p][a] for p,a in zip(centers,rs))))
                   +sum(max(len(F-U) for F in fibers[p]) for p in fibers if p not in centers)
               for rs in itertools.product(*(range(p) for p in centers))),default=0)
    r={"schema":SCHEMA,"period":L,"base_factors":base,"order_cap":M,
       "order_census":census,"external_min_exclusive":lo,"grid":grid,
       "centers":centers,"K":len(E),"claimed_bound":upper}
    # Exhaustive true covering union for small examples; distinct, not same fan oracle.
    true=None
    if math.prod(fibers.keys())<=500_000:
        true=max((len(set().union(*sets)) for sets in itertools.product(*fibers.values())),default=0)
    return r,true

def main():
    results=[]
    for L in (1,4,6,8,10,12,16,18):
        P=[p for p,v in independent_factors(L)]
        for M in (1,4,6,10):
            for lo in (0,7):
                for grid in ([1,1],[2,3],[4,4]):
                    for C in ([],P[:1]):
                        r,true=fixture(L,M,lo,grid,C)
                        got=verify(r)
                        insist(true is not None and true<=got["bound"],"independent oracle")
                        insist(got["status"]!="STRICT_EXCLUSION" or true<got["grid_points"],"false exclusion")
                        results.append({"case":[L,M,lo,grid,C],"bound":got["bound"],
                                        "true_max_union":true,"status":got["status"]})
    positive,_=fixture(12,10,7,[4,4],[5])
    Path("fixture.json").write_text(json.dumps(positive,indent=2)+"\n")
    def mutation(name,f):
        x=copy.deepcopy(positive)
        f(x)
        try:
            verify(x)
        except Reject as e:
            return {"name":name,"reject":str(e)}
        raise RuntimeError("accepted invalid "+name)
    tests=[("omitted_base_prime",lambda x:x["base_factors"].pop()),
           ("omitted_order_row",lambda x:x["order_census"].pop()),
           ("omitted_external_factor",lambda x:x["order_census"][9].update(factors=[])),
           ("fake_complete_flag",lambda x:x.update(base_support_complete=True)),
           ("too_small_K",lambda x:x.update(K=0)),
           ("false_bound",lambda x:x.update(claimed_bound=x["claimed_bound"]-1)),
           ("boolean_K",lambda x:x.update(K=True)),
           ("irregular_order",lambda x:x["order_census"][9].update(e=9)),
           ("composite_factor",lambda x:x.update(base_factors=[[455,1]])),
           ("duplicate_base_prime",lambda x:x["base_factors"].append(x["base_factors"][-1])),
           ("incorrect_valuation",lambda x:x["base_factors"][0].__setitem__(1,2)),
           ("center_outside_base",lambda x:x.update(centers=[11])),
           ("huge_period",lambda x:x.update(period=4097)),
           ("huge_cap",lambda x:x.update(order_cap=301)),
           ("huge_grid",lambda x:x.update(grid=[2500,2500])),
           ("bool_order",lambda x:x["order_census"][0].update(e=True))]
    negatives=[mutation(*t) for t in tests]
    # The CLI must reject duplicate JSON keys and accept original proof.
    Path("duplicate.json").write_text('{"schema":"bad",'+Path("fixture.json").read_text()[1:])
    good=subprocess.run([sys.executable,"-BO","proof_receipt.py","fixture.json"],capture_output=True,text=True)
    bad=subprocess.run([sys.executable,"-BO","proof_receipt.py","duplicate.json"],capture_output=True,text=True)
    insist(good.returncode==0 and bad.returncode==1,"CLI parity")
    negatives.append({"name":"duplicate_json_key","reject":json.loads(bad.stdout)["reason"]})
    # A complete M=300 receipt with only one small base prime, but all order gcds verified.
    # To avoid building huge full fibers, take a 10-point grid, no centers and all eligible external primes above 1000.
    r300,t300=fixture(4,300,1000,[2,5],[])
    out=verify(r300)
    report={"oracle_cases":len(results),"strict_cases":sum(r["status"]=="STRICT_EXCLUSION" for r in results),
            "inconclusive_cases":sum(r["status"]=="INCONCLUSIVE" for r in results),
            "mutations_rejected":len(negatives),"negatives":negatives,"oracle":results,
            "M300_demo":out,"fixture_result":json.loads(good.stdout)}
    Path("results.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k not in ("oracle","negatives")},indent=2))

if __name__=="__main__":
    main()
