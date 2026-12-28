#!/usr/bin/env python3
"""Compare archived W66 residual weight to exact joint-order weight and the W67 corrected table."""
import argparse,csv,math,importlib.util
from fractions import Fraction
from pathlib import Path

def need(ok,msg):
    if not ok: raise ValueError(msg)

def get_rows(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))

def prime_factors(n):
    fs=[]
    d=2
    while d*d<=n:
        if n%d==0:
            fs.append(d)
            while n%d==0: n//=d
        d+=1 if d==2 else 2
    if n>1: fs.append(n)
    return fs

def joint_order(p,L):
    if pow(2,L,p)!=1 or pow(3,L,p)!=1: raise ValueError("L not period")
    e=L
    for q in prime_factors(L):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1: e//=q
    return e

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for opt in ["old","corrected","chunk","checker"]:
        ap.add_argument("--"+opt,required=True,type=Path)
    args=ap.parse_args()
    old=get_rows(args.old)
    corrected={int(r["L"]):r for r in get_rows(args.corrected)}
    known={int(r["L"]):[r["known_sum_ceil"],r["saving"]] for r in get_rows(args.chunk)}
    need(len(old)==len(corrected)==len(known)==250,"wrong coverage")
    need({int(r["L"]) for r in old}==set(corrected)==set(known),"wrong period set")
    mismatches=0
    max_correct=(Fraction(),0)
    max_recorded=(Fraction(),0)
    for r in old:
        L=int(r["L"]); s=corrected[L]
        need([r["known_sum_ceil"],r["saving"]]==known[L],"pinned known mismatch")
        g=int(r["G_L_free"])
        fs=[] if g==1 else [int(p) for p in r["gt1_factors"].split("*")]
        need(math.prod(fs)==g,"factor product")
        need(all(5_000_000<p<110_000_000 and len(prime_factors(p))==1 and prime_factors(p)[0]==p for p in fs),"prime status")
        true=sum((Fraction(1,joint_order(p,L)) for p in set(fs)),Fraction())
        fake=Fraction(r["free_sum_frac"])
        need(fake==sum((Fraction(1,p) for p in fs),Fraction()),"old not 1/p")
        need(Fraction(s["free_sum_frac"])==true,"corrected weight discrepancy")
        k=Fraction(int(r["known_sum_ceil"])-int(r["saving"]),10**12)
        full=k+true
        need(Fraction(s["full_bound_frac"])==full and full<1,"corrected closure")
        mismatches+=true!=fake
        if L==2430234:
            print("L=2430234 joint orders:",[(p,joint_order(p,L)) for p in fs], "old=",fake,"correct=",true)
        max_correct=max(max_correct,(full,L)); max_recorded=max(max_recorded,(k+fake,L))
    print("exact arithmetic: 250/250 pinned rows, misweighted",mismatches,"worst_correct",max_correct,"worst_old",max_recorded)
    spec=importlib.util.spec_from_file_location("w69",args.checker)
    w69=importlib.util.module_from_spec(spec); spec.loader.exec_module(w69)
    print("W69 input accepted preflight:",w69.verify_d1_tsv(args.old,args.chunk,sample_l=[]))
    try: w69.verify_d1_tsv(args.corrected,args.chunk,sample_l=[])
    except ValueError as err: print("W69 rejects corrected authentic table:",err)
    else: raise ValueError("expected rejection")
if __name__=="__main__": main()
