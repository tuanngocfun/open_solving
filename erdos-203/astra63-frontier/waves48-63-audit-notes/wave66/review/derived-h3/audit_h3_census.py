"""Replay candidate census from the Wave65 pinned checker, independently
evaluate K0 and M1 and elementary geometric filters. Does not certify the
completeness of alleged bad-prime support or factor primality.
Usage:
 python3 -B -O audit_h3_census.py <pinned H3 .py> <output TSV>
"""
import argparse
import csv
import importlib.util
from collections import Counter
from math import comb
from pathlib import Path


def need(ok,msg):
    if not ok:
        raise RuntimeError(msg)


def K(u,v,c,d,m,q):
    if min(u,v,c,d)<0 or u+v!=c+d:
        return 0
    return sum(comb(c,v-j)*comb(d,j)*pow(m,j,q)
               for j in range(d+1) if 0<=v-j<=c)%q


def geom_filter(t,q):
    a,b,c,d=t
    need(c+d==a+b-2,"not sharp")
    if q<max(t):
        return "SIZE_IMPOSSIBLE"
    if c==q or d==q:
        return "FULL_DIAGONAL_TRIVIAL"
    if a==q or b==q:
        return "FULL_AXIS_CD"
    if c==q-1 or d==q-1:
        return "DIAGONAL_COMPLEMENT_ONE"
    return "NOT_FILTERED"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checker",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    spec=importlib.util.spec_from_file_location("h3_pinned",args.checker)
    h=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h)
    h.GMP_ECM_BIN="/nonexistent/disabled-for-census-replay"
    cases=[]
    cnt=Counter()
    source=h.enumerate_h3_outside_k0()
    need(len(source)==48,"row count mismatch")
    for idx,(t,fp,exp) in enumerate(source,1):
        a,b,c,d=t
        r=h.analyze_h3_factor_z(*t,fp,use_gnu_factor=True)
        cnt["unfac"]+=len(r["unfactored"])
        for q,m,st,info in r["tested"]:
            need(q>2 and m%q not in (0,1),"degenerate slope")
            k0=K(a-1,b-1,c,d,m,q)
            cd=[[K(a-2+j,b-1-j,c-1,d,m,q),
                 K(a-2+j,b-1-j,c,d-1,m,q)] for j in range(2)]
            det=(cd[0][0]*cd[1][1]-cd[0][1]*cd[1][0])%q
            geom=geom_filter(t,q)
            boundary=bool(det and (a%q==0 or b%q==0))
            cases.append((idx,a,b,c,d,q,m,st,k0,det,int(boundary),geom))
            cnt["tested"]+=1
            cnt["hist:"+st]+=1
            cnt["det"]+=bool(det)
            cnt["boundary"]+=boundary
            cnt["geom:"+geom]+=1
            if boundary:
                cnt["boundary:"+geom]+=1
            if st.startswith("LIVE"):
                cnt["live"]+=1
                cnt["live_geom:"+geom]+=1
            if k0:
                cnt["K0_nonzero"]+=1
                if geom=="NOT_FILTERED":
                    cnt["additional_K0_filter"]+=1
                if st.startswith("LIVE"):
                    cnt["live_K0_nonzero"]+=1
                    if geom=="NOT_FILTERED":
                        cnt["live_additional_K0_filter"]+=1
            elif geom=="NOT_FILTERED":
                cnt["K0_zero_and_not_filtered"]+=1
                if st.startswith("LIVE"):
                    cnt["live_K0_zero_and_not_filtered"]+=1
        print("row",idx,"tested",len(r["tested"]),"live",len(r["live"]),flush=True)
    need(cnt["unfac"]==0 and cnt["tested"]==511 and cnt["live"]==218,
         f"baseline mismatch {cnt}")
    need(len({(r[0],r[5],r[6]) for r in cases})==len(cases),"duplicate cases")
    with args.output.open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(("row","a","b","c","d","q","m","orig_status","K0_mod_q","M1_cd_det","boundary","geometry_filter"))
        w.writerows(cases)
    for key in sorted(cnt):
        print(key,cnt[key])
    print("PASS: candidate table census, geometry filters and K0 classification")


if __name__=="__main__":
    main()
