#!/usr/bin/env python3
"""Aggregate the fresh census using exact K=1 fractions and certified outward integer bounds."""
import argparse, collections, json
from pathlib import Path
from fractions import Fraction
def require(c, description):
    if not c: raise ValueError(description)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("hits",type=Path)
    ap.add_argument("summary",type=Path)
    a=ap.parse_args()
    expected=json.loads(a.summary.read_text())
    rows=collections.defaultdict(dict); counts={}
    total=None
    for line in a.hits.read_text().splitlines():
        tag,*args=line.split()
        args=list(map(int,args))
        if tag=='H':
            q,p,e,r=args
            require(p not in rows[q],f"duplicate hit {q},{p}")
            require(3<p<=50000000 and e>0 and (p-1)%e==0 and e%(q*q)==0 and 0<=r<q*q and r%q in (0,1),"bad hit")
            rows[q][p]=(e,r)
        elif tag=='C': total=tuple(args)
        elif tag=='Q': q,*c=args; counts[q]=tuple(c)
        else: raise ValueError(tag)
    require(total==(expected['total_primes_gt3'],expected['total_odd_order']),"total counts")
    print("total/odd",*total)
    mod=10**30
    scale=10**9
    def interval(forms):
        lo=hi=0
        for f in forms:
            n=f.numerator*mod; d=f.denominator
            lo+=n//d; hi+=(n+d-1)//d
        return lo,hi
    def floor9(lo,hi):
        require(lo//(mod//scale)==hi//(mod//scale),"ambiguous floor")
        return lo//(mod//scale)
    def ceil9(lo,hi):
        unit=mod//scale
        require((lo+unit-1)//unit==(hi+unit-1)//unit,"ambiguous ceil")
        return (hi+unit-1)//unit
    odd_discrepancies=[]
    for q in (5,7,11,13,17,19):
        rec=expected['primes_q'][str(q)]
        require(counts[q]==(rec['d1'],rec['d2'],rec['d2_odd']),"D1/D2 counts")
        hits=rows[q]; odd={p:r for p,r in hits.items() if r[0]%2}
        require(len(hits)==rec['g12_hits'] and len(odd)==rec['g12_odd_hits'] and len(hits)-len(odd)==rec['g12_even_hits'],"hit counts")
        mins={}
        for p,(e,r) in hits.items():
            mins[r]=min(mins.get(r,e),e)
        require(len(mins)==2*q,"complete slopes")
        k1=sum((Fraction(q*q,e) for e in mins.values()),Fraction(0))
        require(k1==Fraction(int(rec['k1_exact_num']),int(rec['k1_exact_den'])),"K=1 fraction mismatch")
        require((k1.numerator*scale+k1.denominator-1)//k1.denominator==rec['k1_ceil_1e9'],"K=1 ceil mismatch")
        lo,hi=interval(Fraction(q*q,e) for e,_ in hits.values())
        require(lo<=hi<mod,"all-hit obstruction")
        require(ceil9(lo,hi)==rec['kinf_ceil_1e9'] and floor9(lo,hi)==rec['kinf_floor_1e9'],"Kinf interval mismatch")
        oddlo,oddhi=interval(Fraction(q*q,e) for e,_ in odd.values())
        actual_odd=floor9(oddlo,oddhi)
        if actual_odd!=rec["odd_floor_1e9"]:
            odd_discrepancies.append((q,actual_odd,rec["odd_floor_1e9"]))
        print(f"odd comparison q={q}: actual={actual_odd} stated={rec['odd_floor_1e9']} interval=[{oddlo},{oddhi}]/{mod}")
        gap1=1-k1*Fraction(1,q-1)
        require(gap1.numerator*scale//gap1.denominator==rec['farkas_gap_floor_1e9'],"Farkas K1 gap")
        gap_inf_floor=(mod*(q-1)-hi)*scale//(mod*(q-1))
        print(f"q={q} d1={counts[q][0]} d2={counts[q][1]} odd_d2={counts[q][2]} hits={len(hits)} odd={len(odd)} k1={k1} Kinf_lower={lo}/{mod} Kinf_upper={hi}/{mod} Kinf_ceil_1e9={ceil9(lo,hi)} odd_floor_1e9={floor9(oddlo,oddhi)} gap_K1_floor_1e9={rec['farkas_gap_floor_1e9']} gap_Kinf_lower_floor_1e9={gap_inf_floor}")
    print("PASS 6/6: exact K=1 and outward-rounded all-hit intervals")
    print(f"Odd floor agrees {6-len(odd_discrepancies)}/6; discrepancies={odd_discrepancies}")
    require(odd_discrepancies==[(5,91828776,91828777)],"unexpected odd-floor outcome")
if __name__=="__main__":
    main()
