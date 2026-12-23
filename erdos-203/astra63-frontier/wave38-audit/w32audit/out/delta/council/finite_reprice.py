#!/usr/bin/env python3
"""Independent direct exact Fraction finite repricing, inherited static envelope."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
from suffix_only import *
START=2003
def load():
    root=Path(__file__).resolve().parents[4]
    repo=root/'w28audit/bundles/wave24'
    one=json.loads((repo/'w24c01_head_dft_2000_6000_results.json').read_text())['rows_2000_6000']
    two=json.loads((repo/'w24c02_head_dft_6000_15187_results.json').read_text())['rows_6000_15187']
    a={int(r['q']):int(r['modelb_q_final_hi_S']) for r in one}
    b={int(r['q']):int(r['w24c02_q_final_hi_S']) for r in two}
    need(not set(a).intersection(b),'duplicate stage')
    a.update(b)
    return a
def main():
    rows=load()
    se=sieve(Q0-1)
    need(set(rows)=={q for q in range(START,Q0) if se[q]},'missing or extra stage')
    p_old_lo=S; p_new_hi=S; stage_old=stage_new=inc=0
    for p in range(5,Q0):
        if not se[p]:continue
        pp=(p-1)**2; num=3*p-1
        if p in rows:
            d=ceil(CEFF*WHEEL*(p_new_hi-p_old_lo)/pp)
            stage_old+=ceil(F(rows[p])*F(100,51));stage_new+=ceil(F(rows[p]+d)*F(25,21));inc+=d
        oldfac=F(17*pp+20*num,17*pp)
        newfac=oldfac if p<START else F(7*pp+10*num,7*pp)
        p_old_lo=(p_old_lo*oldfac).numerator//(p_old_lo*oldfac).denominator
        p_new_hi=ceil(p_new_hi*newfac)
    print(json.dumps(dict(stages=len(rows),oldstage_S=stage_old,newstage_S=stage_new,increment_S=inc,p_newhi_S=p_new_hi),indent=2))
if __name__=='__main__':main()
