#!/usr/bin/env python3
"""Independent two-modulus census via SymPy order, primitive root and power map."""
from itertools import product
from collections import Counter
from fractions import Fraction
from pathlib import Path
import argparse, json, math
from sympy import primerange, n_order, primitive_root

pairs=((13,17),(17,19),(17,23),(19,23))
dirs={"0","inf","1","-1"}
def need(cond,msg):
    if not cond: raise ValueError(msg)
def direction_and_logs(p,e,q):
    # Use a primitive root of the full field instead of brute powers of 2.
    g=pow(int(primitive_root(p)),(p-1)//q,p)
    tab={pow(g,j,p):j for j in range(q)}
    a,b=tab[pow(2,e//q,p)],tab[pow(3,e//q,p)]
    need(a!=0 or b!=0,"zero direction")
    m=(b*pow(a,-1,q))%q if a else None
    return ("inf" if m is None else ("-1" if m==q-1 else str(m))),tab,(a or b)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--live",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);args=ap.parse_args()
    live=json.loads(args.live.read_text())["part_b_two_moduli_crt_census"]["pairs"]
    ps=list(map(int,primerange(5,200001))); out={}
    for q1,q2 in pairs:
        Q=q1*q2; key=f"{q1},{q2}"; lb=live[key]; records=[]; count=Counter(); mass=Counter()
        for p in ps:
            if (p-1)%Q: continue
            e=math.lcm(int(n_order(2,p)),int(n_order(3,p)))
            if e%Q: continue
            m1,tab1,b1=direction_and_logs(p,e,q1);m2,tab2,b2=direction_and_logs(p,e,q2)
            # H=<2,3> is unique subgroup of order e. Its generator has e-th power 1.
            h=pow(int(primitive_root(p)),(p-1)//e,p)
            # Q successive powers of h project to each offset pair once.
            offsets=set()
            for j in range(Q):
                c=pow(h,j,p)
                a=tab1[pow(c,e//q1,p)]*pow(b1,-1,q1)%q1
                b=tab2[pow(c,e//q2,p)]*pow(b2,-1,q2)%q2
                offsets.add((a,b))
            need(len(offsets)==Q and offsets==set(product(range(q1),range(q2))), (p,e,'not all offsets'))
            count[m1,m2]+=1; mass['all']+=Fraction(1,e)
            if m1 in dirs and m2 in dirs:
                mass['in_template']+=Fraction(1,e)
                mass["diagonal" if m1==m2 else "offdiagonal"]+=Fraction(1,e)
            records.append(dict(p=p,e_p=e,m1=m1,m2=m2))
        tpl=[r for r in records if r['m1'] in dirs and r['m2'] in dirs]
        diag=[r for r in tpl if r['m1']==r['m2']];off=[r for r in tpl if r['m1']!=r['m2']]
        for k,v in [('primes_with_q1q2_div_ep',len(records)),('in_template_count',len(tpl)),('diagonal_template_count',len(diag)),('offdiagonal_template_count',len(off)),('distinct_slope_pairs_seen',len(count)),('diagonal_template_primes_sample',diag[:10]),('offdiagonal_template_primes_sample',off[:10])]:
            need(lb[k]==v,(key,k,lb[k],v))
        for typ in ('all','in_template','diagonal','offdiagonal'):
            need(Fraction(lb[f'mass_{typ}_sum_1_over_ep'])==mass[typ],(key,typ,'mass mismatch'))
            need(Fraction(lb[f'mass_{typ}_sum_q1q2_over_ep'])==Q*mass[typ],(key,typ,'conditional mass mismatch'))
        out[key]={'n':len(records),'slope_pairs':len(count),'template':tpl,'diagonal':len(diag),'off_diagonal':len(off),'exact_mass':{k:str(mass[k]) for k in ('all','in_template','diagonal','offdiagonal')},'exact_conditional_mass':{k:str(Q*mass[k]) for k in ('all','in_template','diagonal','offdiagonal')},'all_primes_offset_surjectivity_checks':len(records),'records':records}
    args.out.write_text(json.dumps({'status':'PASS','pairs':out},indent=2)+'\n')
if __name__=='__main__':main()
