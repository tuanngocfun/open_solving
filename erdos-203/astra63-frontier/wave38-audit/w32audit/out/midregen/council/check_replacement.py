#!/usr/bin/env python3
'''Independent positive-envelope replacement and rounding reconciliation.'''
from pathlib import Path
from fractions import Fraction as F
from math import comb,isqrt
import json
root=Path(__file__).resolve().parents[4]
def need(x,m):
    if not x:raise ValueError(m)
def ceil(x):return -(-x.numerator//x.denominator)
def read(path):return json.loads((root/path).read_text())
def rows(path):return [json.loads(x) for x in (root/path).read_text().splitlines()]
ps=[x for x in range(101,200) if all(x%i for i in range(2,isqrt(x)+1))]
old={x['q']:x for x in read('w29audit/Wave29/scripts/reprice_w29_s2_q101_250_results.json')['rows']}
w27={}
for p in sorted((root/'w28audit/bundles/wave27').glob('w27b0[123]*results.json')):
    for x in json.loads(p.read_text())['rows']:
        need(x['q'] not in w27,'duplicate q');w27[x['q']]=x
new=rows('w32audit/out/midregen/replay.jsonl')
need([x['q'] for x in new]==ps and sorted(w27)==ps,'stage coverage')
def g(a):
    # derivative test gives neighboring k choices, independently evaluate.
    k=int(2*a)
    def score(x):return max(F(0),x-a)/comb(x,2)
    return max(score(x) for x in range(max(2,k-2),max(3,k+3)))
def check_coeff(q,A,D,C,E,B):
    d=F(3,20)
    Ap=A-D
    need(A==g(q*d)/(q*(1-d)),'A')
    need(Ap==(q-1)*g((q*q*d-1)/(q-1))/(q*q*(1-d)),'Ap')
    need(B==g(q*q*d)/(1-d),'B')
    # Pure cases follow from g. For positive s,n use convex integer quadratic.
    b0=B/q**2
    num=0
    for cc,bb in ((C/q,F(1,q*q)/(1-d)),((C-E)/q,F(q-1,q**3)/(1-d))):
        need(cc>0,'positive coefficient')
        end=ceil(bb/cc)
        # for s>=end, slope in n nonnegative, n=0 checked by pure cases.
        for mode in (0,1):
            a=A if mode==0 else Ap
            for s in range(1+mode,end):
                sub=F(s-1,q*q) if mode else F(0)
                vertex=F(1,2)+(bb-cc*s)/b0
                for n in {0,max(0,vertex.numerator//vertex.denominator),max(0,ceil(vertex))}:
                    lag=a*comb(s,2)+cc*s*n+b0*comb(n,2)
                    rhs=(F(s,q)-sub-d)/(1-d)+bb*n
                    need(lag>=max(0,rhs),(q,s,n,mode))
                    num+=1
    return num
floor_sum=exactceil_reprice_sum=old_sum=checks=0
for r in new:
    q=r['q']; o=old[q]; d=w27[q]['m2_decomposition']
    exact=lambda k:int(d[k]['exact_S'])
    a,dd,c,e,b=map(F,[r[k] for k in ('A','D','C_mix','E_mixed','B')])
    need(0<a-dd<=a and 0<c-e<=c<=a and 0<b<=a,'rates')
    checks+=check_coeff(q,a,dd,c,e,b)
    off=r['off_mb_hi_S'];st=r['cross_unit_hi_S'];m=r['mixed_S'];mt=r['mixed_transverse_S'];de=r['deep_S']
    need(off==exact('off_mb_hi'),'off parity')
    tail=exact('tail_rem_e_gt_cutoff_plus_d2rem')
    no=exact('q_pg_hi_pre_sxs')-exact('comb_mb_all_save_lo')
    need(tail==exact('q_pg_hi_pre_sxs')-exact('diag_gen_mb_lo')-exact('off_gen_mb_lo'),'tail decomposition')
    need(tail>=0 and 0<=mt<=m and off-st-m-de>=0,'partition')
    h=F(q*q,2)
    mass=[off-st-m-de,st,m-mt,mt,de]
    coeff=[a,a-dd,c,c-e,b]
    need(all(v>=0 for v in mass),'nonnegative mass')
    old_raw=h*a*(tail+off)
    replace=h*(a*tail+sum(x*y for x,y in zip(mass,coeff)))
    saving=old_raw-replace
    baseline=int(o['reprice_S'])
    need(tail+off<=no and int(o['details']['m2_mb_full_diag_S'])==tail+off,'full chosen')
    need(baseline==ceil(old_raw),'source old stage')
    gfloor=saving.numerator//saving.denominator
    need(gfloor==r['saving_combined_floor_S'] and saving==F(r['exact_saving_S']),'saving')
    direct=ceil(replace); ledger=baseline-gfloor
    need(0<=ledger-direct<=1 and direct>=0,'rounding')
    old_sum+=baseline
    floor_sum+=gfloor;exactceil_reprice_sum+=direct
print(json.dumps(dict(n=len(new),finite_checks=checks,baseline=old_sum,saving=floor_sum,conservative_replacement=old_sum-floor_sum,direct_replacement=exactceil_reprice_sum,rounding_extra=old_sum-floor_sum-exactceil_reprice_sum,scope='conditional inherited positive-envelope and actual stage reference law'),indent=2))
