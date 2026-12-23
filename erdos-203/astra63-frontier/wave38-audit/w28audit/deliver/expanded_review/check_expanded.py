#!/usr/bin/env python3
"""Exact conservative reconciliation of finite and expanded head corrections."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
here=Path(__file__).resolve().parents[1]
prior=Path(sys.argv[1]) if len(sys.argv)>1 else here/'prior_w21'
p=next(prior.rglob('w21a01_modelb_head_q11_23_results.json'))
rows={r['q']:r for r in json.loads(p.read_text())['rows_primary']}
original=json.loads((here/'expanded_base/baseline_omitted.json').read_text())
expanded={r['q']:r for r in [json.loads(l) for l in (here/'expanded_base/expand_head.log').read_text().splitlines() if l.startswith('{')]}
S=10**24
delta=F(3,20)
def ck(x,msg):
    if not x: raise RuntimeError(msg)
def scarf(mu,m2):
    ck(mu>=0 and m2>=0,'negative mass')
    if m2==0 or mu==0:return 0
    s=m2/(2*delta)
    v=mu-delta*mu*mu/m2 if mu<=s else m2/(4*delta)
    z=v*S/(1-delta)
    return -(-z.numerator//z.denominator)
all_extra=0
combined=0
clamped=[]
for q in (11,13,17,19,23):
    r=rows[q];o=original[str(q)];x=expanded[q]
    ck(x['q']==q and r['M']==x['M'] and x['E']==5_000_000,'input mismatch')
    base=int(r['q_d2d4_all_hi_S']);tail=int(r['tail_d2_hi_S'])
    ck(tail==int(r['q_pos_gcd_noaff_hi_S'])-int(r['gen_head_lo_S']),'generic tail mismatch')
    new_raw=x['extra_d_S']+x['extra_base_S']
    ck(new_raw==x['extra_M2_S'],'expanded gain mismatch')
    old_gain=o['gain_d_S']+o['gain_23_S']
    ck(0<=old_gain<=tail,'original omitted over budget')
    extra=min(new_raw,tail-old_gain)
    if extra<new_raw:clamped.append(q)
    mu=F(int(r['mu_hi_ceil_S']),S)
    old_charge=scarf(mu,F(base-old_gain,S))
    uncapped_charge=scarf(mu,F(base-old_gain-new_raw,S))
    ck(old_charge==o['new_charge_S'],'old charge mismatch')
    ck(uncapped_charge==x['new_charge_S'] and old_charge-uncapped_charge==x['additional_saving_S'],'uncapped charge mismatch')
    new_charge=scarf(mu,F(base-old_gain-extra,S))
    saving=old_charge-new_charge
    ck(saving>=0,'negative saving')
    ck(tail-old_gain-extra>=0,'tail residual negative')
    all_extra+=saving
    combined+=int(r['stg_d2d4_all_scarf_ceil_S'])-new_charge
    print(json.dumps(dict(q=q,raw_extra_M2_S=new_raw,conservative_extra_M2_S=extra,raw_tail_residual_S=tail-old_gain-new_raw,conservative_tail_residual_S=tail-old_gain-extra,conservative_new_charge_S=new_charge,conservative_extra_saving_S=saving,combined_saving_S=int(r['stg_d2d4_all_scarf_ceil_S'])-new_charge)))
print('CLAMPED',clamped)
print('CONSERVATIVE extra stage saving S',all_extra)
print('CONSERVATIVE combined head saving S',combined)
print('CONDITIONAL ONLY; q11 over-budget is a diagnostic requiring investigation, not an automatic proof of the inherited kernel.')
