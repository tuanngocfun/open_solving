#!/usr/bin/env python3
"""Exact source arithmetic, conditional on inherited law + individual council proofs.
No claim that checksum/source consistency proves theorem. Source council q23 conditional PASS.
"""
import hashlib, json
from fractions import Fraction
from pathlib import Path
from math import isqrt
R=Path(__file__).resolve().parents[3]; O=R/'w32audit/out'; S=10**24
def need(c,m):
    if not c: raise RuntimeError(m)
def rd(path):
    return json.loads(path.read_text())
def prime(n):
    return n>=2 and all(n%k for k in range(2,isqrt(n)+1))
def ceil(x):
    return -( (-x.numerator)//x.denominator )
BASE=2323833265210098180870209; PBASE=988474967898664818109913
prior=(R/'w29audit/release_bundle')
if not prior.is_dir(): prior=R
prior_report=prior/'Erdos203_Wave29_30_Independent_Audit.md'
need(prior_report.is_file(),'missing prior audited baseline report')
need(str(BASE) in prior_report.read_text() and str(PBASE) in prior_report.read_text(),'prior baseline report mismatch')
sources=[prior_report]
def take(rel):
    p=O/rel;sources.append(p);return rd(p)
schedule=take('delta/ledger_grid.json')
need(schedule['Q0']==211 and schedule['delta']==['9/40','11/40','13/40'] and schedule['delta_suffix']=='1/4','wrong schedule')
qs=[r['q'] for r in schedule['rows']]
need(qs==[q for q in range(211,15187) if prime(q)],'schedule q set')
old=sum(r['old_stage_S'] for r in schedule['rows']);new=sum(r['new_stage_S'] for r in schedule['rows'])
need(old==schedule['oldstage'] and new==schedule['newstage'],'stage sums')
sched=BASE-old-schedule['old_suffix']+new+schedule['new_suffix']
need(sched==schedule['global_conditional']==2114178560256033532000756,'schedule charge')
q11=take('core_lp/certificate.json')
need(q11['q']==11 and q11['delta']=='3/20','q11 law')
need(ceil(S*Fraction(q11['objective_exact']))==q11['objective_S'],'q11 rounding')
need(q11['objective_S']+q11['residual_S']==q11['total_S'],'q11 total')
d11=q11['old_S']-q11['total_S'];need(d11==q11['saving_S']==15906732463888242252593,'q11 debit')
sieve=take('sieve_release/summary_exact_floors.json')
need([r['q'] for r in sieve]==[29,31,37,41],'sieve q set')
for r in sieve:
    need(r['n']==len(r['rows'])==len({v['p'] for v in r['rows']})==10,'sieve bijection')
    need(r['sum_floor']==sum(v['floor'] for v in r['rows']),'sieve row sum')
prior_sieve=prior/'w29audit/out/analytic_sieve/pilot_q29_ell13_batch10.json';sources.append(prior_sieve)
old13=rd(prior_sieve)['sum_charge_floor_S'];need(old13==sieve[0]['sum_ell13'],'old ell13')
dsieve=sum(r['sum_floor'] for r in sieve)-old13
need(dsieve==71256332804303132185,'net sieve debit')
midp=O/'midregen/replay.jsonl';sources.append(midp)
mid=[json.loads(line) for line in midp.read_text().splitlines() if line.strip()]
need([r['q'] for r in mid]==[q for q in range(101,200) if prime(q)],'mid stage set')
dm=sum(r['saving_combined_floor_S'] for r in mid)
for r in mid:
    need(Fraction(r['exact_saving_S']).__floor__()==r['saving_combined_floor_S'],'mid floor')
summary=take('midregen/summary.json')
need(dm==summary['combined_row_floors']==123752761078808164616,'mid debit')
q23=take('q23lp/best_certificate.json')
need(q23['lambda_']=='57/100','q23 lambda')
need(ceil(S*Fraction(q23['core_exact']))==q23['core_S'],'q23 core round')
need(ceil(S*Fraction(q23['residual_exact']))==q23['residual_S'],'q23 residual round')
need(q23['core_S']+q23['residual_S']==q23['total_S'],'q23 stage sum')
council23=O/'q23lp/council/REVIEW.md';sources.append(council23)
need('CONDITIONAL PASS' in council23.read_text(),'q23 council not approved')
d23=52950476108273832068330-q23['total_S']
need(d23==q23['saving_S']==4674443192675792359762,'q23 debit')
prefix=PBASE-d11-dsieve; G=sched-d11-dsieve-dm
need(prefix==972496979101972272725135 and G==2098076818698262178451362,'combined')
need(prefix-d23==967822535909296480365373 and G-d23==2093402375505586386091600,'combined with q23')
result={'scale':S,'scope':'CONDITIONAL inherited positive envelope; arithmetic only, no global theorem or solution','baseline_global_S':BASE,'baseline_prefix_through97_S':PBASE,'schedule_debit_S':BASE-sched,'schedule_global_S':sched,'q11_replacement_debit_S':d11,'sieve_net_replacement_debit_S':dsieve,'mid_replacement_debit_S':dm,'combined_without_q23_global_S':G,'combined_without_q23_prefix_S':prefix,'q23_candidate_debit_S':d23,'combined_global_S':G-d23,'combined_prefix_S':prefix-d23,'remaining_q_ge_101_S':G-prefix,'q23_status':'CONDITIONAL PASS per independent q23 council; arithmetic checker does not establish the theorem','source_sha256':{str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}}
print(json.dumps(result,indent=2))
