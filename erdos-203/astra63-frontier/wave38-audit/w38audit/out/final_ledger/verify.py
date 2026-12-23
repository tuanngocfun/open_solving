#!/usr/bin/env python3
"""Pinned arithmetic reconciliation; no assertion of inherited model correctness."""
import hashlib,json
from fractions import Fraction as F
from pathlib import Path
import sys
from math import isqrt
PIN = {'baseline_w33.json': {'source': 'w32audit/out/global_scope/final_with_q57.json', 'sha256': '937fd31c1e87f82da3ba3c07b41d6e96608589a7c518de944ce190edc212700c'}, 'baseline_components_w33.json': {'source': 'w32audit/out/global_scope/ledger.json', 'sha256': 'f9674ba2732851ec89f30763cab33692fadf7652676e4953796432d06c2026f7'}, 'old_schedule_w33.json': {'source': 'w32audit/out/delta/ledger_grid.json', 'sha256': 'a9684b4e84cd975788fa52284702c163caf64926acc762feae4b4a88467618e4'}, 'old_q57_w33.json': {'source': 'w32audit/out/q57_frontier/dual.json', 'sha256': '387fa80d3b33407d71a56ebb68094b051370fe5607fdd660abb124dea996d8b2'}, 'new_schedule_w38.json': {'source': 'w38audit/out/schedule/perprime_ledger.json', 'sha256': '02dfe019a4a2a1804861c426a13e0912116e63d6992d3575130f25ec033ecad5'}, 'new_q57_w38.json': {'source': 'w38audit/out/q57/dual_fast.json', 'sha256': '931a42afa16adb6256d43763187ab8fb4d87e1edaccb6dac956a06ff35ca3d75'}, 'schedule_council_review.md': {'source': 'w38audit/out/schedule/council/REVIEW.md', 'sha256': '5872e7d3141ca986927bb873c02fb5fe70182ed3ab7597ca62b1a29ce70ea242'}, 'schedule_council_replay.log': {'source': 'w38audit/out/schedule/council/replay.log', 'sha256': 'f978a6722469524cbe5a1ee47b3fa4917c4560636d11c212ee7fc43667a3e4b2'}, 'q57_council_review.md': {'source': 'w38audit/out/q57/council/REVIEW.md', 'sha256': '340f08c334a601303bb97a9e30d428308815f31574a3cbb509b67db3ce70b41e'}, 'q57_council_replay.log': {'source': 'w38audit/out/q57/council/replay.log', 'sha256': '993f526bc1d884799b94c246f48d55ec88833aa8e5f60be63e8ffaf42b5a3563'}}
S=10**24
def need(condition,message):
    if not condition: raise ValueError(message)
def ceil(f): return -(-f.numerator//f.denominator)
def pairs(items):
    d={}
    for k,v in items:
        need(k not in d, f"duplicate JSON key {k}")
        d[k]=v
    return d
def bad_const(x): raise ValueError(f"invalid JSON constant {x}")
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def decode(raw): return json.loads(raw,object_pairs_hook=pairs,parse_constant=bad_const)
def read(root):
    need(decode((root/'INPUT_PINS.json').read_bytes())==PIN,"pin manifest changed")
    files={}
    for name,pin in PIN.items():
        raw=(root/'inputs'/name).read_bytes()
        need(hashlib.sha256(raw).hexdigest()==pin['sha256'],f"wrong input hash {name}")
        files[name]=decode(raw) if name.endswith('.json') else raw.decode()
    return files
def reconcile(root):
    x=read(root)
    b=x['baseline_w33.json']; c=x['baseline_components_w33.json']
    s0=x['old_schedule_w33.json']; s1=x['new_schedule_w38.json']
    q0=x['old_q57_w33.json']; q1=x['new_q57_w38.json']
    need(b['scale']==c['scale']==S,'scale')
    need(s0['Q0']==211 and s0['delta_suffix']=='1/4' and s1['suffix']['delta']=='37/100' and s1['suffix']['k']==5,'schedule domains')
    allq=[q for q in range(211,15187) if prime(q)]
    need(len(allq)==1726,'prime count')
    need([r['q'] for r in s0['rows']]==[r['q'] for r in s1['rows']]==allq,'stage identities')
    for r,t in zip(s0['rows'],s1['rows']):
        for k in ['q','old_stage_S','old_moment_S','old_product_lower_S']:
            need(r[k]==t[k],f"schedule replaced different inherited source at q={r['q']} {k}")
        for u in (r,t):
            need(ceil(F(u['old_moment_S']+u['positive_increment_S'])*F(u['new_charge']))==u['new_stage_S'],'direct reprice row ceil')
            need(u['positive_increment_S']>=0,'positive increment')
        need(F(3,20)<=F(t['delta'])<F(1,2),'valid schedule delta')
    old=sum(r['old_stage_S'] for r in s0['rows'])
    need(old==s0['oldstage']==s1['oldstage'],'unchanged old finite')
    need(sum(r['new_stage_S'] for r in s0['rows'])==s0['newstage'],'old finite stage sum')
    need(sum(r['new_stage_S'] for r in s1['rows'])==s1['finite'],'new finite stage sum')
    need(sum(r['positive_increment_S'] for r in s1['rows'])==s1['inc'],'new increments')
    need(s1['old_suffix']==s0['old_suffix'],'unchanged old suffix')
    baseline_sched=c['baseline_global_S']-old-s0['old_suffix']
    need(baseline_sched==s1['base'],'schedule untouched base')
    old_sched=baseline_sched+s0['newstage']+s0['new_suffix']
    new_sched=baseline_sched+s1['finite']+s1['suffix']['charge']
    need(old_sched==s0['global_conditional']==c['schedule_global_S'],'old schedule total')
    need(new_sched==s1['global_conditional'],'replacement schedule total')
    d_sched=old_sched-new_sched
    for q in (q0,q1):
        need(q['delta']=='3/20' and q['verified_columns']==16128 and F(q['min_slack_exact'])>=0,'same q57 law, certificate metadata')
        need(ceil(F(q['total_exact'])*S)==q['total_ceil24'],'q57 rounded charge')
    need(F(q0['total_exact'])==F(q1['prior_total']),'q57 replacement must refer to W33')
    gain=F(q0['total_exact'])-F(q1['total_exact'])
    need(gain==F(q1['gain_exact']) and gain>=0,'q57 exact debit')
    d_q57=(gain*S).__floor__()
    need(d_q57==q1['gain_floor24']==q0['total_ceil24']-q1['total_ceil24'],'q57 safe debit')
    d_33=q0['gain_floor24']; need(d_33==b['q57_debit_S'],'prior q57 debit')
    need(c['combined_global_S']==b['pre_q57_global_S'],'prior pre-q57 binding')
    need(c['combined_global_S']-d_33==b['final_global_S'],'W33 total')
    need(c['combined_prefix_S']-d_33==b['final_prefix_S'],'W33 prefix')
    need(b['final_global_S']-b['final_prefix_S']==b['remaining_tail_S'],'W33 tail')
    need(old_sched-c['combined_global_S']==sum(c[k] for k in ('q11_replacement_debit_S','sieve_net_replacement_debit_S','mid_replacement_debit_S','q23_candidate_debit_S')),'unmodified other replacement debits')
    prefix=b['final_prefix_S']-d_q57
    tail=b['remaining_tail_S']-d_sched
    final=b['final_global_S']-d_sched-d_q57
    need(prefix+tail==final,'split')
    need(d_sched==13423265464021957947133,'expected exact schedule debit')
    need(d_q57==4803419529813617986858,'expected exact q57 debit')
    need(final==2067856491475767130314978,'expected final')
    return dict(scope='CONDITIONAL inherited B0b, static positive envelopes, wheel-transfer, extra-row/analytic-tail bounds; arithmetic only, not an Erdős #203 solution', scale=S, baseline_w33_S=b['final_global_S'], old_schedule_S=old_sched, replacement_schedule_S=new_sched, schedule_debit_S=d_sched, old_q57_S=q0['total_ceil24'], replacement_q57_S=q1['total_ceil24'], q57_debit_S=d_q57, final_prefix_q_le_97_S=prefix, final_tail_q_ge_101_S=tail, final_global_S=final, source_hashes={n:v['sha256'] for n,v in PIN.items()})
if __name__=='__main__':
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
    ledger=reconcile(p)
    if (p/'final_ledger.json').exists():
        need(decode((p/'final_ledger.json').read_bytes())==ledger,'final ledger modified')
    print(json.dumps(ledger,indent=2))
