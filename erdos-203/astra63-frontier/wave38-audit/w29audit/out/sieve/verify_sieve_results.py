"""Check same-law row coverage, exact reported S5 parity, and shell budget.
This is a finite arithmetic verifier, not a proof of inherited envelope.
"""
from pathlib import Path
import json
root=Path(__file__).resolve().parent
S=10**24
def read_jsonl(p):return [json.loads(s) for s in p.read_text().splitlines()]
def need(c,msg):
    if not c: raise RuntimeError(msg)
ref={r['q']:r for r in json.loads((root/'reported_s5.json').read_text())['rows']}
old=read_jsonl(root/'sieve_integer_independent.log')
new=read_jsonl(root/'extend_400m_integer.log')
for rows in (old,new):
    need(len(rows)==len(ref)==16 and {x['q'] for x in rows}==set(ref),'incomplete/duplicate coverage')
for r in old:
    t=ref[r['q']]
    for k,v in r.items():
        if k!='elapsed_ms':
            need(k in t and t[k]==v,(r['q'],k,v,t.get(k)))
    need(r['B0']+r['B1']==r['bad_tail'], 'partition')
for r in new:
    t=ref[r['q']]
    need(r['B0']+r['B1']==r['bad_tail'],'partition')
    need(r['L']==200_000_000 and r['U']==400_000_000 and r['genuine_head']==t['genuine_head'],'shell')
    need(0<=r['gain_M2_S']<=t['tail_rem_after_omitted_and_ts_S'], 'remaining budget')
for r in read_jsonl(root/'extend_400m.log'):
    t=next(x for x in new if x['q']==r['q'])
    need(all(t.get(k)==v for k,v in r.items() if k!='elapsed_ms'),'independent Fraction shell check')
gain=sum(x['gain_M2_S'] for x in new)
charge=sum(x['charge_save_S'] for x in new)
old_charge=sum(x['charge_save_S'] for x in old)
new_prefix=994544853088301667796309-charge
print(json.dumps(dict(verified_w30_stages=len(old),verified_new_stages=len(new),W30_total16_charge=old_charge,new_gain_M2_S=gain,new_charge_S=charge,conditional_prefix_if_W30_S3_S4_correct=new_prefix),indent=2))

opt=read_jsonl(root/'optional_exact_pair.log')
need(len(opt)==2 and {r['q'] for r in opt}=={29,31},'optional inventory')
for r in opt:
    need(r['include_prior_shell'] and r['exact_bads'],'optional scope')
    need(r['L']==200_000_000 and r['U']==400_000_000 and r['genuine_head']==ref[r['q']]['genuine_head'],'optional shell')
    need(r['B0']+r['B1']==r['bad_tail'],'optional partition')
    need(0<=r['gain_M2_S']<=ref[r['q']]['tail_rem_after_omitted_and_ts_S'],'optional budget')
    need(r['charge_save_S']>=next(y['charge_save_S'] for y in new if y['q']==r['q']),'optional dominance')
replacement=charge-sum(y['charge_save_S'] for y in new if y['q'] in {29,31})+sum(r['charge_save_S'] for r in opt)
print(json.dumps(dict(optional_q29_q31_replacement_charge_S=replacement,conditional_prefix_S5_only=996705367445427313936617-replacement,conditional_prefix_if_S3_S4_correct=994544853088301667796309-replacement),indent=2))
