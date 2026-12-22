#!/usr/bin/env python3
"""Independent output consistency gate. Does not regenerate scores, models, or tail bounds."""
import argparse,json
from pathlib import Path

S=10**18
EXPECTED={
 'wave14_allint_ip55_576.jsonl':(2513,552,55),
 'ledger_stacked_ip3_576.jsonl':(9571,358,3),
 'ledger_stacked_ip2_576.jsonl':(15243,358,2),
 'ledger_path_f_ip2_750k_10m_576.jsonl':(16381,358,2),
 'ledger_path_g_ip3_750k_10m_576.jsonl':(10169,358,3),
 'ledger_path_i_ip2_576.jsonl':(16654,358,2),
}
BASE=set('phase binding_branch max_pass_N residual_max_pass_N case2_eff_N case1_max_pass_N case1_dominates_case2 val_N split_N val_N1 split_N1 horizon tail_only_w_last horizon_gap case1_horizon case1_tail_only_w_last bf_verified'.split())
C1=set('case1_val_N case1_split_N case1_val_N1 case1_split_N1 case1_horizon_gap'.split())
BF=set('case2_bf_verified case1_bf_verified'.split())
ENV=set('cert_LB cons_horizon_gap case1_cons_horizon_gap min_horizon_gap_all_branches branches_covered bf_branches_verified'.split())

def need(ok,msg):
    if not ok: raise ValueError(msg)
def exactint(x):
    return type(x) is int and x>=0
def pairs_no_duplicates(items):
    out={}
    for k,v in items:
        need(k not in out, f'duplicate JSON object key {k}')
        out[k]=v
    return out
def read(path):
    return [json.loads(line, object_pairs_hook=pairs_no_duplicates, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f'nonfinite {x}'))) for line in path.read_text().splitlines()]
def layout(name):
    env=name.startswith('ledger_path_i')
    c1=env or name.startswith(('ledger_path_f','ledger_path_g'))
    fields=BASE| (C1 if c1 else set())| (ENV if env else BF if c1 else set())
    fields |= ({'K','e_hor'} if 'allint' in name else set() if env or name.startswith('ledger_path_f') or name=='ledger_stacked_ip2_576.jsonl' else {'e_floor'})
    return fields,c1,env

def scores(r,n,prefix):
    a,b=r[prefix+'val_N'],r[prefix+'val_N1']
    need(exactint(a) and exactint(b) and a<S<=b, f'boundary {prefix}')
    for k,budget in [('split_N',n),('split_N1',n+1)]:
        v=r[prefix+k]
        need(type(v) is list and len(v)==3 and all(exactint(x) for x in v) and sum(v)==budget, f'budget {prefix+k} expected {budget}: {v}')

def gate(rows,name):
    expect,bind,K=EXPECTED[name]
    fields,c1,env=layout(name)
    seen=set()
    gaps=[]
    for r in rows:
        need(type(r) is dict and set(r)==fields,'schema mismatch')
        phase=r['phase']
        need(exactint(phase) and phase<576 and phase not in seen,f'phase invalid or duplicate: {phase}')
        seen.add(phase)
        b=r['binding_branch']
        need(b==('ENV1' if env else 'case2'),'unexpected binding branch')
        n=r['max_pass_N']
        need(exactint(n) and n>0 and r['case2_eff_N']==n and r['residual_max_pass_N']==n-1,'residual/eff mismatch')
        c=r['case1_max_pass_N']
        need(exactint(c) and c>n and r['case1_dominates_case2'] is True,'case1 mismatch')
        for k in ('case2_eff_N','residual_max_pass_N'): need(exactint(r[k]),k)
        scores(r,n-1,'')
        if c1: scores(r,c,'case1_')
        for p in ('','case1_'):
            h,w=r[p+'horizon'],r[p+'tail_only_w_last']
            need(exactint(h) and exactint(w) and w>h,'horizon must be strict')
            gap=w-h
            if p+'horizon_gap' in r: need(exactint(r[p+'horizon_gap']) and r[p+'horizon_gap']==gap,'gap inconsistent')
            if env:
                g=r[p+'cons_horizon_gap']; need(exactint(g) and 0<g<=gap,'conservative gap invalid')
            else: g=gap
            gaps.append(g)
        need(type(r['bf_verified']) is bool,'invalid BF flag')
        if env:
            need(type(r['cert_LB']) is int and r['cert_LB']==n+1,'certificate boundary')
            need(type(r['branches_covered']) is int and r['branches_covered']==32,'branch coverage flag')
            need(type(r['min_horizon_gap_all_branches']) is int and r['min_horizon_gap_all_branches']==min(r['cons_horizon_gap'],r['case1_cons_horizon_gap']),'all branches gap')
            need(r['bf_branches_verified']==(['ENV0:01111','ENV1:11111'] if r['bf_verified'] else []),'BF envelope labels')
        elif c1:
            need(r['case1_bf_verified'] is r['bf_verified'] and r['case2_bf_verified'] is r['bf_verified'],'BF branch flags')
        if 'K' in r: need(type(r['K']) is int and r['K']==K,'K mismatch')
        if 'e_floor' in r: need(exactint(r['e_floor']) and r['e_floor']>0,'e_floor')
        if 'e_hor' in r: need(exactint(r['e_hor']) and r['e_hor']>0,'e_hor')
    need(seen==set(range(576)),'canonical integer phase key set incomplete')
    worst=sorted(rows,key=lambda r:(r['max_pass_N'],-r['val_N'],r['phase']))
    need({x['phase'] for x in worst[:10]}=={x['phase'] for x in rows if x['bf_verified']},'wrong top-10 BF set')
    w=worst[0]
    need(w['max_pass_N']+1==expect and w['phase']==bind,'claimed bound/binding discrepancy')
    return {'ledger':name,'rows':len(rows),'reported_LB':expect,'reported_binding_phase':bind,
            'reported_val_N':w['val_N'],'reported_val_N1':w['val_N1'],'split_N':w['split_N'],
            'minimum_reported_horizon_gap':min(gaps),'reported_BF_phases':10,
            'case1_adjacent_scores_present':c1,'coverage_not_recomputed':True}

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();total=0
    for name in EXPECTED:
        files=list(a.root.rglob(name));need(len(files)==1,f'expected one {name}, got {files}')
        result=gate(read(files[0]),name); print(json.dumps(result,sort_keys=True));total+=result['rows']
    print(f'PASS: {total} reported rows; structural only, no independent producer replay or theorem verification')
if __name__=='__main__': main()
