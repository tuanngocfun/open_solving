#!/usr/bin/env python3
"""Pinned final arithmetic extension, never a theorem verifier."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
O=Path(__file__).resolve().parents[1]
S=10**24
PIN={'global_scope/ledger.json': 'f9674ba2732851ec89f30763cab33692fadf7652676e4953796432d06c2026f7', 'q57_frontier/dual.json': '387fa80d3b33407d71a56ebb68094b051370fe5607fdd660abb124dea996d8b2', 'q57_frontier/council/REVIEW.md': 'e8ed2fba702821c5d4fae8f4b6a932c1f320ca7546f16abd93fc1094e8cce121'}
def need(c,m):
    if not c:raise ValueError(m)
for p,h in PIN.items():
    need(hashlib.sha256((O/p).read_bytes()).hexdigest()==h,'pin '+p)
a=json.loads((O/'global_scope/ledger.json').read_text())
b=json.loads((O/'q57_frontier/dual.json').read_text())
ceil=lambda x:-(-x.numerator//x.denominator)
need(a['combined_global_S']==2093402375505586386091600,'pre-q57 total')
need(a['combined_prefix_S']==967822535909296480365373,'pre-q57 prefix')
old=ceil(F(b['prior_total'])*S);new=ceil(F(b['total_exact'])*S)
debit=(F(b['gain_exact'])*S).__floor__()
need(old==492946469420970724022189 and new==485627270384987044179557,'local charge')
need(debit==b['gain_floor24']==7319199035983679842631 and old-new>=debit,'conservative gain')
g=a['combined_global_S']-debit;p=a['combined_prefix_S']-debit
need(g==2086083176469602706248969 and p==960503336873312800522742,'final')
print(json.dumps(dict(scope='CONDITIONAL, inherited positive-envelope and B0b laws',scale=S,pre_q57_global_S=a['combined_global_S'],q57_debit_S=debit,final_global_S=g,final_prefix_S=p,remaining_tail_S=g-p),indent=2))
