#!/usr/bin/env python3
"""Pinned arithmetic consumer: pins from independently observed audit outputs.
Byte integrity and exact arithmetic only; does NOT prove inherited bounds.
"""
import hashlib,json,sys
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
PIN={
'src/ledger/wave32_tiered_ledger.json':'863c0c9c450e5993be35667e333fd024e59ecd031e803b389ed65da3270e8061',
'out/delta/ledger_grid.json':'a9684b4e84cd975788fa52284702c163caf64926acc762feae4b4a88467618e4',
'out/core_lp/certificate.json':'425498a51cdb55549d4edf504083928e96afbade4ea9c15bc94f68c1d4042051',
'out/midregen/summary.json':'b6a0d80d34b71ec88b9d839518bd3f1ed604433fec8b4e0b051e628722d6d064',
'out/sieve_release/summary_exact_floors.json':'db6d92c856d718022c062c45c0ecfe7a950ac9a08c604d3b11f40bc6328209a4',
'out/q23lp/best_certificate.json':'3d2968199552da2736b1f9f2718a77e7a549464ddcc3f5d0839939f4e1e2dc8a',
'out/q23lp/residual.json':'0e216dc6a7d89831239b750739acbddf75d51a52cf87befcaae797f2d57e569c'}
S=10**24
BASE=2323833265210098180870209; PREFIX=988474967898664818109913
def need(b,m):
 if not b:raise ValueError(m)
def pairs(kv):
 d={}
 for k,v in kv:
  need(k not in d,'duplicate key '+k);d[k]=v
 return d
def reject_constant(v):raise ValueError('nonfinite JSON constant '+v)
def auth(root,k):
 raw=(root/k).read_bytes()
 need(hashlib.sha256(raw).hexdigest()==PIN[k],'wrong source digest '+k)
 return json.loads(raw,object_pairs_hook=pairs,parse_constant=reject_constant)
def ceil(x):return -(-x.numerator//x.denominator)
def prime(n):return n>1 and all(n%p for p in range(2,isqrt(n)+1))
def main(root):
 w,g,c,m,s,h,r=(auth(root,k) for k in PIN)
 need(w['scale_S']==str(S) and w['w29_30_audited_baseline']=={'prefix_q_le_97_S':str(PREFIX),'global_S':str(BASE)},'baseline')
 need(g['Q0']==211 and g['delta_suffix']=='1/4','schedule domain')
 rows=g['rows']
 need([a['q'] for a in rows]==[q for q in range(211,15187) if prime(q)],'row bijection')
 for a in rows:
  need(0<=ceil(F(a['old_stage_S'])/F(a['old_charge']))-a['old_moment_S']<=1,'old rounding range')
  need(ceil(F(a['old_moment_S']+a['positive_increment_S'])*F(a['new_charge']))==a['new_stage_S'],'new ceiling')
  need(a['positive_increment_S']>=0,'increment sign')
 for output,key in [('oldstage','old_stage_S'),('newstage','new_stage_S'),('positive_increment','positive_increment_S')]:
  need(sum(a[key] for a in rows)==g[output],output)
 sched=BASE-g['oldstage']-g['old_suffix']+g['newstage']+g['new_suffix']
 need(sched==g['global_conditional'] and sched-BASE==g['change'],'schedule total')
 need(c['q']==11 and ceil(F(c['objective_exact'])*S)==c['objective_S'],'q11 core arithmetic')
 need(c['objective_S']+c['residual_S']==c['total_S'],'q11 sum')
 d11=c['old_S']-c['total_S'];need(d11==c['saving_S'] and d11>=0,'q11 debit')
 need(m['stages']==m['census_matches']==m['survivor_hash_matches']==21,'mid count')
 mid=m['combined_row_floors'];need(mid==m['separate_D_floors']+m['separate_mix_deep_floors']+m['rounding_extra'],'mid sum')
 need([a['q'] for a in s]==[29,31,37,41],'sieve q ids')
 for a in s:
  need(a['n']==len(a['rows'])==len(set(b['p'] for b in a['rows']))==10,'sieve partners')
  need(a['sum_floor']==sum(b['floor'] for b in a['rows']),'sieve floors')
  need(a['sum_ell13']==sum(b['ell13'] for b in a['rows']),'old sieve floors')
 sv=sum(a['sum_floor'] for a in s)-s[0]['sum_ell13']
 need(s[0]['sum_ell13']==5449350720198247656,'old single divisor')
 need(h['m2_S']==r['m2_upper_S']==r['tail_S']+r['off_S']+r['diag_S'],'q23 m2')
 need(h['core_S']==ceil(F(h['core_exact'])*S) and h['residual_S']==ceil(F(h['residual_exact'])*S),'q23 ceiling')
 need(h['total_S']==h['core_S']+h['residual_S'],'q23 sum')
 d23=52950476108273832068330-h['total_S'];need(d23==h['saving_S'],'q23 debit')
 p=PREFIX-d11-sv; total=sched-d11-sv-mid
 print(json.dumps(dict(scale=S,status='CONDITIONAL ONLY; source arithmetic, not theorem',schedule=sched,q11_debit=d11,sieve_net=sv,mid_debit=mid,prefix_without_q23=p,global_without_q23=total,q23_candidate_debit=d23,prefix_if_q23_council_passes=p-d23,global_if_q23_council_passes=total-d23),indent=2))
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2])
