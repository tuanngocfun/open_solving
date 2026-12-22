"""W21 independent diagnostic: exact conservative common-factor schedule DP.
Conditional on the inherited moment envelopes and fixed anchor law.
Each pair weight has one prior density cap per DISTINCT r in union of support
(not two), as W20A-02 w_odd_bounds, W19A-03 and suffix kernel use.
This allows a universally safe common factor max(1,D'/D0), even for filtered
moments. Grid optimum is for this robust envelope only, not exact DFT objective.
"""
import pathlib,json
from fractions import Fraction as F
S=10**24
D0=F(20,17)
DELTA0=F(3,20)
ROOT=pathlib.Path(__file__).resolve().parents[2]
def read(pattern):
 p=list(ROOT.glob(pattern))
 if len(p)!=1: raise ValueError((pattern,len(p)))
 return json.loads(p[0].read_text())
def require(c,msg):
 if not c: raise ValueError(msg)
def scarf(mu,m2,d):
 if not m2 or mu==0:return F(0)
 if mu is not None and mu<=m2/(2*d):
  return (mu-d*mu*mu/m2)/(1-d)
 return m2/(4*d*(1-d))
def up(x,scale=S):return (x.numerator*scale+x.denominator-1)//x.denominator
def show(x):return str(up(x,10**6)/10**6)
def load_rows():
 out=[]
 def add(rows,mu,m2,stg):
  for row in rows:
   out.append((int(row['q']),F(int(row[mu]),S) if mu else None,F(int(row[m2]),S),F(int(row[stg]),S)))
 a=read('w20/W20A-02*/*json');add(a['rows'],'mu_unif_hi_ceil_S','q_d2p_d4all_hi_S','stg_w20_scf_unif_ceil_S')
 a=read('w20/W20A-03*/*json');add(a['rows'],'mu_maxrho_hi_S','q_d2d4d6_hi_S','stg_d2d4d6_ratscarf_maxrho_hi_S')
 a=read('w20/W20A-04*/*json');add(a['rows'],'mu_hi_S','q_d2d4_hi_S','stg_d2d4_ratscarf_hi_S')
 a=read('w19/W19A-03/*json');add(a['rows_500_2000'],None,'q_pos_gcd_dir_hi_S','stg_pos_gcd_dir_hi_S')
 a=read('w19/W19A-04/*json');add(a['rows_2000_15187'],None,'q_final_hi_S','stg_fin_hi_S')
 out.sort()
 import math
 require([r[0] for r in out]==[q for q in range(29,15187) if all(q%d for d in range(2,math.isqrt(q)+1))],'Prime coverage')
 return out
def solve(rows,suffix,power,grid):
 # S-grid upper ceiling at each backward step keeps denominators bounded.
 # All arithmetic exact; optimum of rounded-up recurrence.
 V=up(suffix); schedule=[]
 for q,mu,m2,old in reversed(rows):
  best=None
  for d in grid:
   h=max(F(1),(F(1)/(1-d)/D0)**power)
   c=min(old,scarf(mu,m2,d)) if d==DELTA0 else scarf(mu,m2,d)
   v=up(c+h*F(V,S))
   cand=(v,d)
   if best is None or cand<best:best=cand
  V,d=best;schedule.append((q,str(d)))
 return F(V,S),sorted(schedule)
def main():
 rows=load_rows();sh=read('w19/W19A-08/*json')['cutoffs']['M=385']['101']['cutoff_lt_0_10']['val_at_q0_ceil_1e12'];suffix=F(int(sh),10**12)
 h1=read('w19/W19A-05/*json')['certified_all_offset_5group_lp']['table'];h1=next(F(x['best_all_offset_cert_exact']) for x in h1 if x['delta']=='3/20')
 h2=F(int(read('w20/W20A-01*/*json')['totals_q11_23']['d2d4_all_rat_scarf_hi_S']),S)
 old=h1+h2+suffix+sum(r[3] for r in rows)
 print('BASELINE',show(old),len(rows))
 report={'scope':'conditional robust grid schedule, not global DFT re-evaluation','baseline':str(old),'power':{}}
 grid=[F(k,200) for k in range(1,101)]
 for power in [1,2]:
  v,sch=solve(rows,suffix,power,grid);tot=h1+h2+v
  changes=[(q,d) for q,d in sch if F(d)!=DELTA0]
  report['power'][str(power)]={'total_hi':str(tot),'total_ceil6':show(tot),'delta_schedules':dict(sch),'changed_count':len(changes),'changed':changes}
  print('POWER',power,'score',show(tot),'changes',len(changes),changes[:20])
 (pathlib.Path(__file__).parent/'robust_schedule_results.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
