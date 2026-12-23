#!/usr/bin/env python3
from pathlib import Path
from fractions import Fraction as F
import json,runpy,subprocess
H=Path(__file__).resolve().parent
archived=json.loads((H/'refinement_fast.json').read_text())
D=json.loads((H/'dual_fast.json').read_text())
subprocess.run(['g++','-O3','-std=c++17',str(H/'profiles.cpp'),'-o',str(H/'profiles')],check=True)
gl=runpy.run_path(str(H/'refine_fast.py'))
def need(c,m):
 if not c:raise ValueError(m)
need(json.loads((H/'refinement_fast.json').read_text())==archived,'archived profile mismatch')
a=gl['tight'];st=gl['st'];eta=gl['ETA'];eqB=gl['eqB'];eq=gl['eq'];cb=gl['cb'];cs=gl['cs'];K=gl['K'];extra=gl['extra']
mom=gl['occupancy_term']
B=[eta]+eqB+list(map(F,K['b_ub_exact']))+[eta*x for x in cb]
specs=[(x,1) for x in eq]+K['ub_specs']
d=F(D['delta']);y=list(map(F,D['dual_exact']))
need(len(y)==len(B)==195 and all(x>=0 for x in y[7:]),'dual signs')
mn=None
for u,v in zip(st,a):
 dead=sum(yj*sgn*mom(u,s) for yj,(s,sgn) in zip(y[1:140],specs) if yj)
 live=dead+y[0]+sum(yj*mom(u,s) for yj,s in zip(y[140:],cs) if yj)
 gap=min(dead,live-max(F(0),(v-d)/(1-d))/eta)
 mn=gap if mn is None else min(mn,gap)
need(mn>=0 and mn==F(D['min_slack_exact']),'dual slack')
raw=sum(x*b for x,b in zip(y,B));total=min(F(1),raw+extra/(1-d))
old=F(json.loads((H.parents[2]/'w32audit/out/q57_frontier/dual.json').read_text())['total_exact'])
need(raw==F(D['dual_obj_exact']) and total==F(D['total_exact']) and old==F(D['prior_total']),'dual objective')
gain=old-total
need(-(-total.numerator*10**24//total.denominator)==D['total_ceil24'],'ceil')
need(gain.numerator*10**24//gain.denominator==D['gain_floor24'],'floor')
need(D['total_ceil24']==480823850855173426192699 and D['gain_floor24']==4803419529813617986858,'expected')
print('Exact profile replay and 16128 rational dual columns PASS',mn)
print('New conditional ceiling',D['total_ceil24'],'net debit floor',D['gain_floor24'])
