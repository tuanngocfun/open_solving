#!/usr/bin/env python3
# Stdlib only. Recompute candidate constraints and state objective via exact replay.
from pathlib import Path
from fractions import Fraction as F
import json,sys
path=Path(__file__).with_name('tighten.py')
exec(compile(path.read_text().split("if '--solve' in sys.argv:")[0],str(path),'exec'))
cert=json.loads(Path(__file__).with_name('dual.json').read_text())
d=F(cert['delta']);need(d==F(3,20),'wrong delta')
y=list(map(F,cert['dual_exact']))
B=[ETA]+eqB+list(map(F,K['b_ub_exact']))+[ETA*x for x in cb]
need(len(y)==len(B)==195 and all(z>=0 for z in y[7:]),'dual signs/length')
specs=[(s,1) for s in eq]+K['ub_specs']
minslack=None
for u,a in zip(st,tight):
    dead=sum(yj*sgn*occupancy_term(u,s) for yj,(s,sgn) in zip(y[1:140],specs) if yj)
    live=dead+y[0]+sum(yj*occupancy_term(u,s) for yj,s in zip(y[140:],cs) if yj)
    slack=min(dead,live-max(F(0),(a-d)/(1-d))/ETA)
    minslack=slack if minslack is None else min(minslack,slack)
need(minslack>=0,'dual invalid')
raw=sum(x*b for x,b in zip(y,B)); total=min(F(1),raw+extra/(1-d))
old=F(J['part3_tightened_lp_sweep']['table'][0]['rhomap_ON']['total_exact'])
need(raw==F(cert['dual_obj_exact']) and total==F(cert['total_exact']) and old==F(cert['prior_total']) and old-total==F(cert['gain_exact']),'certificate arithmetic')
ceil=-(-total.numerator*10**24//total.denominator)
need(ceil==cert['total_ceil24'],'ceiling')
need((old-total).numerator*10**24//(old-total).denominator==cert['gain_floor24'],'gain floor')
print('PASS',2*len(st),'exact columns','minslack',minslack,'total_ceil24',ceil,'safe_gain_floor24',cert['gain_floor24'])
