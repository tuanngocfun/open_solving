#!/usr/bin/env python3
"""Sum single-prime analytic cross-tail deductions for distinct genuine head endpoints."""
from pathlib import Path
from fractions import Fraction as F
from subprocess import run
import json,sys
S=10**24
PARTNERS=((59,58),(233,232),(349,348),(523,522),(1103,551),(929,928),(2089,1044),(1277,1276),(1451,1450),(1567,1566))
Q=29; ELL=13; U=400_000_000
path=Path(__file__).with_name('analytic_single_partner.py')
def need(x,msg):
 if not x: raise RuntimeError(msg)
def invoke(p,e,cap=None):
 args=[sys.executable,'-B','-O',str(path),str(Q),str(p),str(e),str(ELL),str(U)]
 if cap is not None:args.append(str(cap))
 return json.loads(run(args,check=True,capture_output=True,text=True).stdout)
need(len({p for p,e in PARTNERS})==len(PARTNERS),'duplicate head partner')
need(all(e<=100_000_000 for p,e in PARTNERS),'not genuine-head range')
A=F(3*Q,20);n=max(A.numerator//A.denominator+1,2*A.numerator//A.denominator); C=(n-A)/(Q*F(17,20)*(n*(n-1)//2))
rows=[]
for p,e in PARTNERS:
 row=invoke(p,e); need(row['q']==Q and row['ell']==ELL and row['U']==U and row['partner_prime']==p and row['partner_order']==e and row['cap_test'] is None,'mismatched invocation')
 total,finite,tail=map(F,(row['mass_total'],row['finite_debit'],row['tail_mass']));need(total-finite==tail>=0,'mass accounting')
 need(row['ordered_mass_floor_S']==int(2*S*tail) and row['charge_floor_S']==int(S*C*Q*Q*tail),'floor mismatch')
 rows.append(row)
 print(f'partner={p} e={e} correction={row["charge_floor_S"]}/S',file=sys.stderr,flush=True)
# independent capped-convolution parity on first and a high-support partner.
parity=[]
for p,e in (PARTNERS[0],PARTNERS[4],PARTNERS[-1]):
 r=invoke(p,e,2);need(r['cap_test']==2 and F(r['tail_mass'])==0,'capped direct parity mismatch');parity.append({'partner_prime':p,'partner_order':e,'n_finite_selected':r['n_finite_selected'],'tail_mass':r['tail_mass']})
res={'q':Q,'ell':ELL,'U':U,'scale_S':S,'partners':rows,'parity':parity,'sum_charge_floor_S':sum(r['charge_floor_S'] for r in rows),'sum_ordered_mass_floor_S':sum(r['ordered_mass_floor_S'] for r in rows),'sum_exact_charge_floor_S':int(S*C*Q*Q*sum(F(r['tail_mass']) for r in rows)), 'scope':'conditional inherited Model B generic positive partner envelope; only pairs touching one selected distinct genuine head and one generic row e>U; replace (do not add to) p=59 single-partner pilot'}
print(json.dumps(res,indent=2))
