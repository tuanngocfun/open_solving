import itertools as it, json, subprocess, sys, tempfile
from fractions import Fraction as F
from pathlib import Path
source = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(source))
import w94_exp2_lp_farkas_dual_verifier as m
from collections import Counter

def infeasible(a,b):
    lo=hi=None
    for x,y in zip(a,b):
        if x==0:
            if y<0: return True
        elif x>0:
            v=F(y,x)
            hi=v if hi is None else min(hi,v)
        else:
            v=F(y,x)
            lo=v if lo is None else max(lo,v)
    return lo is not None and hi is not None and lo>hi

n=Counter()
for a in it.product(range(-2,3),repeat=2):
  for b in it.product(range(-2,3),repeat=2):
    inst={'period':12,'num_rows':2,'num_cols':1,'sparse_A':[[0,0,a[0]],[1,0,a[1]]],'b':list(b)}
    vc={str(i+1):{'coeffs':{'x':a[i]},'rhs':b[i]} for i in range(2)}
    bad=infeasible(a,b)
    for y in it.product(range(3),repeat=2):
      theory=sum(x*z for x,z in zip(a,y))==0 and sum(x*z for x,z in zip(b,y))<0
      f=m.verify_farkas_certificate(inst,list(y))['status']=='PASS'
      v=m.verify_vipr_subset(vc,[{'id':3,'lincomb':[[1,y[0]],[2,y[1]]]}])['status']=='PASS'
      if f!=theory or v!=theory or (f and not bad): raise RuntimeError((a,b,y,f,v,theory,bad))
      n['Farkas_oracle_cases']+=1;n['VIPR_oracle_cases']+=1;n['accepted_exact_contradictions']+=f
clauses=[[1],[-1],[2],[-2],[1,2],[1,-2],[-1,2],[-1,-2]]
for k in range(1,5):
  for cf in it.combinations(clauses,k):
    sat=any(all(any(tr[abs(l)-1]==(l>0) for l in c) for c in cf) for tr in it.product([False,True],repeat=2))
    db={str(i+1):c for i,c in enumerate(cf)}
    for h in it.permutations(range(1,k+1)):
      r=m.verify_lrat_rup(db,[{'id':k+1,'clause':[],'hints':list(h)}])
      n['LRAT_hint_permutations']+=1
      if sat:
        n['LRAT_satisfiable_probes']+=1
        if r['status']=='PASS': raise RuntimeError((cf,h))
      elif r['status']=='PASS': n['LRAT_valid_empty_derivations']+=1
print(json.dumps(dict(n),sort_keys=True))
def cli(payload):
    with tempfile.TemporaryDirectory() as t:
      p=Path(t)/'artifact.json';p.write_text(json.dumps(payload))
      r=subprocess.run([sys.executable,'-B',str(source/'w94_exp2_lp_farkas_dual_verifier.py'),'--verify',str(p)],capture_output=True,text=True)
      return {'rc':r.returncode,'stdout':r.stdout.strip(),'stderr':r.stderr.strip()[-300:]}
inst={'period':12,'num_rows':2,'num_cols':1,'sparse_A':[[0,0,1],[1,0,-1]],'b':[0,-1]}
base={'kind':'farkas','instance':inst,'dual_y':[1,1]}
print('FARKAS_NO_BINDING',cli(base))
alter=dict(inst,period=999999)
print('FARKAS_SELF_REHASH',cli(dict(base,instance=alter,expected_period=999999,expected_input_hash=m.canonical_instance_hash(alter))))
print('BOOLEAN_PERIOD',cli(dict(base,instance=dict(inst,period=True),expected_period=1)))
print('VIPR_INVALID_SENSE_ACCEPTED',cli({'kind':'vipr','constraints':{'1':{'sense':'>=','coeffs':{'x':1},'rhs':0},'2':{'sense':'>=','coeffs':{'x':-1},'rhs':-1}},'derived_steps':[{'id':3,'lincomb':[[1,1],[2,1]]}]}))
print('VIPR_MISSING_RHS',cli({'kind':'vipr','constraints':{'1':{'coeffs':{'x':1}},'2':{'coeffs':{'x':-1},'rhs':-1}},'derived_steps':[{'id':3,'lincomb':[[1,1],[2,1]]}]}))
print('VIPR_ALIAS_CLAUSE_ID',cli({'kind':'vipr','constraints':{'1':{'coeffs':{'x':1},'rhs':0},'01':{'coeffs':{},'rhs':-1}},'derived_steps':[{'id':3,'lincomb':[[1,1]]}]}))
print('LRAT_INVALID_ZERO',cli({'kind':'lrat','initial_clauses':{'1':[0],'2':[0]},'proof_steps':[{'id':3,'clause':[],'hints':[1,2]}]}))
# Initial boolean True accepted as literal 1 and float 1.0 accepted too.
print('LRAT_BOOL_INITIAL',cli({'kind':'lrat','initial_clauses':{'1':[True],'2':[-1]},'proof_steps':[{'id':3,'clause':[],'hints':[1,2]}]}))
print('LRAT_INVALID_INITIAL_NO_STRUCTURED_FAIL',cli({'kind':'lrat','initial_clauses':{'1':[{}]},'proof_steps':[{'id':3,'clause':[],'hints':[1]}]}))
print('VIPR_INVALID_RATIONAL_NO_STRUCTURED_FAIL',cli({'kind':'vipr','constraints':{'1':{'coeffs':{'x':True},'rhs':-1}},'derived_steps':[{'id':3,'lincomb':[[1,1]]}]}))
