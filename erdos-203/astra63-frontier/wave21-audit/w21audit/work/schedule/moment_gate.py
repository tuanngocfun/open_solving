"""Exact arithmetic checks for W21T-01 corrected scope and third-moment targets."""
import pathlib,json
from fractions import Fraction as F
root=pathlib.Path(__file__).resolve().parents[2]
p=next(root.glob('w20/W20A-02*/*json'))
rows=json.loads(p.read_text())['rows'];S=10**24;delta=F(3,20)
def need(c,m):
 if not c: raise ValueError(m)
def report_num(f): return {"exact":str(f),"decimal":float(f)}
out=[]
for row in rows:
 q=row['q']
 u=F(int(row['mu_unif_hi_ceil_S']),S);v=F(int(row['q_d2p_d4all_hi_S']),S)
 m=min(u,v/(2*delta));x=v/m
 # For these rows, verify all extremizers for two upper moments admissible on [0,1].
 feasible=(0<x<=1 and 0<m/x<=1 and x>delta)
 B=(m-delta*m*m/v)/(1-delta)
 if feasible:
  need(m/x*(x-delta)/(1-delta)==B,'extremizer charge mismatch')
  need(m/x*x<=u and m/x*x*x==v,'extremizer moment mismatch')
 out.append({'q':q,'mu_hi':report_num(u),'m2_hi':report_num(v),'two_moment_upper':report_num(B),'extremizer_feasible':feasible,'atom':report_num(x),'atom_mass':report_num(m/x),'m3_threshold':report_num(v*v/m),'m3_over_m2_threshold':report_num(x),'simple_cubic_threshold':str(27*delta/16)})
# counterexample: tight upper M3 instead of arbitrary chosen slack; mu fixed
mu=F(1,5);M2=F(1,5);M3=F(1,20);actual= [(F(2,5),F(1,2)),(F(3,5),F(0))]
need(sum(p*x for p,x in actual)==mu,'first');need(sum(p*x*x for p,x in actual)==F(1,10),'second');need(sum(p*x**3 for p,x in actual)==M3,'third')
# E X² <= sqrt(mu*M3)=1/10, E X>0 >= mu²/(1/10)=2/5, vs old 1/5
need(mu*M3==F(1,100),'cauchy')
# variance degeneracy defeats exact moment claim
# E X=1, E X²=1 forces X=1 a.s.; E X³=2 impossible despite naive Hankel determinants nonnegative.
outp=pathlib.Path(__file__).parent/'moment_gate_results.json';outp.write_text(json.dumps({'rows':out,'two_moment_atoms_feasible':sum(r['extremizer_feasible'] for r in out),'counterexample':{'mu':'1/5','M2':'1/5','M3':'1/20','old_support_bound':'1/5','improved_support_bound':'2/5'},'hankel_degenerate_counterexample':{'mu':1,'m2':1,'m3':2}},indent=2))
print('All tested Heavy-16 two-moment maximizers feasible on [0,1]:',sum(r['extremizer_feasible'] for r in out),'/',len(out))
for r in out:
 if r['q'] in [29,31,37,59,97]:print('q',r['q'],'critical M3/M2',r['atom']['decimal'],'M3 threshold',r['m3_threshold']['decimal'])
