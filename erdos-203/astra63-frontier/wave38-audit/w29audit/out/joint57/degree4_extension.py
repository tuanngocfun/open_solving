from pathlib import Path
# Same proof as verify_q57.py, plus conditional degree-4 moments. Solver only proposes a dual;
# all columns are then checked by exact arithmetic.
exec(Path(__file__).with_name('verify_q57.py').read_text().split("table=J['part3_tightened_lp_sweep']['table'];")[0])
import numpy as np
from scipy.optimize import linprog
cs4=[]
for choices in combinations_with_replacement(range(5),4):
 spec=tuple(choices.count(i) for i in range(5))
 if all(n<=len(grp) for n,grp in zip(spec,grps)):cs4.append(spec)
cb4=[sum(moments(g)[1] for g in row_subsets(spec)) for spec in cs4]
print('degree4 conditional exact',len(cs4),'specs',flush=True)
csall=cs+cs4; B=[ETA]+eqB+list(map(F,K['b_ub_exact']))+[ETA*x for x in cb+cb4]; E=7
specs=[(x,1) for x in eq]+K['ub_specs'];V=len(B)
d=F(3,20); G=[max(F(0),(a-d)/(1-d))/ETA for a in alpha]+[F(0)]*len(st)
rows_live=[];rows_dead=[]
for u in st:
 un=[sgn*occupancy_term(u,s) for s,sgn in specs]
 cn=[occupancy_term(u,s) for s in csall]
 rows_live.append([1]+un+cn);rows_dead.append([0]+un+[0]*len(csall))
rows=rows_live+rows_dead; A=np.array(rows,dtype=np.float64);gf=np.array([float(g) for g in G]);bf=np.array([float(b) for b in B])
active=set(np.linspace(0,len(rows)-1,300,dtype=int)); active|={i for i in range(len(rows)) if sum(st[i%len(st)])<=2}
for it in range(120):
 ids=sorted(active)
 sol=linprog(bf,A_ub=-A[ids],b_ub=-gf[ids],bounds=[(None,None)]*E+[(0,None)]*(V-E),method='highs-ds')
 need(sol.success,sol.message)
 slacks=A@sol.x-gf
 if slacks.min()>=-1e-9:break
 bad=np.where(slacks<-1e-9)[0];active.update(map(int,bad[np.argsort(slacks[bad])[:100]]))
else:raise RuntimeError('cutting plane budget')
S=10**12
y=[F(round(float(v)*S),S) if i<E else F(max(0,round(float(v)*S)),S) for i,v in enumerate(sol.x)]
vals=[sum(F(a)*v for a,v in zip(rr,y) if a and v) for rr in rows]
shift=max(F(0),max(g-v for g,v in zip(G,vals))); y[1]+=shift
need(all(v>=0 for v in y[E:]),'negative multiplier')
minslack=min(sum(F(a)*v for a,v in zip(rr,y) if a and v)-g for rr,g in zip(rows,G));need(minslack>=0,'infeasible exact')
raw=sum(a*b for a,b in zip(y,B));total=min(F(1),raw+extra/(1-d));old=F(J['part3_tightened_lp_sweep']['table'][0]['rhomap_ON']['total_exact'])
res={'scope':'conditional inherited q5/7 block, delta=3/20', 'delta':str(d),'conditional_degree4_specs':cs4,'conditional_degree4_B':[str(x) for x in cb4],'dual_exact':[str(x) for x in y],'dual_obj_exact':str(raw),'min_slack_exact':str(minslack),'verified_columns':len(rows),'total_exact':str(total),'prior_total':str(old),'gain_exact':str(old-total),'total_ceil24':-(-total.numerator*10**24//total.denominator),'gain_floor24':(old-total).numerator*10**24//(old-total).denominator}
Path(__file__).with_name('degree4_extension.json').write_text(json.dumps(res,indent=2)+'\n')
print('degree4 total ceil24',res['total_ceil24'],'gain floor24',res['gain_floor24'],'verified',res['verified_columns'],flush=True)
