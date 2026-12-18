from fractions import Fraction as F
from pathlib import Path
import json,re
from odd_suffix import bound

S=10**16
prior_budget=F(439249602288969640313,4723920000000000000000)
extra_base=F(28801619501,743008370688)
old_head,new_head,old_env,new_env=map(int,Path('old_suffix_savings.log').read_text().split())
assert old_head==4421901037768799-4112919158615432
assert old_env==2320848530164370775
t1=bound(old_env);t2=bound(new_env)
assert t1==(654161960222045,2999888821167)
assert t2==(464274975735809,2129095535785)
credit=F(old_head-new_head+sum(t1)-sum(t2),S)
assert credit==F(280297286300883,S)

def entry(f,a):
    finite=re.fullmatch(r'q=(\d+) old=(\d+) new=(\d+) ordered_pairs=(\d+) finite_upper_scaled=(\d+)',f.strip())
    assert finite
    q,o,n,p,c=map(int,finite.groups())
    analytic=json.loads(a)
    assert analytic['q']==q and analytic['alive']==[o,n]
    assert p==n*n+2*n*o
    assert int(analytic['scale'])==10**18
    return q,F(c,S)+F(int(analytic['charged']),10**18)

data=Path('baseline_q5_29.log').read_text().strip().splitlines()
assert len(data)==16
fees=dict(entry(*data[i:i+2]) for i in range(0,len(data),2))
assert list(fees)==[5,7,11,13,17,19,23,29]
assert sum(fees.values())==F(50860568451233224,10**18)
series=[(31,'check_q31_finite.log','q31_analytic_exact.log')]
for q in (37,41,43,47,53,59,61):
    tag=f'deep14_q{q}'+('_D128M' if q>=47 else '')
    series.append((q,tag+'_finite.log',tag+'_an.log'))
for q,fn,an in series:
    p,x=entry(Path(fn).read_text(),Path(an).read_text())
    assert p==q
    fees[q]=x
budgets={q:prior_budget-extra_base+credit-sum(w for p,w in fees.items() if p<=q) for q in fees}
assert budgets[31]==F(79863384369211693135171,2834352000000000000000000)
assert budgets[61]==F(2766551232800473339363,2834352000000000000000000)
if __name__=='__main__':
    print('old-family credit',credit,float(credit))
    for q,b in budgets.items():print(q,'charge',fees[q],'reserve',b,float(b))
