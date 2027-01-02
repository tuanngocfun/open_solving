"""Independent W95 fresh-verifier audit.
Usage: python -BO fresh95.py PATH_TO_W95_SOURCE
All false-PASS tests exercise read-only temporary synthetic inputs, no Git changes.
"""
import sys
import json
from pathlib import Path
from fractions import Fraction
from math import gcd, lcm
import subprocess, tempfile

source=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(source))
import w95_fresh_verifier as target

def factors(n):
    ans=[]
    p=2
    while p*p<=n:
        v=0
        while n%p==0:
            n//=p
            v+=1
        if v: ans.append((p,v))
        p+=1
    if n>1: ans.append((n,1))
    return ans

def order(p):
    a=b=1
    for d in range(1,p):
        a=a*2%p;b=b*3%p
        if a==b==1: return d
    raise ValueError("nonunit")

# Small full exact G oracle, trial factoring and iterative modular orders.
# Keep periods bounded to permit completely independent deterministic factoring.
totals={'valid_lt_one':0,'correct_ge_one_reject':0,'unit_g':0,'non_unit':0,'factor_valuation_gt1':0,
        'false_bound_reject':0,'incomplete_reject':0,'order_mutation_reject':0,'duplicate_reject':0,
        'honest_split_bins':0}
for L in range(1,33):
    G=gcd(2**L-1,3**L-1)
    entries=[(p,order(p),v) for p,v in factors(G)]
    m=sum((Fraction(1,d) for p,d,v in entries),Fraction())
    totals['unit_g' if G==1 else 'non_unit']+=1
    if any(v>1 for p,d,v in entries): totals['factor_valuation_gt1']+=1
    got=target.verify_residual_fraction_bound_certified(L,G,entries,[],3,str(m))
    if got['passed']!=(m<1): raise AssertionError((L,G,m,got))
    totals['valid_lt_one' if m<1 else 'correct_ge_one_reject']+=1
    wrong=target.verify_residual_fraction_bound_certified(L,G,entries,[],3,str(m+Fraction(1,999)))
    if wrong['passed']: raise AssertionError(("false_bound",L))
    totals['false_bound_reject']+=1
    if entries:
        for category,bad in (
            ('incomplete_reject',entries[:-1]),
            ('order_mutation_reject',[(entries[0][0],entries[0][1]*2,entries[0][2])]+entries[1:]),
            ('duplicate_reject',entries+[entries[0]]),
        ):
            got=target.verify_residual_fraction_bound_certified(L,G,bad,[],3,str(m))
            if got['passed']: raise AssertionError((category,L,got))
            totals[category]+=1
        bins=[]
        for p,d,v in entries:
            step=lcm(d,2)
            first=1+step*((3-1)//step+1)
            H=p**v
            c=0; prod=1
            while prod*(first+c*step)<=H:
                prod*=first+c*step;c+=1
            if c<1:raise AssertionError(('zero capacity',L,p))
            bins.append(dict(H=H,d=d,c=c,first=first,step=step))
        bm=sum((Fraction(b['c'],b['d']) for b in bins),Fraction())
        got=target.verify_residual_fraction_bound_certified(L,G,[],bins,3,str(bm))
        if got['passed']!=(bm<1):raise AssertionError(('bin',L,G,bm,got))
        totals['honest_split_bins']+=1
print("BOUNDED_ORACLE",json.dumps(totals,sort_keys=True))

for tag,L,G,known,bins,cutoff,bound,kwargs in [
    ('L12_TRUE',12,455,[(5,4,1),(7,6,1),(13,12,1)],[],3,'1/2',{}),
    ('FALSE_UNIT_L12',12,1,[],[],3,'0',{}),
    ('FALSE_UNIT_L55440',55440,1,[],[],3,'0',{}),
    ('TRUNCATED_L12',12,5,[(5,4,1)],[],3,'1/4',{}),
    ('FORGED_GCD_POWER_L12',12,25,[(5,4,2)],[],3,'1/4',{}),
    ('FALSE_UNIT_IGNORES_PARAMS',12,1,[],[],3,'0',{'claimed_tail_str':'999','directional_q':4,'directional_k':22}),
    ('L12_MIXED_ORDER_REJECT',12,455,[(5,4,1)],[dict(H=91,d=12,c=1,first=13,step=12)],5,'1/3',{}),
    ('L12_MASS_REJECT',12,455,[(5,4,1),(7,6,1),(13,12,1)],[],5,'1/4',{}),
    ('L12_CONDITIONAL_CLAIM',12,455,[(5,4,1),(7,6,1),(13,12,1)],[],5,'1/2',{'directional_q':2,'directional_k':1}),
]:
    result=target.verify_residual_fraction_bound_certified(L,G,known,bins,cutoff,bound,**kwargs)
    print(tag,json.dumps(result,sort_keys=True))
    if tag.startswith(('FALSE_UNIT','TRUNCATED','FORGED_GCD','L12_CONDITIONAL')) and not result['passed']:
        raise AssertionError(("expected known vulnerability",tag,result))
    if tag.endswith('_REJECT') and result['passed']:raise AssertionError((tag,result))
print("L12 actual G",gcd(2**12-1,3**12-1))
print("L55440 actual G bits",gcd(2**55440-1,3**55440-1).bit_length())

# Direct finite-grid oracle for conditioning on b even, q=2, k=1.
L=12
points=[(a,b) for a in range(L) for b in range(L) if b%2==0]
masses=[Fraction(sum(pow(2,a,p)*pow(3,b,p)%p==1 for a,b in points),len(points)) for p in (5,7,13)]
print("CONDITIONAL_SUPPORT",len(points),[str(x) for x in masses],"sum",str(sum(masses,Fraction())))

cases={
    'empty':'',
    'comments_only':'# blank\n',
    'duplicate':'12\t455\n12\t455\n',
    'fabricated_wrong_gcd':'55440\t1\n',
    'zero_period_gcd':'0\t0\n',
    'extra_column':'12\t455\tbogus\n',
    'leading_zeros':'00012\t000455\n',
    'unicode_int':'１２\t４５５\n',
    'out_of_order':'13\t1\n12\t455\n',
    'negative':'-12\t455\n',
    'huge':'12\t'+'9'*4500+'\n'
}
with tempfile.TemporaryDirectory() as td:
    for name,raw in cases.items():
        p=Path(td)/'rows.tsv';p.write_text(raw)
        r=subprocess.run([sys.executable,'-BO',str(source/'w95_fresh_verifier.py'),'--check-tsv',str(p)],capture_output=True,text=True)
        report=json.loads(r.stdout)
        print("CLI",name,r.returncode,report['status'],report['code'],report['case_count'],report['actual_replay_run'])
