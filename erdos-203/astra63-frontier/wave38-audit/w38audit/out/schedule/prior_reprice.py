#!/usr/bin/env python3
"""Conditional positive-envelope repricing; no bare asserts, integer/Fraction only.

For q>=Q0>=2003, changed factors lie strictly beyond fixed wheel prefix 1009.
Let K_D(a,b)=base(a,b)*prod_{r|lcm(a,b),r<q}D_r, with base>=0 independent D.
Increasing D preserves positivity, and for any fixed retained pair envelope whose
weights are bounded by K_D, the increase is <= raw difference on all pairs.
Apply unchanged wheel-prefix bound conditioned on suffix support; all changed
factors lie outside that prefix. This is conditional on inherited W24 static
pair moment and W19A08 universal wheel bound, not independent producer replay.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,sys

S=10**24
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
P24=ROOT/'w28audit/bundles/wave24'
if (HERE/'inputs').is_dir(): P24=HERE/'inputs'
S9_PATH=HERE/'inputs/w30_s9_cross_upper_tighten_results.json'
if not S9_PATH.is_file(): S9_PATH=ROOT/'w29audit/out/cross_replay/w30_s9_cross_upper_tighten_results.json'
WHEEL=F(483746185419315208017331,S)
WHEEL101=F(509513958059491394227440,S)
CEFF=F(11770945995591419762,420616723037386655)
R=F(1700544250009601808535929289507735377530934642848018843574751505131,1726207104121829035978029298918159537654372180562819544805529615884)
D0=F(20,17)
DOLD=F(3,20)
OLD_SUFFIX=93516988932662953481898
GLOBAL=2323833265210098180870209
END=15187

def ceil(x):return -(-x.numerator//x.denominator)
def floor(x):return x.numerator//x.denominator
def req(b,m):
    if not b: raise RuntimeError(m)
def primes(n):
    a=bytearray(b'\1')*((n+1)//2);a[0]=0
    for p in range(3,isqrt(n)+1,2):
        if a[p//2]:
            k=p*p//2;a[k::p]=b'\0'*((len(a)-k+p-1)//p)
    yield 2
    k=a.find(1)
    while k>=0:
        yield 2*k+1
        k=a.find(1,k+1)
def factor(p,D):return 1+D*F(3*p-1,(p-1)**2)
def load_rows():
    a=json.loads((P24/'w24c01_head_dft_2000_6000_results.json').read_text())['rows_2000_6000']
    b=json.loads((P24/'w24c02_head_dft_6000_15187_results.json').read_text())['rows_6000_15187']
    rows={r['q']:(int(r['modelb_q_final_hi_S']),int(r['modelb_stg_fin_hi_S'])) for r in a}
    rows.update({r['q']:(int(r['w24c02_q_final_hi_S']),int(r['w24c02_stg_fin_hi_S'])) for r in b})
    req(len(rows)==1469,'row count')
    req(sum(v[1] for v in rows.values())==256530600160071372519178,'row sum')
    req(all(ceil(F(m)*F(100,51))==v for m,v in rows.values()),'stage scaling')
    return rows

def C2_stage(q,d):
    a=q*d
    n=max(2,int(2*a))
    # max_n (n-a)/(q(1-d) Choose(n,2)), multiplied by q²/2.
    return (n-a)*q/(2*(1-d)*F(n*(n-1),2))
def old_charge(q):
    return C2_stage(q,DOLD) if q<500 else F(100,51)
def new_charge(q,d):
    return C2_stage(q,d) if q<500 else 1/(4*d*(1-d))
def load_mid_rows(rows):
    j=json.loads(S9_PATH.read_text())
    fix={257:7808503971198671319505,317:6496919937694606595376,389:5357180857703250679249}
    old={int(r['q']):int(r['new_raw_S']) for r in j['rows_w27b04']}
    old.update({r['q']:fix.get(r['q'],int(r['sel_30_cross_S'])) for r in j['rows_w28c']})
    req(sum(old.values())==307157455201991108849821,'repaired q211..499 sum')
    old.update({r['q']:int(r['new_sel_S']) for r in j['rows_w24a03']})
    req(sum(old.values())==724226959082981847998134,'repaired q211..1999 sum')
    for q,u in old.items():
        # Upper bound old moment from outward-rounded old-stage bound.
        rows[q]=(ceil(F(u)/old_charge(q)),u)
    return rows

def run(Q0,delta,dsuf,rows,detail=False):
    # Stage charge exactly BBMST continuous coefficient (not integer A_coeff) as in W24.
    # q-local coefficient uses delta_q; predecessor distortion only for r<q.
    req(Q0>=211,'fixed prefix wheel compatibility')
    wheel=WHEEL if Q0>=2003 else WHEEL101
    ds3=delta if isinstance(delta,tuple) else (delta,delta,delta)
    req(all(DOLD<=d<F(1,2) for d in ds3),'head delta domain')
    req(DOLD<=dsuf<=F(1,4),'RS exponent domain')
    oldlo=newhi=S
    oldstage=newstage=inc=0
    raw_suf=0
    data=[]
    ns,ds=(1/(1-dsuf)).numerator,(1/(1-dsuf)).denominator
    for q in primes(50_000_000):
        if q<5:continue
        if q<END:
            d=ds3[0 if q<500 else 1 if q<2000 else 2]
            if q>=Q0:
                m,old=rows[q]
                # Ceiling encloses the *unfiltered* raw predecessor increment,
                # with fixed prefix wheel factor. Pooled5/7 gain not assumed here.
                increment=ceil(CEFF*wheel*F(newhi-oldlo,(q-1)**2))
                revised=ceil(F(m+increment)*new_charge(q,d))
                oldstage+=old;newstage+=revised;inc+=increment
                if detail:data.append(dict(q=q,old_stage_S=old,old_moment_S=m,old_charge=str(old_charge(q)),new_charge=str(new_charge(q,d)),old_product_lower_S=oldlo,new_product_upper_S=newhi,positive_increment_S=increment,new_stage_S=revised))
            dr=DOLD if q<Q0 else d
            oldlo=floor(oldlo*factor(q,D0))
            newhi=ceil(newhi*factor(q,1/(1-dr)))
        else:
            p2=(q-1)**2
            raw_suf+=(newhi+p2-1)//p2
            den=ds*p2
            newhi=(newhi*(den+ns*(3*q-1))+den-1)//den
    X=50_000_000
    req(11**17<X*4**17,'log X>17')
    integral=sum(F(i,17**k) for k,i in enumerate((1,4,12,24,24)))/X
    remainder=ceil(newhi*F(579,577)**4*F(X,X-1)**2*integral)
    suffix=ceil(CEFF*wheel*R*F(raw_suf+remainder)/(4*dsuf*(1-dsuf)))
    total=GLOBAL-oldstage-OLD_SUFFIX+newstage+suffix
    result=dict(Q0=Q0,delta=[str(d) for d in ds3] if isinstance(delta,tuple) else str(delta),delta_suffix=str(dsuf),oldstage=oldstage,newstage=newstage,positive_increment=inc,old_suffix=OLD_SUFFIX,new_suffix=suffix,global_conditional=total,change=total-GLOBAL,raw_suffix=raw_suf,remainder=remainder)
    if detail:result["rows"]=data
    return result

if __name__=='__main__':
    rows=load_mid_rows(load_rows())
    if sys.argv[1:]==['--ledger-grid']:
        print(json.dumps(run(211,(F(9,40),F(11,40),F(13,40)),F(1,4),rows,detail=True),indent=2));sys.exit(0)
    if sys.argv[1:]==['--ledger211']:
        print(json.dumps(run(211,F(1,4),F(1,4),rows,detail=True),indent=2));sys.exit(0)
    for Q0,d,ds in [(2003,F(3,10),F(1,4)),(2003,F(1,4),F(1,4)),(2003,F(3,10),DOLD),(15187,DOLD,F(1,4)),(15187,DOLD,F(1,5)),(211,F(1,4),F(1,4)),(503,F(1,4),F(1,4)),(211,F(1,5),F(1,4))]:
        print(json.dumps(run(Q0,d,ds,rows)),flush=True)
