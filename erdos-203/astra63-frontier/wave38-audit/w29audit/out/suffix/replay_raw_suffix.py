#!/usr/bin/env python3
"""Independent odd-only sieve and exact ceil recurrence for W19/W30 suffix.
The wheel multiplier and envelope constants are inherited hypotheses, not proved here.
No optional input files; all constants used in the arithmetic are printed/pinned.
"""
from fractions import Fraction as F
from math import isqrt
import json

S = 10**24
X = 50_000_000
Q = 15187
D = F(20,17)
C = F(11770945995591419762,420616723037386655)
H = F(51,100)
R = F(1700544250009601808535929289507735377530934642848018843574751505131,1726207104121829035978029298918159537654372180562819544805529615884)
WHEEL_1009 = 483746185419315208017331
WHEEL_101 = 509513958059491394227440
EXPECTED_RAW = 3488576563311690604943
EXPECTED_PROD = 3370970502813701229545391214
EXPECTED_REM = 87635537187738978207
EXPECTED_SUFFIX = 93516988932662953481898


def ceil(x):
    return -(-x.numerator//x.denominator)


def up(n,d):
    if n < 0 or d <= 0:
        raise ValueError('nonnegative numerator and positive denominator required')
    return -(-n//d)


def eq(a,b,label):
    if a != b:
        raise RuntimeError(f'{label}: {a} != {b}')


def main():
    # odd-only sieve: index i denotes integer 2i+1; last entry <= X.
    size=(X+1)//2
    odd=bytearray(b'\1')*size
    odd[0]=0
    for p in range(3,isqrt(X)+1,2):
        if odd[p//2]:
            start=p*p//2
            odd[start::p]=b'\0'*((size-start+p-1)//p)
    count=1 # prime 2
    P=S
    raw=0
    raw50=0
    raw60=0
    k=odd.find(1)
    while k != -1:
        p=2*k+1
        count+=1
        if p>=5:
            p2=(p-1)**2
            c=up(P,p2)
            if p>=Q: raw+=c
            if p>=50_000: raw50+=c
            if p>=60_000: raw60+=c
            d=D.denominator*p2
            P=up(P*(d+D.numerator*(3*p-1)),d)
        k=odd.find(1,k+1)
    eq(count,3_001_134,'complete prime count')
    eq(P,EXPECTED_PROD,'Euler product ceil')
    eq(raw,EXPECTED_RAW,'suffix finite sum')
    eq(raw50,1378295643518737682767,'50k cross-check')
    eq(raw60,1191076477121806498973,'60k cross-check')
    if not 11**17 < X*4**17:
        raise RuntimeError('log X >17 certificate failed')
    integral=sum(F(i,17**k) for k,i in enumerate((1,4,12,24,24)))/X
    rem=ceil(P*F(579,577)**4*F(X,X-1)**2*integral)
    eq(rem,EXPECTED_REM,'RS remainder')
    suffix=ceil(C/H*F(WHEEL_1009,S)*(raw+rem)*R)
    baseline=ceil(C/H*F(WHEEL_101,S)*(raw+rem)*R)
    eq(suffix,EXPECTED_SUFFIX,'direct prefix1009 Model B suffix')
    reported=93516988932896622794769
    if suffix>reported:
        raise RuntimeError('reported suffix not conservative')
    print(json.dumps(dict(X=X,Q=Q,prime_count=count,prod_ceil_S=P,raw_sum_S=raw,raw50_S=raw50,raw60_S=raw60,analytic_remainder_S=rem,wheel1009_ceil_S=WHEEL_1009,wheel101_ceil_S=WHEEL_101,transference_R=str(R),C_eff=str(C),charge_den=str(H),prefix101_suffix_S=baseline,prefix1009_suffix_S=suffix,reported_prefix1009_suffix_S=reported,reported_slack_S=reported-suffix,scope='integer replay only; conditional on inherited wheel/envelope and analytic bounds',status='PASS'),indent=2))


if __name__=='__main__': main()
