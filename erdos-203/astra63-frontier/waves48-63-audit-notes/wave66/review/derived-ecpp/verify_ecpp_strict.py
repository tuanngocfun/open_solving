#!/usr/bin/env python3
"""Pinned Row23 ECPP proof. Independent strict left-to-right affine checker."""
import copy
import json
import math
from pathlib import Path
import re
import sys

TARGET=47778793478006777540502046835048230771302701319397758720141735312106947883646058230748370405945947271759064996758550008333829614524697010778904141971273846599758698683060939

def need(ok,msg):
    if not ok: raise ValueError(msg)

def num(x):
    need(type(x) is str and re.fullmatch(r'0|-?[1-9][0-9]*',x) is not None,'noncanonical integer string')
    return int(x)

def unique_pairs(pairs):
    d={}
    for k,v in pairs:
        need(k not in d,'duplicate JSON key')
        d[k]=v
    return d

def add(P,Q,a,n):
    if P is None:return Q
    if Q is None:return P
    x,y=P; z,w=Q
    if x==z:
        if (y+w)%n==0:return None
        need(y==w,'equal x with mixed signs: nonuniform reduction')
        den=2*y; num=3*x*x+a
    else:
        den=z-x; num=w-y
    need(math.gcd(den,n)==1,'nonunit denominator')
    l=num*pow(den,-1,n)%n
    u=(l*l-x-z)%n
    return u,(l*(x-u)-y)%n

def mul(k,P,a,n):
    need(k>=0,'negative scalar')
    Q=None
    for bit in bin(k)[2:]:
        Q=add(Q,Q,a,n)
        if bit=='1':Q=add(Q,P,a,n)
    return Q

def mr64(n):
    need(2<=n<1<<64,'terminal range')
    if n==2:return True
    if n%2==0:return False
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        if a%n==0:continue
        x=pow(a,d,n)
        if x==1 or x==n-1:continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

def verify(c):
    need(num(c['prime_decimal'])==TARGET and c['target_row']==23 and c['tuple']==[8,11,12,5],'wrong target')
    need(type(c['steps']) is list and len(c['steps'])==c['step_count']==23,'step count')
    need(c['digits']==len(str(TARGET)) and c['bit_length']==TARGET.bit_length(),'metadata')
    e=TARGET; gaps=[]
    for st in c['steps']:
        need(set(st)=={'type','N','t','s','a','P'} and st['type']=='ecpp','step schema')
        n,t,s,a=map(num,(st['N'],st['t'],st['s'],st['a']))
        need(type(st['P']) is list and len(st['P'])==2,'point schema')
        px,py=map(num,st['P'])
        need(n==e and math.gcd(n,6)==1 and n>3 and s>0,'chain')
        need(0<=a<n and 0<=px<n and 0<=py<n,'noncanonical field representative')
        m=n+1-t; q,rem=divmod(m,s)
        need(m>0 and not rem and 1<q<n,'strict decreasing chain')
        fourth=math.isqrt(math.isqrt(n)); ce=fourth+(fourth**4!=n)
        need(q>(ce+1)**2,'conservative Hasse bound')
        b=(py*py-px**3-a*px)%n
        need(math.gcd(4*a**3+27*b*b,n)==1,'singular curve')
        Q=mul(s,(px,py),a,n)
        need(Q is not None and mul(q,Q,a,n) is None,'point order')
        gaps.append(q-(ce+1)**2);e=q
    need(mr64(e),'base prime')
    return e,min(gaps)

def rejected(fn):
    try:fn()
    except (ValueError,KeyError,TypeError):return True
    return False

def main():
    c=json.loads(Path(sys.argv[1]).read_text(),object_pairs_hook=unique_pairs)
    e,gap=verify(c)
    print(f'PASS strict independent 23-link ECPP; terminal={e}; minimum conservative Hasse gap={gap}')
    need(rejected(lambda:add((0,1),(0,6),1,35)),'mixed-sign composite regression')
    need(add((0,1),(0,6),1,7) is None,'mod-7 inverse regression')
    need(rejected(lambda:mul(130,(1,2),0,35)),'reachable mixed-sign scalar regression')
    variants=[]
    for name in ('a','t','s'):
        d=copy.deepcopy(c); d['steps'][0][name]=str(num(d['steps'][0][name])+1);variants.append(d)
    d=copy.deepcopy(c);d['prime_decimal']='35';variants.append(d)
    d=copy.deepcopy(c);d['steps'].pop();variants.append(d)
    d=copy.deepcopy(c);d['steps'][0]['P'][0]=str(num(d['steps'][0]['P'][0])+1);variants.append(d)
    need(all(rejected(lambda d=d:verify(d)) for d in variants),'negative mutation accepted')
    print('PASS mixed-sign, mod-7 and reachable scalar regressions; 6/6 certificate mutations rejected')

if __name__=='__main__':main()
