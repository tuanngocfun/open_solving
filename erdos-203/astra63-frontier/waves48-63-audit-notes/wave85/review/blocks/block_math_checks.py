#!/usr/bin/env python3
"""Exhaustive small-block witness cross-check; no import of source T02."""
from itertools import combinations
import math,json
from fractions import Fraction as F
from independent_blocks import valid_group,saving,need

def order(p,a):
    d=1;x=a%p
    while x!=1:d+=1;x=x*a%p
    return d

def census(block):
    L=math.lcm(*(e for p,e in block));seen=set()
    for x in range(L):
        a=[pow(2,x,p) for p,e in block]
        for y in range(L):
            seen.add(tuple((ax*pow(3,y,p))%p for ax,(p,e) in zip(a,block)))
    return len(seen)

p0=[5,7,11,13,17,19,23,29,31,37,41,43,47]
p0=[(p,math.lcm(order(p,2),order(p,3))) for p in p0]
checked=[];counterexamples=[]
for n in (2,3,4):
    for block in combinations(p0,n):
        L=math.lcm(*(e for p,e in block))
        if L>120:continue
        img=census(block);full=img==math.prod(e for p,e in block)
        need(full==valid_group(block),"rank-vs-enumeration mismatch")
        if not full and all(valid_group(b) for b in combinations(block,2)):
            counterexamples.append({'block':block,'image':img,'product':math.prod(e for p,e in block)})
        checked.append((n,full))
# Prove independent disjoint-block union calculation by enumerating arbitrary target coordinates on examples.
positive_examples=[]
for ps in [(5,7,23),(5,7,23,71)]:
    block=tuple((p,math.lcm(order(p,2),order(p,3))) for p in ps)
    need(valid_group(block),"expected full-block example")
    need(0<saving(block)<sum(F(1,e) for p,e in block),"saving limits")
    start=(1,)*len(block);visited={start};frontier=[start]
    while frontier:
        v=frontier.pop()
        for a in (2,3):
            w=tuple((k*a)%p for k,(p,e) in zip(v,block))
            if w not in visited:visited.add(w);frontier.append(w)
    need(len(visited)==math.prod(e for p,e in block),"positive image")
    for target in [start,tuple(2%p for p,e in block),tuple(pow(3,i,p) for i,(p,e) in enumerate(block))]:
        found=F(sum(any(a==b for a,b in zip(v,target)) for v in visited),len(visited))
        expected=1-math.prod(F(e-1,e) for p,e in block)
        need(found==expected,"positive exact union")
    positive_examples.append({'block':block,'image':len(visited),'saving':str(saving(block)),'union':str(expected),'offsets_tested':3})
out={'status':'PASS','small_blocks_checked':len(checked),'by_size_and_full':{f'{n}:{b}':checked.count((n,b)) for n in (2,3,4) for b in (True,False)},'pairwise_independence_insufficient_examples':counterexamples[:5],'counterexample_count':len(counterexamples),'positive_examples':positive_examples}
print(json.dumps(out,separators=(',',':')))
