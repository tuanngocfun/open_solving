"""Budget only: no claim that the new whole-stage cap meets it."""
from check import F, front, old, sch, prime
from itertools import product
from math import lcm
from hashlib import sha256
from pathlib import Path
import sys

log=Path(sys.argv[2]).read_bytes()
assert sha256(log).hexdigest()=="42c1d3c248499d2a0bdfa3084eecf67edcaffb713c42910c64a8dece85b88146"
import re
def endpoint(q):
    line=next(x for x in log.splitlines() if x.startswith(f'q {q} '.encode()))
    records={label.decode():(int(lo),int(hi)) for label,lo,hi in
        re.findall(rb'(known|cross|both|head) \[([0-9]+),([0-9]+)\]',line)}
    assert len(records)==4
    assert records['head']==tuple(sum(records[k][i] for k in ('known','cross','both')) for i in (0,1))
    return records['head'][1]
head5,end7=endpoint(5),endpoint(7)
assert (head5,end7)==(1381971486672195,2075167015778506)
rows=[]
for p in range(5,100002,2):
    if p==71 or not prime(p):continue
    e=lcm(old.order(2,p),old.order(3,p))
    if e>50000 or p not in (e+1,2*e+1) or p==2*e+1 and e%2==0:continue
    if max(old.factors(e))==7:rows.append(old.row(p))
assert len(rows)==43
J=U=H=V=F()
delta=F(sch[7],100)
for A,B in product(rows,repeat=2):
    z=1/(4*delta*(1-delta)*A[7][0]*B[7][0])
    for r in (2,3,5):
        for m,_,_ in old.reduce_forms(A,B,r):z/=m
    k=set(A)|set(B)
    if 5 in k:z*=F(5,4)
    z*=1+F(13,36)*(1 if 5 in k else F(1,4))
    dirs={old.direction(M[2],2) for M in (A,B) if 2 in M}
    sl={old.direction(M[3],3) for M in (A,B) if 3 in M}
    if len(dirs)>1:continue
    if not dirs:V+=z
    elif max(M.get(2,(1,))[0] for M in (A,B))==2 and 3 not in k:
        assert dirs=={0}
        J+=z
    elif 1 not in dirs:U+=z/4
    elif 2 not in sl and len(sl)<=1:H+=z/6
# wheel_index2odd.cpp adds every stage to running accumulators.
# Since interval addition adds endpoints, their upper-endpoint difference
# is exactly the per-stage upper charge, not an interval subtraction.
head=F(end7-head5,10**16)
assert head==F(693195529106311,10**16)
print("old cumulative head5",F(head5,10**16))
print("old cumulative head7",F(end7,10**16))
print("old isolated stage 7 head",head,float(head))
giveback=F(11080,20736)*(J+V)+U+H
start=F(84806890917763878598331,85030560000000000000000)
budget=1-start+head-giveback
for label,r in [('J7',J),('U7',U),('H7',H),('V7',V),('stage 7 giveback',giveback),('whole stage 7 target (strict)',budget)]:
    print(label,r,float(r))
assert 0<giveback<head
