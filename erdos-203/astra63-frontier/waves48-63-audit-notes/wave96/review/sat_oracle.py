#!/usr/bin/env python3
"""Independent W96 L=12 finite mathematics/proof oracle."""
import itertools
import math
import sys
from pathlib import Path

def require(condition, label):
    if not condition:
        raise RuntimeError(label)

if len(sys.argv) != 2:
    raise SystemExit('usage: sat_oracle.py PATH_TO_W96_SOURCE_DIR')
sys.path.insert(0,sys.argv[1])
import w96_sat_rup_cert_verifier as subject
inst,steps=subject.build_l12_restricted_point_instance_and_proof()
ps=(5,7,13)
points=((0,0),(0,1),(0,2),(1,8))
L=12
G=math.gcd(2**L-1,3**L-1)
require(G==math.prod(ps),'factorization')
residues=[[(-pow(2**a*3**b,-1,p))%p for a,b in points] for p in ps]
require(all(len(set(row))==4 for row in residues),'distinct at each prime')
expected=[[4*j+i+1 for j in range(3)] for i in range(4)]
expected += [[-a,-b] for j in range(3) for a,b in itertools.combinations(range(4*j+1,4*j+5),2)]
require(inst==dict(period=L,num_vars=12,clauses=expected),'CNF model')
masks=[]
for m in range(G):
    covered=[any((2**a*3**b*m+1)%p==0 for p in ps) for a,b in points]
    masks.append(covered)
require(max(map(sum,masks))==3,'maximum coverage')
witnesses=[226,376,142,51]
require(all(masks[m]==[j!=i for j in range(4)] for i,m in enumerate(witnesses)),'witnesses')
# Independent exhaustive logical implication for each proof addition;
# RUP checked via unconstrained unit propagation rather than supplied hints.
def up_conflict(clauses, new):
    assignment={abs(lit):lit<0 for lit in new}
    while True:
        changed=False
        for cl in clauses:
            if any(abs(x) in assignment and assignment[abs(x)]==(x>0) for x in cl):
                continue
            u=set(x for x in cl if abs(x) not in assignment)
            if not u: return True
            if len(u)==1:
                x=u.pop()
                assignment[abs(x)]=x>0
                changed=True
        if not changed: return False
db={i:cl for i,cl in enumerate(inst['clauses'],1)}
for s in steps:
    require(s['op']=='a','expected additive proof')
    require(up_conflict(list(db.values()),s['clause']), 'independent RUP:'+s['id'])
    db[int(s['id'])]=s['clause']
require(steps[-1]['clause']==[],'empty')
truth_satisfying=0
minimal=[0]*4
for bits in itertools.product((False,True),repeat=12):
    clause_flags=[any(bits[abs(lit)-1]==(lit>0) for lit in cl) for cl in expected]
    if all(clause_flags): truth_satisfying+=1
    for i in range(4):
        if all(flag for j,flag in enumerate(clause_flags) if j!=i): minimal[i]+=1
require(truth_satisfying==0 and all(minimal),'CNF truth table')
print('G',G,'residues',residues,'all_m',G,'coverage_histogram',[sum(sum(mask)==i for mask in masks) for i in range(5)],'drop_witnesses',witnesses)
print('CNF rows',len(expected),'assignments',2**12,'satisfying',truth_satisfying,'single_coverage_clause_removed_SAT_counts',minimal)
print('independent_RUP_steps',len(steps),'empty_reached',True)
