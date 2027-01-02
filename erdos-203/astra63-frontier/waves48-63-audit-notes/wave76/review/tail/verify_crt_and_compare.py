#!/usr/bin/env python3
import json,re,sys
from fractions import Fraction as F
from math import gcd,prod,lcm
from pathlib import Path
from verify_tail_independent import G,Gp,joint,prime,check
rows=json.loads(Path(sys.argv[1]).read_text()); out={}
for row in rows:
 q=row['q'];Q=q*q;allk={};restricted={}
 for e,fs in row['orders']:
  for p,a in fs:
   j=joint(p,e)
   if j%Q:continue
   k=j//Q;allk[p]=k
   aa=pow(2,k*q,p);bb=pow(3,k*q,p)
   if aa!=1 and bb in (1,aa):restricted[p]=k
 for fam,arr in [('ANY_D2',allk),('G1G2',restricted)]:
  ks=list(arr.values()); n=len(ks); seen=set(); comps=[]
  for i in range(n):
   if i in seen:continue
   todo=[i];seen.add(i);cc=[]
   while todo:
    j=todo.pop();cc.append(ks[j])
    for k in range(n):
     if k not in seen and gcd(ks[k],ks[j])>1:seen.add(k);todo.append(k)
   comps.append(cc)
  lc=[lcm(*c) for c in comps];check(all(gcd(a,b)==1 for i,a in enumerate(lc) for b in lc[i+1:]),'CRT')
  uc=prod(max(F(0),1-sum(F(1,k) for k in c)) for c in comps);ub=max(F(0),1-sum(F(1,k) for k in ks));
  if uc>ub:out[q,fam]=(uc,uc-ub)
expected={(11,'ANY_D2'):(F(2,33),F(2,33)),(13,'G1G2'):(F(460,987),F(11,987)),(17,'ANY_D2'):(F(559,1386),F(701,13860)),(17,'G1G2'):(F(115,132),F(1,264)),(19,'ANY_D2'):(F(98813,117990),F(1277,235980))}
check(out==expected,'CRT gains mismatch')
print('PASS 5/5 exact CRT uncovered bounds and gains')
orig=Path(sys.argv[2]).read_text();ind=Path(sys.argv[3]).read_text();
mo={(m,w,q):(int(k)+1,F(fr)) for m,w,q,k,fr in re.findall(r'margin\[(G:prime|Gp:prime) w=(32|64|128) q=(\d+) K-1=(\d+)\] = (\S+)',orig)}
mi={}
for q,w,m1,g1,m2,g2 in re.findall(r'q=(\d+) w=(32|64|128) G:prime (\d+) gap=(\S+); Gp:prime (\d+) gap=(\S+);',ind):
 mi['G:prime',w,q]=(int(m1),F(g1));mi['Gp:prime',w,q]=(int(m2),F(g2))
check(len(mo)==len(mi)==36 and mo==mi,'reported exact margin mismatch')
print('PASS all 36/36 bound and strict rational-margin pairs (G:prime/Gp:prime, 32/64/128) match independent replay')
