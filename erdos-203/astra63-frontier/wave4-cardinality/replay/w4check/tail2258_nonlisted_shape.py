"""Scan unlisted integer shapes for full-law type envelopes versus producer slot 0."""
import pathlib,runpy,json
from fractions import Fraction as F
from math import isqrt,gcd
R=pathlib.Path(__file__).resolve().parent.parent
B=runpy.run_path(str(R/'w3audit/noncube_fast_replay.py')); f=B['f']
W3=R/'w3input/erdos203_wave3_release'
load=lambda p:json.loads((W3/'census'/p).read_text())
slot0={(b,g):F(*x[0]) for b,g,x in load('odd_tails_mixed100k_M50_Q97_H600000.json')}
flagged={int(s.split()[0]) for s in (R/'w3audit/shape125.tsv').read_text().splitlines()}
H=600000
spf=list(range(H+1))
for q in range(2,isqrt(H)+1):
 if spf[q]==q:
  for e in range(q*q,H+1,q):
   if spf[e]==e:spf[e]=q
tops={};win=[]
for e in range(40001,H+1):
 if e in flagged:continue
 g=gcd(e,144);m=e
 while m%2==0:m//=2
 while m%3==0:m//=3
 b=0 if m==1 else 1 if g==1 else 2
 w=F(1,e)
 while m>1:
  q=spf[m];w*=f.fl.get(q,F(q*q,q*q-1))
  while m%q==0:m//=q
 k=b,g
 if w>tops.get(k,(0,0))[0]:tops[k]=(w,e)
 if w>slot0[k]:
  win.append((w/slot0[k],e,k,w,slot0[k]))
print('n exceeding',len(win))
for rec in sorted(win,reverse=True)[:10]:print('bad',rec)
for k,(w,e) in sorted(tops.items()):print('type',k,'e',e,'score',w,'slot 0',slot0[k])
