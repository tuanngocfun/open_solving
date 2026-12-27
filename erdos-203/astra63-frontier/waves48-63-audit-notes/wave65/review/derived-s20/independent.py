from collections import Counter
from fractions import Fraction
from math import isqrt,gcd
from pathlib import Path
import csv
import sys
if len(sys.argv)!=3: raise SystemExit('Usage: independent.py W64_S5_DIR W65_TSV')
base=Path(sys.argv[1])
new=Path(sys.argv[2])
def ck(c,s):
 if not c: raise ValueError(s)
def ids(p): return list(map(int,p.read_text().split()))
def rows(p): return list(csv.DictReader(p.open(),delimiter='\t'))
closed0=rows(base/'s20_sb_w64_closed.tsv'); remaining=ids(base/'s20_sb_remaining_w64.txt'); queue=ids(base/'s20_sb_queue.txt')
new0=rows(new); new_ids=[int(r['L']) for r in new0]
ck(len(new_ids)==100 and len(set(new_ids))==100,"new cardinality")
ck(new_ids==remaining[:100],"unexpected batch")
ck(len(set(queue))==6376 and len(set(remaining))==6176,"queue sizes")
ck(set(queue)==set(remaining)|{int(r['L']) for r in closed0},"old split")
ck(not (set(new_ids)&{int(r['L']) for r in closed0}),"old overlap")
ck(not (set(new_ids)&set(ids(base/'s20_ge100.txt'))),"ge100 overlap")
ck(not (set(new_ids)&set(ids(base/'s20_in95_100.txt'))),"in95 overlap")
cntrows=[tuple(map(int,l.split())) for l in (base/'s20_cnt_e.txt').read_text().splitlines()]
cnt=dict(cntrows);ck(len(cnt)==len(cntrows),"dup count e")
PMAX=22000000
isprime=bytearray(b'\1')*(PMAX+1);isprime[0:2]=b'\0\0'
for p in range(2,isqrt(PMAX)+1):
 if isprime[p]: isprime[p*p::p]=b'\0'*((PMAX-p*p)//p+1)
def ds(n):
 small=[d for d in range(1,isqrt(n)+1) if n%d==0]
 return sorted(set(small+[n//d for d in small]))
def factors(n):
 for p in range(2,isqrt(n)+1):
  if n%p==0:
   yield p
   while n%p==0:n//=p
   if p*p>n:break
 if n>1: yield n
def strip(n,g):
 while (a:=gcd(n,g))>1:n//=a
 return n
worst=(Fraction(0),0)
res_counts=Counter()
for r in new0:
 L=int(r['L']); G=int(r['G_hex'],16); D=ds(L)
 ck(G>0 and max(1,G.bit_length())==int(r['bits']),f'bits {L}')
 ck(pow(2,L,G)==1%G and pow(3,L,G)==1%G,f'G divisibility {L}')
 qS=sum((Fraction(cnt.get(e,0),e) for e in D),Fraction(0))
 gd={e:gcd(G,gcd(pow(2,e,G)-1,pow(3,e,G)-1)) for e in D}
 qR=Fraction(0);nz=tcap=0
 for e in D:
  pe=gd[e]
  for p in factors(e):pe=strip(pe,gd[e//p])
  if pe==1:continue
  step=e if e%2==0 else 2*e
  for p in range(step+1,PMAX+1,step):
   if isprime[p]: pe=strip(pe,p)
   if pe==1:break
  if pe==1:continue
  j=(PMAX-1)//step+1
  candidate=1+j*step;c=0
  while pe>=candidate:
   pe//=candidate;candidate+=step;c+=1
  if c:
   qR+=Fraction(c,e);nz+=1;tcap+=c
 ck((qS,qR,qS+qR,nz,tcap)==(Fraction(r['qS']),Fraction(r['qR']),Fraction(r['qTot']),int(r['nz']),int(r['tcap'])), f'row mismatch {L}')
 ck(qS+qR<1 and r['closed']=='1',f'closed {L}')
 worst=max(worst,(qS+qR,L));res_counts[tcap]+=1
print('100/100 exact qS,qR, qTot, nz,tcap conditional on stored G; all G divide both powers; worst',worst,'tails',dict(res_counts))
print('partition',304490+22092+200+100,'remaining',181+194+6076)
