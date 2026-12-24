import json
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'d_m3'/'moment_full_results.json'
q=29
data=json.loads(P.read_text())
def req(b,m):
 if not b:raise ValueError(m)
for rec in data:
 if rec['status']!='LIVE':continue
 a,b,c,d,m=rec['canon'];sizes=[q-a,q-b,c,d];sets=[]
 for e,n in zip(rec['example'],sizes):
  rr=[]
  for x in range(q):
   v=sum((-1)**j*e[j]*pow(x,n-j,q) for j in range(n+1))%q
   if v==0:rr.append(x)
  req(len(rr)==n and sum(rr)%q==0,'root/center mismatch')
  sets.append(rr)
 A,B,C,D=sets
 uncovered=[(x,y) for x in A for y in B if (x+y)%q not in C and (x+m*y)%q not in D]
 req(not uncovered,'not a grid cover')
 ncovered=sum(x not in A or y not in B or (x+y)%q in C or (x+m*y)%q in D for x in range(q) for y in range(q))
 req(ncovered==q*q,'not whole field cover')
 print(rec['canon'],sets,'grid',len(A)*len(B),'covered',ncovered)
print('5/5 PASS')
