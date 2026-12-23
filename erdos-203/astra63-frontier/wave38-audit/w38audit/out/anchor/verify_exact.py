#!/usr/bin/env python3
"""Standalone exact consumer of full census and overlap exclusions, stdlib only."""
import math,json,itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
def need(c,m):
 if not c: raise ValueError(m)
def egcd(a,b):
 if not b:return a,1,0
 g,s,t=egcd(b,a%b)
 return g,t,s-a//b*t
def prime(n):
 return n>=2 and all(n%k for k in range(2,math.isqrt(n)+1))
def factors(n):
 out=[];d=2
 while d*d<=n:
  if n%d==0:
   out.append(d)
   while n%d==0:n//=d
  d+=1
 if n>1:out.append(n)
 return out
def indep(r,s):
 e,p,a,b=r;f,q,c,d=s
 for h in factors(math.gcd(e,f)):
  if (a*d-b*c)%h==0:return False
 return True
def core_bound(rows,pp):
 core=[r for r in rows if r[1] in pp and r[1]!=23]
 M=math.lcm(*(r[0] for r in core))
 need(math.gcd(M,11)==1 and next(r[0] for r in rows if r[1]==23)==11,'CRT split')
 # explicitly fix p5,p7 translated to selected offsets 0; independent.
 roots=[r for r in core if r[1] in (5,7)]
 need(len(roots)==2 and indep(*roots),'translation')
 masks={}
 for e,p,a,b in core:
  ms=[bytearray((M*M+7)//8) for c in range(e)]
  for x in range(M):
   for y in range(M):
    i=x*M+y;ms[(a*x+b*y)%e][i>>3]|=1<<(i&7)
  masks[p]=[int.from_bytes(z,'little') for z in ms]
 root=masks[5][0]|masks[7][0]
 other=[r for r in core if r[1] not in (5,7)]
 best=0;count=0
 for os in itertools.product(*(range(r[0]) for r in other)):
  z=root
  for r,o in zip(other,os):z|=masks[r[1]][o]
  best=max(best,z.bit_count());count+=1
 cv=1-(1-F(best,M*M))*F(10,11)
 loss=sum(F(1,r[0]) for r in rows if r[1] in pp)-cv
 return loss,dict(M=M,best=best,configurations=count,coverage=str(cv))
def forest(rows,pp=()):
 # Independently build maximum-weight forest by choosing each new vertex's best
 # connecting edge, or starting new component if no edge to current forest.
 # Start with contracted anchor core, then expand.
 visited={i for i,r in enumerate(rows) if r[1] in pp}
 loss=F(0);edges=[]
 while len(visited)<len(rows):
  es=[]
  for i,r in enumerate(rows):
   if i in visited:continue
   for j in visited:
    s=rows[j]
    if indep(r,s):es.append((F(1,r[0]*s[0]),i,j))
  if es:
   w,i,j=max(es);visited.add(i);loss+=w;edges.append([rows[i][1],rows[j][1],str(w)])
  else:visited.add(next(i for i in range(len(rows)) if i not in visited))
 return loss,edges
def main():
 cert=[]
 for d in map(json.loads,(HERE/'census.jsonl').read_text().splitlines()):
  L=d['L'];rows=d['census'];G=math.gcd((1<<L)-1,pow(3,L)-1);seen=set()
  for e,p,a,b in rows:
   need(p>3 and prime(p) and p not in seen and G%p==0,'p census')
   seen.add(p)
   while G%p==0:G//=p
   need(L%e==0 and pow(2,e,p)==pow(3,e,p)==1,'order')
   need(all(pow(2,e//t,p)!=1 or pow(3,e//t,p)!=1 for t in factors(e)),'order minimal')
   h,u,v=egcd(a,b);g,s,t=egcd(h,e)
   need(g==1,'primitive normal')
   z=(pow(2,u*s,p)*pow(3,v*s,p))%p
   need(pow(z,a,p)==2 and pow(z,b,p)==3,'actual characters')
  need(G==1 and len(rows)==d['n'],'complete census')
  raw=sum(F(1,r[0]) for r in rows)
  old,edges=forest(rows)
  need(old==F(d['hunter_loss']),'independent tree')
  record=dict(L=L,n=len(rows),raw=str(raw),hunter_loss=str(old),hunter_deficit=str(1-raw+old),hunter_edges=edges)
  if L==720720:
   for pp in [(5,7,13,19,23),(5,7,11,13,19,23),(5,7,11,13,17,19,23)]:
    c,meta=core_bound(rows,pp); a,e=forest(rows,pp)
    record.setdefault('clustered',[]).append(dict(core=pp,meta=meta,core_loss=str(c),attach_loss=str(a),deficit=str(1-raw+c+a),edges=e))
   need(F(record['clustered'][0]['deficit'])>0,'basic clustered proof')
  else:need(1-raw+old>0,'forest proof')
  cert.append(record)
  print(json.dumps(record),flush=True)
 print('PASS: five complete independent exact census/overlap certificates',flush=True)
if __name__=='__main__':main()
