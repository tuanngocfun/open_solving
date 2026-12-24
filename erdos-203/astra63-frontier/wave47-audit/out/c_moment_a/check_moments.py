import random, importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('orig',Path(__file__).resolve().parents[1]/'d_m3'/'moment_full.py')
orig=importlib.util.module_from_spec(spec);spec.loader.exec_module(orig)
q=29;rng=random.Random(203)
def es(S):return [1, sum(S)%q,*orig.es(S)]
def prod(xs):
 r=1
 for x in xs:r=r*x%q
 return r
def weights(S):return {x:pow(prod(x-y for y in S if x!=y),-1,q) for x in S}
def req(x): 
 if not x:raise ValueError('moment mismatch')
for a,b,c,d,m in [(25,25,4,2,4),(19,17,14,6,2),(22,14,11,9,2),(26,24,3,3,4)]:
 al,be=q-a,q-b; W=max(al,be,c,d)
 for t in range(4):
  A,B,C,D=[rng.sample(range(q),n) for n in [al,be,c,d]]
  E=[es(S)+[0]*(W-len(S)) for S in [A,B,C,D]]
  H=[orig.h(E[i],W) for i in range(2)]
  WA,WB=weights(A),weights(B)
  P={(x,y):prod(x+y-z for z in C)*prod(x+m*y-z for z in D)%q for x in A for y in B}
  for w in range(W+1):
   for u in range(w+1):
    direct=sum(WA[x]*WB[y]*pow(x,u,q)*pow(y,w-u,q)*P[x,y] for x,y in P)%q
    derived=0
    for da in range(w+1):
     for db in range(w-da+1):
      for dc in range(w-da-db+1):
       dd=w-da-db-dc
       derived+=(-1)**(dc+dd)*orig.poly(c-dc,d-dd,m,al-1-u+da)*H[0][da]*H[1][db]*E[2][dc]*E[3][dd]
    req(direct==derived%q)
print('16 random offset configurations, all w<=max(size), all u<=w direct vs expanded PASS')
