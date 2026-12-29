"""Independent explicit integer set cover and exact polynomial remainder."""
import json,sys,math,itertools
from collections import Counter
from sympy import Symbol, Poly, Matrix, QQ, prod, factorint, Rational, gcd, diff, expand, sympify
from pathlib import Path
z,x,y=Symbol('z'),Symbol('x'),Symbol('y')
def need(ok,msg):
    if not ok:raise ValueError(msg)
A=[-4,-3,-2,-1,1,2,3,4]
B=list(range(-5,6))
C=[-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8]
D=[-3,-1,1,3]
sets=[A,B,C,D]
def poly(S,v): return prod(v-i for i in S)
P=[poly(S,z) for S in sets]
for F,S in zip(P,sets):
    need(Poly(F,z).degree()==len(S) and gcd(F,diff(F,z))==1,'squarefree normalized')
original=json.loads(Path(sys.argv[1]).read_text())[0]['set_polynomials']
s=Rational(12,5)
for r,S in zip(original,sets):
    F=z if 0 in S else 1
    for i in S:
        if i>0:F*=z*z-i*i*s
    r=Poly(sympify(r['polynomial']),z,domain=QQ)
    need(r==Poly(F,z,domain=QQ),'exact scaling factorization')
    need(gcd(r,r.diff()).degree()==0,'squarefree original')
# Two monic polynomial divisions, no Groebner algorithm.
Q=P[2].subs(z,x+y)*P[3].subs(z,x-y)
remx=Poly(Q,x,domain=QQ[y]).rem(Poly(P[0].subs(z,x),x,domain=QQ[y])).as_expr()
remy=Poly(remx,y,domain=QQ[x]).rem(Poly(P[1].subs(z,y),y,domain=QQ[x])).as_expr()
need(remy==0,'exact normalized remainder')
orig=[sympify(r['polynomial']) for r in original]
Q=orig[2].subs(z,x+y)*orig[3].subs(z,x-y)
r=Poly(Q,x,domain=QQ[y]).rem(Poly(orig[0].subs(z,x),x,domain=QQ[y])).as_expr()
r=Poly(r,y,domain=QQ[x]).rem(Poly(orig[1].subs(z,y),y,domain=QQ[x])).as_expr()
need(r==0,'exact original remainder')
counts=Counter((a+b in C,a-b in D) for a,b in itertools.product(A,B))
need(counts[False,False]==0 and sum(counts.values())==88,'integer cover')
need(max(max(S)-min(S) for S in sets)==16 and all(sum(S)==0 for S in sets),'diameter and centering')
# independent coefficient convolution for M2, m=-1
a,b,c,d=map(len,sets)
def coeff(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:return 0
    return Poly((1+z)**c*(1-z)**d,z).nth(v)
M=Matrix([[coeff(a-1-2+t+2*(j==0),b-1-t+2*(j==1),c-2*(j==2),d-2*(j==3)) for j in range(4)] for t in range(3)])
minors=[int(M[:,list(i)].det()) for i in itertools.combinations(range(4),3)]
g=math.gcd(*minors)
need(g==2**3*11**2*13**2,'rank-three all proper')
power_sums=[sum(u*u for u in S) for S in sets]
need(power_sums[0]==60,'v2 nonzero all proper')
print(json.dumps({'status':'PASS','normalized_sets':sets,'exact_remainder_zero':True,'original_exact_remainder_zero':True,'all_squarefree':True,'integer_pair_counts':{str(k):v for k,v in counts.items()},'max_diameter':16,'centered':True,'sum_squares':power_sums,'M2':[[int(v) for v in row] for row in M.tolist()],'M2_minors':minors,'M2_gcd':g,'M2_gcd_factors':{str(k):int(v) for k,v in factorint(g).items()},'all_proper_primes_rank_three':True},sort_keys=True))
