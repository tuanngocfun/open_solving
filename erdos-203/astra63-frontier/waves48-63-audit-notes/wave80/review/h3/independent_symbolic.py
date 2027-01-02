import sympy as S
from math import comb
a,b,c,m=S.symbols('a b c m')
d=a+b-c-2
N=S.Matrix([[0,-m*(b-c+(b-d)*m),-(c-b+(2-a-c)*m),m*(a+d-2+(b-d)*m)],
[a+1,m*(b+1),-(b-1+(a-1)*m),-(a-1+(b-1)*m)],
[d-a+(c-a)*m,0,-m*(2-b-c+(b-d-2)*m),c-b+2+(d+b-2)*m]])
P=(a-c)*(a-c-2)*m**3+(-2*a*a-a*b+3*a*c+4*a-b*c-c*c-2*c)*m*m+(-a*b-a*c-2*b*b+3*b*c+4*b-c*c-2*c)*m+(b-c)*(b-c-2)
for i, factor in enumerate([-2*m*(m-1),-2*(m-1),-2*m,-2*m]):
    if not (S.expand(N[:,[j for j in range(4) if i!=j]].det()-factor*P)==0): raise ValueError("independent audit mismatch")
if not (S.expand(P.subs(m,-1)+3*(a-b)*(d-c))==0): raise ValueError("independent audit mismatch")
if not (all(S.expand(x)==0 for x in N*S.Matrix([m*(m-1),-(m-1),m,-m]))): raise ValueError("independent audit mismatch")
print('Symbolic minors, kernel and m=-1 identity: PASS')
# independent direct polynomial coefficient checks, using expression-to-Poly over QQ
def C(c,d,j):
    return S.Poly(sum(comb(c,j-i)*comb(d,i)*m**i for i in range(d+1) if 0<=j-i<=c),m)
n=0
for aa in range(3,19):
  for bb in range(3,19):
    for dd in range(2,aa+bb-3):
      cc=aa+bb-2-dd
      K=C(cc,dd,bb-1)
      pp=S.Poly(P.subs({a:aa,b:bb,c:cc}),m)
      g=K.gcd(pp)
      while g.degree()>0 and g.eval(0)==0:g=g.exquo(S.Poly(m,m))
      while g.degree()>0 and g.eval(-1)==0:g=g.exquo(S.Poly(m+1,m))
      if g.degree()>0:
          print('OUT-OF-SAMPLE common factor',aa,bb,cc,dd,str(g.as_expr()))
          raise SystemExit(1)
      n+=1
print('gcd support verified',n,'balanced shapes a,b=3..18, c,d>=2')
