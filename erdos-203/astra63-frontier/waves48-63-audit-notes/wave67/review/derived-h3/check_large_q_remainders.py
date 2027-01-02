"""Independent exact modular proof by polynomial remainders, NOT reciprocal coefficients.

Use ordinary signed elementary e coefficients in all four polynomials.
P_C(X+Y)P_D(X+mY) vanishes on A x B iff its remainder modulo P_A(X),P_B(Y)
is zero (distinct roots). At degree c+d-w each entry has weight w under
coefficient e_ij weight j; unknown e_iw enters linearly, and coefficients
above w cannot contribute. This triangular system is independently checked.
"""
from math import comb
from itertools import product
def need(x,msg):
    if not x: raise ValueError(msg)
def remainder_power(n,p,q):
    # p in descending order, monic, len p - 1 degree.
    deg=len(p)-1
    v=[0]*(max(n,deg-1)+1); v[n]=1
    for k in range(n,deg-1,-1):
        z=v[k]%q
        for j in range(1,deg+1):v[k-j]=(v[k-j]-z*p[j])%q
        v[k]=0
    return v[:deg]
def calc(t,m,q,w,E):
    a,b,c,d=t
    eA,eB,eC,eD=[list(e)+[0]*(n+1-len(e)) for e,n in zip(E,t)]
    R=[remainder_power(i,eA,q) for i in range(c+d+1)]
    S=[remainder_power(i,eB,q) for i in range(c+d+1)]
    Tdeg=c+d-w
    pair=[(i,Tdeg-i) for i in range(a) if 0<=Tdeg-i<b]
    out=[0]*len(pair)
    for j,u in enumerate(eC):
      if not u: continue
      for k,v in enumerate(eD):
       if not v or j+k>w:continue
       h=c-j; l=d-k
       for i in range(h+1):
        for n in range(l+1):
         z=u*v*comb(h,i)*comb(l,n)*pow(m,n,q)%q
         X=h-i+l-n;Y=i+n
         for p,(xx,yy) in enumerate(pair):
          out[p]=(out[p]+z*R[X][xx]*S[Y][yy])%q
    return out
def solve(M,rhs,q):
    mat=[list(row)+[v] for row,v in zip(M,rhs)]
    nc=len(M[0]) if M else 0; piv=[]; r=0
    for j in range(nc):
      p=next((i for i in range(r,len(mat)) if mat[i][j]%q),None)
      if p is None:continue
      mat[r],mat[p]=mat[p],mat[r];inv=pow(mat[r][j]%q,-1,q)
      mat[r]=[u*inv%q for u in mat[r]]
      for i in range(len(mat)):
       if i!=r:
        v=mat[i][j]
        mat[i]=[(x-v*y)%q for x,y in zip(mat[i],mat[r])]
      piv.append(j);r+=1
    if any(not any(row[:-1]) and row[-1] for row in mat):return None,None
    free=[j for j in range(nc) if j not in piv]
    part=[0]*nc
    for i,j in enumerate(piv):part[j]=mat[i][-1]
    bases=[]
    for f in free:
      v=[0]*nc;v[f]=1
      for i,j in enumerate(piv):v[j]=-mat[i][f]%q
      bases.append(v)
    return part,bases
def extend(E,w,v,t):
    return [e+[v[i]] if w<=t[i] else e for i,e in enumerate(E)]
def get_M(t,m,q,w):
    E=[[1]+[0]*min(n,w-1) for n in t]
    base=calc(t,m,q,w,E)
    need(not any(base),"unexpected zero background")
    active=[i for i,n in enumerate(t) if w<=n]
    cols=[]
    for i in active:
      v=[0]*4;v[i]=1
      cols.append(calc(t,m,q,w,extend(E,w,v,t)))
    return list(zip(*cols)),active
def main(t,q,m):
    E=[[1] for i in range(4)]
    need(not any(calc(t,m,q,0,E)),"K0")
    M1,a1=get_M(t,m,q,1)
    sub=[[r[2],r[3]] for r in M1]  # A,B independently centered
    sol,b=solve(sub,[0]*len(sub),q)
    need(sol==[0,0] and not b,"centering determinant")
    E=[[1,0] for i in range(4)]
    mats={w:get_M(t,m,q,w) for w in range(2,max(t)+1)}
    bases={}
    for w,(M,act) in mats.items():
      part,basis=solve(M,[0]*len(M),q)
      need(part is not None,"zero impossible")
      need(len(basis)==(1 if w<=3 else 0),"unexpected nullity")
      if w<=3:bases[w]=basis[0]
    def eval_ts(t0,s0,wmax):
      state=extend(extend(E,2,[t0*x%q for x in bases[2]],t),3,[s0*x%q for x in bases[3]],t)
      for w in range(4,wmax+1):
        M,act=mats[w]
        residual=calc(t,m,q,w,state)
        part,basis=solve(M,[-x%q for x in residual],q)
        if part is None:return w
        need(not basis,"nonunique")
        v=[0]*4
        for i,x in zip(act,part):v[i]=x
        state=extend(state,w,v,t)
        need(not any(calc(t,m,q,w,state)),"wrong elimination")
      return 0
    A=eval_ts(1,0,6)
    B=eval_ts(0,1,6)
    C=eval_ts(1,1,5)
    need((A==4 and B==6) or (A==6 and B==6 and C==5),"no elimination")
    # With full column rank after w3, w4 residual is c*t^2, w5 is c*t*s,
    # w6 is c*t^3+c'*s^2, so these evaluations imply t=s=0.
    # Then all remaining e_iw vanish. Monomials are not distinct split sets.
    print(t,q,m,"nullities 1,1 then 0", "failure weights",A,B,C,"ELIMINATED")
for t,q,m in [((4,11,10,3),73,33),((4,11,8,5),2111,357),((4,11,7,6),71,61)]:
    main(t,q,m)
