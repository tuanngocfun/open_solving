#!/usr/bin/env python3
"""Independent weighted-polynomial verification, with exact finite-field arithmetic."""
import json

def add(a,b,p):
    c=dict(a)
    for k,v in b.items(): c[k]=(c.get(k,0)+v)%p
    return {k:v for k,v in c.items() if v}
def scale(a,k,p):return {m:(k*v)%p for m,v in a.items() if (k*v)%p}
def mul(a,b,p):
    c={}
    for (i,j),u in a.items():
        for (k,l),v in b.items():
            q=(i+k,j+l);c[q]=(c.get(q,0)+u*v)%p
    return {k:v for k,v in c.items() if v}
def linprod(c,d,e,p):
    if c<0 or d<0:return []
    a=[1]
    for z in [1]*c+[e]*d:
        b=a+[0]
        for k,v in enumerate(a):b[k+1]=(b[k+1]+z*v)%p
        a=b
    return a
def solve_case(p,m):
    c=d=4;e=pow(m,-1,p);N=c+d
    table={(i,j):linprod(i,j,e,p) for i in range(c+1) for j in range(d+1)}
    def U(i,j,k):
        a=table.get((i,j),[]); return a[k] if 0<=k<len(a) else 0
    def inv3(A):
        def det3(X):
            (a,b,c),(d,e,f),(g,h,i)=X
            return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%p
        det=det3(A)
        if not det:raise ValueError("singular")
        return [[det3([[int(r==j) if k==i else A[r][k] for k in range(3)] for r in range(3)])*pow(det,-1,p)%p for j in range(3)] for i in range(3)]
    # normalized moment sequences as weighted polynomials in X=h2(A), Y=h3(A)
    one={(0,0):1}; X={(1,0):1};Y={(0,1):1}
    A=[one,{},X,Y,mul(X,X,p),scale(mul(X,Y,p),2,p),add(mul(mul(X,X,p),X,p),mul(Y,Y,p),p)]
    seq=[A,[one,{}]+[{}]*5,[one,{}]+[{}]*5,[one,{}]+[{}]*5]
    if U(c,d,2)!=0:raise ValueError('not weight-zero root')
    T=c+d*e
    det=(1-e)*(T-1)*(T-e)%p
    if not det:raise ValueError('first-order centering not forced')
    allres={}
    for w in range(2,7):
        sz=3 if w<=c else 1
        rhs={}
        def coeff(s):
            return [U(c,d,s),U(c-w,d,s),U(c,d-w,s)][:sz]
        def known(s):
            # nested product over four factors; excludes unknown terms, currently zero
            z={}
            for i in range(w+1):
              for j in range(w+1-i):
                for l in range(w+1-i-j):
                  h=w-i-j-l
                  t=mul(mul(seq[0][i],seq[1][j],p),mul(seq[2][l],seq[3][h],p),p)
                  z=add(z,scale(t,U(c-l,d-h,s+i),p),p)
            return z
        rows=list(range(2-w,3))
        forcing={s:known(s) for s in rows}
        if sz==3:
            inv=inv3([coeff(s) for s in (0,1,2)])
            vals=[]
            for vec in inv:
                z={}
                for k in range(3):z=add(z,scale(forcing[k],-vec[k],p),p)
                vals.append(z)
        else: vals=[scale(forcing[0],-1,p)]
        for k,v in enumerate(vals):seq[k+1][w]=v
        res={s:known(s) for s in rows if known(s)}
        allres[str(w)]={str(s):[[i,j,k] for (i,j),k in sorted(v.items())] for s,v in res.items()}
    # Verify mixed case w5 forces XY=0, pure cases each w6 forces X^3 or Y^2=0.
    w5=allres["5"];w6=allres["6"]
    if not any(v and len(v)==1 and v[0][:2]==[1,1] and v[0][2] for v in w5.values()):raise ValueError('mixed not forced')
    for target in [(3,0),(0,2)]:
        if not any(any(tuple(term[:2])==target and term[2] for term in row) for row in w6.values()):
            raise ValueError('pure not forced')
    # check all genuine weighted equations prior to w5 satisfied identically.
    if any(allres[str(w)] for w in range(2,5)):raise ValueError('unexpected lower constraints')
    mat=[]
    for row in [w6["1"],w6["2"]]:
        mat.append([next((v for i,j,v in row if (i,j)==m),0) for m in [(3,0),(0,2)]])
    det6=(mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0])%p
    if not det6:raise ValueError('weight6 monomial system singular')
    return dict(p=p,m=m,eps=e,center_det=det,weight6_det=det6,weighted_residuals=allres)

def cover(p,m,A,B,C,D):
    pairs=[(x,y) for x in A for y in B]
    if not all((x+y)%p in C or (x+m*y)%p in D for x,y in pairs):raise ValueError('not cover')
    if len(A)+len(B)-2!=len(C)+len(D):raise ValueError('not degree balanced')
    if any(sum(S)%p for S in (A,B,C,D)):raise ValueError('not centered')
    # actual moments from complete homogeneous via direct exponent compositions
    def h2(S):return sum(x*x for x in S)+sum(x*y for i,x in enumerate(S) for y in S[i+1:])
    def elem2(S):return sum(x*y for i,x in enumerate(S) for y in S[i+1:])
    e=pow(m,-1,p); c,d=len(C),len(D)
    vec=[h2(A)%p,h2(B)%p,elem2(C)%p,(elem2(D)*e*e)%p]
    def U(i,j,k):
      t=linprod(i,j,e,p);return t[k] if 0<=k<len(t) else 0
    res=[]
    for s in range(c+d-1):
        coeffs=[U(c,d,s+2),U(c,d,s),U(c-2,d,s),U(c,d-2,s)]
        res.append(sum(a*b for a,b in zip(coeffs,vec))%p)
    if any(res[:3]) or not any(res[3:]):raise ValueError('counterexample mismatch')
    return dict(p=p,m=m,pairs=len(pairs),vec=vec,actual_rows=res[:3],extra_rows=res[3:])
if __name__=='__main__':
    print(json.dumps(dict(balanced=[solve_case(29,16),solve_case(607,295)],covers=[
      cover(7,1,[0,1,6],list(range(1,7)),[0,1,6],[2,3,4,5]),
      cover(11,2,[1,2,8],list(range(1,11)),[5,7,10],[0,3,4,5,6,7,9,10])
    ]),indent=2))
