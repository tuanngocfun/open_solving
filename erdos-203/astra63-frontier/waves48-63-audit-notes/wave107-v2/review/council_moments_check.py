import itertools,json
from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def det(M):
    n=len(M)
    if n==0:return 1
    return sum((-1)**i*M[0][i]*det(tuple(r[:i]+r[i+1:] for r in M[1:])) for i in range(n))

def run(c,d,p,e,a2,a3):
    @lru_cache(None)
    def coeff(a,b,k):
        if k<0 or a<0 or b<0:return 0
        if a==b==0:return int(k==0)
        if a:return (coeff(a-1,b,k)+coeff(a-1,b,k-1))%p
        return (coeff(a,b-1,k)+e*coeff(a,b-1,k-1))%p
    if coeff(c,d,2)!=0:raise ValueError('orientation root mismatch')
    # For pure normalized branches the reciprocal coefficients are simply indicator of divisibility by 2 or 3.
    A=[int(w%(2 if a2 else 3)==0) for w in range(7)]
    B,C,D=[1,0],[1,0],[1,0]
    for w in range(2,min(6,c+d)+1):
        rows=list(range(2-w,3))
        active=[0]+([1] if w<=c else [])+([2] if w<=d else [])
        mat=[tuple((coeff(c,d,k), coeff(c-w,d,k), coeff(c,d-w,k))[i] for i in active) for k in rows]
        # Construct known-order terms by convolution grouped around C/D factors.
        rhs=[]
        for k in rows:
            total=0
            for j in range(min(c,w-1)+1):
                for l in range(min(d,w-j,w-1)+1):
                    n=w-j-l
                    for h in range(n+1):
                        if n-h>=len(B):continue
                        total+=C[j]*D[l]*A[h]*B[n-h]*coeff(c-j,d-l,k+h)
            rhs.append(-total%p)
        for ix in itertools.combinations(range(len(rows)),len(active)):
            X=tuple(mat[i] for i in ix); dd=det(X)%p
            if dd:break
        else:return ['SINGULAR',w]
        sol=[]
        for k in range(len(active)):
            Y=tuple(row[:k]+(rhs[ix[j]],)+row[k+1:] for j,row in enumerate(X))
            sol.append(det(Y)*pow(dd,-1,p)%p)
        if any((sum(x*y for x,y in zip(row,sol))-r)%p for row,r in zip(mat,rhs)):return ['EXCLUDED',w]
        for i,S in enumerate((B,C,D)):
            S.append(sol[active.index(i)] if i in active else 0)
    return ['NOT_EXCLUDED',min(6,c+d)]

a=json.loads((Path(__file__).parent/'moments/pure_low.json').read_text())
rows=a['rows']
keys=[('EXCLUDED','EXCLUDED'),('EXCLUDED','NOT_EXCLUDED'),('NOT_EXCLUDED','EXCLUDED'),('NOT_EXCLUDED','NOT_EXCLUDED')]
sel=[next(x for x in rows if (x[4][0],x[5][0])==key) for key in keys]+[rows[-1]]
for c,d,p,e,b2,b3 in sel:
    x,y=run(c,d,p,e,1,0),run(c,d,p,e,0,1)
    if (x,y)!=(b2,b3):raise ValueError((c,d,p,e,x,y,b2,b3))
    print(c,d,p,e,x,y)
if sum(r[4][0]==r[5][0]=='EXCLUDED' for r in rows)!=265:raise ValueError('count mismatch')
print('five cases all exact; tally 265 (from independent agent data)')
