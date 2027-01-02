"""Independent council replay: exact QR minor counts and modular nonvanishing."""
from fractions import Fraction as F
from math import comb
from itertools import combinations
import json
from pathlib import Path

H = Path(__file__).parent
def need(x,msg):
    if not x:
        raise ValueError(msg)
def det(a):
    a=[list(map(F,row)) for row in a]
    d=F(1)
    n=len(a)
    for k in range(n):
        i=next((i for i in range(k,n) if a[i][k]),None)
        if i is None: return 0
        if i!=k: a[i],a[k]=a[k],a[i];d=-d
        p=a[k][k];d*=p
        for i in range(k+1,n):
            c=a[i][k]/p
            for j in range(k+1,n): a[i][j]-=c*a[k][j]
            a[i][k]=0
    need(d.denominator==1,'integral determinant')
    return int(d)

def sub(m, rows, cols):
    return [[v for j,v in enumerate(row) if j not in cols] for i,row in enumerate(m) if i not in rows]

data=json.loads((H/'qr_independent.json').read_text())['records']
out=[]
for q in [3,5,7,11,13,17,19,23,29]:
    r=(q-1)//2
    R={i*i%q for i in range(1,q)}
    m=[[int((j-i)%q in R) for j in range(q)] for i in range(q)]
    k=(q-1)//4 if q%4==1 else (q+1)//4
    lam=k-1
    # B proportional to inverse; avoid fractions. q=1 mod4: r M^-1 = B.
    # q=3 mod4: kr M^-1 = B.
    scale=r if q%4==1 else k*r
    B=[[2*(m[i][j]+int(i==j))-1 if q%4==1 else r*m[j][i]-lam for j in range(q)] for i in range(q)]
    for i in range(q):
        for j in range(q):
            need(sum(m[i][l]*B[l][j] for l in range(q))==scale*int(i==j),'inverse product')
    D=det(m); need(D==r*k**r and D%q==r,'det')
    pairs=list(combinations(range(q),2))
    c1=sum(v!=0 for row in B for v in row); cm=sum(v%q!=0 for row in B for v in row)
    need(c1==cm==(3 if q==3 else q*q),'cofactor count')
    c2=cm2=principal=0
    for i,j in pairs:
        for a,b in pairs:
            d=B[i][a]*B[j][b]-B[i][b]*B[j][a]
            c2+=d!=0;cm2+=d%q!=0
            if (i,j)==(a,b): principal+=d!=0
            need((d!=0)==(d%q!=0),'field nonzero equivalence')
    formula=3 if q==3 else (q*r//2*(r*(q-r)+(r+2)*(q-r-2)) if q%4==1 else comb(q,2)*(2*r*k+k*k))
    need(c2==cm2==formula,'codim2 formula')
    need(principal==(comb(q,2) if q%4==3 and q>=7 else 0),'principal count')
    # Independently sample original complements, including nonsymmetric signs.
    C1=C2=0
    for i in range(min(q,3)):
        for j in range(q):
            a=det(sub(m,{i},{j}))
            need(F((-1)**(i+j)*a,D)==F(B[j][i],scale),'direct cofactor')
            C1+=1
    for row in pairs[::max(1,len(pairs)//7)]:
        for col in pairs[::max(1,len(pairs)//7)]:
            i,j=row;a,b=col
            d=det(sub(m,set(row),set(col)))
            invminor=B[a][i]*B[b][j]-B[a][j]*B[b][i]
            need(F((-1)**(i+j+a+b)*d,D)==F(invminor,scale**2),'direct minor')
            C2+=1
    rec=next(x for x in data if x['q']==q)
    need(rec['det']==D and rec['minor1_nonzero']==c1 and rec['minor2_nonzero']==c2 and rec['principal2_nonzero']==principal,'peer receipt match')
    out.append(dict(q=q,det=D,minor1_nonzero=c1,minor2_nonzero=c2,principal2_nonzero=principal,minor1_total=q*q,minor2_total=len(pairs)**2,direct1=C1,direct2=C2))
print(json.dumps({'status':'PASS','records':out,'totals':{k:sum(x[k] for x in out) for k in ['minor1_total','minor2_total','direct1','direct2']}},indent=2))
