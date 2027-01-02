"""Independent exact QR matrix identity and cofactor audit, stdlib only."""
import json
from fractions import Fraction
from math import isqrt

def check(condition, context):
    if not condition:
        raise ValueError(context)

def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))

def det_bareiss(rows):
    a = [r[:] for r in rows]
    n = len(a)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for j in range(n-1):
        pivot = next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j],a[pivot] = a[pivot],a[j]
            sign=-sign
        v=a[j][j]
        for i in range(j+1,n):
            ai=a[i]
            x=ai[j]
            for h in range(j+1,n):
                z,r=divmod(v*ai[h]-x*a[j][h],prev)
                check(r==0,"Bareiss exact divisibility")
                ai[h]=z
            ai[j]=0
        prev=v
    return sign*a[-1][-1]

def det_mod(rows,q):
    a=[[x%q for x in r] for r in rows]
    n=len(a); d=1
    for j in range(n):
        i=next((i for i in range(j,n) if a[i][j]),None)
        if i is None:
            return 0
        if i!=j:
            a[i],a[j]=a[j],a[i];d=-d
        p=a[j][j];d=d*p%q
        inv=pow(p,-1,q)
        for i in range(j+1,n):
            t=a[i][j]*inv%q
            for h in range(j+1,n):
                a[i][h]=(a[i][h]-t*a[j][h])%q
            a[i][j]=0
    return d%q

def minor(m,rs,cs):
    return [[v for j,v in enumerate(row) if j not in cs] for i,row in enumerate(m) if i not in rs]

def verify(q,orientation):
    k=(q-1)//2
    res={x*x%q for x in range(1,q)}
    M=[[int((orientation*(j-i))%q in res) for j in range(q)] for i in range(q)]
    det=det_bareiss(M)
    expected=k*((q-(-1 if q%4==3 else 1))//4)**k
    check(det==expected,("det",q,orientation))
    check(det_mod(M,q)==det%q==k,("mod",q,orientation))
    if q%4==1:
        den=k
        num=[[2*(M[i][j]+int(i==j))-1 for j in range(q)] for i in range(q)]
    else:
        a=(q+1)//4; l=(q-3)//4
        den=a*k
        num=[[k*M[j][i]-l for j in range(q)] for i in range(q)]
    check(den%q!=0,("unit denominator",q))
    check(all(sum(M[i][h]*num[h][j] for h in range(q))==den*int(i==j) for i in range(q) for j in range(q)),("rational inverse",q,orientation))
    # Jacobi identity for all complementary one-row/one-column minors:
    cof_nonzero=0
    cof_direct=0
    for i in range(q):
        for j in range(q):
            c=Fraction(det*num[j][i],den)*(-1)**(i+j)
            check(c.denominator==1,("cofactor integral",q,i,j))
            check(bool(c)==bool(c.numerator%q),("nonzero over Q and F_q agree",q,i,j))
            cof_nonzero+=bool(c)
            if q<=13:
                r=minor(M,{i},{j})
                check(det_bareiss(r)==c and det_mod(r,q)==c.numerator%q,("direct cofactor",q,i,j))
                cof_direct+=1
    check(cof_nonzero==(q*q if q>=5 else q),("nonzero cofactor count",q))
    # Principal codimension 2 minors vanish for symmetric Paley circulant.
    principal2=0
    principal2_direct=0
    if q%4==1:
        for i in range(q):
            for j in range(i+1,q):
                c=Fraction(det*(num[i][i]*num[j][j]-num[i][j]*num[j][i]),den*den)
                check(c==0,("principal2",q,i,j))
                principal2+=1
                if q<=17:
                    r=minor(M,{i,j},{i,j})
                    check(det_bareiss(r)==0 and det_mod(r,q)==0,("direct principal2",q,i,j))
                    principal2_direct+=1
    return dict(q=q,orientation=orientation,det=str(det),det_bits=det.bit_length(),det_mod_q=det%q,cofactors=q*q,nonzero_cofactors=cof_nonzero,direct_cofactors=cof_direct,zero_principal_codim2=principal2,direct_principal_codim2=principal2_direct)

def main():
    records=[verify(q,s) for q in range(3,62,2) if is_prime(q) for s in (1,-1)]
    print(json.dumps(dict(status="PASS",prime_count=len(records)//2,matrices=len(records),cofactor_count=sum(r["cofactors"] for r in records),direct_cofactors=sum(r["direct_cofactors"] for r in records),zero_principal_codim2=sum(r["zero_principal_codim2"] for r in records),direct_principal_codim2=sum(r["direct_principal_codim2"] for r in records),records=records),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
