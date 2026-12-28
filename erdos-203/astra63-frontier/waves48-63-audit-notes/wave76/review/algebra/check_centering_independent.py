"""Independent exact check of M1_CD and K0 for all 61 canonical shapes.
Build coefficients by convolution of (X+Y)^c(X+mY)^d; compute integer
Sylvester determinants with Bareiss, and trial-divide resultant support only.
"""
from math import comb, gcd
from itertools import product

def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def coeff(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:
        return [0]
    return [comb(c,v-i)*comb(d,i) if 0<=v-i<=c else 0 for i in range(d+1)]
def trim(p):
    while len(p)>1 and p[-1]==0:
        p.pop()
    return p
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            r[i+j]+=x*y
    return trim(r)
def sub(p,q):
    z=[0]*max(len(p),len(q))
    for i,x in enumerate(p):z[i]+=x
    for i,y in enumerate(q):z[i]-=y
    return trim(z)
def evalp(p,x,q=None):
    r=0
    for z in reversed(p):
        r=r*x+z
        if q is not None:r%=q
    return r
def clean(p):
    p=trim(list(p))
    need(p!=[0],'zero polynomial')
    while len(p)>1 and p[0]==0:
        p=p[1:]
    while len(p)>1 and sum(p)==0:
        z=[0]*(len(p)-1)
        z[-1]=p[-1]
        for j in range(len(z)-2,-1,-1):
            z[j]=p[j+1]+z[j+1]
        need(p[0]+z[0]==0,'division by m−1')
        p=trim(z)
    cont=0
    for x in p:cont=gcd(cont,x)
    return cont,[x//cont for x in p]
def res(p,q):
    n,m=len(p)-1,len(q)-1
    if n==0:return p[0]**m
    if m==0:return q[0]**n
    # Sylvester matrix; Bareiss elimination with row pivots and exact divisions.
    N=n+m
    rows=[]
    for i in range(m):
        rows.append([0]*i+list(reversed(p))+[0]*(m-i-1))
    for i in range(n):
        rows.append([0]*i+list(reversed(q))+[0]*(n-i-1))
    prev,sign=1,1
    for i in range(N-1):
        j=next((j for j in range(i,N) if rows[j][i]),None)
        if j is None:return 0
        if j!=i:
            rows[i],rows[j]=rows[j],rows[i]
            sign=-sign
        piv=rows[i][i]
        for j in range(i+1,N):
            for k in range(i+1,N):
                z=rows[j][k]*piv-rows[j][i]*rows[i][k]
                need(z%prev==0,'Bareiss nonexact division')
                rows[j][k]=z//prev
            rows[j][i]=0
        prev=piv
    return sign*rows[-1][-1]
def factor_19(n):
    # Every resultant of current 61 shapes factors into small primes <=19.
    f={}
    for p in (2,3,5,7,11,13,17,19):
        e=0
        while n>0 and n%p==0:
            n//=p;e+=1
        if e:f[p]=e
    need(n==1,f'nontrivial residual={n}')
    return f

def main():
    shapes=[]
    n_proper=0
    max_bits=0
    large=[]
    kc,dc=set(),set()
    for a in range(3,12):
        b=11
        for d in range(2,(a+9)//2+1):
            c=a+9-d
            t=(a,b,c,d)
            mx=max(t)
            K=coeff(a-1,b-1,c,d)
            D=sub(mul(coeff(a-2,b-1,c-1,d),coeff(a-1,b-2,c,d-1)),
                  mul(coeff(a-2,b-1,c,d-1),coeff(a-1,b-2,c-1,d)))
            kcont,k=clean(K);dcont,det=clean(D)
            kf,df=factor_19(kcont),factor_19(dcont)
            kc.update(kf);dc.update(df)
            need(all(p<=mx for p in kf|df),f'large content {t}')
            r=abs(res(k,det))
            f=factor_19(r)
            max_bits=max(max_bits,r.bit_length())
            if r.bit_length()>140:large.append(t)
            for p in f:
                if p<=mx:continue
                n_proper+=1
                common=[m for m in range(2,p) if evalp(K,m,p)==evalp(D,m,p)==0]
                need(not common,f'BAD {t} q={p} roots={common}')
            print(t, 'Kcont',kcont,'Dcont',dcont,'res_bits',r.bit_length(),'factorization',f)
            shapes.append(t)
    need(len(shapes)==61 and len(large)==8 and max_bits==284 and n_proper==61,'count mismatch')
    print('PASS 61 independent Bareiss resultants; 8 large; 284 bits; 61 proper prime/shape tests; content K0 primes',sorted(kc),'det primes',sorted(dc))
if __name__=='__main__':main()
