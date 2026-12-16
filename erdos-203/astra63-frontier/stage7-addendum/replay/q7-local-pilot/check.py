"""Finite pure/noncube q=7 pilot; uses the archived stage-7 checker."""
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import isqrt,lcm,prod
import sys
from pathlib import Path
D=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(D/'stages-five-seven'))
import check_stage7_split as old
def coef(t):
    _,d,s=t
    return (d,1) if s else (1,d)
def exact(q,A,B):
    ts=sorted({d[q] for d in (A,B) if q in d},reverse=True)
    if len(ts)<2:return tuple(ts)
    M,a,s=ts[0]; N=ts[1][0]
    u,v=coef(ts[0]); x,y=coef(ts[1])
    # The depth of the free variable after eliminating the first pivot.
    z=u*y-v*x
    while N>1 and z%q==0:
        z//=q; N//=q
    return (ts[0],(N,0,not s)) if N>1 else (ts[0],)

@cache
def free_anchor(n2,n3):
    k2=[(x,y) for x,y in product(range(16),repeat=2) if all(old.form((min(m,16),a,s),x,y)==0 for m,a,s in n2)]
    k3=[(x,y) for x,y in product(range(9),repeat=2) if all(old.form((min(m,9),a,s),x,y)==0 for m,a,s in n3)]
    n=len(k2)*len(k3)
    rows=[]
    for R in old.anchors:
        pieces={}
        for i,((x,y),(u,v)) in enumerate(product(k2,k3)):
            key=(old.form(R[2],x,y) if 2 in R else 0,old.form(R[3],u,v) if 3 in R else 0)
            pieces[key]=pieces.get(key,0)|(1<<i)
        if len(pieces)==R.get(2,(1,))[0]*R.get(3,(1,))[0]:
            rows.append(tuple(pieces.values()))
    if not rows:return F(1)
    rows=sorted(rows,key=len)
    # Upper bound the survivor density using subsets; ignore any anchor
    # not guaranteed to meet every translate of the predecessor kernel.
    # Normalize the first offset by a translation in the kernel.
    best=0
    for group in (rows[:4],rows[:5]):
        first,*others=group
        if len(group)==5 and prod(map(len,others))>100000:continue
        u=first[0]
        for rr in others:u|=rr[0]
        m=u.bit_count()
        for combo in product(*others):
            u=first[0]
            for mask in combo:u|=mask
            m=min(m,u.bit_count())
        best=max(best,m)
    return 1-F(best,n)

def unit_tests():
    for q in (2,3,5):
        ts=[(q**a,b,s) for a in (1,2) for b in range(q**a) for s in (False,True) if not s or b%q==0]
        for t,u in product(ts,repeat=2):
            N=max(t[0],u[0]);w=exact(q,{q:t},{q:u})
            for x,y in product(range(N),repeat=2):
                assert (old.form(t,x,y)==old.form(u,x,y)==0)==all(old.form(v,x,y)==0 for v in w)
    # Parallel mod 2, but the determinant is nonzero mod 4.
    assert exact(2,{2:(4,0,False)},{2:(4,2,False)})==((4,2,False),(2,0,True))

def density_5(V):
    if not V:return F(1,4) # distorted full-fibre cap
    points=[(x,y) for x,y in product(range(5),repeat=2) if all(old.form((min(5,m),a,s),x,y)==0 for m,a,s in V)]
    return F(sum((x+y)%5==0 for x,y in points),len(points))

def main():
    unit_tests()
    rows=[]
    for p in range(5,100002,2):
        if p==71 or any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        e=lcm(old.order(2,p),old.order(3,p))
        if e>50000 or (p-1)//e>2 or max(old.factors(e))!=7:continue
        rows.append((p,old.row(p),p-1==2*e and e%2==0))
    assert len(rows)==74 and sum(I for _,_,I in rows)==31
    # Independent order-first census: reconstruct using exponent tests,
    # without using the multiplicative-order routine above.
    verify=[]
    for e in range(7,50001,7):
        fs=old.factors(e)
        if max(fs)!=7:continue
        for h in (1,2):
            p=h*e+1
            if p==71 or any(p%d==0 for d in range(2,isqrt(p)+1)):continue
            if not all(pow(g,e,p)==1 for g in (2,3)):continue
            if any(all(pow(g,e//r,p)==1 for g in (2,3)) for r in fs):continue
            verify.append((p,h==2 and e%2==0))
    assert sorted(verify)==sorted((p,I) for p,_,I in rows)
    total=[F(0)]*4
    ranking=[]
    for (p,A,I),(u,B,J) in product(rows,repeat=2):
        if not(I or J):continue
        T,U,V=[old.reduce_forms(A,B,r) for r in (2,3,5)]
        S,W,X=[exact(r,A,B) for r in (2,3,5)]
        g=F(7,6)**sum(old.direction(D[7],7)==2 for D in (A,B))
        h=F(19,25) if A[7][0]==B[7][0]==7 and old.direction(A[7],7)!=old.direction(B[7],7) else F(1)
        raw=F(10000,4*19*81*A[7][0]*B[7][0])
        def value(T,U,V,t):
            z=raw
            for m,_,_ in T+U+V:z/=m
            if V:z*=F(5,4)
            c=density_5(V)
            return z*t*(h+(g-h)*c)
        a=value(T,U,V,old.retained(T,U))
        b=value(S,W,X,old.retained(S,W))
        c=value(T,U,V,free_anchor(T,U))
        d=value(S,W,X,free_anchor(S,W))
        vals=(a,min(a,b),min(a,c),min(a,b,c,d))
        for i,x in enumerate(vals):total[i]+=x
        if a>vals[3]:ranking.append((a-vals[3],p,u))
    assert int(total[0]*10**15)==15987345496728
    assert total[3]<=min(total[1:3])<=total[0]
    assert total[1]==total[3]==F(888284462510545423,65396742242673623040)
    assert total[2]==total[0]
    assert total[0]-total[3]==F(168466982232396011,70067938117150310400)
    assert len(ranking)==634
    for label,v in zip(('pinned local diagnostic','exact predecessor','exact anchor subsets','combined pointwise minimum'),total):print(label,v,float(v))
    print('saving',total[0]-total[3],float(total[0]-total[3]),'terms improved',len(ranking), 'largest', sorted(ranking,reverse=True)[:8])
if __name__=='__main__':main()
