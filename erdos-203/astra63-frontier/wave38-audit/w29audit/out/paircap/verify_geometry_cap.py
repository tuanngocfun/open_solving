#!/usr/bin/env python3
"""Exact local geometry-aware BBMST cap; no inherited producer dependencies."""
from fractions import Fraction as F
from itertools import combinations
from random import Random

def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)

def mask(q, a,b,c,depth=None):
    mod=depth or q
    return sum(1<<(x*q+y) for x in range(q) for y in range(q) if (a*x+b*y-c)%mod==0)

def fields(q):
    return [mask(q,1,s,c) for s in range(q) for c in range(q)]+[mask(q,0,1,c) for c in range(q)]

def data(N,A,rows):
    # Return integer counts. For bitsets that represent empty sets, max is zero.
    B=0
    for cell in rows:
        B|=cell
    bc=A.bit_count(); ac=B.bit_count()
    beta=(A&B).bit_count()
    aa=[cell.bit_count() for cell in rows]
    bi=[(A&cell).bit_count() for cell in rows]
    bij=sum((A&r&s).bit_count() for r,s in combinations(rows,2))
    # Multiply all defect terms by N^2.
    defect=bc*ac-N*beta
    first=sum(max(0,bc*x-N*y) for x,y in zip(aa,bi))
    T=first+(N-bc)*min(bij,sum(bi)-max(bi,default=0))
    # The exact duplicate identity in counts:
    dupA=sum(bi)-beta
    dupX=sum(aa)-ac-dupA
    signedfirst=sum(bc*x-N*y for x,y in zip(aa,bi))
    require(defect==signedfirst+(N-bc)*dupA-bc*dupX,'defect identity')
    require(dupA>=0 and dupX>=0 and T>=0 and defect<=T,'defect cap')
    return bc,ac,beta,aa,bi,bij,T

def check(N,A,rows,deltas):
    bc,ac,betac,aa,bi,bij,T=data(N,A,rows)
    b=F(bc,N); a=F(ac,N); beta=F(betac,N)
    for delta in deltas:
        d=min(a,delta); D=1/(1-delta)
        phi=d/a if a else F(0)
        exact=(b-phi*beta)/(1-d)
        # Independent explicit normalized hit/nonhit counts:
        survivors=F(bc-betac,N-ac) if ac<N else F(0)
        hits=F(betac,ac) if ac else F(0)
        surv_weight=(1-a)/(1-d)
        hit_weight=(a-d)/(1-d)
        require(surv_weight+hit_weight==1,'mass')
        # a=0 and ac=N are automatically fine.
        require(exact==surv_weight*survivors+hit_weight*hits,'kernel direct count')
        require(exact==b+phi*(b*a-beta)/(1-d),'exact defect')
        crude=min(1,D*b,b+D*b*F(sum(aa),N))
        improved=min(crude,b+D*F(T,N*N))
        require(0<=exact<=improved<=crude,'local cap')
    return len(deltas)

def main():
    deltas=(F(0),F(3,20),F(1,2),F(4,5))
    cases=0
    for q in (2,3):
        N=q*q
        ls=fields(q)
        targets=[0,(1<<N)-1]+ls+[1<<i for i in range(N)]
        for selector in range(1<<len(ls)):
            rows=[l for i,l in enumerate(ls) if selector>>i&1]
            for A in targets:
                cases+=check(N,A,rows,deltas)
    random=Random(203)
    for q in (5,7,11):
        N=q*q
        ls=fields(q)
        for _ in range(500):
            rows=random.sample(ls,random.randrange(min(len(ls),10)+1))
            A=random.choice(ls+[1<<random.randrange(N)])
            cases+=check(N,A,rows,deltas)
        # A:x=0, B_i:y=s*x, all concurrent at (0,0)
        A=mask(q,1,0,0)
        rows=[mask(q,-s,1,0) for s in range(q)]
        for n in range(1,q+1):
            chosen=rows[:n]
            bc,ac,betac,*_=data(N,A,chosen)
            defect=F(bc*ac-N*betac,N*N)
            require(defect==F((n-1)*(q-1),q**3),'sharp concurrent defect')
            cases+=check(N,A,chosen,deltas)
        # All parallel bad cells transverse to A, any saturation.
        for n in range(q+1):
            chosen=[mask(q,0,1,c) for c in range(n)]
            bc,ac,betac,*_=data(N,A,chosen)
            require(bc*ac==N*betac,'parallel union independence')
            cases+=check(N,A,chosen,deltas)
    for r in (2,3,5):
        q=r*r; N=q*q
        for _ in range(200):
            v=random.choice((r,q)); w=random.choice((r,q))
            A=mask(q,1,0,random.randrange(v),v)
            a=random.randrange(w)
            B=mask(q,a,1,random.randrange(w),w)
            bc,ac,betac,*_=data(N,A,[B])
            require(bc*ac==N*betac,'unit determinant high-depth')
            cases+=check(N,A,[B],deltas)
    # Counterexample to grouping by mod-r slope at higher depth.
    N=81; A=mask(9,1,0,0); B1=mask(9,0,1,0); B2=mask(9,3,1,0)
    b,a,betac,*_=data(N,A,[B1,B2])
    require((b,a,betac)==(9,15,1),'mod9 counts')
    require(F(b*a-N*betac,N*N)==F(2,243),'mod9 defect')
    cases+=check(N,A,[B1,B2],deltas)
    # DP1 counterexample local q=11, target point and one line.
    q=11; N=q*q; A=1
    B=mask(q,1,8,1)
    require((A&B)==0,'q11 overlap')
    bc,ac,betac,*_=data(N,A,[B])
    actual=F(bc,N-ac); old=F(bc,N)/F(17,20)
    require(actual==F(1,110) and F(1,N)<actual<old,'DP1 witness')
    cases+=check(N,A,[B],deltas)
    # Nonuniform predecessor law integration, all fixed fibres.
    q=5; N=q*q; A=mask(q,1,0,0)
    rows=[mask(q,0,1,0),mask(q,-1,1,0),mask(q,1,0,1)]
    profiles=[(F(1,7),()),(F(2,7),(0,)),(F(3,7),(0,1)),(F(1,7),(0,1,2))]
    for delta in deltas:
        D=1/(1-delta); b=F(A.bit_count(),N)
        actual=F(0); first=F(0); second=F(0); crude=F(0)
        # Last prefix excluded from E0 to check true joint integration.
        prior_mass=sum(weight for weight,ids in profiles[:-1])
        for weight,ids in profiles[:-1]:
            bc,ac,betac,aa,bi,bij,T=data(N,A,[rows[i] for i in ids])
            a=F(ac,N); beta=F(betac,N); d=min(delta,a)
            actual+=weight*(b-(d/a if a else 0)*beta)/(1-d)
            first+=weight*sum(max(0,b*F(x,N)-F(y,N)) for x,y in zip(aa,bi))
            second+=weight*F(bij,N)
            crude+=weight*b*F(sum(aa),N)
        cap=min(D*b*prior_mass,b*prior_mass+D*crude,b*prior_mass+D*(first+(1-b)*second))
        require(actual<=cap,'integration')
        cases+=1
    print('PASS',cases,'exact local and predecessor-integrated cap checks')
    print('q=11 DP1 point:',F(1,121),'actual:',F(1,110),'old D cap:',F(20,2057))
    print('mod9 transverse-but-slope-grouping defect:',F(2,243))
    print('All-transverse concurrent F_r bound attained on r=5,7,11; parallel union exact.')

if __name__=='__main__':
    main()
