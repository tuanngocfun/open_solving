#!/usr/bin/env python3
"""Independent local-cover census by bitmask subset dynamic recurrence."""
import json
from itertools import combinations
from pathlib import Path
from collections import Counter

def h(S,q,lim=15):
    # complete homogeneous coefficients via h_k(S∪{x})=h_k(S)+x h_{k-1}(S∪{x})
    v=[1]+[0]*lim
    for x in S:
        for i in range(1,lim+1):
            v[i]=(v[i]+x*v[i-1])%q
    return v

def ls(mask,q):
    return [j for j in range(q) if mask>>j&1]

def census(q, amax,bmax):
    subsets=[ls(i,q) for i in range(1<<q)]
    squares={i*i%q for i in range(1,q)}
    stats={}
    for i,A in enumerate(subsets):
        if not 2<=len(A)<=amax:continue
        for j,B in enumerate(subsets):
            if not 2<=len(B)<=bmax:continue
            groups=[0]*q
            for x in A:
                for y in B:
                    groups[(x+y)%q]|=1<<((x+2*y)%q)
            full=sum(1<<k for k,g in enumerate(groups) if g)
            d=[0]*(1<<q)
            for s in range(1,1<<q):
                bit=s&-s
                d[s]=d[s^bit]|groups[bit.bit_length()-1]
            cover=0
            C=(full-1)&full
            while C:
                D=d[full^C]
                if D and C.bit_count()+D.bit_count()<=q:
                    cover+=1
                C=(C-1)&full
            if not cover:continue
            ha,hb=h(A,q,6),h(B,q,6)
            a1,b1=ha[1],hb[1]
            anti=all((-x)%q in A for x in A)
            p2=sum(x*x for x in A)%q
            cls=lambda x: 'zero' if x==0 else 'square' if x in squares else 'nonsquare'
            pa,pb=any(ha[len(A)+1:]),any(hb[len(B)+1:])
            c=stats.setdefault((len(A),len(B)),Counter())
            vals={'total':True,'A1_zero':a1==0,'A1_zero_non_antipodal':a1==0 and not anti,'B1_zero':b1==0,'both_zero':a1==b1==0,
                  'h2_'+cls(ha[2]):True,'p2_'+cls(p2):True,'proxyA':pa,'proxyB':pb,'proxyEither':pa or pb}
            for k,v in vals.items():
                c[k]+=cover*int(v)
    agg=sum(stats.values(),Counter())
    return {'aggregate':dict(agg),'by_size':{str(k):dict(v) for k,v in sorted(stats.items())}}
def structured(q):
    ans=[]
    for a,b in combinations(range(1,(q+1)//2),2):
        A=[a,b,q-a,q-b]
        for O in combinations(range(q),2):
            B=[y for y in range(q) if y not in O]
            for d in (2,4,6):
                D=set(range((q-d)//2+1,(q-d)//2+1+d))
                C={(x+y)%q for x in A for y in B if (x+2*y)%q not in D}
                if 0<len(C)<=q-d:ans.append([sorted(A),B,sorted(C),sorted(D)])
    return ans
def control():
    q=13;m=2;A=[1,2,11,12]; B=[x for x in range(q) if x not in [6,7]]
    C=[0,1,2,6,7,11,12];D=[4,5,6,7,8,9]
    out=[]
    for u in range(q):
        a=[(x+u)%q for x in A]; c=[(x+u)%q for x in C];d=[(x+u)%q for x in D]
        pairs=sum((x+y)%q in c or (x+2*y)%q in d for x in a for y in B)
        out.append({'translate':u,'A1':h(a,q,1)[1],'cover_pairs':pairs})
    return {'A_mom':h(A,q),'B_mom':h(B,q),'translates':out}
if __name__=='__main__':
    r={'q5_full':census(5,4,4),'q7_2_3':census(7,3,3),'q7_2_4_2_3':census(7,4,3),'q7_full':census(7,6,6),
       'q11_structured':structured(11),'q13_structured':structured(13),'control':control()}
    print(json.dumps(r,indent=2))
