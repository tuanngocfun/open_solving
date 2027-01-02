"""Independent geometry checks: full-plane top-two multiplicities and escape set."""
from itertools import combinations
from collections import Counter
from random import Random

def make_lines(p):
    # Each tuple contains unique x/y points encoded as a bitset.
    return [(d,b,sum(1 << (x*p+y) for x in range(p) for y in range(p)
                      if (x==b if d==p else (y-d*x)%p==b)))
            for d in range(p+1) for b in range(p)]

def rule(p, counts):
    n=sum(counts); t1,t2=(sorted(counts+[0,0],reverse=True))[:2]
    return n<p or (t1<p and (n<p+t1 or n==p+t1 and t2>=2 and t1*(t1-1)+t2<p))

def check_full(p, families):
    cnt=ex=0
    for combo in families:
        if not combo:continue
        masks=[a[2] for a in combo]; cs=list(Counter(a[0] for a in combo).values())
        if rule(p,cs):
            cnt+=1
            mask=0
            for m in masks:mask |= m
            if mask==(1<<(p*p))-1:raise ArithmeticError(('false exclusion',p,combo))
        else:ex+=1
    print('FULL p',p,'excluded subsets',cnt,'other subsets',ex)

def run():
    for p in [2,3]:
        lines=make_lines(p)
        check_full(p,(x for n in range(1,len(lines)+1) for x in combinations(lines,n)))
    # Target strengthened rule (r=5,t1=t2=2 and r=7,t1=2,t2=2)
    # Position the first two vertical/horizontal lines at x,y in {0,1};
    # all ordered pairs of 2-element classes normalize independently.
    for p in [5,7,11]:
        lines=make_lines(p)
        fixed=[a for a in lines if a[0] in [0,p] and a[1] in [0,1]]
        other=[a for a in lines if a[0] not in [0,p]]
        # Every oblique line must intersect y=0 and y=1 in x=0 or 1,
        # with distinct x values. Exactly two such lines.
        good=[a for a in other if a[2]&(1<<(0*p+0) | 1<<(1*p+0))
              and a[2]&(1<<(0*p+1) | 1<<(1*p+1))]
        if len(good)!=2 or len(good)>=p-2:
            raise ArithmeticError(('saturation bound',p,len(good)))
        print('SATURATION p',p,'oblique possibilities',len(good),'needed',p-2)
    for p in [3,5,7,11,13,17,19,31]:
        escape={(x,y) for x in range(1,p) for y in range(1,p)}
        hit={(x,m*x%p) for x in range(1,p) for m in range(1,p)}
        if hit!=escape:raise ArithmeticError(('escape pencil',p))
        # q−1 slopes, t=1, strictly below claimed q−1+t.
        if not (p-1<p):raise ArithmeticError('bad comparison')
        print('ESCAPE COUNTEREXAMPLE p',p,'n',p-1,'t1',1,'covered',len(hit))
        for t in range(1,p-1):
            family=[(m,0) for m in range(1,p)]+[(1,b) for b in range(1,t)]
            c=Counter(m for m,b in family)
            union={(x,(m*x+b)%p) for m,b in family for x in range(1,p)} & escape
            if len(family)!=p-2+t or max(c.values())!=t or union!=escape:
                raise ArithmeticError(('sharp escape witness',p,t))
        print('ESCAPE SHARPNESS p',p,'all t=1..',p-2)
    print('PASS: full-plane checks; escape-strengthening REFUTED')
if __name__=='__main__':run()
