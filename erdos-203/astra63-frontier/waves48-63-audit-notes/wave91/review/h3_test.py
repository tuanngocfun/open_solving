"""Independent finite checks of W91 blueprint; no prime realizability claim."""
from itertools import product

def check(q, lines, claimed):
    if len(lines) != claimed or len(set(lines)) != claimed:
        raise ValueError('count')
    misses = [(x,y) for x,y in product(range(q), repeat=2)
              if not any((a*x+b*y-c)%q==0 for a,b,c in lines)]
    if misses:
        raise ValueError(misses[0])
    counts = [sum((a,b)==n for a,b,c in lines) for n in {(a,b) for a,b,c in lines}]
    print(q, len(lines), len(counts), max(counts), len(misses))
    return max(counts)
print('q lines directions max_parallel misses')
for q in (3,5,7,43):
    check(q, [(1,0,c) for c in range(q)], q)
    check(q, [(1,0,0)]+[(-m,1,0) for m in range(q)], q+1)
    S={i*i%q for i in range(1,q)}
    N=set(range(1,q))-S
    lines=([(1,0,c) for c in S|{0}]+[(0,1,c) for c in N|{0}]
           +[(-m,1,0) for m in N])
    if check(q,lines,(3*q+1)//2)>=q:
        raise ValueError('full parallel family')
q=3
for c in (0,1):
    both=[(x,y) for x,y in product(range(q*q),repeat=2)
          if x==0 and (x+q*y-c)%(q*q)==0]
    print('mod 9 intersection c=', c, both)
