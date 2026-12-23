"""Independent generalized CRT density and finite multicomponent stress test."""
from math import gcd,lcm
from itertools import combinations,product
from random import Random
from collections import Counter
def check(b,msg):
    if not b:raise RuntimeError(msg)
rows=[(114689,68922,57344),(163841,94362,40960),(557057,106800,139264)]
L=lcm(*(d for p,a,d in rows))
ks=[]
for (_,a,d),(_,b,e) in combinations(rows,2):
    g=gcd(d,e);k=g//gcd(g,a-b);ks.append(k)
    print("pair",d,e,"gcd",g,"difference",a-b,"k divisor",k)
K=lcm(*ks)
check(K*L==19964887040,"CRT index")
print("CRT index",K*L,"k period",K,"l period",L)

# Independent finite set evaluation with arbitrary multicomponent intersections.
# Each synthetic primitive-normal congruence is attached to a fixed modulus.
def mask(atoms,mod):
    return sum(1<<(x*mod+y) for x,y in product(range(mod),repeat=2)
        if all((a*x+b*y-c)%d==0 for a,b,c,d in atoms))
def union(ms):
    m=0
    for t in ms:m|=t
    return m
def subfibres(A,q):
    m=q*q;out=[]
    for x0,y0 in product(range(q),repeat=2):
        bits=[1<<((x0+q*x)*m+(y0+q*y)) for x,y in product(range(q),repeat=2)]
        out.append(sum(1<<i for i,b in enumerate(bits) if A&b))
    return out
def project(a,q):
    return tuple((u,v,c,d//q if d==q*q else d) for u,v,c,d in a)
def new_mask(G,q):
    return mask(tuple(z for a in G for z in project(a,q)),q*q)

rng=Random(9033)
counts=Counter()
for q in (2,3,5):
    full=(1<<(q*q))-1
    def atom():
        d=rng.choice([q,q*q]);u,v=rng.randrange(d),rng.randrange(d)
        while u%q==v%q==0:u,v=rng.randrange(d),rng.randrange(d)
        return u,v,rng.randrange(d),d
    for _ in range(1500):
        # Include exactly q separate maximal sets with random additional atoms,
        # so each proper subfamily fails by local area even when nonparallel.
        G=[tuple([atom() for _ in range(rng.randrange(1,4))]+[(1,0,rng.randrange(q*q),q*q)]) for _ in range(q)]
        old=[subfibres(mask(a,q*q),q) for a in G]; n=subfibres(new_mask(G,q),q)
        for j in range(q*q):
            if union([x[j] for x in old])==full:
                check(all(x[j]!=0 for x in old),"full fibre missing set")
                check(n[j]==full,"contraction lost full fibre")
                counts[q,"hit"]+=1
            counts[q,"fibre"]+=1
    # Non-vacuous all-q covering cases: grid with vertical q strips on fibres
    # and lower-depth extra atoms, arbitrary residues chosen coherently.
    for x0,y0 in product(range(q),repeat=2):
        G=[((1,0,x0+q*t,q*q),(0,1,y0,q)) for t in range(q)]
        old=[subfibres(mask(a,q*q),q) for a in G];n=subfibres(new_mask(G,q),q)
        j=x0*q+y0
        check(union([x[j] for x in old])==full and n[j]==full,"coherent case")
        counts[q,"constructed"]+=1
print("activation cases",dict(counts))
# OR alternatives: construct cover with one chosen representative per direction,
# another candidate impossible on this fibre, and detect unsound intersection merging.
for q in (2,3,5):
    G=[((1,s,0,q*q),) for s in range(q)]+[((0,1,0,q*q),),((1,0,1,q), (0,1,0,q*q))]
    old=subfibres(union(mask(a,q*q) for a in G),q)[0]
    good=subfibres(new_mask(G[:-1],q),q)[0];wrong=subfibres(new_mask(G,q),q)[0]
    check(old==(1<<(q*q))-1 and good==old and wrong==0,"OR alternative")
    print("OR branch essential q",q)
