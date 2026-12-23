from fractions import Fraction as F
from itertools import product, combinations

def need(c, msg):
    if not c:
        raise RuntimeError(msg)
def clip(alpha, d, cost, in_bad):
    if alpha == 0:
        return F(1)
    return (1-d/alpha)/(1-d) if in_bad else 1/(1-d)
def value(a, E, FB, d):
    if not a:
        return E
    return (a + E - d*(1 + FB/a))/(1-d)

delta = F(3,20)
D = 1/(1-delta)
a = F(1,5)
hv = value(a,F(8,5),F(0),delta)
lv = value(a,F(0),F(0),delta)
adaptive = (value(a,F(8,5),F(0),0)+lv)/2
need(hv == F(33,17) and lv==F(1,17), "Bellman individual endpoints")
need((hv+lv)/2==1 and adaptive==F(79,85), "Bellman total")
print('Bellman full/adaptive:',(hv+lv)/2,adaptive)

checks=0
# A 4-point uniform reference tests all binary bad sets and quarter-gridded f∈[0,1].
for flags in product((0,1), repeat=4):
    a=F(sum(flags),4)
    if a==0: continue
    for f in product((F(0),F(1,4),F(1,2),F(3,4),F(1)),repeat=4):
        E=sum(f)/4; FB=sum(v*w for v,w in zip(flags,f))/4
        dmax=min(a,delta)
        baseline=value(a,E,FB,dmax)
        for d in (F(0), dmax/2, dmax):
            direct=sum(clip(a,d,None,bool(b))*(b+c) for b,c in zip(flags,f))/4
            need(direct==value(a,E,FB,d),'functional identity')
            need(baseline<=direct,'[0,1] full-clipping optimum')
            checks+=1
print('Bellman no-go/exact identities:',checks)

# Block profile X=F11², Y=F7². B1 x0=0 and B2 x0=1.
X=list(product(range(11),repeat=2)); Y=list(product(range(7),repeat=2))
mass_x={}
for x in X:
    mass_x[x]=F(0) if x[0]==0 else (F(7,187)/11 if x[0]==1 else F(180,187)/99)
density={x:mass_x[x]*len(X) for x in X}
need(sum(mass_x.values())==1,'normalization')
need(max(density.values())==D,'X cap')
hit=0; ymarg={y:F(0) for y in Y}
for x in X:
    for y in Y:
        z=mass_x[x]/len(Y)
        ymarg[y]+=z
        need(z<=D**2/(len(X)*len(Y)),'joint cap')
        if x[0] in (0,1): hit+=z
need(all(z==F(1,len(Y)) for z in ymarg.values()), 'Y uniform, cap')
need(hit==F(7,187)==1-D*F(9,11),'optimality by safe capacity')
seq=F(1,10)
need(hit<seq,'improvement')
print('Block sequential/LP optimum:',seq,hit)
