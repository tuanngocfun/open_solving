from math import gcd,lcm,isqrt
from collections import Counter
from pathlib import Path
def order(a,p):
    j=1;x=a%p
    while x!=1:j+=1;x=x*a%p
    return j
star=0;total=0
for p in range(7,98,2):
    if any(p%d==0 for d in range(3,isqrt(p)+1,2)):continue
    d=order(2,p);e=lcm(d,order(3,p));L=lcm(4,e)
    predicted=lcm(d//gcd(d,4),order(6,p))==e
    # All residues as raw group elements, independent of slope conventions.
    x=[pow(2,k,p) for k in range(L)];y=[pow(3,k,p) for k in range(L)]
    count=Counter(((k-l)%4,x[k]*y[l]%p) for k in range(L) for l in range(L))
    measured=len(count)==4*e
    assert predicted==measured,(p,predicted,measured)
    if measured:
        assert set(count.values())=={L*L//(4*e)},p
        star+=1
    total+=1
print('star surjectivity iff checked',total,'primes; surjective',star)
# replay set containment using independent prior outputs
def rows(path):
    return {int(line.split()[0]):tuple(map(int,line.split()[1:])) for line in Path(path).read_text().splitlines()[1:]}
old=rows('../d_wheel/pilot_wheel_unclosed.tsv');new=rows('run/unclosed.tsv')
assert new.keys()<=old.keys()
assert all(new[x][0]==old[x][0] and new[x][1]<=old[x][1] for x in new)
print('pointwise old/new residual ceilings:',len(old),len(new),'new exclusions',len(old)-len(new))
