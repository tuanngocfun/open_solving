from math import isqrt,lcm
from pathlib import Path
from fractions import Fraction
# Verify admissibility against all actual multiplicative-order rows through 10k.
checked=0
for p in range(3,10001,2):
    if any(p%j==0 for j in range(3,isqrt(p)+1,2)):continue
    d=1;a=2%p
    while a!=1:a=a*2%p;d+=1
    assert ((p%8 in [1,7]) == ((p-1)//d%2==0));checked+=1
# Verify exact periodic enumeration for trial d and P, without any primality assumption.
for d in range(1,100):
    step=lcm(2,d)
    for P in [10,20,57,100,541,1000]:
        p0=1+step*((P-1)//step+1)
        accept=lambda p: (p%8 in [1,7])==((p-1)//d%2==0)
        offsets=[k for k in range(8) if accept(p0+step*k)]
        brute=[p0+step*k for k in range(800) if accept(p0+step*k)]
        assert brute==[p0+step*(8*(j//len(offsets))+offsets[j%len(offsets)]) for j in range(len(brute))]
print('actual prime rows:',checked,'candidate enumeration cases:',99*6)
# Reconcile old/new unresolved sets (no losses allowed).
def read(path):return {int(l.split()[0]) for l in Path(path).read_text().splitlines()[1:]}
old=read('baseline/unclosed.tsv');new=read('pilot_wheel_unclosed.tsv');assert new<=old
print('1M old/new unresolved, additional exclusions:',len(old),len(new),len(old-new))
