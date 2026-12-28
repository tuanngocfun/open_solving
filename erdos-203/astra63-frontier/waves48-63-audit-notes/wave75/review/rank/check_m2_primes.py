"""Unconditional integer trial-primality check for the 35 printed M2 primes."""
import re,sys,math
from pathlib import Path
s=Path(sys.argv[1]).read_text()
primes={int(x) for x in re.findall(r'CHECKING M_2 .*? q=(\d+)',s)}
if len(primes)!=35: raise ValueError(len(primes))
for p in sorted(primes):
    if p<2 or p%2==0 or any(p%d==0 for d in range(3,math.isqrt(p)+1,2)): raise ValueError(p)
    print(p,'trial_division_through',math.isqrt(p),'PRIME')
print('35/35 PRIME')
