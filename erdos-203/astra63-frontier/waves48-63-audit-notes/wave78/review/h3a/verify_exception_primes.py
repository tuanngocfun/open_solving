"""Trial-divide every supplied residual prime and check the one quadratic discriminant."""
import json
from math import isqrt,prod
from pathlib import Path
here=Path(__file__).parent
ex=json.load(open(here/'all-k0.json'))['exceptions']
rt=json.load(open(here/'k0-roots.json'))
def require(x,msg):
    if not x:raise ValueError(msg)
def trial_prime(n):
    return n==2 or (n>2 and n%2 and all(n%d for d in range(3,isqrt(n)+1,2)))
for a,b in zip(ex,rt):
    q=b['q']
    require(trial_prime(q),f'not prime {q}')
    require(a['residual'] in (q,q*q),'factor product mismatch')
    if not b['roots']:
        a1,b1,c1=b['g']
        D=(b1*b1-4*a1*c1)%q
        require(pow(D,(q-1)//2,q)==q-1,'quadratic has possible roots')
print(json.dumps({'status':'PASS','primetest':'exhaustive odd divisors <= isqrt(q)','prime_records':len(rt),'large_quadratic_discriminant_nonsquare':True}))
