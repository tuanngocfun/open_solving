from math import comb
from itertools import product
from json import dumps
from pathlib import Path
primes=(5,7,11,13,17,19,23,29,31)
count=survivals=0
for p,N in product(primes,range(4,101)):
    # Exhaustively enumerate b, S after pinning A1=1.
    rows=[(comb(N,s)%p,comb(N-2,s)%p,comb(N,s+2)%p) for s in range(N-1)]
    sols=[(b,h) for b,h in product(range(p),repeat=2) if all((b*x+h*y+a)%p==0 for x,y,a in reversed(rows))]
    n=N+1
    while n%p==0:n//=p
    should=n==1
    if bool(sols)!=should or (should and sols!=[(p-1,0)]):
        raise ValueError((p,N,sols,should))
    count+=1; survivals+=bool(sols)
result={'status':'PASS','checks':count,'survivals':survivals,'primes':primes,'N_range':[4,100]}
Path(__file__).with_suffix('.json').write_text(dumps(result,indent=2)+'\n')
print(dumps(result))
