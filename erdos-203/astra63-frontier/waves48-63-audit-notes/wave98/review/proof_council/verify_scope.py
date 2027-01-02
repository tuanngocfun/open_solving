"""Independent finite-model witness and proof-scope check."""
import math, itertools, json
cases={24:(51,[(0,b) for b in range(4)]),48:(329913,[(a,b) for a in range(2) for b in range(4)])}
def primes_of(n):
    result=[]
    d=2
    while d*d<=n:
        if n%d==0:
            result.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:result.append(n)
    return result
rows={}
for L,(m,points) in cases.items():
    G=math.gcd(2**L-1,3**L-1)
    primes=primes_of(G)
    hits=[[p for p in primes if (m*2**a*3**b+1)%p==0] for a,b in points]
    if not all(hits):raise RuntimeError('invalid fixture witness')
    if not all(pow(2,L,p)==pow(3,L,p)==1 for p in primes):raise RuntimeError('period mismatch')
    # The witness for S need not cover all L x L: verify this distinction directly.
    uncovered=next((a,b) for a,b in itertools.product(range(L),repeat=2) if all((m*2**a*3**b+1)%p for p in primes))
    rows[L]={'G':G,'primes':primes,'finite_point_set_size':len(points),'m':m,'hits':hits,'uncovered_grid_point':uncovered}
print(json.dumps(rows,indent=2))
