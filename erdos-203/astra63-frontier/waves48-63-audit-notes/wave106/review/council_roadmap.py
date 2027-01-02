"""Independent direct binomial checks for unequal-cardinality adjacent-zero theorem."""
import math,json
from itertools import combinations

def prime(n): return n>1 and all(n%d for d in range(2,math.isqrt(n)+1))
def require(x,msg):
    if not x: raise RuntimeError(msg)
counts={'recurrence':0,'boundary':0,'admissible_pairs':0,'graphs':0}
for q in filter(prime,range(3,32)):
    for c in range(q):
        for d in range(q):
            T=c+d
            for e in range(2,q):
                U=[sum(math.comb(c,k-j)*math.comb(d,j)*pow(e,j,q) for j in range(max(0,k-c),min(d,k)+1))%q for k in range(T+1)]
                for n in range(1,T):
                    require(((n+1)*U[n+1]-(c+d*e-(1+e)*n)*U[n]-e*(T-n+1)*U[n-1])%q==0,'recurrence')
                    counts['recurrence']+=1
                if T>=q:
                    s=T-q
                    require(U[s+1]==math.comb(d,s+1)*pow(e-1,s+1,q)%q!=0,'boundary')
                    counts['boundary']+=1
                for r in range(max(0,T-q),min(T-2,q-3)+1):
                    require((U[r+1],U[r+2])!=(0,0),'adjacent zeros')
                    counts['admissible_pairs']+=1
# Actual finite graph cover brute-force for all nontrivial slopes and A,B size >=2 at q3,5.
for q in (3,5):
    sets=[set(x) for k in range(2,q+1) for x in combinations(range(q),k)]
    for A in sets:
        for B in sets:
            for m in range(2,q):
                edges={((a+b)%q,(a+m*b)%q) for a in A for b in B}
                for mask in range((1<<q)-1):
                    C={j for j in range(q) if mask>>j&1}; D={v for u,v in edges if u not in C}
                    if len(D)<q:
                        require(len(C)+len(D)>=len(A)+len(B)-2,'actual cover')
                        counts['graphs']+=1
print(json.dumps(counts,sort_keys=True))
