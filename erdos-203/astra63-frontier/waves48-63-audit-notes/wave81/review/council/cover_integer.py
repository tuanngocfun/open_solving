import itertools,json
A=set(range(-4,5))-{0}
B=set(range(-5,6))
C={0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8}
D={-3,-1,1,3}
pairs=list(itertools.product(A,B))
missing=[(a,b) for a,b in pairs if a+b not in C and a-b not in D]
if missing:raise RuntimeError(missing)
for q in [17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101]:
 sets=[{x%q for x in s} for s in (A,B,C,D)]
 if list(map(len,sets)) != [8,11,13,4]:raise RuntimeError(q)
 if any((a+b)%q not in sets[2] and (a-b)%q not in sets[3] for a,b in itertools.product(*sets[:2])):raise RuntimeError(q)
print(json.dumps({'sizes':list(map(len,(A,B,C,D))),'integer_pairs_checked':len(pairs),'missing':missing,'sets':[sorted(s) for s in (A,B,C,D)],'all_proper_primes_q_ge_17':'injective reduction: maximum diameter 16'},indent=2))
