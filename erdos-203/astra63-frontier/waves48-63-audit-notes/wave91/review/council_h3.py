from collections import Counter
from itertools import product
q=43
# 3 is a primitive root; parity of exponent encodes square class.
E={pow(3,j,q):j%2 for j in range(q-1)}
if len(E)!=42: raise ValueError("generator")
lines=[(1,0,0),(0,1,0)]
for a,b in E.items():
    lines.extend([(0,1,a),(-a,1,0)] if b else [(1,0,a)])
def histogram(F):
    return Counter(sum((a*x+b*y-c)%q==0 for a,b,c in F) for x,y in product(range(q),repeat=2))
print(len(lines),histogram(lines))
print(Counter(histogram(lines[:j]+lines[j+1:])[0] for j in range(len(lines))))
print(pow(2,23,47),pow(2,1,47))
