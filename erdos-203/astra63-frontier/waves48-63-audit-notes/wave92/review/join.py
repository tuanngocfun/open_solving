"""Usage: python join.py PATH_TO_WAVES. Conditional bookkeeping, not a proof checker."""
from pathlib import Path
import sys, json
from fractions import Fraction

here = Path(__file__).resolve().parent
previous = Path(sys.argv[1])/'wave91/review'
def check(ok, key):
    if not ok:
        raise ValueError(key)

def ids(values, n):
    check(len(values)==len(set(values))==n and all(type(x) is int for x in values), n)
    return set(values)

def largest(n):
    d = 2
    while d*d <= n:
        while n % d == 0:
            n //= d
        d += 1
    return max(d-1,n)

old = json.loads((previous/'join.json').read_text())['ids']
co = json.loads((previous/'cohort.json').read_text())
U = ids(old['canonical'],557)
A = ids(old['finite_union'],152)
P = ids(co['prior22'],22)
B = ids(co['other61'],61)
C = ids(old['outside_claims'],344)
check(P == ids(old['prior22'],22) and A == P | ids(old['inherited'],130),'prior')
check(B == ids(old['unverified_claims'],61) and B|C == ids(old['remaining'],405) and A|B|C == U,'partition')
rank = sorted(B,key=lambda x:(largest(x),x))
batches = dict(zip(('1A','1B','1C','tail'),(rank[:8],rank[8:20],rank[20:24],rank[24:])))
# Playbook transcription; tail defined by complement.
check(rank[:24] == [
    10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800,
    10434600,10639200,10043280,10666656,10989000,10848600,10464480,10966032,
    10778040,10017000,10703880,10513800,10101600,10870200,10496640,10153080], 'ranking')
check([(largest(v[0]),largest(v[-1])) for v in batches.values()] == [(13,29),(31,59),(61,79),(79,2179)],'ranges')
D = set(rank[:8])
rows = json.loads((here/'direction.json').read_text())['rows']
check(ids([r['L'] for r in rows],8)==D,'direction')
for r in rows:
    check(r['passed'] is True and 0 <= Fraction(r['bound']) == 1-Fraction(r['margin']) < 1,r['L'])
expected = ''.join('%d\t%x\n'%(r['L'],int(r['gcd_hex'],16)) for r in sorted(rows,key=lambda r:r['L'])).encode()
for f in ('fold.tsv','batch.tsv'):
    check((here/f).read_bytes()==expected,f)
sets = dict(canonical=U,inherited=A,canary=D,finite_union=A|D,remaining=U-A-D,
            unverified_claims=B-D,outside_claims=C)
out = dict(scope='Conditional on W91 and acceptance of all eight finite directional proofs; not a gate verdict.',
           counts={k:len(v) for k,v in sets.items()},ids={k:sorted(v) for k,v in sets.items()},
           batches=batches,largest_prime=[largest(x) for x in rank])
data = json.dumps(out,indent=2)+'\n'
path = here/'join.json'
if path.exists():
    check(path.read_text()==data,'join.json')
else:
    path.write_text(data)
print(out['counts'])
