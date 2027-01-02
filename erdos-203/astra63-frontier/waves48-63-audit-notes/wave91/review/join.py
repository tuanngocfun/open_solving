"""Membership + arithmetic-record join, not a substitute for fresh GCD computation.
python3 -BO join.py PATH_TO_waves48-63-audit-notes PATH_TO_CENSUS > join.json
"""
import sys,json,hashlib,subprocess
from pathlib import Path
from fractions import Fraction as F
root=Path(sys.argv[1])
here=Path(__file__).resolve().parent
def check(test):
    if not test: raise ValueError("invalid W91 join")
def unique(pairs):
    check(len(pairs)==len(dict(pairs)))
    return dict(pairs)
def load(path):return json.loads(path.read_bytes(),object_pairs_hook=unique)
def ids(xs,n):
    check(len(xs)==len(set(xs))==n and all(type(i)==int for i in xs))
    return set(xs)
a=load(root/'wave89/review/cohort_reconciliation.json')
b=load(root/'wave90/review/cohort_peer.json')
U=ids(b['canonical_557_ids'],557)
P=ids(a['unverified_prior34'],34)
N=ids(a['unverified_new94'],94)
C=ids(a['claimed213'],213)
B=ids(b['baseline_85_ids'],85)
D=ids(b['new_45_ids'],45)
check(B==ids(a['certified85'],85) and B|P|N==C<=U)
check(D&P==ids(b['new_prior12_ids'],12) and D&N==ids(b['new_outside_33_ids'],33))
old=B|D
check(old==ids(b['conditional_130_ids'],130))
check(U-old==ids(b['conditional_remaining_427_ids'],427))
check(C-old==ids(b['conditional_unverified83_ids'],83))
obj=load(here/'direction.json')
rows=obj['rows']
W=ids([r['L'] for r in rows],22)
check(W==P-D==ids(b['conditional_prior22_ids'],22) and W<=C-old and W.isdisjoint(N))
check(W==ids(load(here/'cohort.json')['prior22'],22))
raw=(here/'realgcd.tsv').read_bytes()
check(raw==(here/'mods.tsv').read_bytes() and hashlib.sha256(raw).hexdigest()==obj['gcd_sha256'])
G=unique([(int(x),int(y,16)) for x,y in map(bytes.split,raw.splitlines())])
check(G.keys()==W)
for r in rows:
    check(G[r['L']]==int(r['gcd_hex'],16) and r['passed'] is True)
    t=F(r['bound'])
    check(0<t<1 and t==F(r['directional_known'])+F(r['tail'])==1-F(r['margin']))
subprocess.run([sys.executable,'-BO',str(here/'direction_peer.py'),sys.argv[2]],check=True,stdout=subprocess.DEVNULL)
new=old|W
check(C-new==N-D==ids(b['conditional_new61_ids'],61))
check(U-new==(U-old)-W and len(new)==152 and len(U-new)==405)
sets=dict(canonical=U,inherited=old,prior22=W,finite_union=new,remaining=U-new,unverified_claims=C-new,outside_claims=U-C)
print(json.dumps(dict(scope='finite only; assumes fresh GCD replays and W90 verdict',counts={k:len(v) for k,v in sets.items()},ids={k:sorted(v) for k,v in sets.items()}),indent=2))
