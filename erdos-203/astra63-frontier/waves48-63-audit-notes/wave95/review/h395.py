"""Independent finite geometry and scalar CRT audit. Usage: python -BO h395.py W95_SOURCE."""
import sys, json, math
from pathlib import Path
from itertools import product
from collections import Counter
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import w95_issue4_falsification_suite as src

def req(x,msg):
    if not x: raise ValueError(msg)
def isprime(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))
def analyze(q,shift,extension=False):
    S={r*r%q for r in range(1,q)}
    N=set(range(1,q))-S
    directions=N-{min(N)} if extension else set()
    # At q=43 omit -1 as in Wave94; at all other odd primes omit a nonsquare.
    if extension and q-1 in N: directions=N-{q-1}
    lines=[(1,0,c) for c in S|{0}]+[(0,1,c) for c in S|{0}]
    lines += [(1,(-s)%q,shift) for s in S]+[(1,(-s)%q,1) for s in directions]
    pts=[(x,y) for x,y in product(range(q),repeat=2)]
    hist=Counter(sum((a*x+b*y-c)%q==0 for a,b,c in lines) for x,y in pts)
    misses=[(x,y) for x,y in pts if not any((a*x+b*y-c)%q==0 for a,b,c in lines)]
    return {'q':q,'n':len(lines),'missing_directions':q+1-len({(a,b) for a,b,c in lines}),
            'max_point_multiplicity':max(hist),'max_parallel':max(Counter((a,b) for a,b,c in lines).values()),
            'histogram':dict(sorted(hist.items())), 'misses':misses}

def order(a,p):
    return next(i for i in range(1,p) if pow(a,i,p)==1)

def main():
    selftest=src.run_selftest(); req(selftest['all_passed'],'source selftest')
    summaries=[]
    for q in [p for p in range(3,44) if isprime(p)]:
        core,ext=analyze(q,0),analyze(q,0,True)
        req(not core['misses'] and not ext['misses'],'core or ext missed')
        req(core['n']+core['missing_directions']==2*q and ext['n']==2*q-1 and ext['missing_directions']==1,'counts')
        if q>=5: req(core['max_parallel']<q and core['max_point_multiplicity']<q,'nontrivial')
        summaries.append((q,core['n'],core['missing_directions'],ext['n'],ext['missing_directions']))
    lit65,lit85=analyze(43,1),analyze(43,1,True)
    req(len(lit65['misses'])==231 and lit85['misses']==src.EXPECTED_EXT_MISSES,'literal miss mismatch')
    qr={r*r%43 for r in range(1,43)}
    req(set(lit65['misses'])<=set(product(set(range(1,43))-qr,repeat=2)), 'actual core missing quadrant')
    # Source counts QR x QR, disjoint from true holes, but happen to have same cardinality.
    source_core_holes=[(x,y) for x,y in product(qr,repeat=2) if (x-1)%43 not in qr]
    req(len(source_core_holes)==231 and not set(source_core_holes)&set(lit65['misses']),'coincidence')
    # In literal extended set the absent NQR slope -1 would hit all ext holes; hence testing all NQR is too weak.
    req(all((x+y)%43==1 for x,y in lit85['misses']),'omitted slope')
    # Explicit independent target residues: at 7, (a,b)=(0,0); at 11 (1,1).
    residues=(-1%7, -pow(6,-1,11)%11)
    m=next(x for x in range(77) if x%7==residues[0] and x%11==residues[1])
    req(m==20 and (m+1)%7==0 and (6*m+1)%11==0,'m20 targets')
    O=(math.lcm(order(2,7),order(3,7)),math.lcm(order(2,11),order(3,11)))
    req(O==(6,10) and not any(t%6==0 and t%10==1 for t in range(30)),'scalar parity distinction')
    sample_same=[(a,b) for a,b in product(range(30),repeat=2) if (pow(2,a)*pow(3,b)*m+1)%77==0]
    req(bool(sample_same),'same exponent pair exists')
    req(order(2,23)==order(3,23)==11,'p23 witness')
    checks=0
    for n in range(-20,10001):
        req(src.is_prime_exact(n)==isprime(n),'primality')
        checks+=1
    for n in (True,False,'43',None,4.5):
        req(not src.is_prime_exact(n),'bad q type')
        checks+=1
    req(isprime(11240807) and (11240807-1)%29**2==0 and (11240807-1)%29**3!=0,'valuation')
    print(json.dumps({'selftest_cases': selftest['case_count'],'q_count':len(summaries),'q_counts':summaries,
        'literal65_miss_count':len(lit65['misses']),'literal85_misses':lit85['misses'],'correct85_histogram':analyze(43,0,True)['histogram'],
        'source_core_wrong_quadrant_miss_count':len(source_core_holes),'wrong_quadrant_intersection':len(set(source_core_holes)&set(lit65['misses'])),
        'm20':m, 'same_exponent_sample':sample_same[0], 'scalar_conflict_checked':True, 'primality_comparisons':checks,'status':'SCOPED_PASS'},indent=2))
if __name__=='__main__': main()
