#!/usr/bin/env python3
"""Independently check AP certificate combinations in original full lifts.

For a C-only pair the full congruence is A_a+B_b-C_z=0.
For D-only it is A_a+mB_b-D_z=0.  Combining rows with the
provided *integer* coefficients cancels the m=-1 coefficient vector and
leaves (m+1)*sum_D c_i B_b=0 modulo q^r.  The latter sum is a unit since
its reduction is -rhs, and 0<abs(rhs)<23.  Thus m=-1 modulo q^r,
without any assumption on the first nonzero digit of m+1.
"""
import argparse, itertools, collections, json
from pathlib import Path


def require(x, msg):
    if not x:
        raise ValueError(msg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    args=ap.parse_args()
    base=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    path=base/'wave83/review/m6_ap'
    aset=set(range(-5,6))
    counts=collections.Counter()
    by_size=collections.Counter()
    absrhs=set()
    witnesses=[]
    for k in range(1,5):
        c0=set(range(k-9,10-k)); d0=set(range(-k,k+1))
        require(len(c0)+len(d0)==20,'base labels')
        active=sorted({(f,z) for f,P in [('C',c0),('D',d0)] for z in range(-10,11) if z not in P})
        require(len(active)==22,'active labels')
        expected={frozenset(e) for n in range(3) for e in itertools.combinations(active,n)}
        seen=set()
        for row in json.loads((path/f'ap_all_large_prime_k{k}.json').read_text()):
            extra=frozenset(map(tuple,row['extra']))
            require(row['k']==k and extra in expected and extra not in seen and len(extra)==len(row['extra']),'duplicate/invalid config')
            seen.add(extra)
            c=c0|{z for f,z in extra if f=='C'}
            d=d0|{z for f,z in extra if f=='D'}
            mandatory={}
            uncovered=[]
            for a,b in itertools.product(aset,repeat=2):
                cs=a+b in c; ds=a-b in d
                if not cs and not ds:uncovered.append((a,b))
                elif cs and not ds:mandatory[a,b]=('C',a+b)
                elif ds and not cs:mandatory[a,b]=('D',a-b)
            require(not uncovered,'base cover must hold')
            counts['configs']+=1
            if row['status']=='contradiction':
                # Accumulate each coefficient by variable, and keep the
                # residual slope coefficient of each B-variable separately.
                total={}; slope={}; used=set()
                for a,b,f,z,coef in row['terms']:
                    require(type(coef) is int and coef!=0 and (a,b) not in used and mandatory.get((a,b))==(f,z),'nonmandatory term')
                    used.add((a,b)); counts['terms']+=1
                    for v,w in [(('A',a),coef),(('B',b),coef if f=='C' else -coef),((f,z),-coef)]:
                        total[v]=total.get(v,0)+w
                    if f=='D': slope[b]=slope.get(b,0)+coef
                require(not any(total.values()),'base coefficient vector nonzero')
                U=sum(b*c for b,c in slope.items())
                require(-U==row['rhs'] and 0<abs(U)<23,'unit check')
                absrhs.add(abs(U))
                counts['contradictions']+=1
                by_size[len(extra)]+=1
                # Toy full-lift check: arbitrary B lifts, every q has same unit.
                for q in (23,29,31,101):
                    for r in range(2,6):
                        n=q**r
                        u=sum(c*(b+q*(b*b+7)) for b,c in slope.items())
                        require(u%q!=0,'lift sum not unit')
                        for s in range(1,r):
                            for t in (1,2,q-1):
                                require((q**s*t*u)%n!=0,'delayed tilt contradiction lost')
                                counts['toy_unit_checks']+=1
            elif row['status']=='cover_all_depth':
                require(k==1 and len(extra)==2 and all(f=='C' for f,z in extra),'wrong family')
                missing=sorted((a,b) for a,b in itertools.product(aset,repeat=2) if a+b not in c)
                require(missing==sorted(map(tuple,row['missing_pairs'])) and len(missing)==3,'missing-pair list')
                require({a-b for a,b in missing}==d,'distinct projected D')
                witnesses.append(sorted(z for f,z in extra))
                for q in (23,29,31,101):
                    for r in range(2,6):
                        n=q**r
                        # All q-adic valuations of m+1 including pure -1.
                        for s in range(1,r+1):
                            for t in (1,2,q-1):
                                m=-1+q**s*t
                                D={(a+m*b)%n for a,b in missing}
                                require(len(D)==len(d) and {x%q for x in D}=={x%q for x in d},'D singleton')
                                C={z%n for z in c}
                                require(all((a+b)%n in C or (a+m*b)%n in D for a,b in itertools.product(aset,repeat=2)),'not cover')
                                counts['construction_checks']+=1
                counts['families']+=1
            else: raise ValueError('unrecognized status')
        require(seen==expected,'missing subset')
    require(counts['configs']==1016 and counts['contradictions']==1012 and counts['terms']==8009 and counts['families']==4,'AP totals')
    require(sorted(witnesses)==[[-10,-9],[-10,9],[-9,10],[9,10]],'families')
    q17data=json.loads((base/'wave79/review/q17/independent_q17.json').read_text())
    for group in q17data:
        m=group['m']; seen=set()
        for entry in group['entries']:
            original=entry['cover']
            require([len(x) for x in original]==group['shape'],'q17 shape')
            require(all(len(set(x))==len(x) and all(0<=z<17 for z in x) for x in original),'q17 bounds')
            key=tuple(tuple(sorted(X)) for X in original)
            require(key not in seen,'q17 duplicate');seen.add(key)
            A,B,C,D=map(set,original)
            require(all((x+y)%17 in C or (x+m*y)%17 in D for x,y in itertools.product(A,B)),'q17 not cover')
            eligible={(x,y,(x+y)%17) for x,y in itertools.product(A,B) if (x+m*y)%17 not in D}
            require(len(eligible)==entry['strict_c_count'],'q17 eligibility count')
            used=set();terms=[];coeff=collections.Counter()
            for x,y,z,t in entry['certificate']['rows']:
                require((x,y,z) in eligible and z in C and (x,y,z) not in used and t%17!=0,'q17 invalid certificate term')
                used.add((x,y,z))
                coeff.update({('A',x):t,('B',y):t,('C',z):-t})
                terms.append(-t*((x+y-z)//17))
            require(not any(t%17 for t in coeff.values()) and sum(terms)%17==entry['certificate']['rhs_mod17']!=0,'q17 certificate contradiction')
            counts['q17_terms']+=len(terms);counts['q17_covers']+=1
    require(counts['q17_covers']==224 and counts['q17_terms']==4330,'q17 totals')
    payload={'status':'PASS','counts':dict(counts),'contradictions_by_added_active_labels':dict(by_size),'unit_abs_rhs':sorted(absrhs),'families':sorted(witnesses),'scope':'q>=23, retained AP projected singleton A/B/C/D, at most two new distinct projected output labels, every r>=2 and every m=-1 mod q but not -1 mod q^r'}
    args.out.write_text(json.dumps(payload, indent=2)+'\n')
    print(json.dumps(payload,indent=2))
if __name__=='__main__':main()
