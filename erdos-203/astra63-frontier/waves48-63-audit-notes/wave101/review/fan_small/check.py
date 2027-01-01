"""Small independent set-based oracle for the Wave101 finite fan bound."""
import itertools as it
import json, math, sys, time
from pathlib import Path

def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)

def subsets(seq):
    return [c for k in range(len(seq)+1) for c in it.combinations(seq,k)]

def points(n):
    side = math.isqrt(n)+1
    return tuple(divmod(i,side) for i in range(n))

def classes(ps,pts):
    all_bins = {}
    for p in ps:
        bins = {}
        for i,(a,b) in enumerate(pts):
            bins.setdefault(pow(2,a,p)*pow(3,b,p)%p,set()).add(i)
        all_bins[p] = (frozenset(),)+tuple(map(frozenset,bins.values()))
    return all_bins

def union(c):
    return frozenset().union(*c)

def exact_max(ps,B):
    return max((len(union(choices)) for choices in it.product(*(B[p] for p in ps))),default=0)

def bound(ps,C,B):
    h=sum(max(map(len,B[p])) for p in ps)
    outside=set(ps)-set(C)
    candidates=[]
    for choice in it.product(*(B[p] for p in C)):
        u=union(choice)
        candidates.append(len(u)+sum(max(len(s-u) for s in B[p]) for p in outside))
    return h,max(candidates),h-max(candidates)

def main():
    pkg=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'input'
    sys.path.insert(0,str(pkg))
    from w101_ge100_verifier import compute_fan_bound_python
    todo=0; assignments=0; shifts=0; strict=0; exact_tests=0; duplicate_tests=0; nonstrict=0
    t=time.monotonic()
    for ps in subsets((5,7,11,13)):
        L=math.lcm(*(p-1 for p in ps))
        for n in range(1,21):
            pts=points(n)
            B=classes(ps,pts)
            exact=exact_max(ps,B)
            exact_tests+=1
            assignments+=math.prod(len(B[p]) for p in ps)
            shifted=classes(ps,[(a+L,b+L) for a,b in pts])
            require(B==shifted,('period shift',ps,n,L))
            shifts+=1
            bounds={}
            for C in subsets(ps):
                h,b,mc=bound(ps,C,B)
                actual=compute_fan_bound_python(ps,C,n)
                require(actual==(h,b,mc),('stock parity',ps,n,C,actual,h,b,mc))
                require(exact<=b<=h,('bound',ps,n,C,exact,h,b,mc))
                require(not (b<n and exact>=n),('strict false exclusion',ps,n,C))
                require(C!=ps or exact==b,('full centers',ps,n,C))
                require(C or b==h,('no centers',ps,n))
                bounds[C]=b
                todo+=1
                strict+=b<n
                nonstrict+=b>=n
                if C:
                    D=C+(C[0],)
                    # Duplicate centers enlarge an assignment domain, not a valid
                    # one-class-per-prime certificate; here they must not improve bound.
                    weird=compute_fan_bound_python(ps,D,n)
                    require(weird[1]>=b,('duplicate center reduced bound',ps,n,D,weird,b))
                    duplicate_tests+=1
            for C in bounds:
                for p in set(ps)-set(C):
                    D=tuple(sorted(C+(p,)))
                    require(bounds[D]<=bounds[C],('monotonic',ps,n,C,D,bounds))
    print(json.dumps(dict(status='PASS',exact_max_pool_grid_pairs=exact_tests,full_assignment_count=assignments,fan_cases=todo,strict_cases=strict,nonstrict_cases=nonstrict,positive_shift_cases=shifts,duplicate_center_probes=duplicate_tests,elapsed_s=round(time.monotonic()-t,3)),indent=2))
if __name__=='__main__':
    main()
