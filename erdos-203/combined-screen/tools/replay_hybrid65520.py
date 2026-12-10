"""Independent integer model for the published N=65520 line relaxation.

Dependency: ortools==9.14.6206. The input table is only a source of
candidate primes: their product, orders and primality are checked.
"""
from fractions import Fraction as F
from math import gcd, isqrt, lcm
from pathlib import Path
import json

from ortools.sat.python import cp_model

N = 65_520


def require(b, message):
    if not b:
        raise ValueError(message)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def pool(path):
    rows = json.loads(path.read_text())['rows19']
    g = gcd((1 << N)-1, pow(3,N)-1)
    ds = [d for d in range(1,N+1) if N%d==0]
    ans = []
    for p in sorted({r['p'] for r in rows}):
        if g % p:
            continue
        require(p > 3 and prime(p), f'nonprime {p}')
        while g % p == 0:
            g //= p
        e = lcm(*(next(d for d in ds if pow(a,d,p)==1) for a in (2,3)))
        o6 = next(d for d in ds if pow(6,d,p)==1)
        require(e%o6==0, f'not a subgroup at {p}')
        ans.append((p,e//o6,e))
    require(g==1, 'incomplete pool after dividing all known primes')
    return ans


def odd_prime_tail_upper(exclude, cutoff=200_000):
    """Exact rational upper bound, rounding each term upward + integral tail."""
    sieve = bytearray(b'\1') * (cutoff+1)
    sieve[:2] = b'\0\0'
    for d in range(2,isqrt(cutoff)+1):
        if sieve[d]:
            sieve[d*d::d] = b'\0' * (1+(cutoff-d*d)//d)
    D = 10**15
    up = sum((D+p*p-1)//(p*p) for p in range(3,cutoff+1,2)
             if sieve[p] and p not in exclude)
    return F(up,D) + F(1,cutoff)


def solve(rows):
    lumps = [(p,i,F(i,e)) for p,i,e in rows if i>1]
    constant = sum((F(1,e) for _,i,e in rows if i==1), F(0))
    M = lcm(*(i for _,i,_ in lumps))
    require(M==16380 and len(lumps)==32, 'line signature changed')
    fixed = [(q,F(1,q),0) for q in (3,5,7,13)] + [(4,F(1,4),2)]
    require([q for q in range(3,14,2) if prime(q) and M%q==0]==[3,5,7,13]
            and all(M%i==0 for i,_,_ in fixed), 'fixed classes do not match modulus')
    remaining = odd_prime_tail_upper({3,5,7,13})
    E = F(61,140)
    require(constant+remaining <= E, 'published rational constant does not dominate the tail')
    print('exact tail upper:',remaining,'vs available budget:',E-constant,flush=True)
    D = lcm(E.denominator,*(w.denominator for _,_,w in lumps+fixed))
    model = cp_model.CpModel()
    v = [model.new_bool_var(f'p{p}_offset{j}') for p,i,_ in lumps for j in range(i)]
    pos = 0; offsets = []
    for _,i,_ in lumps:
        offsets.append(v[pos:pos+i]); pos += i
        model.add_exactly_one(offsets[-1])
    z = model.new_int_var(0, D, 'minimum_line_intensity')
    bases = [int(D*w) for _,_,w in lumps]
    for tau in range(M):
        bias = int(D*E) + sum(int(D*w) for i,w,a in fixed if tau%i==a)
        model.add(z <= bias + sum(bases[k]*t[tau%len(t)] for k,t in enumerate(offsets)))
    model.maximize(z)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 45
    solver.parameters.num_search_workers = 4
    status = solver.solve(model)
    require(status==cp_model.OPTIMAL, f'expected optimum, got {solver.status_name(status)}')
    optimum = F(solver.value(z),D)
    t = [next(i for i,x in enumerate(block) if solver.boolean_value(x)) for block in offsets]
    # Recount witness directly; maximality comes from the integer solver.
    check = min(E + sum(w for i,w,a in fixed if tau%i==a)
                + sum(w for (_,i,w),a in zip(lumps,t) if tau%i==a) for tau in range(M))
    require(check==optimum==F(3635,4368), 'optimum or exact witness recount differed')
    print(f'OPTIMAL {optimum} ≈ {float(optimum):.9f}; exact recount passed; {M} line classes')


def main():
    path = Path(__file__).resolve().parents[2]/'binomial-hybrids'/'data'/'period19_data.json'
    rows = pool(path)
    require(len(rows)==56,'unexpected complete pool size')
    try:
        # Negative control: the source list cannot silently omit prime 5.
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp)/'missing.json'
            f.write_text(json.dumps({'rows19':[{'p':p} for p,_,_ in rows if p!=5]}))
            pool(f)
    except ValueError as exc:
        require(str(exc)=='incomplete pool after dividing all known primes','wrong negative-control gate')
    else:
        raise ValueError('omitted prime not detected')
    solve(rows)


if __name__=='__main__':
    main()
