"""Exact hybrid-cover extension of the 1,200-prime bound (Theorem 4 model)."""
import json
from fractions import Fraction as F
from itertools import product

from verify_mod36_cardinality1200 import SCALE, build, inflation_factors, pick, self_test, worst
from verify_mod36_order35000 import CAP, verify_pool
from verify_mod36_smooth53 import (
    CERTIFICATE, D, FIXED, POINTS, form, is_prime_exact, norm, orbit_representatives, require,
)

BUDGET = 1199


def odd_caps(rows, anchors):
    """Return a uniform upper inflation and row-specific inflations."""
    require(all(any((p-1) % (q*q) != 0 for p in ps) for q, ps in anchors.items()),
            'a deletion coordinate has no saturated anchor')
    # Anchor validation in build verifies v_q(e_p)=1. Thus the anchor
    # test just above gives v_q(e_p)=v_q(p-1)=1.
    upper = {q: F(q*q, q*q-1) for q in range(5, CAP+1, 2) if is_prime_exact(q)}
    upper.update(inflation_factors(anchors))

    def local(p, e, q):
        if q < 5:
            return F(1)
        ps = anchors.get(q, ())
        if len(ps) == 1 and norm(p, e, q) != norm(ps[0], rows[ps[0]], q):
            return F(1)
        return upper[q]

    return upper, local


def cube_representatives():
    admissible = []
    for p, t in FIXED.items():
        cubes = {pow(z, 3, p) for z in range(1, p)}
        table = {}
        for x, y in POINTS:
            u = pow(2, x, p)*pow(3, y, p) % p
            c = form(t, (x, y))
            require(table.setdefault(c, u) == u, 'inconsistent anchor character')
        require(len(table) == len(set(table.values())) == t[0], 'anchor not bijective')
        admissible.append([c for c, u in table.items() if -pow(u, -1, p) % p in cubes])
    todo = set(product(*admissible))
    shifts = {tuple(form(t, (x, y)) for t in FIXED.values())
              for x, y in POINTS if x%3 == y%3 == 0}
    require((len(todo), len(shifts)) == (192, 48), 'unexpected cube offset space')
    while todo:
        rep = min(todo)
        orbit = {tuple((r+s)%t[0] for r, s, t in zip(rep, d, FIXED.values())) for d in shifts}
        require(orbit <= todo and len(orbit) == 48, 'cube orbits do not partition')
        todo -= orbit
        yield rep


def cube_measures(rows):
    pure = orbit_representatives(rows)
    vectors = json.loads(CERTIFICATE.read_text())['weights']
    require(len(vectors) == len(pure), 'missing pure measure')
    weights = dict(zip(pure, vectors))
    for rep in cube_representatives():
        # A pure translation may transport a probability vector, but it
        # is not a symmetry of A_3. Delete the target A_3 after transport.
        for x, y in POINTS:
            s = tuple(form(t, (x, y)) for t in FIXED.values())
            src = tuple((r-l)%t[0] for r, l, t in zip(rep, s, FIXED.values()))
            if src in weights:
                break
        else:
            raise ValueError('no matching pure orbit')
        w = weights[src]
        fresh = [0 if a%3 == b%3 == 0 else w[((a-x)%36)*36+(b-y)%36] for a, b in POINTS]
        total = sum(fresh)
        require(total > 0, 'conditioning deleted all mass')
        scaled = [f*D//total for f in fresh]
        scaled[next(i for i, f in enumerate(fresh) if f)] += D-sum(scaled)
        require(all(not f or a%3 != 0 or b%3 != 0 for f, (a, b) in zip(scaled, POINTS)),
                'mass on the algebraic cube locus')
        yield rep, scaled


def direct_checks(rows):
    # Every fourth power modulo 5 is 0 or 1. For the unit case the p=5
    # hit coset contains all of (2,0)+4Z², not just a chosen representative.
    for x, y in POINTS:
        if (x%4, y%4) == (2, 0):
            require(form(FIXED[5], (x, y)) == 2 and
                    pow(2, x, 5)*pow(3, y, 5)%5 == 4, 'bad fourth-power coset')

    # Verify the zero-offset rule at selected saturated primes against
    # modular powers, and find an actual counterexample without saturation.
    for saturated in (True, False):
        p, e = min((p, e) for p, e in rows.items()
                   if e%3 == 0 and (((p-1)//e)%3 != 0) == saturated)
        cubes = {pow(z, 3, p) for z in range(1, p)}
        a, b = norm(p, e, 3)
        hit_offsets = { (a*x+b*y)%3 for x, y in product(range(e), repeat=2)
                        if -pow(pow(2,x,p)*pow(3,y,p)%p, -1, p)%p in cubes }
        require(hit_offsets == ({0} if saturated else {0, 1, 2}),
                'cube saturation regression failed')
        print('cube modular-power control', p, e, sorted(hit_offsets), flush=True)


def main():
    self_test()
    rows = verify_pool()
    direct_checks(rows)
    anchors = pick(rows, 24, 10)
    require(len(anchors) == 1068 and sum(map(len, anchors.values())) == 3006,
            'unexpected reusable schedule')
    upper, local = odd_caps(rows, anchors)
    for cube, cases in ((False, None), (True, list(cube_measures(rows)))):
        vals = []
        for rep, prefix, _ in build(rows, anchors, BUDGET, cases=cases, fl=upper, local=local,
                                    tail_multiplier=F(CAP+1,CAP), cube=cube):
            value, allocation = worst(prefix, BUDGET)
            cap = F(value, SCALE**2)
            vals.append(cap)
            print('cube' if cube else 'noncube', rep, allocation, cap,
                  f'{float(cap):.12f}', flush=True)
        require(len(vals) == (4 if cube else 12) and max(vals) < 1,
                'hybrid exclusion failed')
        print('worst', max(vals), f'{float(max(vals)):.12f}', flush=True)


if __name__ == '__main__':
    main()
