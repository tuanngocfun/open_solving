"""Exact offset-uniform recursive coordinate splits for one fixed 53-smooth pilot."""
from fractions import Fraction as F
from math import lcm

from pilot_swapped_53 import anchored_caps, build_swapped_base
from verify_smooth_43_exclusion import factor_int
from screen_smooth_47 import require

ANCHORS = (107, 743)
EXPECTED = F(-305224240691000012993193414463309, 125739587132926826112260288040960000)


def subset_weights(n, weights):
    """Zeta transform: from exact support masks to all-contained row sums."""
    out = list(weights)
    for j in range(n):
        step = 1 << j
        for start in range(0, 1 << n, 2*step):
            for i in range(start, start+step):
                out[i+step] += out[i]
    return out


def best_tree(n, D, mass):
    """Escape bound per subset in integer units D^popcount(subset)."""
    size = 1 << n
    require(D > 0 and 0 < n <= 15 and len(mass) == size and mass[0] == 0,
            'unexpected scale, empty support, or problem size')
    powers = [D**k for k in range(n+1)]
    values = [1] + [0]*(size-1)
    choice = [0]*size
    splits = 0
    best = 0
    for S in range(1, size):
        scale = powers[S.bit_count()-1]
        W = mass[S]
        best = (D-W)*scale
        low = S & -S
        # Canonical split: A contains the lowest coordinate and B is nonempty.
        rest = S ^ low
        B = rest
        while B:
            A = S ^ B
            crossed = W - mass[A] - mass[B]
            val = values[A]*values[B] - crossed*scale
            if val > best:
                best, choice[S] = val, B
            splits += 1
            B = (B-1) & rest
        values[S] = max(0, best)
    return F(best, powers[n]), choice, splits


def evaluate_tree(S, choice, row_masks, row_caps, *, clamp=True):
    """Independent Fraction replay over the original row list, not the DP."""
    contained = [p for p, m in row_masks.items() if m&S == m]
    B = choice[S]
    if not B:
        v = 1-sum(row_caps[p] for p in contained)
        return max(F(0), v) if clamp else F(v)
    A = S ^ B
    cross = sum(row_caps[p] for p in contained
                if row_masks[p]&A and row_masks[p]&B)
    v = evaluate_tree(A, choice, row_masks, row_caps) * evaluate_tree(B, choice, row_masks, row_caps) - cross
    return max(F(0), v) if clamp else v


def print_tree(S, choice, primes):
    B = choice[S]
    if not B:
        return tuple(q for i,q in enumerate(primes) if S&(1 << i))
    return (print_tree(S^B, choice, primes), print_tree(B, choice, primes))


def self_test():
    # Three independent singleton caps 1/5 and two crossing caps 1/20.
    # Flat splitting gives .412; a nested split gives .422.
    weights = [0, 4, 4, 1, 4, 1, 0, 0]
    toy, _, _ = best_tree(3, 20, subset_weights(3, weights))
    require(toy == F(211, 500), 'nested split fixture failed')
    # An event crossing the sole cut cannot be counted as independent.
    crossing, _, _ = best_tree(2, 10, subset_weights(2, [0, 0, 0, 3]))
    require(crossing == F(7, 10), 'crossing debit was lost')


def main():
    self_test()
    _, _, old, w, normal = build_swapped_base()
    caps = anchored_caps(w, normal, *ANCHORS)
    primes = sorted({q for e in old.values() for q in factor_int(e)})
    n = len(primes)
    require(len(old) == 2215 and n == 15, 'unexpected 47-free pool')
    row_masks = {p:sum(1 << primes.index(q) for q in factor_int(e)) for p,e in old.items()}
    require(all(row_masks.values()), 'unexpected constant event')
    D = lcm(*(x.denominator for x in caps.values()))
    totals = [0]*(1 << n)
    for p, x in caps.items():
        totals[row_masks[p]] += x.numerator*(D//x.denominator)
    mass = subset_weights(n, totals)
    floor, choice, splits = best_tree(n, D, mass)
    full = (1 << n)-1
    require(splits == (3**n - 2*(2**n) + 1)//2, 'split enumeration count mismatch')
    require(evaluate_tree(full, choice, row_masks, caps, clamp=False) == floor, 'tree replay differed')
    require(floor == EXPECTED, 'pinned bound changed')
    print('coordinates:', primes, 'subset cuts evaluated:', splits, 'scale:', D)
    print('root tree:', print_tree(full, choice, primes))
    print(f'best signed escape lower bound: {floor} (~{float(floor):.12f})')


if __name__ == '__main__':
    main()
