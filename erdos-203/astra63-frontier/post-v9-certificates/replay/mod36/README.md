# Exact 40,000-table extension of the unrestricted mod-36 cardinality certificate

**Conclusion.** In the finite pure or standard noncube polynomial-coset hybrid
models, at least **1,346** distinct fixed primes are necessary. In the standard
cube hybrid model, at least **1,715** are necessary. No order or subgroup-index
cap is assumed in these statements. The number 40,000 is a census cutoff
inside the proof, not a restriction on any hypothetical cover.

| Family | Excluded row budget | Worst bound (scale 10^18) | First next budget's bound |
|---|---:|---:|---:|
| noncube (and pure by CRT) | 1,345 | 999943867909875088 | 1000061533909875088 |
| cube | 1,714 | 999891221521822096 | 1000012205521822096 |

## What changed

* The 12 noncube and four cube base laws and the odd line-deletion schedule
  (3,006 rows on 1,068 coordinates) are inherited from the pinned
  [mod-36 certificate](https://github.com/tuanngocfun/open_solving/blob/3696c5e1078f78bc57ed55fb153dae42257d4e50/erdos-203/combined-screen/notes/MOD36_HYBRID1200.md).
  The proof of algebraic puncture transport and the old complete census to
  35,000 remain dependencies. The known-row cap uses the correct saturation
  filter on cube phases and the extra puncture factor \(q^2/(q^2-1)\) for known
  support above 35,000. The factor for unseen coordinates above 35,000
  stays \(35001/35000\), even though the order cutoff increases.
* A standalone gcd-strip census supplies 730 additional distinct primes.
  The certificate uses all 6,443 rows and applies the analytic exterior only
  at orders \(e>40000\). For a base component \(g\), a small-prime support
  \(S\), and \(n\) extra support primes from the \(q>100\) table, use
  \(d=g\prod_{q\in S}q\) and
  \(e\ge\max(d\lceil 40001/d\rceil,d\cdot101^n)\).
  The rounding is valid because **\(d\mid e\)**. Evaluate the first threshold
  crossing before pruning: above it, another small prime introduces a
  factor at most \(c_q/q<1\); after \(n=3\), the lower denominator grows by
  101 per step and the upper inflation grows by less than 101.
* With every feasible budget split, charge 2/3-only rows as \(A\), odd-only
  rows as \(B\), and crossing rows as \(C\). The first two unions depend on
  disjoint coordinates in the product law, so the bound is \(A+B-AB+C\)
  with \(A,B\) clipped to 1. Each known or unseen row gets upward rounding;
  the verifier maximizes over all compatible targets, orbits and splits.
  The next-budget failures only mark a ceiling of this fixed certificate
  (its upper bound exceeds 1), not the existence of a cover.
* The pure consequence uses the noncube case: arbitrary pure targets at the
  finitely many distinct covering primes can be realized by CRT, choosing
  an additional valuation one at an unused prime to force noncube. No
  algebraic cells need be added.

## Offline replay

Python 3.10+ with NumPy. The base inputs are shipped from the public
pinned commit and validated by SHA-256 in the script. No network is
needed after unpacking.

```sh
cd mod36
python3 -B mod36_cardinality_40000.py > /tmp/erdos203-mod36.log
diff -u mod36_cardinality_40000.log /tmp/erdos203-mod36.log
```

This is a post-v9 partial result with exact arithmetic replay. It is not
formalized in Lean, not a published review verdict, and not a solution of
the original problem.
