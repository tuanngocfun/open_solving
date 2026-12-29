# Wave 80 T06 independent audit

**Verdict: PASS within the abstract capped mass/cofactor model; not a covering theorem for actual primes.**

The supplied T06 ran at the pinned checkout 44bd926ac607c66503de672eedaa36e86324b3a2 under Python 3 with `-B -O`, exit 0, no skipped checks or errors, elapsed 2211 ms; see live.json (checkout path normalized). It checks 6144 rows against the pinned width table and reaggregates width 256/512/1024, with 13 direct boundary GCD checks, not 6144 fresh GCD calculations.

An independently implemented check uses successive integer quotient caps, independently strips all lower-order prime factors by an LCM of GCDs, and fully enumerates the finite atom subsets to prove superadditivity. It freshly recalculates all 64 q=13 primitive tail caps, matching the pinned table, and the unfiltered caps as needed. Reproduce from this directory with:

```sh
ERDOS_REPO_DIR=<pinned-checkout> python3 -B -O independent_m6.py
```

| cutoff | model | reproduced K lower bound | positive gap at K−1 |
|---:|---|---:|---:|
| 91 | unfiltered | 1035 | 241877/33153120 |
| 91 | primitive | 1046 | 3793/622440 |
| 123 | unfiltered | 1372 | 44145161/10936400475 |
| 123 | primitive | 1411 | 15907/2518425 |

For W32 unfiltered, directly check the supplied 1034-slot multiset: mass 397595563/33153120, no maximal-cofactor-power defects; appending one slot at 91 preserves the cofactor condition and yields mass 397959883/33153120 ≥ 12. Thus 1035 is sharp for this abstract relaxation, not necessarily sharp for the original number-theoretic problem.

## New strengthening: primitive width 64 ≥ 1412

For each chosen low-slot distribution, for each prime p present below cutoff C, let d=p^a be the largest power dividing a selected low slot. Under the maximal global cofactor-power rule, there must be at least p entries divisible by d: if global exponent is higher, those entries are still multiples of d. So if n low entries are divisible by d, at least max(0,p−n) tail entries must be divisible by d. Set h(d)=1/C−1/(C rounded upward to a multiple of d), a nonnegative per-slot penalty.

A subset S of these distinct-prime power atoms is safe for additive debit if, for every nonempty J⊆S, h(lcm(J)) ≥ Σ_{d∈J} h(d). Each tail slot divisible by some atoms in S then pays at least the sum of their unit penalties. Summing over slots proves tail penalty ≥ Σ max(0,p−n) h(d), with no independence assumption and no double-debit. Enumerate all safe subsets exactly, maximize their lower penalty, then enumerate all low choices and maximize discounted low mass minus guaranteed penalty. The empty atom subset is always safe. Zero-penalty atoms need not be included.

The primitive width64 enumerates 8192 low count choices and gives K≥1412, gap at K=1411 exactly 16741/16789500. Width32 primitive enumerates 256 choices and remains K≥1046, with stronger gap 77069/9129120. No claim of exact sharpness for either primitive bound.

Remaining scope: all results inherit the low cap list {2,42,47} and the necessary cofactor law. Additional realizability, true prime identities and B1–B5 remain open. No reason to close issues #3/#4 or merge PR #2 solely from this track.
