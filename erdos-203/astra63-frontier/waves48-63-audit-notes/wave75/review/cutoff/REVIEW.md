# Wave 75 Track 07 independent review

**Verdict: scoped lower bounds PASS; stated tightness is not established by the submitted gate. New cutoff-free necessary cardinality bounds below are stronger. Global proof and issue closure HOLD.**

The submitted Python script, run under `python -B -O`, verified all 192 low-order exact GCD factor lists (product equality and trial primality), recomputed the five CRT component gains, and output the lower bounds 52, 108, 250, 680, 670, 738 for $q=5,7,11,13,17,19$. See `replay.log`. These numbers refer only to pure G1/G2 depth-at-least-two finite coverings of the projected escape obligation. The same five CRT products as Wave 74 arise, on the low-order list only: $2/33$, $460/987$, $559/1386$, $115/132$, $98813/117990$. The components are joined by common factors of $k$ and their least common multiples are coprime; conditional on any fixed compatible point modulo $Q=q^2$, a covered fiber has relative weight at most $1/k$ and the component uncovered lower bounds multiply by CRT. Larger orders can join components; no claim is made for the full infinite pool.

The dynamic cofactor optimization is a sound *relaxation* of the necessary top-digit lemma used in W74: for each prime $r\ne q$ from the selected low orders, choose precisely as many other lines as needed to satisfy the maximum observed $r$-power multiplicity. A chosen extra can satisfy multiple requirements, which are encoded as one subset. The least possible $k$ for that subset is the smallest multiple of the product of the required prime powers above the threshold. Reusing identical integer $k$ values is permitted in this relaxation. The dynamic program maximizes the extra charge relative to the uniform baseline. The additional `max(len(subset)+n_extra, ceil(rhs))` cannot generally use the cardinality of a *maximum-charge* plan as a lower bound on cardinality of all plans, but the charge bound dominates in every actual tested case. Thus the submitted actual lower bounds survive independently of this generic issue.

## P1: false PASS for submitted q=13 tightness witness

At $q=13$, the submitted live script prints `witness_cofactor_ok=False` at $K=680$ (but still returns `PASS`). Its selected plan for binding subset $[2]$ has one extra $k=60$, which introduces other prime-power obligations not satisfied by the other repeated $k=59$ slots. This does not affect the contradiction at $K=679$; it does mean that the specific witness and its asserted tightness were not verified. The exact stronger contradiction gaps for the two binding subsets are $31/3540$ and $10/1239$.

A valid *abstract multiset* witness for the relaxed charge plus all top-layer-count constraints is $[2] + 5[60] + 674[59]$. It has 680 elements and charge surplus $5/708$ over 12. Its maximum cofactors $2^2,3,5,59$ occur at least $2,3,5,59$ times respectively. The analogous q=17 witness is $[11]+10[44]+659[42]$, with 670 elements and surplus $2/231$ over 16. Its maximum cofactors are $2^2,3,7,11$ with sufficient multiplicities. Neither is an actual prime cover or evidence of existence. Indeed, the next section proves the multiplicities in these multisets are impossible for distinct primes of the specified joint orders. Tightness is therefore limited to that numerical relaxation, and **not** a true cardinality threshold.

## New result: exact multiplicity-cap sharpening

Fix $q$ and $Q=q^2$. Let $p$ be any selected distinct prime, with exact joint order $e_p=Qk$ (the depth bound requires $Q\mid e_p$). The exact order divides $p-1$, hence $p\ge Qk+1$. Moreover $p\mid G_k$, where

$$G_k=\gcd(2^{Qk}-1,3^{Qk}-1).$$

If $c$ distinct selected primes have the same $k$, their product divides $G_k$ and is at least $(Qk+1)^c$. Therefore

$$c\le C_k:=\max\{j\in\mathbb Z_{\ge0}:(Qk+1)^j\le G_k\}.$$

This bound holds for arbitrarily large primes and requires **no factorization of the additional GCDs**. It is also conservative: other slopes and primes of smaller exact order can consume the product but cannot increase the upper bound. Multiple distinct primes of the same exact order are permitted up to this bound, not silently identified as one prime.

For original cutoff $X$ set $t=\lceil X/Q\rceil$. The pinned exact low-order factor certificate contains every multiple of $Q$ below $X$. Independently reverify all 192 products, factor primality, and exact joint orders by *enumerating the divisors* of each certified exponent and finding the first simultaneous power 1. G1/G2 membership is checked via the q-th powers of normalized generators: when $a=2^k\bmod p$ has order $Q$, $b=3^k\bmod p$ has normalized slope congruent to 0 or 1 modulo $q$ iff $b^q$ is 1 or $a^q$, respectively. Distinct prime identities are deduplicated. This reproduces all six low G1/G2 lists (only q=13 and 17 nonempty).

Compute $C_k$ exactly for $k=t,\ldots,t+7$. Permit all low G1/G2 rows, $C_k$ slots at each such $k$ (regardless of slope), and an unlimited number of slots at $k=t+8$, representing all larger $k$. For any selection of at most $N$ primes, the sum of $1/k$ is at most the sum of the $N$ largest weights in this relaxed list. Greedy sorting by increasing $k$ gives the upper bound. Since the pure G1/G2 escape dual requires $\sum_p 1/k\ge q-1$, the following strict contradictions exclude all $N<K$ without a prime cutoff:

| $q$ | Original W75 bound | New necessary $K$ | Strict deficit at $K-1$ |
|---:|---:|---:|---:|
| 5 | 52 | 82 | $1/630$ |
| 7 | 108 | 153 | $2407/88920$ |
| 11 | 250 | 329 | $263/16016$ |
| 13 | 680 | 770 | $503809/116387040$ |
| 17 | 670 | 795 | $3853/970200$ |
| 19 | 738 | 882 | $4043/297528$ |

Every boundary is checked by exact `Fraction`; no optimization over real primes and no sufficiency claim. In particular q=13 $k=59$ has $G=1$, so no such prime exists; q=17 $k=42$ has capacity only 3. This explains why abstract cofactor-only multisets cannot certify actual tightness. Larger windows can only improve or preserve this relaxed lower bound, but no global bridge follows from any one finite window without additional arguments. The strategy is immediately extensible without complete prime factorizations.

## Reproduction

From the pinned repo root, with Wave 75 source available, run:

```sh
b=erdos-203/astra63-frontier/waves48-63-audit-notes
python -B -O /path/to/wave75/source/03_dynamic_cutoff_free_192_and_crt/w75_t07_dynamic_cutoff_and_crt.py "$b/wave72/review/tail/low_order_certificate.json"
python -B -O /path/to/wave75/review/cutoff/multiplicity_cap_bound.py "$b/wave72/review/tail/low_order_certificate.json"
```

The first run is the submitted replay (`replay.log`); the second is independent exact arithmetic (`multiplicity_cap_bound.log`). Neither closes Issue #3 (unrelated historical provenance/certificate replay) or Issue #4 (full H3/global bridge). No private queue used.
