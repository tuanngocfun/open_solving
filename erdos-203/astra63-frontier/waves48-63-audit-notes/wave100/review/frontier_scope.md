# Wave 100 finite exclusion scope and frontier accounting

## Exact conclusion supported by the independent fan certificates

For positive $D$ let $G(D)=\gcd(2^D-1,3^D-1)$ and let $P_D$ be its
distinct prime divisors. In the repository's pure-cover model a prime $p>3$
has joint order $e_p=\operatorname{lcm}(\operatorname{ord}_p 2,\operatorname{ord}_p3)$.
If the common period divides $D$, every covering prime belongs to $P_D$,
since $e_p\mid D$ is equivalent to $p\mid G(D)$.

For each finite list $S$ of $n$ exponent pairs let $A_{p,r}\subseteq S$
be the set covered when the multiplier has residue $r\bmod p$. Fix a
center set $C\subseteq P_D$ and write $U_C(r)=\bigcup_{p\in C}A_{p,r_p}$.
For every possible assignment, including the residues of any single integer
multiplier, the total covered count is at most

$$
B_C=\max_{r_C}\left(|U_C(r)|+
\sum_{p\in P_D\setminus C}\max_{r_p}|A_{p,r_p}\setminus U_C(r)|\right).
$$

This follows just by separating the center union from each remaining set; it
overcounts remaining overlap, hence is an upper bound rather than the actual
maximum union. If $B_C<n$, the pool cannot cover $S$, and therefore cannot
cover the full exponent torus. If a tested exponent coordinate is zero,
replace both coordinates by their values plus $D$; all eligible prime
residues are unchanged, and both exponents are positive.

The six exact fan computations in the separately generated Python and native
GMP/C++17 evidence give:

| D | n | Width | Upper bound | Strict margin |
|---:|---:|---:|---:|---:|
| 55,440 | 1,600 | 2 | 1,580 | 20 |
| 55,440 | 1,000 | 3 | 995 | 5 |
| 55,440 | 800 | 4 | 784 | 16 |
| 65,520 | 1,200 | 2 | 1,173 | 27 |
| 65,520 | 800 | 3 | 790 | 10 |
| 65,520 | 600 | 4 | 591 | 9 |

Thus **these independent strict fan receipts exclude the two fixed pure-cover
pools**, and every pure-cover period dividing either of them. They do not rule
out unrestricted compositeness with factors outside the pools, a separate
hybrid covering model, or larger periods not dividing either tested value.
They also do not certify that the uncovered value is prime.

## Divisor corollary

If $d\mid D$, then $2^d-1\mid2^D-1$ and $3^d-1\mid3^D-1$, so $G(d)\mid G(D)$
and $P_d\subseteq P_D$. No cover supported by the smaller pool is possible if
the larger pool cannot cover the test points. Consequently:

$$
\begin{aligned}
55{,}440 &= 2^4 3^2 5\cdot7\cdot11, \\
65{,}520 &= 2^4 3^2 5\cdot7\cdot13, \\
\gcd(55{,}440,65{,}520)&=5{,}040=2^4 3^2 5\cdot7.
\end{aligned}
$$

By the divisor-count formula, each family has 120 positive divisors of
which 60 are common. The union contains **180 distinct positive periods
(including 1)**. This is a corollary of the two certificates, not a claim of
180 new exclusions. The set cannot be added to the GE100 ledger.

## Novelty qualifier: the periods were already excluded by earlier work

The reviewed repository's erdos-203/preprint/main.tex, paragraph
“Relation to earlier work,” explicitly states that an earlier two-dimensional
finite block-union bound excludes pure covers with common period
$N\le65{,}520$. More directly, the repository's pre-existing
erdos-203/period-12252240/period.tex claim excludes every pure-cover period
dividing 12,252,240. Both W100 periods divide that value:

* $12{,}252{,}240=221\cdot55{,}440$;
* $12{,}252{,}240=187\cdot65{,}520$.

The same preprint cites a prior obstruction covering divisors of 720,720,
which also equals 13 times 55,440 and 11 times 65,520. The preprint additionally
states a distinct 53-smooth joint-order obstruction for $e_p\le100{,}000$,
which applies to these pools, and a cardinality lower bound of 1,200 distinct
fixed primes (the W100 pools have just 55 and 56). This audit did not reproduce
those older proofs; the statements document that the **conclusions are not
novel relative to the earlier results in this repository**.

The progress here is an independent exact, simple, replayable fan-bound
route, and improvement from the W99 *fan method's* non-strict bounds, not
the discovery of two previously unknown excluded periods. A suitable label
is “additional independently validated strict finite-pool fan certificates
for previously excluded small periods.”

## Canonical GE100 cohort

I read the pinned parent checkout's
erdos-203/astra63-frontier/waves48-63-audit-notes/wave92/review/join.json.
All seven ID arrays are duplicate-free; the canonical list has 557 elements,
minimum 10,002,960 and maximum 10,999,800. Its intersection with the union
of the two divisor families is empty (their maximum is 65,520).

The counts remain 557=160+397, 160=152+8, and 397=53+344. No canonical GE100 ID
is newly excluded, no historical 748 subtraction is justified, and Batch 1B
remains NOT_EXECUTED. These fixed-period certificates may update a separate
method-level evidence register, not the canonical cohort. This scope audit
supports RELEASE of the six certificates as finite math; no basis to close
original Issues #3/#4 or merge PR #2 on these results alone.
