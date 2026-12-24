# Exact GCD-equality certificate: portable streaming replay + dyadic split

## Verdict and rationale

**PASS for method and two full-size spot witnesses; HOLD for the entire W46 census until all 1,143 rows replay.** The directly supplied Stage B lists are incomplete, so even a full S1 GCD audit alone cannot establish full interval closure. Modular divisibility of a submitted G into both powers is only a lower bound on the true gcd. Example: at L=12, submitting G=1 passes both modular divisibility tests yet omits actual common factors (the exact gcd is 455). This can remove legitimate unknown prime rows and invalidate claimed density upper bounds.

## Efficient exact replay without giant serialized integers

The simplest portable approach stores only canonical (decimal L, unprefixed lowercase hexadecimal G) pairs and recomputes G exactly with GMP: A=2^L-1, B=3^L-1, gcd(A,B). Expanded powers exist transiently in memory; never ship them. At L=6M each power occupies on the order of 1 MB, far smaller than slow replay time. Two W46 full-scale rows replayed in 3.18s total, with G bit-lengths 1,913 and 452. Rough serial extrapolation for 1,143 rows is about 30 minutes, not measured. Deterministic shards parallelize by period.

A second independent replay avoids even constructing 3^L:

Write $L=2^t m$, m odd. The identity $2^L-1=(2^m-1)\prod_{j=0}^{t-1}(2^{2^j m}+1)$ is exact, with all factors odd and pairwise coprime. For a lower plus factor A, $2^{2^j m}$ is -1 modulo A and every later plus factor is 2 modulo A; every plus factor likewise has residue 2 modulo the minus factor. Consequently gcd(A,B)=1 for distinct factors. Skip the trivial factor 1.

For each factor A_j compute r_j=3^L mod A_j and g_j=gcd(A_j,r_j-1). The product of g_j over all factors equals G exactly. This uses only the independent factor sizes and modular exponentiation, never builds the full B. On both W46 spots this alternative gives precisely the same G, in 7.46s. Prefer direct replay for time. **Do not assume arbitrary cyclotomic factors are pairwise coprime**: cyclotomic evaluations can share prime divisors when index ratios are prime powers (e.g. Phi_2(2)=3, Phi_6(2)=3, or Phi_1(3)=2, Phi_2(3)=4). Dyadic factors after the above special partition are provably pairwise coprime specifically for base 2.

A proof-carrying alternative is a per-factor positive divisor g_j | A_j, g_j | (r_j-1), and Bezout/inverse witness $u_j(r_j-1)/g_j\equiv1\pmod{A_j/g_j}$ (trivial if A_j/g_j=1). That proves quotient coprimality and thus exact gcd. It still needs the large modular exponent and often a large inverse, so no advantage claimed over Euclid. Factorwise certificates must include all factors and their exact product.

## Minimal registry and schema

1. Pinned metadata: theorem scope pure finite periodic covers; interval and split points; period list generated independently from exact census/Stage A; source SHA-256 for every registry; exact arithmetic/rounding convention.
2. Canonical target list: one unique positive ASCII decimal L per line, no leading zeros; all target keys match independent census or stage classification exactly.
3. GCD list: precisely one row `L gcd_hex` for each expected L, lowercase canonical unprefixed hexadecimal decoded explicitly in base16 (including digit-only hex). Unknown/missing/duplicate rows rejected. No arbitrary common-divisor certificate accepted.
4. Stage B: one exact decision record per independently determined target. Include exact G key, known rows and their certified union/forest bound, every primitive residual block and its distinct-prime capacity/geometry proof, exact signed rational final upper, and pass iff upper<1. Special-only reports are not substitutes for these records.
5. For W46 S1, 1,143/1,143 supplied keys match the separately computed exact threshold census. The remaining 1,141 GCD equalities remain untested by this spot audit. For S2/S3/S4, restore full Stage-A nonclosure and Stage-B target/gcd/decision rows, not merely summaries or special cases. Only then can the whole interval be partitioned and proved covered by exclusion certificates.

## Replay

```sh
g++ -std=c++17 -O3 -Wall -Wextra verify_gcd.cpp -lgmpxx -lgmp -o /tmp/w46_gcd_cert
/tmp/w46_gcd_cert spots.targets spots.gcd direct
/tmp/w46_gcd_cert spots.targets spots.gcd split
python3 -B -O mutate.py /tmp/w46_gcd_cert
python3 -B -O prepare_shards.py
# optional output directory must not preexist:
python3 -B -O prepare_shards.py /tmp/w46_shards
# Run each shard via /tmp/w46_gcd_cert shard_XX.targets shard_XX.gcd direct.
```

Mutation suite: 1 positive control and 8 negative mutations for each replay mode, including proper-divisor omission, extra factor, missing, duplicate, unexpected target, invalid canonical hex, duplicate registry key, and decimal/hex confusion. All pass, including digit-only hex fixture. Source data remain unchanged.
