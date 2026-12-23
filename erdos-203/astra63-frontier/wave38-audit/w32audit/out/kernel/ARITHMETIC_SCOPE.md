# W32 u256 kernel independent replay and ingress repair

## Scope
The producer ZIP includes the kernel and three exit-status smoke tests, **not** the 21 genuine stage inputs, full per-row W27B comparison log, or producer/host scripts for those rows. Consequently the claimed 21/21 genuine-stage parity remains unverified by this replay. Synthetic canonical arithmetic does independently pass.

## Reproduction
From the extracted audit workspace:
```sh
python3 -B -O w32audit/src/kernel/test_kernel_u256.py
python3 -B -O w32audit/out/kernel/verify_u256.py
python3 -B -O w32audit/out/kernel/verify_u256.py w32audit/src/kernel/kernel_hardened_u256.cpp --patched
```
The last invocation validates the entire byte payload before launching the C++ arithmetic kernel. There is no raw execution of a failing payload. The original producer's C++ is left byte-for-byte intact. For host integration, call the validator explicitly; stock executable remains unsafe with malformed input.

## Why the bounded wrapper makes fixed-width arithmetic safe
Let S=10^24, q a prime in [11,257], each represented order e<=10^9, and per-row count of distinct non-{5,7} predecessor primes <=11.
- Both pooled 5/7 and union-support count can produce at most k=23 distortion factors. Precomputed 2S*20^23 <2^181, and 17^23 <2^95.
- Used q^v entries are at most e1*e2<=10^18<2^60. The unused q-powers may wrap as unsigned u128 at large exponents, but no validated row can reach those entries. The running odd denominator initially <= e1*e2, and every common predecessor prime power divides this product.
- All local gradient coordinates are nonnegative and less than their prime-power modulus. Products and determinant operations fit u128. Products of ratio numerators and denominators are <= (10^9)^2. Hence comb ratio is <=1.
- AB denominator is nonzero and <=2^128-1; AB numerator is <=2^64-1. Affine numerator and denominator are nonzero-denominator u128 quantities. Tail denominator is nonzero u64. Source ratio upper bound is 4 in both cases.
- With max local distortion (20/17)^23 and 2S, mb_hi < 2^89; all computed AB and affine quotients, after multiplication by source ratio <=4 and ceiling, fit u128 comfortably. Intermediate products with <=128-bit values fit u256. The distortion denominator <=17^23*10^18<2^155 and affine denominator <2^192, so long-division remainder doubling fits u256.
- At most 2^20 items and a partition into consecutive positive-length groups: the complete unique triangular table enumerates at most 2^39 unordered pairs. The total per-pair contribution <2^92, so six output aggregates fit their fixed widths (u256 sums, ordered count u64).
- Decimal parser input is exact ASCII digits, bounded by width; integer masks exactly match a unique predecessor-prime list with correct prime power, directions and distortion counts. Thus no alternate tokenization, silently truncated mask, negative input, malformed division, omitted group, overlap, or duplicated pair table is accepted by ingress.
- Source correctness not established by ingress: it does not check prime p and minimal joint order, the affine/RHO table construction, or any on-disk source binding. It checks a conservative arithmetic domain for **host-generated** canonical rows, not arbitrary mathematically meaningful data. It is a wrapper, not a security sandbox and not a proof of global certificate validity.

Canonical fixtures stress q=131..257, predecessor masks >127 including r=251, large numerator/denominator rational arithmetic, both order-depth groups, exact pooled distortion, cross-direction and mixed/deep sums. Python Fraction and integer implementation recomputes all pair contributions using the source's documented rounding convention; pair group count also checked against n(n-1)/2.
