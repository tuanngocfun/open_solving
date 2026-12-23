# W30 S5 exact replay and shell-extension audit
Scope: conditional Model B generic moment envelope, not an unconditional covering theorem. All numbers represent integer units at scale S=10^24.

## Source-level independence
The W30 producer's newly invalid rows have 100,000,000 < e <= 200,000,000 and at least one of the 19 displayed trial primes dividing p=i*e+1. Because p>100M, this proves compositeness. Multiplicity is counted once per admissible (e,i) row even if more than one trial divisor divides p. The trial-prime wheel is an inherited *superset*: exact joint-order/minimality checking is needed only for the head e<=100M, where deterministic MR with bases 2,3,5,7,11 suffices for p<=200,000,001. The enumeration includes all powers of q with smaller-prime smooth parts. The head actual rows are genuine, not generic.

Disjointness from prior bad-row correction is not just an order-range statement. The S5 partner set excludes **all old bad-head rows**, retaining only genuine head and the new shell. Prior corrections remove pairs touching old bad heads, so no pair removed here can have been removed there, including the inherited corrections with infinite partner sets. Genuine-head affine/off-diagonal/diagonal replacements involve both endpoints in the genuine head only, and hence also have no overlap. The same observation makes new S5 deductions disjoint from S3/S4 genuine-head geometry deductions if those are proved correct.

Within new bads, B0=no factor 5 or 7, B1=has either factor. C1 computes B0-touch then C2 B1-touch excluding B0; formula delta*(2*m-delta-2*b0) in C2 avoids the cross duplication. C1 assigns D=20/17 to the counterpart if it has 5 or 7; C2 multiplies D once outside and uses ordinary gcd factors 5,7. Therefore 5-only + 7-only never receives D^2. Other prior primes retain cap weights for the union. The weighted gcd convolution is positive and exact.

Important subtlety in older `omitted_correction.py`: its two deltas **do** count old B0 x B1 twice, but this is *not* a newly discovered flaw. The original producer subtracts the **full** cross upper debit `compute_cross_c1c2_hi_S` (without divisor or base exponent cutoff), before recovering omitted increments in both component lower corrections. The code has `corr_pg = corr_c1 + corr_c2 - cross_c1c2_hi`. Leaving the full debit unchanged when adding omitted positive terms is valid. A disjoint implementation of just the omitted terms would be a conservative smaller correction, not necessary to repair this construction. This reasoning is specific to the Heavy-16 producer with the full cross debit; it does not license arbitrary overlapping deductions.

## Independent integer replay
The compressed base-exponent sum uses finite differences. For observed exponents A_0<...<A_m, B_0<...<B_n and f(A,B)=rho[min(A,4),min(B,2)]/(2^A 3^B), define lambda_{i,j} as the forward mixed difference of f, with 0 beyond the last index. Then f(max(a,a'),max(b,b')) equals the sum of lambda over the common upper-right prefix indices. Thus sum x(a,b)y(a',b')f(max(a,a'),max(b,b')) is the sum of lambda times the two cumulative weights. This is an exact identity, not an approximation. The reimplementation scales row weights, divisor coefficients and base factors to integer common denominators, checks that every division is exact, and floors the final gain and charge independently. It keeps all D caps (no DP1). See `sieve_integer_independent.py`, its logs, and the embedded exact inherited rho table. Only the original inherited generic law and rho table are assumptions: neither is independently established here.

## New disjoint 200M..400M shell
For this experiment discard **all** 100M<e<=200M partner rows, including apparently genuine and unsieved rows. Keep genuine e<=100M and all admitted 200M<e<=400M rows, then remove only newly trial-divisible rows in the second shell. Any old S5 pair touches 100M..200M; no new S5-extension pair touches this range. Thus disjointness is exact, though losing partner mass makes the extension conservative. The primality checker is still only called for e<=100M.

An independent Fraction run for q29 and q31 produced:

| q | Generic shell rows | New trial-composite rows | M2 saving | charge saving |
|---:|---:|---:|---:|---:|
|29|7271|2612|126007412449255220338|280207659826757669596|
|31|9361|3338|144703729641977241366|318844737617984166637|

Sum charge saving = 599052397444741836233/S (about 0.00059905). This is a valid new conditional deduction under the same inherited envelope, not a global bound or proof of E203. Any additional shell must similarly exclude all prior removed endpoints or establish a disjoint partition. Report all tail-remain arithmetic after independent regenerated rows are available.

## Final exact coverage and arithmetic
- W30 S5 regenerated **16/16** stages; every common field except runtime matches the supplied JSON; sum 6488658072566371388263/S including q29 and 6098493731156218503856/S excluding q29. The full run used the pinned inherited shape iterator but independent integer finite-difference arithmetic. The portable shape-recursion implementation was separately executed and matched q29,q31. 
- New disjoint 200–400M shell regenerated 16/16 stages using the integer transform, independently checked against direct Fraction pair sums at q29/q31. Total M2 floor 2387215220507311192244/S; total charge saving **5004238319692025788237/S**. Each row fits its own retained tail remainder after omitted corrections and old S5. W30 S5-only prefix would become 991701129125735288148380/S; if W30 S3/S4 also pass their own independent proof checks, prefix would become 989540614768609642008072/S. Do not confuse a truncated prefix with a global charge.
- The optional sharper variant is in `sieve_integer_optional.py`, using exact MR/order tests for new 200–400M rows (p<=800M+1, within deterministic five-base range), keeping 100–200M rows as partners but not marking them bad. Prior S5 only removed pairs both endpoints <=200M, so even a newly bad row paired with a prior-shell bad row is *new*. The full old-head correction still cannot overlap because old bad heads are excluded. At q29, 6097 of 7271 new shell rows are invalid and total charge saving is 723408756638982259710/S. At q31, 7880 of 9361 are invalid and saving is 844275893332634672324/S. Combined =1567684649971616932034/S; remaining M2 headroom 2370050556589336044665/S and 3015125358048958409336/S respectively. Use **instead of**, not in addition to, conservative q29/31 new-shell savings. Optional pilot is 2/16, not an all-stage claim.

Replay from this folder:
```sh
python3 -B -O sieve_integer_independent.py
python3 -B -O sieve_integer_independent.py --shell 200-400
python3 -B -O sieve_integer_optional.py --shell 200-400 --include-prior-shell --exact-bads 29 31
python3 -B -O verify_sieve_results.py
```
The saved log comparison is not a substitute for running the commands. Keep exact inherited kernel assumptions explicit.

Replacing conservative q29/q31 new-shell charges by optional exact-bad values gives combined 16-stage deduction 5972870572218900884038/S, with conditional S5-only prefix 990732496873208413052579/S or 988571982516082766912271/S if S3/S4 independently hold. This substitution is checked in verify_sieve_results.py.
