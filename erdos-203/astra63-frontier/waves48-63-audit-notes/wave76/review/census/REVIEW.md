# Wave 76 Track 09: independent census audit

## Scope and status
The uploaded C++ kernel is byte-for-byte identical to Wave75's pinned production source (SHA-256 `a5f6614cb7e4f0a7b1018d266c5b4ef5026174bf06628fa1eea9ece327f544fc`). This is a finite cutoff (P=50,000,000) computation, not a proof of the unrestricted problem. Pools A/B/C restrict depth-2 slots to the G1/G2 slope predicate; ALL_D2 admits all depth-2 slopes but excludes depths 0 and 1. The code still applies the full affine-plane top-digit obstruction, not the stronger punctured-torus theorem, and the applicability condition on the target obligation/projection is independent of the finite numerical result. Therefore no general global bridge or Issue #3/#4 closure follows.

## Replayed and verified
- Original T09 quick run with Python `-B -O`: 1/1 positive and 12/12 malformed parser fixtures, W74 historical 60/66 rows matching all 780 fields, independent toy 5000 with 667 direct joint orders, 66/66 keys, 660 noncharge integers, 198 exact rational floor inclusions, one ambiguous toy bracket. The toy wrapper exposes that bracket; production fails closed on an ambiguous bracket.
- Independent pinned Wave75 review toy implementation re-executed at P=500 and P=5000: respectively 93 and 667 direct orders, all 66 rows and 660 + 198 per-row quantities, exact rational brackets. Independent variant uses trial primality, direct separate orders, dictionary peeling, not SPF/BSGS kernel.
- Original full C++ kernel compiled with `g++ -O3 -std=c++17 -Wall -Wextra`; no warnings. Fresh full raw replay completed in a separate process; see result below.

## Remaining reproducibility defect
`resolve_cpp_src` currently looks in two fixed `/tmp` locations before the pinned prior repository source and never selects the bundled source by a path relative to the script. This can silently select a stale external source even when archive binding and repository pins pass. Neither fixed path existed in the actual audit; the actual quick run selected the pinned repository copy whose digest equals the submitted copy. The independently compiled full run explicitly uses the actual bundled copy. Recommend a deterministic package-relative resolution, direct SHA-256 assertion against manifest/pin before compilation, and recording the actual digest; avoid relying on system temp overrides. This is a provenance gap in the original entry point, not an arithmetic disagreement in the tested bytes.

## Arithmetic interpretation
- The SPF sieve and simultaneous multiplicative order computation are unchanged from reviewed W75. All primes p>3 are included through cutoff; exact order uses repeated removal of prime divisors of p-1.
- Integer multiplication for modular powers is within 64 bits at P=50M. Accumulation uses signed 128 bits, more than sufficient at stated cutoff.
- Line group obstruction is sound for a minimal global full-plane cover where the top-digit fiber is a full F_r². A restricted escape argument requires projection to be constant along the varied fiber (Q|(L/r)); this premise cannot be inferred from the numbers.
- Integer `ch0,ch1,ch2` are **floors**, not upper bounds. For a sum with floor f at 10^9 scale, strict upper bound is (f+1)/10^9. C++ floors are obtained from agreeing exact 10^18 lower/upper brackets.
- Finite pool reductions do not include tails, all slopes at mixed depth, or global lifting. Keep HOLD absent the independent bridge and provenance obligations.

## Reproduction
From clean pinned repository plus submitted archive, run:
```sh
ERDOS_REPO_DIR="$REPO" python -B -O "$PACKAGE/04_issue3_and_strict_50m_census/w76_t09_census_and_parser_neg.py"
g++ -O3 -std=c++17 -Wall -Wextra "$PACKAGE/04_issue3_and_strict_50m_census/w75_mixed_pools_and_alld2.cpp" -o /tmp/census_w76
/tmp/census_w76 > full_raw.log
python -B -O verify_full_raw.py "$REPO" "$PACKAGE" full_raw.log
```
See logs and final verdict below.

## Final live result: scoped PASS

The standalone production C++ run exited 0 after 4m15.671s wall (4m9.150s user), with complete raw 67-line output. Independently counted header with an odd-only Eratosthenes sieve: pi(50M)=3,001,134, minus p=2,3 leaves 3,001,132 records. The original W76 parser then accepted all 66 Cartesian keys; a second direct table reader matched all 858 integer fields to the Wave75 expected tuples. W74 published 25/25 and W73 B/C baseline 12/12 also matched.

| q | W73 stronger ALL_D2 survivors | W74_T2 survivors | change | W74_T2 charge floor |
|---:|---:|---:|---:|---:|
|5|33,691|33,684|-7|2,430,117,871|
|7|15,878|15,878|0|1,665,384,830|
|11|5,960|5,960|0|1,919,461,943|
|13|4,164|4,164|0|1,803,531,181|
|17|2,259|2,236|-23|1,241,318,560|
|19|1,805|1,805|0|771,706,727|

Thus the six new ALL_D2 T2 rows, previously W75 expected-only, are **freshly verified**, not merely historical comparison. The source resolution defect was independently reproduced in a benign synthetic stale-file mock, without compiling that synthetic file. This does not affect the confirmed source/run, but should be fixed in the original automated gate. Keep PR HOLD and issues #3/#4 OPEN.
