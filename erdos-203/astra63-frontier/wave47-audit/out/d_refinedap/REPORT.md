# Exact Stage-A stronger dyadic progression pricing

**Status: RELEASE candidate for the stated finite-period pure-cover exclusion only.** Independent review should check the inherited cyclotomic argument too. No implication to arbitrary periods or Erdős #203 closure.

## Proof

Retain every premise of the integer Stage-A proof in `../exact_stageA/PROOF.md`. The improvements below do not require any number-theoretic assumptions beyond that argument. For unknown primes of individual order d, enumerate the lower-bound arithmetic progression p_j = p_0 + s j, where s = lcm(2,d) and p_0 is its first member above cutoff P. Use Q = 256 and let floor-log lower certificate f(x) = Q b + t_n where b = floor(log_2 x), n = floor(Q x / 2^b), and t_n = bit_length(n^256)-1-2048. Then f(x) is nondecreasing in positive integer x (including a power-of-two boundary) and f(x) <= Q log_2 x. All 256 table entries are independently verified by integer powers.

The baseline prices blocks with sizes 1,1,2,4,8,... at the first member of each block. Each block of length len is now split into min(8,len) equal subblocks; that divisor exists because len is always a power of two. Each subblock charges f(p_j) for every member, using its first index j. The result is a nondecreasing lower-bound sequence for individual log costs. For every prefix the new total charge is >= baseline: each subblock first index is >= the old block first index. Hence charging the same strict cyclotomic budget Q(phi(d)+2)-known_log_lb-1 can never permit more unknown primes than the old cap. The maximal admissible prefix is found greedily; a partially affordable subblock terminates immediately. It follows that the new sum of upward-rounded known and residual densities at scale 10^12 is <= the baseline for every L. All calculations are integer. C++ uint64 is sufficient in this range: modular products <=14M^2, progression arguments < 10^14, cap*S <=7.000002e18. Known density summed over all 910,077 primes is <=910,077 in unscaled units; summed residual terms are <=2 per divisor, so the scaled period bounds fit uint64.

## Exact reproducible comparison

Cutoff P=14,000,000; eligible periods L<=7,000,000. Sieve counts are identical to baseline: 910,077 primes and 607,598 contributing joint orders. All 7,000,000 cap comparisons and period comparisons pass; 6,988,109 individual d caps strictly decrease; sum of cap reductions across all d is 4,546,232,750 (not a coverage credit). Baseline unresolved rows 541,202; improved 537,914. New exact exclusions: **3,288**, total **6,462,086**. This is a 0.61% reduction in unresolved rows, not a global closure.

| Period interval | Old unresolved | New unresolved | Additional exclusions |
|---|---:|---:|---:|
| 1...1M |57670|57548|122|
|1M+1...2M|72073|71738|335|
|2M+1...3M|77289|76972|317|
|3M+1...4M|80651|80366|285|
|4M+1...5M|83022|82614|408|
|5M+1...6M|84844|83861|983|
|6M+1...7M|85653|84815|838|

The first run took 16.0s wall time with no warnings using -Wall -Wextra. All baseline unresolved-row membership and old upper numerical values were independently compared to the original baseline TSV; no mismatch. `new_exclusions.tsv` lists each gained period and its exact new rounded bound.

Reproduction (regenerates potentially large 19 MB unclosed.tsv; not required to ship generated file):

```sh
g++ -O3 -std=c++17 -Wall -Wextra refined.cpp -o /tmp/refined_stageA
/tmp/refined_stageA 7000000 8
python3 -B -O verify.py
```

`verify.py` also reads the original root baseline's `../exact_stageA/unclosed.tsv`; regenerate that first following its proof if not packaged. This is complementary to, and does not establish, missing Wave46 full Stage-B certificates. Further work should pursue exact residual GCD/budget certificates rather than claim these modest AP savings cross the remaining ~538k unresolved periods.
