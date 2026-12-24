# Independent W46 Direction 1 audit

**Verdict:** PARTIAL PASS for the census, supplied-G algebra and sampled numerical evidence; **HOLD** for the claimed unconditional exclusion of all finite pure periods through 6,000,000. No inference to Erdős #203 itself.

## Reproduced from independent code

- exact_census.cpp uses a linear SPF sieve to determine joint orders of every prime 5 <= p <= 12,000,000. There are 788,058 primes considered and 526,216 with joint order at most 6,000,000. For each period in (5,000,000,6,000,000], each summand c_e/e is independently bracketed by integer floor/ceiling at scale 10^12, summed without floats. Maximum bracket width was 142 units (1.42e-10); NO intervals overlap the thresholds 0.95 or 1. Counts:

| Slice | S<0.95 | 0.95<=S<1 | S>=1 |
|---|---:|---:|---:|
| (5M, 5,333,333] | 332950 | 193 | 190 |
| (5,333,333, 5,666,666] | 332956 | 190 | 187 |
| (5,666,666, 6M] | 332951 | 195 | 188 |

Thus all 1,143 threshold rows and exact rational S-known values match the archived TSV; 998,857 remaining periods have S-known<0.95. This census is not yet an all-prime covering obstruction because the residual primes beyond the cutoff remain unaccounted.

- All 1,143 GCD rows satisfy common-divisor congruences; this only proves G_stored divides gcd(2^L−1,3^L−1), not the opposite inclusion. Direct full GMP gcd recomputation matches the stored G exactly for L=5,569,200 (the tightest stored S1 upper 165847469/167076000) and L=5,000,400. The other 1,141 full gcds are not independently replayed.
- independent_rows.py independently rebuilt each known row at p<=1000, certified all 30,989 reported Hunter intersections are surjective (2x2 minor gcd), checked the graph is a forest, reconstructed all 45,377 primitive residual blocks from supplied G including removal of known primes, and verified residual arithmetic and 1,143 total sums. The chosen core union maximum and unknown-prime directional cap/weighted capacities are not independently certified. No theorem release from these checks.
- S2 supplied verify_w46_s2.py actually executes with python -B -O: 31/31 unique Stage-B special cases, worst upper 298459/314280 at L=5,028,480 and residual 403/5205420 at L=5,205,420 reproduce. This tests supplied common-divisors, not equality; not all 997 Stage-B periods.

## Concrete blockers

1. The supplied C1 script uses hardcoded /working_dir paths. After adapting paths in a copy (not original), audit1 and audit2 run; audit3 dies with FileNotFoundError for W46_S3_5333k_5666k/w46_s3_sb2_special.txt. Other S3/S4 special files and per-period borderline lists absent. C1's audit4 only counts lines, not cap proofs.
2. Stage-A's residual arithmetic uses double log/lgamma, unexplained absolute 1e-7 numerical padding, and floating sum threshold. Stage-A2 hybrid similarly uses floating selection and residual terms. A list of exact borderline sums alone does not certify every AP cap nor that each unlisted period safely passes. No verified directed-rounding or integer input certificate supplied.
3. Stage-B S2 routine declares closure via floating S+R<0.9999, saving only selected specials. GCD source itself computes full gcd via coprime factors (sound algorithmic intent), but no rowwise certificate or complete replay of the 997/1059/909 closure counts can be inspected. S4 Python verifier requires missing order/cap maps and rem/border lists.
4. Top-level verifier checks counts, cached council PASS, and common-divisor congruences; these do not establish coverage completeness. Its parser treats digit-only GCD strings as decimal although source outputs hex, a latent format bug (no digit-only row observed here).

## Recommendation

Prioritize a repair release before extending to 7M. Export a canonical period registry with one exact route and upper bound per period, prove all caps using integer product certificates or directed MPFR enclosures, provide exact GCD equality replay with direct GMP or quotient-coprimality proof, and archive every Stage-B target/gcd/result (or a self-contained replay recipe). Exact integer floor/ceil order-sum sieve eliminates the threshold-census objection, and can be reused with conservative Stage-A caps. Keep HOLD until full all-prime proof is regenerated. Do not imply all finite periods are excluded on the basis of these partial checks.

## Reproduction

In this directory: compile exact_census.cpp (g++ -O3 -std=c++17), run the executable, then python3 -B -O independent_rows.py. The census generates count_e.tsv and census_ge95.tsv. Other evidence: census.log, rows.log, actual_gcd_spots.tsv, c1_replay.log and s2_special_replay.log. The two generated census TSV files are reconstructible and may be omitted from the release.

