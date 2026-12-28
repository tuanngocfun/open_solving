# Wave 77 independent finite/census audit — scoped PASS / Issue #3 HOLD

**Scope:** actual clean pinned Wave76 base `ef8dc04d0bee3723553c899443fb08095dca5121`; public artifacts only. No private W62 688-period queue accessed, reconstructed or published.

## T06 exact-savings-independent D1 recomputation

Actual source invocation under Python `-B -O` passed. Fresh 5M C++ joint-order census gives 348,511 eligible primes and 341,029 nonzero order bins. Exact known charges upper-bound check passes 250/250; 248 periods have raw known+corrected residual charge below one, worst `259783/270200` at L=2431800. Two exceptions close by subtracting the exact p5/p7 overlap:

| L | raw charge | pair-overlap corrected | strict margin |
|---:|---:|---:|---:|
| 2431440 | 14203/13815 | 109019/110520 | 1501/110520 |
| 2433600 | 2494751/2433600 | 2393351/2433600 | 40249/2433600 |

The known-prime census is valid because the simultaneous order divides p-1 and the algorithm removes every possible prime factor while both powers remain 1. The arithmetic union bound assumes at most one coset per eligible prime in the finite periodic model. For p5 and p7, the two congruences are x+3y (mod 4), 2x+y (mod 6); for any target pair (u,v), the mod4 system has two choices for y of parity v and a unique x for each. The mod3 equation has three possible x and a unique y. Chinese remainder gives 2*3=6 preimages on (Z/12)^2; therefore overlap 1/24 exactly holds for all 24 intercept pairs, and L divisible by 12 lifts uniformly. If either prime's class is absent, include arbitrary cosets before taking the upper bound; this can only enlarge the union. No inherited geometry savings used.

The real worst overall corrected bound is the first exception, larger than the second by 736561/249038400, confirming the typo in W76 prose. The source does **not** recompute the full residual equality or exact GMP stripping: it reads SHA-pinned corrected residual charge values from Wave67. Those were independently full-power checked in Wave76 (250/250); W77 T06 by itself is not another full-GMP replay. The direct T06 invocation also relies on external preflight/Git HEAD rather than its own hash of the census C++ source. No new D1 periods are counted.

## T07 provenance: real replays, still incomplete

Actual T07 passed 22/22 artifact pins (including explicit historical CRLF allowances). 191 S17 public summary rows and 72 EXACT_9/119 STRICTLY_CONSERVATIVE status counts; S18 union 10+10+40+127=187, all 1683 deterministic fields match archived reference and 10 historical delta records are disjoint. S19 W62 in95 106 keys, W64 in95 191 keys, 85 gap keys. Fresh direct GMP samples across S17/18/19 passed 3/3 with 420 distinct divisor bins (30s wall). The 187-row union comparison is reconciliation, not a fresh producer replay. It reuses pinned S17 arithmetic and direct-sample scripts; the nested S17 check still recognizes a PASS substring, whereas the three direct-sample lines are checked exactly. Exact issue status remains OPEN: 678 historical S18 missing-delta targets; GE100 S18/S17/S19 182/183/192; historical S19 in95 gap 85.

### New independently computed public S19 sample

The already-published gap boundary L=10668000 is present in the SHA-pinned public W64 S19 in95 queue. No private list used or reconstructed. The new helper takes full powers via GMP, enumerates all 192 divisors, checks exact simultaneous orders for primes through 22M (using sieve and exact modular tests), and strips valuations from every divisor's gcd that are supported at a smaller order or by known primes. An unknown prime of exact order e must be congruent to 1 modulo lcm(e,2), so the residual product cap uses increasing integers in that progression above 22M. Precisely, for e|L, G_e divides G_L by geometric sums and G_e = gcd(G_L, 2^e−1, 3^e−1), so modular exponentiation modulo G_L reconstructs each exact G_e without approximation. A prime with smaller exact simultaneous order f|e, f<e, divides G_{e/r} for some prime r|e; stripping all such valuations removes only primes not of exact order e. Conversely an exact-order-e prime cannot divide any G_{e/r}. Exhausting all 192 divisors therefore covers every eligible prime p|G_L. For unknown distinct primes p_i sorted by size, their product divides the remaining h and p_i is at least the ith integer of the progression; if that product exceeds h, the cardinality is impossible. Zero cap here establishes no omitted prime. This proof uses no overlap term. Actual GCD has 957 bits, with 76 known primes and zero residual cap bins; independent second replay additionally strips the entire full GCD to one using the 76 distinct known primes (no residual support). exact conservative charge is 5067787/5334000 < 1 with margin 266213/5334000. This is a newly verified **one public period** in the finite union-bound model, not recovery of a historical W62 certificate and not evidence of all 85 historical gap calculations. Keep historical provenance gap 85, distinguish one now independently checked period.

## T08 fresh and historical census

Quick actual T08 passes 12/12 parser rejections, 60/66 W74 history (780 integer fields), toy-5000 66/66 rows (660 noncharge integers and 198 exact Fraction floor inclusions; one straddling bracket). Deterministic resolution uses SHA-pinned historical archive C++ (a5f6614...), no /tmp override. Independently fed the previously pinned actual Wave76 50M raw output into W77's exact parser: all 66 Cartesian keys and 858 integers match. This is parse/revalidate of a previous run, not a new 50M run. A separate new actual T08 --run-50m completed successfully, exit 0; 3m21.294s wall, 196251 ms compile+run, 66/66 keys and 858/858 integer fields, 25/25 W74 and 12/12 W73 baselines. Raw SHA d4ff0fa634c6e597b6b2dd134c36643e739612b7725f2a2aa52d25a7a59b8c10 matches independently run Wave76 byte-for-byte. q5 and q17 ALL_D2 T2 reductions remain 33691→33684 (charge floor 2430117871) and 2259→2236 (1241318560). Fresh census is verified, not inferred from pinned evidence; the unified W77 release command itself was not duplicated. The finite census still assumes the original model; integer floors are not upper bounds without rounding compensation.

## Gate contract defects

Self-test T09 command contract still checks Wave76 track numbering: it demands `--run-d1-gmp` on T08 and `--run-50m` on T09, even though W77 T08 is the census and W77 T09 is the self-test. It rejects actual W77 command lines in a direct contract test. W77 unified gate does not call this self-test validator against actual commands; `_chk_t08` checks parser rejects and toy counts only. An explicit synthetic semantic record with `live_50m.executed=False` passes `_chk_t08` independently of the requested actual heavy flag. This mock does not execute any math. W77 default T08 skips heavy replay explicitly; do not claim all heavy checks when skipped. Add exact mode-specific semantic checks and integrate actual track command contracts; T06 needs an actual new GMP replay or an explicit dependency on prior authentic evidence, rather than pretend to rerun it.

## Reproduce

From a clean checkout of the pinned W76 base, set `ERDOS_REPO_DIR` and point PKG to exact W77 extracted source:
```sh
python -B -O "$PKG/03_issue3_d1_and_strict_census/w77_t06_d1_250_nosaving.py"
python -B -O "$PKG/03_issue3_d1_and_strict_census/w77_t07_issue3_provenance.py"
python -B -O "$PKG/03_issue3_d1_and_strict_census/w77_t08_census_strict_json.py" --toy-cutoff 5000
python -B -O "$PKG/03_issue3_d1_and_strict_census/w77_t08_census_strict_json.py" --toy-cutoff 5000 --run-50m
python -B -O check_w77_track_contract.py "$ERDOS_REPO_DIR" "$PKG"
python -B -O check_public_s19_gap_sample.py "$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes"
```

**Governance:** retain Issue #3 open and PR #2 draft/HOLD. Scope is finite-model certificates, not unrestricted global proof.
