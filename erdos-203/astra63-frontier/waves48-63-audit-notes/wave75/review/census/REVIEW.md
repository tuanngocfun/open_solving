# Wave 75 Track 08 — independent census review

**Scope:** finite periodic covering model, primes up to 50,000,000; not a solution of Erdős #203. The C++ kernel applies the **full affine-plane** top-digit criterion from Wave 73/74. Its new ALL_D2 branch includes all slopes but **only** depth ≥2. Pools A/B/C continue to restrict depth-two slots to G1/G2; no row includes every depth and every slope simultaneously.

## Arithmetic and geometry audit

* The linear SPF sieve is standard. For p>3, the initial exponent p−1 is divided by each prime factor whenever both 2^(e/r) and 3^(e/r) are 1 mod p. This computes lcm(ord_p(2),ord_p(3)) exactly: at every step the simultaneous order divides e; termination exhausts each removable prime factor.
* At q²|e, the G1/G2 predicate computes the order-q projection. If a is nonidentity it has exact prime order q, so b∈{1,a} is precisely the projected slope 0 or 1. ALL_D2 no longer applies this predicate.
* For each prime factor r of a current exponent, let s be its maximum depth in the current pool. If a minimal full-cover subfamily included any depth-s slot, lower-depth slots are constant over the corresponding two-coordinate top-r-digit fiber of the subfamily's LCM period. Minimality gives a fiber they fail to cover, and the depth-s slots must then cover the full affine plane F_r². A primitive pair of normals defines one affine line or an empty constraint; filling empty/missing slots with arbitrary intercepts cannot invalidate a necessary noncoverage criterion for the enlarged slot family. Thus deleting all depth-s slots of a group satisfying the full-plane obstruction is valid. Recompute groups after each simultaneous deletion until no group can be removed.
* Full-plane counting gives n≥r, and if t1<r, n≥r+t1. At equality n=r+t1, t2≥2, Wave 74's T2 theorem needs r−t2≤t1(t1−1). This is the rule used by all W75 modes; W75's new punctured-torus theorem is **not used** by the C++ census. The direction calculation skips n≥2r−1 safely: the strict stronger condition requires n<2r−1; only T2 equality n=2r−1 and t1=r−1 could be lost, but then t1(t1−1)+t2≥r for r≥3, while r=2 rules out t2≥2.
* For restricted escape geometry, the above full-plane argument requires the escape obligation to be constant on the top-r fiber. The sufficient condition for a projection modulo Q is Q|(L/r), not merely r≠q. With q²|e, if Q=q² and the maximal q-depth is exactly two, r=q can violate that condition. The C++ kernel does not decide these projection assumptions. No unrestricted geometric lifting follows.
* Exact arithmetic fits declared production ranges. Products of modular residues are below (50,000,000)²<2^64; BSGS index products and all record/group counts fit signed int at this cutoff. The T2 product explicitly casts to int64. Charge numerator ≤361·10^18 and total ≤3,001,132 such terms fit signed __int128. Per-row integer floor/ceil at 10^18 give lower/upper brackets for the sum; agreeing after division by 10^9 establishes the exact *floor* of the true charge at 10^9 scaling. It is not itself an upper bound: the next grid unit is a strict upper bound. In particular the finite ALL_D2 q=19 charge floor 771706727 certifies charge <0.771706728 (conditional on that finite pool and applicable fiber model), not any infinite-tail theorem.

## Executed independent checks

1. Historical comparison to the pinned Wave74 review's two actual live logs (not rerunning these historical commands): **60/66 rows match all 780 integer fields**. This includes all 54 A/B/C rows and six ALL_D2 stronger baseline rows. The remaining six ALL_D2 T2 rows are new to W75. See `compare_prior_full_logs.py` and `prior_full_logs.log`.
2. Independent implementation uses trial primality and repeated powers separately, then LCM, separate q² slope projection, dictionary-group peeling and exact fractions. At cutoff 500: 93 direct joint-order records, 66/66 rows, 660/660 noncharge scalars, 198/198 exact rational floor inclusions. At cutoff 5,000: 667 direct joint-order records, identical 66-row coverage, 660/660 scalars and 198/198 floor inclusions. One bracket at cutoff 5,000 straddles a grid integer; the original production check correctly fails closed in that situation. Only the diagnostic copy exposes its endpoints, not the production source. See `verify_independent_toy.py` and `toy.log`.
3. Mocked process-output test exercised the original parser (not a numerical replay): one positive fixture passes and 12/12 malformed outputs are rejected, covering duplicate/missing rows, malformed fields, wrong pool/mode, depth/count/charge mismatch, etc. See `test_parser_mock.py` and `parser_mock.log`. The original gate compares all 66 records to 66 bundled expected tuples; these checks improve completeness of the replay but expected values alone are not independent proof.
4. Full fresh production replay: launched against the pinned repository, but as of 15:05 UTC still running with no stdout (C++ output is captured internally). **NOT YET VERIFIED at full cutoff in this audit.** `full_66_replay.log` is empty while pending; it is not PASS evidence. The six ALL_D2 T2 values below are bundled expectations unless a subsequent completed PASS is recorded. 

## New ALL_D2 T2 reductions in bundled expectations and historical cross-check

| q | W73 stronger survivors | W74 T2 survivors | stronger floor | T2 floor |
|---:|---:|---:|---:|---:|
|5|33,691|33,684|2,430,154,859|2,430,117,871|
|7|15,878|15,878|1,665,384,830|1,665,384,830|
|11|5,960|5,960|1,919,461,943|1,919,461,943|
|13|4,164|4,164|1,803,531,181|1,803,531,181|
|17|2,259|2,236|1,242,827,024|1,241,318,560|
|19|1,805|1,805|771,706,727|771,706,727|

The q=5 and q=17 reductions are small finite-scope improvements, not a closure. All six ALL_D2 pools are still nonempty.

## Reproduction

From a checkout of the exact Wave74 review head and the original W75 package:

```sh
ERDOS_REPO_DIR="$REPO" python3 -B -O "$PACKAGE"/02_corrected_escape_and_strict_66_census/w75_t08_strict_census.py
python3 -B -O verify_independent_toy.py "$PACKAGE"/02_corrected_escape_and_strict_66_census/w75_mixed_pools_and_alld2.cpp
python3 -B -O compare_prior_full_logs.py "$PACKAGE"/02_corrected_escape_and_strict_66_census/w75_t08_strict_census.py "$REPO"/erdos-203/astra63-frontier/waves48-63-audit-notes/wave74/review/census
ERDOS_REPO_DIR="$REPO" python3 -B -O test_parser_mock.py "$PACKAGE"/02_corrected_escape_and_strict_66_census/w75_t08_strict_census.py
```

**Governance:** Track 08 numerical result is scoped and only merits PASS if fresh replay passes. Keep PR #2 and Issues #3/#4 open until independent mathematical closure, projection/realizability and infinite-tail obligations are proved. A parser test, finite census, or agreement with hardcoded expected tuples does not justify merge of an unconditional theorem.
