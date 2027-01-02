# W105 follow-up — finite exact-order reference gate prototype

**Verdict: RELEASE as a bounded finite-input arithmetic checker; HOLD broader production proof gate.** This is separate from the original Wave 105 files. It does not authenticate untrusted mathematical producer output or prove any unrestricted tail bound.

## What is implemented

- Mandatory reference TSV, explicit positive period L and prime cutoff Q, strict canonical header and integer rows, distinct ascending prime keys, no blank entries, strict present-file/size/scope checks.
- Independent Eratosthenes sieve of all primes 5 ≤ p ≤ Q, test exact modular powers of 2 and 3 at L; then regenerate true orders by deterministically factoring p−1 and stripping its factors from the order candidate. Verify the minimality criterion at every retained prime. The joint order is their exact least common multiple and divides L.
- Require exact row equality and completeness with independently regenerated rows, not just the producer's self-reported flag or an order multiple.
- Every failure returns nonzero and JSON FAIL with a distinct error code; no runtime checks depend on Python asserts.
- Optional W105 joint/density report **contract**: strict boolean reference comparison flags, matching population; density checks declared period and the fixed M=60 expected fields. Reports outside W105's exact 5M scope are rejected. A passing report contract is explicitly labelled *metadata consistency only*, not independent verification of that report's computation. Truthful output on this limited operation is deliberately separate from downstream proof status.

## Proof of completeness and order exactness (finite scope)

For primes p≥5, p divides both 2^L−1 and 3^L−1 if and only if the two L-th modular powers equal one. Eratosthenes marks every composite because any composite has a prime divisor at most its square root; it marks no prime. Testing every surviving prime in the declared finite interval gives all eligible primes in this interval and only them. The primes 2 and 3 cannot divide the GCD.

By Fermat, each order divides p−1. Factor p−1 by trial division, including every distinct prime divisor. Removing a prime factor q from an exponent E only when a^(E/q)=1 preserves the property that E is an exponent giving one. At termination a^E=1 and a^(E/q)≠1 for every prime divisor q of E. A proper divisor d of E giving one would have E/d divisible by some prime q, hence d would divide E/q, contradicting the check. Therefore E is minimal. Compute lcm(E2,E3) exactly and require it to divide L.

Output finite-scope proof is independent of supplied rows. It cannot be generalized to p>Q, arbitrary unbounded period/cutoff, or the historical missing archive. The prototype bounds Q≤5,000,000, period length ≤256 bits, input snapshots ≤2 MB.

## Actual results

At L=1057002999212160000, Q=5,000,000:

- 348,511 primes ≥5 independently enumerated and tested.
- 2,190 exact eligible rows; original TSV SHA-256 **4a6902beac0d0be61ff21e86cc04ddca8273fe6a464c4c6c641b7fe98d43cc9e**. All 2,190 exact prime/order triples match independently computed canonical bytes.
- Exact reciprocal-order sum **164469527436180007/105700299921216000** (greater than one, hence not a cover or exclusion theorem).
- Valid source density report contract passes; the source joint report has unchecked/false cross-reference metadata and is rejected under the stricter gate. This rejection is a scope/acceptance distinction, not a disagreement with the regenerated finite arithmetic.
- The W105 p=5 false order 28 fixture is rejected even though both modular powers equal one and 28 divides the large period.
- Deliberately falsified report flag and missing report/reference rejected. A synthetically consistent status report can pass the metadata check but is NOT authenticated; this limitation is explicit in returned fields.

Both independent test suites completed **24/24 CLI cases and 900/900 oracle comparisons**, producing byte-identical JSON under -B and -BO. I also compiled the actual W105 C++ engine with -O3 -std=c++17 -Wall -Wextra -Werror -lgmp, ran the stock joint wrapper with the genuine complete reference (3.680 seconds; B1M=3963, B5M=4731), and the fresh emitted report passed the strict contract with genuine reference checks enabled. See `actual_joint_checked_gate.json`. This is a positive production-path demonstration for the joint producer, not independent proof of every result field.

See `tests_B.json`, `tests_BO.json` and `intact_5m_BO.json` for actual outputs; the test runner independently brute-compares 900 small-period/cutoff cases by direct modular iteration and verifies actual CLI exit codes for positive/negative tests. Production integration still needs actual producer execution over the exact validated snapshot (not merely a path reread), executable identity and independent output mathematics, including downstream projection evaluation.

## Replay

Run from this folder, substituting the path to the authentic W105 source folder:

```bash
python3 -B test_exact_order_gate.py /path/to/wave105/source > replay_B.json
python3 -BO test_exact_order_gate.py /path/to/wave105/source > replay_BO.json
cmp replay_B.json replay_BO.json
python3 -BO exact_order_gate.py --reference /path/to/wave105/source/w103_ultra_hp19_pool_5m.tsv --period 1057002999212160000 --p-limit 5000000
```

The receipt validates only the specified prime-cutoff universe. Do not market this as proof of the unrestricted K bound or merge-wide closure. Issue #3/#4 and PR #2 remain HOLD pending other proof obligations.
