# Independent W84 two-moduli arithmetic peer

**Scoped PASS.** The submitted T03 11/11 execution is separately recorded. This council calculation independently verifies the new restricted two-moduli lower bounds, without relying on the specialist's GMP output as a source of known hits.

## Exact alternative order calculation

For each of the four modulus pairs and all 500 positive k, compute the four direction-filter integers at h = e/q for each q. The product of those four filters is divisible by every candidate prime in one of the specified directions. GCD the two products first: this retains all possible direction-pair primes. Restrict this GCD by modular evaluation of 2^e−1 and 3^e−1; recursively strip GCDs with 2^(e/d)−1,3^(e/d)−1 for every prime divisor d of e. This removes every proper-order prime with all its valuations, retaining all exact joint-order candidates in the prefiltered product. Recover the individual direction-pair supports by GCD with the two corresponding filters. The exponent criterion is exact because the projected coefficient vector cannot be zero when q divides the joint order e. This alternative computation changes operation ordering and uses Python integer GCD/modular exponentiation rather than full GMP power GCDs.

All 2,000 orders checked; all 18 nontrivial support integers exactly match the specialist ledger; all missing bins are independently checked equal to one. Integer AP cap uses p ≡1 mod lcm(e,2) and distinct positive factors, no primality assumption required. Every nontrivial bin has cap one.

## Exclusive cell and no double charging

Independently enumerate the complete projected field and collect its incident allowed lines. Every cell is covered and every prescribed line has an exclusive cell in each field 17,19,23,29. For each pair of prescribed lines choose one exclusive cell in each field. CRT gives a joint fiber for that pair. Distinct line pairs correspond to distinct chosen jointly exclusive cells, since an exclusive point belongs to exactly one line. In the restricted model each prime has Q=q1q2 dividing e, is used once and projects onto exactly one prescribed line in each field. Thus its coset contributes only to the chosen fiber associated with its own line pair; no prime is counted for another pair. Conditional mass on that fiber is exactly Q/e=1/k if the prime target is attained; a common period divisible by Q and e makes the distribution uniform within the corresponding image kernel by cyclic subgroup structure. Taking a union bound requires at least mass 1 in every chosen fiber.

Summing those inequalities over prescribed line pairs within a fixed direction pair yields L ≤ N/501 + Σ c_k (1/k−1/501), where c_k is the AP cap and all k>500 contribute no more than 1/501. Coefficients are nonnegative; exact rational ceiling therefore gives a rigorous necessary bound. Taking the maximum with L times the minimal possible k is separately safe. Summing direction pairs cannot double-charge primes because a prime's two slope directions are fixed.

| q pair | Line pairs | All exclusive cell pairs | Lower bound on distinct primes |
|---|---:|---:|---:|
|17,19|1152|18000|577143|
|17,23|1408|26160|705399|
|19,23|1584|32700|793583|

The count of all exclusive cell pairs is diagnostic; mass charging uses only **one chosen cell per line pair**, not every exclusive point. No geometry claim for q=13. No upper bound on actual prime size is assumed for this capacity result.

## Finite census independent check

A separate SPF sieve through 200,000, prime order minimization by modular divisors of p−1, and lookup of the ratio of the two order-q roots reconstruct all 233 prime/pair records and the corresponding exact rational template/diagonal/offdiagonal/all masses. Results reproduce 88/57/44/44 primes and 73/53/42/41 distinct slope pairs. This is a finite prime-size census, not a global obstruction.

## Reproduction

From review/council:
```sh
python3 -B -O crt_bounds_peer.py --input ../crt/two_moduli_k500.tsv --bounds ../crt/two_moduli_bounds.json --out crt_bounds_peer.json
python3 -B -O crt_census_peer.py --input ../crt/census_peer.json --out crt_census_peer.json
```
Both commands executed successfully. The model requires **all** primes have Q|e, one coset per distinct prime and prescribed four-family support at both fields. Allowing primes divisible by just one or neither q, new directions, new offsets, or general lifting destroys the exclusive-pair argument as stated. The new result is a necessary count in a fixed restricted template, not a general Erdős cover exclusion. No global solution or counterexample; Issue #4 remains OPEN, PR #2 HOLD.
