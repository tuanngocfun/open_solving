# Wave 76 Track 08 and new independent D1 bounds

**Scoped PASS: authentic D1 250/250 finite-period certificates, all independent of the previously inherited geometric savings. Issue #3 remains OPEN:** the larger historical replay/provenance obligations remain unresolved. No private queue accessed, reconstructed, or published. Repository audit base: `6f0d55236d40769fbd259e2c689ec99a5e0363c3`.

## Actual fresh executions

* Submitted T08 structural audit: exit 0; 250/250 exact rational combined charges (186 EQ1, 64 GT1; 76 distinct residual primes; 4,590 divisors). S18 public slices 10+10+40+127 = 187/187, all 1,683 deterministic columns exactly match reference; max 527041/527373 at L=10547460. The 10 earlier delta rows are separately disjoint. This is reconciliation of supplied pinned rows, not a fresh S18 producer run. Primality pins 7/7 are identity checks only.
* Submitted T08 separately run with `--run-d1-gmp --workers 2`: exit 0, **250/250 exact full-power GMP GCD and complete <=5M prime stripping** via independently authored pinned Wave70 checker, 153.13s wrapper, 146.95s underlying. Prior Wave66 64 erroneous 1/p residual charges corrected to 1/e; worst original corrected bound 796123552721/10^12 at L=2433600 (uses inherited savings). Scope is only locked public batch.
* **Gate omission:** W76 default `--release` Step 9 invokes T08 *without* `--run-d1-gmp`, so it does not actually verify full-power GCD equality in that invocation. Non-GMP invocation prints `OK [LIVE_REPLAYED] D1_FULL_GMP: NOT_RUN_THIS_INVOCATION`. T08 subprocess checks completion string and exit status of pinned Wave70 verifier; aggregate counts verified from actual separate run here. Correct gate should pass the flag or explicitly label this a structural-only check. T08's S17 audit summary and two empty provenance files are read from clean pinned repo, not individually verified by T08 pins; structural status counts do not prove arithmetic.
* Additional independent `check_public_s17_summary.py`: 191/191 ordered unique keys match archived reference; exact qR subtraction/closure/ref columns and status labels reconcile 72 EXACT_9, 119 STRICTLY_CONSERVATIVE. No direct replay of every S17 row asserted.
* Additional `check_public_direct_samples.py`: naive full powers GMP plus fresh Eratosthenes prime census in exact order progressions (every relevant divisor) at 22M. 3/3 pre-identified public certificate samples, 420 distinct divisor bins: S17 L=10000800 (exact qTot=3218491/3333600 < old bound; qR=1/2000160 vs historical 17599/10000800), S18 max qTot L=10547460 (exact 527041/527373), S19 max publicly completed qTot L=10843560 (exact 5417471/5421780). Exact GCD hex and bit count matched all three. No reconstruction of missing targets, no full S18 replay in this wave.

## New independent proof: remove reliance on archived D1 `known_sum_ceil` and `saving` for all 250 periods

`d1_known_order_census.cpp` uses independent linear SPF sieve for primes 5..5M and exact joint-order reduction from `p-1`: a divisor is stripped only if both modular powers are 1. At termination no factor can be removed, so the result is the minimal simultaneous order. Actual census = **348,511 primes, 341,029 nonzero order bins**. The exact small-prime total for each public period L is the sum of `cnt_e/e` over all divisors e of L. `check_d1_known_charges.py` recomputes all with Fraction, without using the historical rounded charges as arithmetic inputs. All 250 archived `known_sum_ceil / 10^12` are greater than or equal to that independently recomputed total.

For the same D1 periodic model, eligible primes are p dividing gcd(2^L−1,3^L−1); p=2,3 cannot appear. Each eligible prime gives at most one coset of the kernel of `(x,y) -> 2^x 3^y mod p`; its image is cyclic of order e_p, the exact joint order, so each nonempty coset occupies fraction 1/e_p of `(Z/L)^2` when e_p divides L. The newly replayed full GMP stripping and Factor/prime/order checks certify the residual primes and their exact `1/e_p` charge. Thus (fresh small-prime exact charge + freshly checked residual exact charge) is an upper bound for the union independent of any previously inherited saving. This proves **248/250** periods are noncovers immediately (worst of these 259783/270200 at L=2431800). The remaining two have totals:

| L | raw exact total | excess over 1 |
|---:|---:|---:|
| 2431440 | 14203/13815 | 388/13815 |
| 2433600 | 2494751/2433600 | 61151/2433600 |

Both periods are divisible by 12 and therefore admit primes 5 and 7, of exact joint orders 4 and 6. For p=5, 2 is a primitive root and 3=2^3, giving cosets `x+3y=u (mod 4)`; for p=7, 3 is primitive and 2=3^2, giving `2x+y=v (mod 6)`. These primes are included in the fresh small-prime charge. On `(Z/12)^2` the joint map `(x,y)->((x+3y) mod4,(2x+y) mod6)` has exactly six preimages for each of the 24 pairs of residues; executable finite verification checks all **144 points and 24 possible arbitrary intercept pairs**. Hence the unavoidable pair intersection is 6/144=1/24, and because reduction from `(Z/L)^2` to `(Z/12)^2` has uniform fibers when 12 divides L, this proportion is exact for every pair of intercepts at both periods. If either prime is omitted or has empty coset, the original sum over all eligible primes overestimates by at least the omitted weight 1/4 or 1/6, both greater than 1/24 (equivalently, enlarge the cover by choosing arbitrary cosets for both primes before estimating the union). Therefore subtract 1/24 from the raw charge **once**, using only the pair union identity plus union bound for all remaining primes. No assumptions on other intersections or inherited `saving`.

| L | corrected independent bound | strict margin |
|---:|---:|---:|
| 2431440 | 109019/110520 | 1501/110520 |
| 2433600 | 2393351/2433600 | 40249/2433600 |

All 250/250 locked public periods therefore close in the same finite one-coset-per-prime model, independent of inherited `saving` numerical values. The new worst bound across 250 is the second exceptional row 2393351/2433600, which is strictly below 1 and deliberately less tight than the historical 796123552721/10^12. Does not add newly closed periods and does not prove every inherited numerical saving, but removes that dependency **for these 250 only**; the broader historic D1 ranges still need independent accounting. The proof combines live exact GMP result with independently rebuilt small-prime census, not a general proof for unrestricted period or model.

## Remaining Issue #3 blockers

* S18 historical missing shards count = 875 = 187 public in95 + 688 delta. Ten prior delta certificates present; historical remaining file is empty, **678 unreplayed**, plus S18 ge100 182 rows. T08 only checks counts and structural consistency, not original missing target identities.
* S17 ge100 183 rows; S19 W62 106/191 in95 completed rows, missing 85 (public aggregate range [10668000,10813680]); S19 ge100 192. Empty remainder file is not proof of exhaustion. No private W62 queue recovered or published.
* Broader cumulative finite-period proof, original target/census provenance and semantic equalities remain unmet. Keep Issue #3 OPEN and PR #2 HOLD. No default branch merge.

## Reproduce

Set `D` to the pinned repository's `erdos-203/astra63-frontier/waves48-63-audit-notes` directory; `PKG` to this Wave76 source directory; `REPO` to pinned repo root. Run from reviewer folder:

```sh
python -B -O "$PKG/04_issue3_and_strict_50m_census/w76_t08_issue3_provenance_audit.py" --repo-dir "$REPO" --json
python -B -O "$PKG/04_issue3_and_strict_50m_census/w76_t08_issue3_provenance_audit.py" --repo-dir "$REPO" --run-d1-gmp --workers 2 --json
python -B -O check_public_s17_summary.py "$D"
python -B -O check_public_direct_samples.py "$D"
python -B -O check_d1_known_charges.py "$D"
```

Actual logs accompany the scripts. Local diagnostic path in original JSON is omitted in public evidence.
