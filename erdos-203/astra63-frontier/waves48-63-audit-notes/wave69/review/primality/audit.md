# Wave 69 A3/A4 independent review — HOLD Issue #4

Both original A3/A4 CLI programs reproduced their complete saved logs under `python -B -O` using the four authentic upstream inputs listed below. The genuine numerical claims are distinguished here from the reliability of the new generic verification routines.

## A3: correct count/cross-ratio quotient, corrected test scope

An independent BFS of the adjacent transposition generators of S4 acts on `(counts,m)` by swapping the adjacent counts; the slope parameter becomes `1/m`, `m/(m-1)`, and `1/m` respectively. It independently gives 431 classes of the 511 historical tested pairs (362 singleton, 63 double, 1 triple, 5 quadruple). The ten historical `W6_SURV` cases for `q >= 11` form five count classes. This is not a count of the ten `K0=0` cases from W67: no K0 condition is tested here; the W69 A3 docstring and failure text also incorrectly say eight classes. A count/cross-ratio class is not a concrete geometric orbit or proof of elimination.

The source's `dual_ok += 1` increments without running a dual witness test; its primal loops check nonorigin forbidden-line witnesses rather than the specific two private origin-line witnesses of W68. Independent checks of both actual origin-line witnesses and both dual witnesses on all 1,225 odd-modulus `(q,t)` instances passed. For the involution `(x,y) -> (x+y,-y)` the fourth slope remains `1-m=m` at half-slope, not `(q-1)/2` as the source comment states. The 64-case geometric lift replay passed with 26,756,368 grid points and 33,224 origin-only escapes. None of these checks realizes a global arithmetic covering.

## A4: genuine exact targets certified, generic verifier regressions

Independently checked the 137 small cache targets with deterministic MR64, the 17 large Pocklington targets with the prior strict W65 verifier (97 recursive nodes), and the genuine 173-digit ECPP certificate with the prior strict W67 algorithm (23 links; terminal 2270707041304381). All pass. W67's actual 3 CRT/scalar and 6 mutation regressions also pass. These facts preserve the scoped 155/155 target result; they do not validate W69's weakened generic checker.

* W69's `ec_add` reintroduces the W66 mixed-CRT-sign defect fixed in W67: `ec_add((0,1),(0,6),1,35)` returns `(9,12)` even though the operands reduce to opposite points mod 7, yielding infinity there, and to equal points mod 5. The strict W67 function rejects it. An affine point mod 35 cannot represent a mixed infinity/affine result. Use the strict W67 left-to-right checker and retain the regression tests.
* W69 Pocklington accepts repeated factors and multiplies them independently into `F`; it checks individual powers dividing `n-1`, not distinctness and accumulated divisibility. The actual 79453006938284727109 proof remains valid, but a copy with the first factor `[2,2,2]` duplicated is accepted by W69 and rejected by W65's strict checker. Restore strict schema, positivity, uniqueness, cumulative product divisibility, and witness bounds before claiming a general certificate verifier.
* W69's purported 4/4 pin/schema negative tests include two tautologies (a literal string inequality and key omission in a local dictionary) that never hit actual validation. The purported 7/7 composite tests include a domain refusal on a value outside 64 bits, not a composite proof. Re-label and test actual checkers. Authentic cache/ECPP files are pinned, but Pocklington certificates and the H3 summary are not pinned in the A4 CLI. A3 also lacks a standalone input identity check.
* The scope ledger reproduces 269 root-bearing row-prime incidences versus 523 historical bad-prime incidences, leaving a **count difference** of 254 across 48 rows (not individual factor-set enumeration). The three absent row maxima 147939959, 1751621012430827, 584349321811 are below 64 bits and prime by dual MR. The count difference cannot attest all uncached candidate primes; the historical per-row counts must be used as the specified input and the scope kept explicit.

## Repeatable evidence

`independent_a3_a4.py` and its actual stdout `independent_a3_a4.log` accompany this report. The script accepts externally resolved file arguments rather than relying on an internal directory path:

```sh
python -B -O independent_a3_a4.py \
  --cache historical_cache_w66.json \
  --w69-primality verify_w69_primality_scope.py \
  --strict-ecpp verify_ecpp_strict_w67.py \
  --strict-pock verify_max_primes.py \
  --pock-json max_primes.json \
  --ecpp-json p173_ecpp_cert.json
```

Authentic upstream data SHA-256 used in the review:

| File | SHA-256 |
|---|---|
| historical_cache_w66.json | `b336a3e54c91337dcce98030817fc76f7dd3decb2ac91f72fae2bf1c98d938bd` |
| h3_full_pinned.tsv | `62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50` |
| max_primes.json | `28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd` |
| p173_ecpp_cert.json | `d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e` |

**Vote: HOLD PR #2 / keep Issue #4 OPEN.** Preserve the corrected 431 classes, scoped 155 genuine primes, and the geometric witnesses as verified results. Reuse the prior strict checkers and independently enumerate remaining arithmetic candidate scope before closing the issue. Erdős #203 remains open.
