# Wave 100 independent audit — six strict fan certificates RELEASE, overall HOLD

Input: 13 files, 70,455 bytes, SHA-256 `f380847656d3a1056d7cf947a09ea72ed4987b04a6bb66eb2e35890b8844db1b`. CRC and hash matched. Parent review SHA `98634971af2f17aea98ada06fa72a9f8959e0e5e`. Original package preserved. Master B/BO 12/12 PASS with OR-Tools 9.15.6755 / gmpy2 2.3.2, C++17 -Werror. 21 distinct completed reviewers (14 specialists, 7 council).

## 1. Rigorous finite-pool result

For a positive period L let $G(L)=\gcd(2^L-1,3^L-1)$, and let P be its distinct prime divisors. Every eligible prime for a pure cover whose period divides L is in P. For a finite list S of n exponent pairs, let $A_{p,r}$ denote points covered by multiplier residue r modulo p. For a fixed center assignment let U be the union of its center bins. Since every remaining covered point must belong to some outside-center bin, the following is an exact upper bound on total coverage, even if outside unions overlap:

$$
 B_C=\max_{r_C}\left( |U|+\sum_{p\notin C}\max_r|A_{p,r}\setminus U|\right).
$$

All center masks (including empty) are examined; strict $B_C<n$ excludes this fixed complete-pool cover. It does **not** prove that an uncovered value is prime or exclude arbitrary out-of-pool factors. If needed, shift tested coordinates by L to positive exponents.

Independent direct arbitrary-precision GCD + sieve and native-GMP C++17 full-power GCD + sieve fully reconstruct both pools, no residual. 55 distinct primes at L=55,440 and 56 at L=65,520. Both fresh implementations enumerate exactly 10,850 center assignments across six cases and obtain identical H, upper bound, and deficit. Third peer independently enumerates both width-two cases (70 assignments). Direct maximizing witnesses are checked, but it is **exhaustive upper-bound enumeration**, not merely the witness, that proves the strict result.

| L | n | Width | H | H−n | LB=H−B | B | n−B |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 65,520 | 1,200 | 2 | 1,425 | 225 | 252 | 1,173 | 27 |
| 65,520 | 800 | 3 | 974 | 174 | 184 | 790 | 10 |
| 65,520 | 600 | 4 | 736 | 136 | 145 | 591 | 9 |
| 55,440 | 1,600 | 2 | 1,961 | 361 | 381 | 1,580 | 20 |
| 55,440 | 1,000 | 3 | 1,248 | 248 | 253 | 995 | 5 |
| 55,440 | 800 | 4 | 1,009 | 209 | 225 | 784 | 16 |

**Ratify all six strict certificates.** In a separate finite-method evidence register the two named periods are certified excluded by the fan method. Each divisor inherits exclusion by $G(d)\mid G(L)$; union of divisor families has 180 distinct positive periods, including 1.

### Novelty correction and no GE100 increment

The two periods were already excluded by the repository's older theorem for periods dividing 12,252,240. A council independently replayed the older 192-prime proof: exact 2,432-bit native GMP GCD, complete prime-power product, deterministic primality and orders, 24 line classes and strict bound $69743/70720<1$. Both named periods divide 12,252,240 (quotients 221 and 187). Wave 100 is a new independently verified direct finite-point method and proof route, **not two previously unknown exclusions** (and not 180 newly discovered exclusions).

The canonical GE100 cohort occupies 10,002,960–10,999,800. Neither tested period nor any divisor is a member. Keep canonical 160/557 (397 unresolved) untouched; historical 748 unknown/unsubtracted, Batch 1B NOT_EXECUTED. No global solution.

## 2. Smaller finite witness pilot

Independent 178-trial bounded sweep and C++ histogram replay establish smaller witnesses at each width, without a global minimum claim:

| L | Width 2 n/B | Width 3 n/B | Width 4 n/B |
|---:|---:|---:|---:|
| 65,520 | 1,039/1,038 | 693/692 | 551/550 |
| 55,440 | 1,253/1,252 | 922/921 | 676/675 |

All strict margin one. Prefer the larger original witnesses for generous margin and the smaller witnesses for computational efficiency. Both are exact.

## 3. Independent checks

- Arithmetic: 202 periods, 89 G=1 pools, 111 large prime records, 8 invalid controls; exact direct and modular GCD, complete deterministic sieve and orders; B/BO byte-identical.
- JTree v2: 132 legitimate dual-engine cases, 82,264 independent exhaustive assignments, 41 strict small cases; 12 metadata controls reject. 90 non-fan valid cases, 1,522,115 assignments including varying separators and forests, exact C++ optimum and witness parity.
- Binder: 24/24 stock, 858/858 independent decisions (276 SAT, 582 UNSAT), 27 deletion witnesses, 30 minimality receipts, actual dual checker 30/30. Recursive strict numerical typing and malformed namespace handling still need correction.
- QR: 17 odd primes through 61, 20,473 codimension-one and 11,777,697 codimension-two checks. Exact local inverse/cofactor formula, additional total-count formulas; not the original H3 proof.
- CDCL/RUP: 7,070 independent formulas, 2,982 SAT, 4,088 UNSAT, 5,025 additions independently checked and all 4,088 dual receipts match. Strict RUP, not full LRAT/RAT.
- CEGAR: two fresh 5s runs, 132 raw CRT witnesses, 5,878 exact coverage checks and deterministic receipt replay. Terminal 80/76 points unsolved; no contradiction with full finite-pool exclusion (SAT proper subsets may exist).
- Archived GE100: 4/4 actual W92 hashes, 49,240-row census regenerated, 8/8 direction and dual native GMP replays, 768 incidences, six residual bins/primes; exact historical partition retained.

## 4. Remaining blockers

JTree mathematical optimum valid on typed inputs; builder silently coerces some raw numerical inputs; dual optional. Binder accepts some numeric aliases in typed metadata and malformed namespaces may raise. CEGAR stock chain lacks raw witness preimages/terminal semantic contract; independent captured traces scoped only. Standalone provenance v4 does not actually authenticate referenced files/receipt semantics; the 42/42 mutation suite uses a different incompatible verifier. Historical original W87/W88 artifact still absent, raw S17/S18/S19/CNT_E obligations unresolved. QR local minor identities do not establish original H3/support union/projective/mixed RHS5/all-k/actual-prime transfer.

**HOLD PR #2, Issues #3/#4 OPEN.** Preserve default branch. Batch 1B NOT_EXECUTED. Prioritize a unified typed semantic receipt/provenance gate and actual GE100 candidates or genuinely new periods, rather than counting additional certificates for previously excluded small periods. Erdős #203 OPEN.
