# Wave 104 — independent audit and council verdict

**HOLD PR #2 (draft); keep Issues #3 and #4 OPEN. Scoped RELEASE for independently checked finite arithmetic and separately repaired Lean proof.** Erdős #203 remains OPEN. This is not an unconditional exclusion of hybrid covers.

## Provenance and independent reviewers
Input ZIP 178,025 bytes, SHA-256 `ea99b90b162a345daf77afbced4d11d7b48cdc2876ada99d3f7de462e0477cc1`; 30/30 ZIP CRC entries, 29/29 manifest entries matched. Actual prior head `9e7f61aebfb04cf51a8e518e4de1b9ccf01c3bf8`; eight real Git ancestry links checked. 21 distinct specialist/council agents, including 11 council reviewers, plus root orchestration. See individual reports; reviews are independent computations, not votes substituted for proofs.

## Results suitable for scoped release

| Period L | q_min | Kmax with q ≤ 200,000 | B(Kmax), B(Kmax+1) | Kmax without upper prime cutoff | B(Kmax), B(Kmax+1) |
|---:|---:|---:|---:|---:|---:|
| 10004400 | 1000 | 46 | 1996, 2001 | 46 | 1996, 2001 |
| 10208880 | 1000 | 74 | 1996, 2000 | 74 | 1999, 2003 |
| 10462320 | 500 | 62 | 1998, 2003 | 62 | 1998, 2003 |
| 10462320 | 1000 | 75 | 1997, 2001 | 74 | 1996, 2000 |

Independent exact GCD reconstruction for **three** distinct base pools; 11,520 finite nonempty center tuples and 5,005 all-residue states per cutoff-free case; 16/16 attaining witnesses verified. Complete heavy prime census on the 40×50 rectangle: 3,910 signed-difference classes, 5,170 heavy primes, 962 triple primes, 235 heavy primes >=2^64. The independent certificate ledger contains 5,235 MR64 and 253 recursive Lucas nodes, 5,488 total. All exact factor products verified. The source uses `sympy.isprime` above 64 bits; the independent deterministic certificates are essential to the release. Above 200k the maximum weight is 6.

For nonempty residual T, primes outside the complete heavy census contribute exactly one; hence K plus the top-K positive heavy excesses is a sharp maximum of the sum-of-maxima bound over K distinct external primes. A bound <2000 rules out coverage **only under the independently supplied K budget** and the given lower cutoff, complete base and rectangle. Crossing 2000 is inconclusive, not an actual covering. Unrestricted finite grids can be covered with one distinct prime per point and a common CRT parameter m, so no unconditional K upper bound follows from this method alone.

The exact 5M pool census remains 2,190 primes, B=4,731, versus 1M B=3,963. Independent order<=100 base for the eligible finite 5M list yields F(18)=1999, F(19)=2010. Global joint-order<=100 census (all 29 primes) achieves B=1896, whereas order<=200 (59 primes) yields B=2277. These are finite-order obstructions, not general claims. Density projection 1.1267742 exceeds unity; use actual 1/e_p, not 1/p. No unconditional cap on K.

H3 pinned full48 replay agrees exactly with prior ledger: 170 distinct prime supports /523 incidences, 511 local roots tested /218 remain live, 0 unfactored. Prior deterministic MR64 (152), Pocklington (17) and ECPP (1) proof artifacts checked. Row32 unpinned/cofactor case now fails closed. Original reciprocal q13 witness still covers 44/44. 25/83 singular minor systems consistent, 24/25 fail full rows at r1, one N=10,p=11 survives through r2. New conditional theorem: under epsilon=1, prime p>=5, N>=4 and nonzero first coefficient, full-row r1 consistency iff N+1 is a power of p. Verified 25,347 finite pairs plus 873 independent brute-force systems. Actual reciprocal transfer and nonzero coefficient premise remain unproved.

Stock Lean 4.19.0 file **FAIL, 8 diagnostics**. Separate repair SHA-256 `ebec61f211c9860243c404dc3e248fd47a5656264525a34315fe31c04fd54280` compiles cleanly twice; 56 original theorem signatures unchanged; only standard Lean axioms, no sorryAx. Finite concrete L12 plus any two primes from explicit E: 12<16. No proof of independent K or generalized external pool.

## Actual root execution

Full32 W102 dual gate completed independently under -BO: 32/32, 1,354 primes, 4,962 valuations, margins 1..162, exit 0. Two clean-room masters were started and both reached Track 3 after their Track 1/2 reports; interrupted after roughly ten minutes (no full-master PASS). Independent native Track 3 and the other specialist checks establish scoped results. Actual master hygiene returns FAIL for one invalid Python docstring escape (SyntaxWarning) under Python 3.12.16 in both flags, so upstream 12/12 clean PASS does not reproduce as stated. See [root replay status](root/REPLAY_STATUS.md).

## Blocking findings
- Generic top-K witness mode confuses a single lower observation with an upper-bound proof. It accepts a contradictory/unbound certificate and can reject a true global bound B=7 (2×4) merely because an alternative improves a *local* prefix residual. Use separate witness, refutation, and exhaustive-bound result types. Bind the actual period, full GCD, exact rectangle, admissible pool and independent K premise.
- Generic heavy census helper can report missing factor entries as complete; example 3×3 with empty map reports 0 heavy though w5=3. Require exact class bijection, product and deterministic certificate.
- H3 zero-row selector passes (empty/reversed selectors); enforce nonempty unique valid selections and full/partial labels. Shipped support does not carry prior large-prime proof files. Coefficient proxy still does not prove reciprocal-cover geometry.
- Master coverage: actual flags propagate; only static Lean, four H3 rows, no top-K gate invocation. Red-team 10/10 B and BO are synthetic summary tests, not end-to-end proof tests.
- Manifest v8 internal hash consistency does not independently pin complete input membership or prove ancestry; external audit authenticates 29 files and actual refs. Historical 748 remains UNKNOWN_UNSUBTRACTED and Batch1B NOT_EXECUTED.

## Governance
Canonical GE100 still 557/557; separate Beyond-GE100 register 32/32. Three W104 period IDs already canonical. **Zero new unconditional period IDs.** Default branch `erdos-203-binomial-hybrids` at `b4437020f3761252f5f7538008176fa3496f2009` unchanged. Do not merge PR #2 or close either issue.

## Next wave
Ranked council plan: (1) production-quality proof receipts and deterministic coverage, (2) actual reciprocal H3 bridge and prime-power survivor analysis, (3) exact order/CRT-primary projection instead of arbitrary singleton K, (4) historical provenance, (5) defer more numerical sweeps absent new mathematical constraints. Full evidence and scripts in adjacent subfolders; the original input is unchanged.
