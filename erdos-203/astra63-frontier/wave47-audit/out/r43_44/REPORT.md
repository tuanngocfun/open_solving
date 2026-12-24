# Independent W43–44 replay and threshold census

## Results

- Both supplied archive manifests pass (see `w43-replay.log` and `w44-replay.log`).
- Both supplied top-level verifiers run successfully under `python3 -B -O`.
- New **independent exact screening census**: compute joint orders from a fresh sieve of primes and smallest prime factors; compute the contribution count per order; accumulate each contribution over all multiples using integer lower/upper enclosures at scale $2^{44}$. The upper endpoint is lower plus one iff the division has a remainder; the sum of these errors is tracked. Classification uses only integer products and comparisons. Both bounds fall in one threshold interval for every tested period.

| Wave | Periods screened | primes $5\le p\le 2L_{max}$ | $S_{known}<0.95$ | $0.95\le S_{known}<1$ | $S_{known}\ge1$ | ambiguous |
|---|---:|---:|---:|---:|---:|---:|
| 43 | 1,000,000 | 412,847 | 998,857 | 582 | 561 | 0 |
| 44 | 1,000,000 | 539,775 | 998,864 | 576 | 560 | 0 |

Both complete high-mass target sets exactly equal the unique archived TSV and JSONL sets (1,143 and 1,136), including classification at 1. No numerical ambiguity or missed threshold case. See executable source `independent_census.cpp`, result lists and counts.

All 2,279 supplied JSONL records have exact positive deficits, distinct residual orders, and upper equal to known upper plus sum of residual upper rows. This is a reconciliation check on saved scalars, not a proof that residual/cap/union coefficients are mathematically valid. Tightest recorded W43 and W44 upper fractions respectively $34487977/35380800$ at $L=2948400$ and $30550141/30888000$ at $L=3603600$.

## Scope and potential audit blockers

- W43 top-level verifier checks a hardcoded integer partition sum, modular divisibility of two claimed gcds rather than recomputing full gcds, and comparison of four hardcoded exact fractions. W44 similarly verifies a hardcoded partition, JSONL scalar inequalities and selected council JSON fields. Neither performs the full computational proof.
- The archived council scripts W43 C1/C2 and W44 C1/C2 refer to unavailable absolute `/working_dir/...` paths. Many referenced intermediate lists/caps are not included (W43 C1 requires multiple `w43_rem_*.txt` files); replay of their original audited stage chain is blocked, not failed. Their top-level archive pass should not be presented as full reproducibility.
- W44's `s2_scan_and_stage_a_4m.cpp` uses double-precision log/lgamma and a fixed `rhs+1e-7` tolerance, including subtraction of two lgamma values, to determine residue-class caps; it also rejects via an unpadded initial log comparison. Subsequent exact GMP replay is restricted to reported boundary cases with estimated bound >=0.99. The source does not supply a rigorous universal floating-error envelope (the claim “zero floating-point reliance” does not follow from these checks). The independent threshold census validates the $S_{known}$ split, but does not validate these caps or the remaining low-mass stage closures. Preserve HOLD for fully unconditional, independently reproduced interval claims until complete exact caps or outward rounding/error proof and all intermediate stage labels are supplied.

## Independent geometric check

W44 generalized rectangle parity construction is elementary and sound: for odd prime $q$ and $1\le r_1,r_2\le(q-1)/2$ take $A=[0,2r_1-1]$, $B=[0,2r_2-1]$ represented by integers. Within $A\times B$, if $x+y$ is odd, it lies in the odd sequence $1,3,\ldots,2(r_1+r_2)-3$; otherwise $x-y$ is even and lies in $-2(r_2-1),\ldots,2(r_1-1)$ by steps of 2. Each line list has $r_1+r_2-1<q$ distinct residues because 2 is invertible. Outside this rectangle, the complementary vertical/horizontal lines cover. Therefore the four-direction cover works for every such odd prime. Exact independent enumeration at $q=29$ verifies all 196 ordered rectangles (105 up to swapping sizes), see `check_rows_and_parity.log`. The supplied W43 witness script also runs successfully. This is a finite-field geometric cover construction, not an integer Erdős #203 cover.

Erdős #203 remains OPEN. No archive source or remote repository was edited.
