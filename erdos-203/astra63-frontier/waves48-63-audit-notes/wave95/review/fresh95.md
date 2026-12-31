# W95 fresh-verifier independent audit

**Scoped arithmetic PASS, proof-grade standalone gate HOLD.** Run `python -BO fresh95.py PATH_TO_W95_SOURCE`. The accompanying log records actual execution against untouched source.

## Reproduced improvements

The old W94 mixed-order bin on L=12 (actual G=455) now rejects with E_PEER:ERR_ORDER_NOT_MINIMAL. Forged total mass with the genuine G likewise rejects. Independent oracle recomputes full integer GCD, trial factors, and first joint orders by iterative residues (not the incoming code). All 32 periods 1–32 have exact strict bounds that pass, including 17 unit GCDs and one repeated prime valuation. All 15 nontrivial GCDs also pass valid conservative split-bin bounds. 77 negative tests (32 wrong bound, 15 each incomplete factors, duplicated factors and nonminimal orders) correctly reject. Separate CLI 4500-digit input now returns structured E_TSV_OVERSIZED_INT and negative input rejects.

## P0: unbound GCD still allows a counterfeit complete certificate

`w95_fresh_verifier.py:45–136` never computes or authenticates the asserted GCD. The exact arithmetic is conditional on the value `gcd_val`; in particular the G=1 branch returns immediately.

| Test | Actual return |
|---|---|
| L12, true G455, full factors, bound 1/2 | PASS, 1/2 |
| L12, false G1, empty factors/bins | PASS, 0 |
| L12, truncated G5, factor (5,4,1) | PASS, 1/4 |
| L12, fabricated valuation G25, factor (5,4,2) | PASS, 1/4 |
| L55440, false G1, empty factors/bins | PASS, 0 |
| L12, false G1, contradictory tail '999', q=4,k=22 | PASS, 0 |

L12 exact full GCD 455 is computed independently in the probe. L55440's actual GCD has 489 bits; the W93 independent public full-factor replay established 55 prime factors and exact joint mass 21493/18480 > 1. The counterfeit unit input would spuriously report a mass-zero proof for a period not excluded by that bound. This does not imply such a period covers: it disproves the claimed certification contract.

Repair: treat the function as a conditional helper only; for any certificate promotion require actual native direct/folded GCD equality or a trusted exact recomputation artifact. Resource bounds must HOLD rather than accept an asserted identity. Ensure domain checks apply even to G=1; cap known prime size and exponents (current `is_prime_small` trial division and `p**exp_e` lack resource caps).

## Directional scope mismatch

The fresh function sums every known prime as 1/order, while it optionally inflates only the residual bins using q,k. The actual scoped real direction verifier has separate stripe accounting. This helper cannot certify the conditioned mass with no stripe normal or anchor conditions. For L12 and q2,k1, complete true factors (5,4),(7,6),(13,12) and claimed mass 1/2 are accepted. Direct enumeration over 72 points of (Z/12)^2 with b even has conditional event densities 1/4,1/3,1/12 respectively, whose sum is 2/3 > 1/2. That is a countermodel to interpreting this helper's arithmetic as a universal conditional mass upper bound, not an actual global cover. Remove directional options from the standalone unconditional helper or bind verified stripe conditions and recompute directional known mass.

## CLI syntax parser is not fresh arithmetic

`--check-tsv` simply strips lines, parses the first two decimal columns and counts them (ignores extra columns). It outputs `actual_replay_run=true` and PASS, even for empty/comment-only input, duplicate periods, wrong GCD (L55440,G1), zero period/GCD, extra column, leading zeros, Unicode fullwidth digits and reverse order. This is acceptable only as a clearly labeled syntax smoke test, not the W94 native GCD checker or certification. The strict row identity and mathematical GCD equality checks must happen before a gate consumes such a receipt. Rename status/scope and enforce nonempty canonical exact schema, positive sorted distinct IDs, validation of true GCD and expected cohort if intended as proof.

**No new exclusion, no Batch 1B clearance.** P0 findings concern standalone fresh verifier and interpretation of its receipt. They do not undermine the independently verified existing eight canaries.
