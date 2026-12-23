# W29/W30 independent archived-output ledger audit

**Verdict: archive arithmetic PASS; global mathematical claim HOLD.** The consumer uses exact fractions and integers. It validates archived row IDs and fields, not producer regeneration, assumptions of the BBMST law, validity of all interval bounds, or independent suffix proof.

## Findings

1. Independently enumerated all primes in [5,15187). The seven intervals have respectively 2,5,16,28,42,208,1469 primes. 15187 is the next prime after 15173. W30 stock verifier nevertheless tests only the sum of the declared counts, not prime bijection. W29 stock verifier checks interval identities by enumeration, but not provenance.
2. Both stock ledger verifiers ran under `python3 -B -O`. W29 accepted 5 of 6 malicious in-memory mutations: invalid status/DP1 kernel; compensated cross-band one-unit change breaking the prefix binding; negative band; duplicate band ID; duplicate JSON key. It rejected actual interval overlap. W30 accepted all 8: wrong status/source (DP1), duplicate interval label omitting a real interval, counterbalanced wrong prime counts, false delta breakdown, negative band, fractional count coerced to integer, false theorem metadata, duplicate scale JSON key. These are semantic consumer bypasses, not attacks on the mathematical producer.
3. New pinned source consumer binds 14 archived inputs, rejects duplicate keys and noncanonical integer fields, checks exact ordered q row identity for 1768 ordinary stages plus the combined q5,7 fraction, verifies W29 prefix source arithmetic, W30 S3/S4 exact fractional-saving arithmetic and W30 S5 stage charge and tail-remainder accounting. Source identity does not prove source soundness. In particular, prefix may remain conditional.
4. W30 S4 has off-moment parity references only for q47,53. For q59,61,67,71,73,79,83,89,97 the stored boolean false means no reference field existed; it is not an observed mismatch. Those nine deductions total 328689249134819492440/S. If all nine are withheld, arithmetic prefix remains 994873542337436487288749/S; if all S3/S4 geometry credits are withheld, prefix still 996705367445427313936617/S (conditional on S5 and inherited assumptions).

## Unsafe minimum selection in W30

W30 S9 line 304 chooses min(w24_S,new_S) in [211,241]. For q211, w24_S=9697911045053396728021 is smaller than repaired raw 9763858274194327567520. The old value is not a certified competing upper bound: W24A01 imports w22c01, the known flawed h57 producer. The same issue exists for the explicitly HOLD q257,317,389 retained W24A02 values in W29 and W30; W24A02 uses h57_joint. Even if every other term is valid, taking the minimum of a repaired bound with an unvalidated bound cannot be justified.

Choose repaired raw values for these four rows **without claiming their inherited proof chain is verified**:

| q | add-back / S |
|---:|---:|
|211|65947229140930839499|
|257|89901638793328815537|
|317|158571923804300806978|
|389|114459516788002129486|
| Total |428880308526562591500|

Arithmetic candidate after add-back:
- W30 conservative suffix: 2334884532334232395602148/S.
- W30 tightened suffix: 2329903150399968699869476/S.

Both remain greater than 1; neither solves Erdős #203. These are arithmetic-only candidates, not release-grade bounds. Confirm each raw repair and original source law before release. Do not silently transfer `CONDITIONAL` status over an unresolved minimum.

## Replay

Requires the two extracted current archives and prior Wave28 audit tree, not just this script. Source paths are relative to those roots; all 14 exact archive inputs are byte-pinned. Example:

```bash
python3 -B -O verify_wave29_30_source_binding.py --current /path/w29audit --prior /path/w28audit
```

The optional suffix is checked as ledger arithmetic only; its raw W19 source was not present in the available prior archive. Do not describe its number as independently reproduced by this consumer.
