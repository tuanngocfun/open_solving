# Independent N17/N19 arithmetic audit

Source: authenticated Wave 102 register `w102_n17_n19_factorization_register.json` (SHA-256 `265ede1fed8c7aa05cbeb4ac67c30ef727b0dc770c607f8586cf139d15217f27`).

The preflight independently reconstructed all 16 prime-power products and verified 4,064 exact modular valuations, 918 distinct primes by deterministic trial division (largest 5,464,032,289), product bit/decimal lengths, all count/max/contains fields, and both exact mass fractions using independently computed multiplicative orders. All 16 period multipliers, and all 81 represented pairwise GCD identities, match. The two pools of periods (register and 32 new Beyond-GE100 fan certificates) are disjoint.

Full exact GCD is computed directly by GMP from the actual integers 2^L-1 and 3^L-1, comparing the result with the decimal expansion of the independently reconstructed product. This is not a bit-length-only check. `register_gcd_results.jsonl` and `register_tail_results.jsonl` contain per-period receipts; repeated L's, if any, must be deduplicated. `summarize_register.py` produces the combined status. The file `register_preflight.json` is separate divisibility-and-primality evidence, not itself a completeness proof.

The N17 row (L=12,252,240) has GCD 2,432 bits and 192 primes; N19 (L=232,792,560) has GCD 4,697 bits and 322 primes. These two large cases passed direct exact equality.

## Scope and limitations

Every submitted row has `fan_optimizer_status=SKIPPED_MISSING_SOURCE` and the top-level source path is machine-specific. This register supports factorization results, **not** the statement that width-2/3/4 fan optimization was actually run and failed. Do not ratify a fan exclusion from this data alone. If the earlier v9 cardinality theorem (minimum 1,200 primes for a pure cover in scope) is accepted, all these pools are below that threshold; that is a separate proof route and must not be conflated with the missing fan receipts. No implication of global Erdős #203 solution, historical frontier reconstruction, or Issue #4 completeness.

## Replay

From this directory (passing the path to the authentic JSON):

```bash
g++ -O3 -Wall -Wextra -Werror -std=c++17 register_gcdr.cpp -lgmp -o register_gcdr
python3 -BO register_check.py /path/to/w102_n17_n19_factorization_register.json
python3 -BO check_labels_intersections.py /path/to/w102_n17_n19_factorization_register.json
python3 -BO summarize_register.py
```

All arithmetic processes are bounded to two workers in the primary replay. `register_tail.py` was an optional three-worker run of the largest six non-N19 cases to improve throughput. `replay_pending.py` accepts the same input path plus optional workers count and resumes unfinished periods using existing receipts. Delete old receipts before an entirely fresh audit. The binary is generated locally and not a source deliverable.
