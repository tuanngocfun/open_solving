# Wave 100 junction-tree certificate contract: independent scoped review

**PASS for the mathematical objective and receipt verifier on tested legitimate integer inputs.** No evidence here that the two large claimed exclusions are independently established; those require the separate full-pool fan replay.

## Independent derivation

For one residue assignment, let selected indexed point masks be `A_p`. For any valid forest of bags with running intersection, define

```
U_JT = sum_i |union of A_p over p in B_i|
       - sum_{ij in E} |union of A_p over p in (B_i intersect B_j)|.
```
At every covered index, the marked bag graph has at least one component; the difference counts those components. Thus `U_JT >= |union_p A_p|`. The running-intersection property makes the corresponding sum of individual cardinalities count each prime once, so the Wave 100 objective equals `H - U_JT`. Minimizing that expression is safe: a strict minimum larger than `H - n` implies all complete-pool assignments cover fewer than `n` indexed positions. A witness of the minimum alone would be insufficient; this verifier also independently recomputes the DP and compares the objective.

## Executed checks

- 132 full small legitimate certificates across 11 periods and widths 1–4, with disjoint forests, fan trees, and multi-prime bags joined by empty separators. 44 empty-point cases, 50 repeated-point-index cases, 108 cases with explicit valid owner maps.
- Independently reconstructed complete small GCD prime lists by integer trial division and computed residue masks by modular inverses. Brute-enumerated 82,264 distinct hit-mask combinations including an empty mask, using the union formula above (no stock DP, no stock inclusion–exclusion); verified exact H/min-cost and union bound at every assignment.
- All 41 strict outcomes passed independent actual-union comparison. All 132 typed receipts passed stock Python and the independently compiled stock C++17 check, built with `g++ -O3 -std=c++17 -Wall -Wextra -Werror` without diagnostics.
- 12 ordinary metadata consistency controls with fresh canonical digests rejected: extra field, floating coordinates and prime, boolean count, wrong n, threshold, witness cost, owner, separator, DP and residue fields, missing pool record.
- `python -B` and `python -BO` receipts byte-identical.

Reproduce with original incoming sources and compiled stock engine:
```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror "$I/w100_jtree_w4_engine.cpp" -o /tmp/w100_jtree_check
python -B jtree_contract.py "$I" /tmp/w100_jtree_check
python -BO jtree_contract.py "$I" /tmp/w100_jtree_check
```
See `jtree_contract.json` for all small objectives.

## Remaining interface caveats (not a false finite-cover proof)

- `build_jtree_cert_v2` silently integer-coerces supplied coordinates, bag primes, and edge indices before producing the receipt. E.g. an input coordinate 0.25 becomes 0, and the returned receipt correctly verifies the rounded integer instance, not the caller's original noninteger input. Prefer rejecting noninteger builder inputs rather than coercing. Verifier itself rejects nonintegral actual certificate fields.
- `solve_jtree_overlap_dp_v2` accepts a caller-provided owner map without explicit validation in the direct API; the full verifier validates the ownership keys, ranges and containment before replay. C++ uses its own valid owner map; optimum is unchanged by choice of valid owner.
- Repeated point coordinates are accepted. This is harmless for the mathematical indexed-position cover obstruction (every indexed occurrence would have to be covered), but avoid describing the list as a distinct point set unless uniqueness has been checked.
- JSON parser consumes a parsed object and does not enforce unique raw JSON property occurrences; the object and digest are fully compared after parsing. An input-level strict schema or duplicate-key rejection is a useful representation hygiene improvement only. Dual C++ replay is optional, so identify which engine actually ran.
- These checks do not establish completeness of historical provenance, original H3/all-k results, or general Erdős #203.

Recommendation: scoped RELEASE of the mathematical JTree certificate procedure, and narrow builder input validation follow-up. Retain overall HOLD until independent full-period tests and issue-level evidence are complete.
