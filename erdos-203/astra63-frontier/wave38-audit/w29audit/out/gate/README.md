# Wave 30 release-gate audit and replacement

## Independent replay of producer's red-team suite

Both stock gates were copied with the supplied suite to an isolated temporary directory, then executed with `python3 -B -O`. Results:

| Gate | Old 28 probes blocked | New 12 blocked | Total blocked / 40 |
|---|---:|---:|---:|
| W29 v2 | 10 | 2 | 12 |
| W30 v2.1 | 28 | 6 | 34 |

The six W30 bypasses match its report: negative exponent, obfuscated builtins, default-argument DMAX, BOM/whitespace keys, direct `int.__truediv__`, manifest CRLF/trailing space. See `stock_v2.log` and `stock_v2_1.log`.

Additional structural issue: AST syntax inspection cannot establish arbitrary Python semantics. Even a perfectly hygienic producer returning a wrong integer may pass. The v2.1 blanket ban on AST division also blocks valid `Path / "name"` and exact Fraction division. Do **not** chase more AST denylist rules as a security or proof boundary.

## Replacement: integrity vs. evidence

`pinned_gate.py` has two modes, deliberately different from the original API.

1. **snapshot**: verifies exact external SHA-256 manifest pin, strict ASCII paths and LF manifest grammar, exact file/directory inventory, no links/nonregular files, and every listed byte hash. Does not import or execute producer code.
2. **results**: additionally requires a separate externally pinned policy JSON outside the bundle. The policy describes exact inventory and per-file normalized result schema, moment type/family, dmax and expected rows (including q, kernel, cap model, bounds and status). It checks exact canonical integer arithmetic, primality in the finite q≤15173 domain and cross-file same-moment q disjointness. Every JSON in a normalized result bundle must have a contract. No unanchored mode; no producer self-authorization.

The policy is an explicit trust anchor, created **after external review**, never generated anew from a submitted archive on each verification. An attacker can rehash their own archive; supplying such a rehash as a trusted pin is not authentication. Even with a valid pin, neither mode establishes a covering-system inequality, independent source-to-output regeneration, tail compatibility, proof non-overlap, or a theorem. Specific historical Wave29/30 master-ledger schemas are not accepted by the normalized result mode without translation and independent row contracts. Snapshot integrity only is established on these original archives. The finite q limit is intentional; infinite-tail certificates require a different method-specific verifier.

The immutable snapshot is assumed to be a fresh, quiescent extraction in a controlled workspace; not hardened against concurrent filesystem writers or maliciously replaced parent directories. Archive extraction and pin distribution are separate responsibilities.

## Replay

```sh
python3 -B -O test_gate.py
python3 -B -O pinned_gate.py snapshot <Wave29> 6e93e5e04889b7cd523318f86c6261a8c4f851a710a3efef25db66efc2f8145a
python3 -B -O pinned_gate.py snapshot <Wave30> c013db74158673460057ce6cddaf36d1ad6ea443f9f02a579e5f021d3fc82458
```

Observed: 1 positive clean normalized fixture accepted (including a valid Path division), all 55 negative fixtures refused. The first 40 model the original attacks under the new trust boundary, not a rerun of the incompatible AST API. Modified producers are refused because they differ from immutable approved bytes, **not** because the new gate purports to understand their semantics. The additional 15 exercise canonical numbers, path traversal, duplicate manifests, law and status, inventory, hardlinks and policy modification. Duplicate q across files is rejected even when the two files are individually correctly hashed and their exact rows are supplied in a valid policy.

Original W29 and W30 inventory checks: 18/18 and 19/19 manifested files respectively, excluding manifests themselves. The supplied ZIP SHA-256 matches the user-provided W29 digest and pasted W30 digest. This is not proof validation. Keep the global score HOLD until mathematical gates pass.
