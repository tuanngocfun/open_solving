# Wave 79 T07 — engineering HOLD resolved; local factor/primality certificate PASS

Pinned checkout: `70c6167b38ffe2e745abfa824d304f129e0824e9`. Shipped certificate hash `2f12827c8fdefe9292fe04ee79ab35619e53df2a180ae7388f9b0a157dc40a96` equals the exact Wave 78 shipped certificate.

## Actual live execution

`ERDOS_REPO_DIR=/tmp/repo_w79 python3 -B -O w79_t07_pure_python_45_factor_and_90_certs.py`: exit 0, all 12 named checks true, 93,383 ms total, 27,255 ms factor discovery. Actual recomputation of 48 residuals (45 greater than 1), 45/45 factorizations with exact products and 0 partials. 90 distinct prime factors, 79 deterministic 64-bit Miller–Rabin and 11 full recursive Pocklington roots (100 visited certificate nodes, max 166-bit prime, 371-bit residual). All 12 source negative controls rejected; no GP present. Output `regenerated-certificates.json` is byte-for-byte equal to the shipped W79 and W78 certificate (same SHA-256), including row identities, all exact factorizations and recursive witness trees.

Independent replay of both shipped and newly generated cert via pinned Wave 78 `review/certs/strict_replay.py` (alternate seven-base deterministic MR, independently traversed full n−1 Pocklington certificates) passed all 45 products/90 primes/100 nodes and 10/10 negative controls; compare `shipped-independent-replay.json` and `generated-independent-replay.json`. `audit_cert_payload.py` provides an independent schema layer, replays both payloads, compares exact byte hashes, and rejects all five additional metadata tests in `full-independent-replay.json`.

## Scope / minor metadata and portability findings

- Source's explicit factor discovery is pure Python; it uses exact integer arithmetic, not a probabilistic acceptance rule (large probable primes are accepted only after recursively verified Pocklington). Its symbolic residual calculation additionally uses SymPy 1.14.0 (ground types reported `python`). The immediate script has no subprocess import, but its **transitive W65 enumerator module imports subprocess and includes external factor helpers and an embedded factor table**. Source calls only `enumerate_h3_outside_k0`, and that function does not use those helpers or table. Therefore say “no external factoring binary executed” rather than "no transitive subprocess imports." No evidence of use of the precomputed integer factor table in W79.
- Actual strict verifier still accepts three metadata variants: extra unknown top-level field, extra unknown row field, integral-valued float component of shape. It rejects the added Boolean row square/bits cases correctly. This is a schema strictness gap, not a demonstrated false primality assertion or invalid shipped certificate. The independent wrapper rejects all five, including extra fields and float shapes. Source negatives already reject unknown **certificate-node** keys, not all enclosing payload keys.
- Original script's output path is hard-coded under /tmp. A CLI output path would make replays more portable and avoid collisions among concurrent runs. The source self-validates freshly generated output and the independent check validates the shipped JSON, with exact byte equality in this run.

## Decision

T07 engineering HOLD from W78 (PARI/GP dependency and missing live integer factor discovery) is closed for this pinned replay; numerical certification of the shipped bytes is independently complete. Still **Issue #4 OPEN**, not proof of unrestricted H3 branch support or a global covering obstruction. The 45 residual products are specific W77 stripped augmented-minor resultants, and full local-to-global obligations remain independent.

## Additional audited runtime confirmation

`audit_residual_calls.py <repo> <T07 source>` separately exercised the sole transitive W65 shape enumerator (48 exact shapes) with the embedded integer factor table replaced by an access-failing sentinel and all external factoring helpers replaced by failure functions. It then performed fresh integer factorization of all 45 pinned W77 residuals and built and checked all 90 prime certificates without reading supplied certificate data. Python's process audit hook rejected any attempted subprocess, spawn, fork, exec or system call; the final log reports zero attempted process calls, all expected results, and PASS. This complements, rather than replaces, the original T07 full symbolic residual recomputation. See `residual-call-audit.json`.
