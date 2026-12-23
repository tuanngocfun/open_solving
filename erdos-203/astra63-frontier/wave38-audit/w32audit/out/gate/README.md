# Wave 33 scoped snapshot-gate audit

## Findings

1. The supplied stock V3 suite reports 58 checks (1 positive, 57 negatives) with exit 0 under `python3 -BO`. However, case 27 `mark_cli` invokes a nonexistent sibling `pinned_gate.py` instead of `pinned_gate_v3.py`. Failure-to-launch gets counted as an expected rejection, not evidence of CLI semantics. The claimed separate 73/73 adversarial suite is not included in this archive.
2. The two reported static fixes are present: `root.parents` symlink checking and lower-case suffix classification of JSON. Duplicate escaped JSON keys, invalid numeric encodings, traversal, unexpected files/directories, and hard-link cases are rejected by stock fixtures subject to the authenticated external policy assumption.
3. Stock V3 still has a directory-path TOCTOU: a controlled test monkeypatches `inventory` to replace a nested directory **after inventory** with a symlink to an identical payload in another directory. Leaf-only `O_NOFOLLOW` does not prevent the intermediate symlink traversal. Stock V3 accepts. This is a scoped path-confinement defect, not a hash attack: the read bytes still match the externally pinned digest. It does not directly change a mathematical ledger.
4. V4 opens every root and policy directory component using anchored `dir_fd` plus `O_DIRECTORY|O_NOFOLLOW`; traversal is descriptor-rooted, every regular-file read is bounded/single-link/no-follow, and before/after inode metadata and inventory are checked. It returns an authenticated in-memory byte map. The result policy is read under an anchored external directory too. This is not an atomic filesystem snapshot or an execution sandbox. Do not run later arbitrary path-based sources based on gate success; authenticate and freeze/copy the actual bytes into a trusted immutable execution environment first. An independently reviewed externally retained manifest/policy pin remains mandatory. It is not a theorem prover or arbitrary source analyzer, and does not establish mathematical validity.
5. The V4 CLI test independently creates a properly pinned malformed result (schema_version 999), invokes the actual V4 CLI, demands exit status 1 *and* exact rejection reason, and fails the test if process launch or diagnostics do not match. A positive CLI control is also run.
6. Additional scope: directory descriptors prevent the parent-symlink race shown in the fixture and ordinary intermediate-path redirections; metadata checks detect many ordinary concurrent changes, but no claim of atomicity, hostile mount namespace safety, or unbounded resource denial-of-service resistance.

## Replay

Run in this directory:
```sh
python3 -BO test_gate_v4.py
python3 -BO test_gate_v4_independent.py
```

* Supplied V3: 58 reported (one false-positive test methodology confirmed).
* Patched V4: 58/58, including real CLI rejection.
* Additional independent: 19/19, including explicit V3 accepted race and V4 denied counterpart; the V3 accepted fixture is a reproduced vulnerability, not a pass of its policy.
* No untrusted producer scripts were executed.
