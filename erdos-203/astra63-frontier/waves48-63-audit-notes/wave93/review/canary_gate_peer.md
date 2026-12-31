# W93 independent peer review of W92 canary wrapper

**Verdict: scoped PASS, not a fresh proof/census/GCD attestation.** I ran
`python3 -B canary_gate.py PATH_TO_WAVES REGENERATED_CENSUS --self-test`
independently; exit 0 and all six lines matched the existing log:

```text
PASS 8 known 768 residual 6 bins 6 worst 209171/234600 10322400
REJECT updated-hash residual: peer arithmetic rejected direction: ValueError: (10701600,)
REJECT updated-hash endpoint: peer arithmetic rejected direction: ValueError: (10701600, Fraction(18515849, 21403200))
REJECT updated-hash IDs: peer arithmetic rejected direction: ValueError: ('IDs',)
REJECT updated-hash status: peer arithmetic rejected direction: ValueError: (10701600, Fraction(18515849, 21403200))
SCOPED PASS W92 eight-proof canary; fresh upstream REPLAY.md required, not attested here.
```

## Independent negative controls
Using temporary copies only, I generated each of the pinned peer's 11
mutations separately, asserted the mutation actually changed the document,
executed the peer directly with the changed direction JSON, and invoked the
wrapper with the change's freshly computed SHA-256. All 11 direct invocations
exited 1 with a mathematical or structural ValueError (not a stale checksum)
and all 11 wrapper invocations rejected at the peer stage.

| Mutation | Direct peer rejection |
| --- | --- |
| normal [1,0] | (10701600, 7) |
| selected primes [5] | (10701600, 5) |
| bound 1 | (10701600, Fraction(18515849, 21403200)) |
| margin 0 | same exact fraction |
| tail 0 | same exact fraction |
| c=2 | (10701600, 254800) |
| first=22167602 | (10701600, 254800) |
| residual=0x1 | (10701600,) |
| known=[] | (10701600,) |
| L=10920000 | ('IDs',) |
| passed=False | (10701600, Fraction(18515849, 21403200)) |

Appending bytes to peer.py, batch.tsv, fold.tsv and census.tsv individually
also failed closed: respectively unexpected peer code, fold/batch mismatch,
fold/batch mismatch, and unexpected regenerated census. The original
census, peer and fold SHA-256 values respectively matched the constants
fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d,
c66ba42827cff94a9639f94f59d0a6f58cfb90ca97bbfeaaab410c91c3bed56c,
631291e7bee16b1e83bbb9297ab4260a3e113746772d7c0976737b32c0ed96f9.

## Trust boundary and remaining limits
The wrapper uses a fixed peer hash and invokes it in isolated Python mode with
explicit ValueError checks; peer factors the stored residual bins, checks
prime-power valuations/order with modular arithmetic, rational directional
mass, bound and strict margin. The wrapper also binds ordered IDs, true
statuses, exact JSON GCDs to the pinned fold bytes, fold=batch equality,
and exact summary/negative-control output. In the original probe, the SHA for direction JSON
came from the colocated manifest; it was not an independently anchored
revision signature. A legitimate regenerated direction can be accepted if
mathematically and structurally consistent with the fixed tables. Hashes
are byte integrity, not proof of origin nor freshness.

No GCDs are computed from full powers by this wrapper or its peer;
the peer checks valuations for supplied known and residual factors but
cannot establish absence of a missing factor from an erroneously incomplete
stored GCD. A stale census of exactly the pinned bytes is acceptable to this
wrapper. The `--self-test` validates negative controls rather than freshness;
the wrapper does not verify that the caller actually ran upstream replay.
Require zero-exit fresh W92 REPLAY.md (census regeneration plus both complete
GMP GCD calculations and cmp steps) and record that separately. The scoped
PASS is for eight W92 finite proofs only, and implies neither current W93
cohort promotion nor closure of unrestricted Erdős #203/#3/#4. No external
edits, shared source mutations or new claims were made.

The published wrapper additionally pins the normal direction hash to the exact W92 reviewed bytes. Root reran it in optimized Python: the same arithmetic summary and all four refreshed-hash mutations matched this log. This does not turn the wrapper into a freshness attestation.
