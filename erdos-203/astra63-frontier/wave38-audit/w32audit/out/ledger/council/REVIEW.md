# Scope-verifier red team and pinned conditional arithmetic

Stock Wave32 and prior scoped checker are intentionally arithmetic-only, but neither validates all source labels. Running new mutations under `python3 -B -O`, the scoped verifier accepted 8/10 (SOLVED status, changed tier label/status, zero declared delta, altered release baseline, reordered seven row floors, changed discrepancy, invented approval). It rejected wrong total and wrong scale. No mathematical conclusion follows from passing a sum check. Results in mutations.log.

The strict replacement `pinned_consumer.py` reads seven source JSON blobs once each, compares bytes against hard-coded SHA256 values observed at audit time, rejects duplicate JSON keys/nonfinite constants, and computes conditional arithmetic from authenticated contents. It checks exact all-prime q sequence over [211,15187), 1,726 old/new stage rows, stage rounding (recovered old rounding within one unit), all finite sums, q11 dual objective ceiling and residual sum, the 21-stage geometry floor aggregation, sieve per-q/partner uniqueness and aggregated correction, and q23 candidate arithmetic. It does not execute source files. 10/10 changed source ledgers refused by pins. This is a *fixed snapshot consumer*, not a filesystem lease or trust bootstrap: distribute the verifier/digest through a trusted channel; a modified verifier with replaced pins is not a check. Hash agreement is distinct from proof validity and replay of inputs; the q23 candidate stays optional until its independent council passes.

Output conditional without q23: 2098076818698262178451362/S, prefix 972496979101972272725135/S. With q23 IF council approves, 2093402375505586386091600/S and prefix 967822535909296480365373/S. Neither less than one globally, neither a solution to #203. The script expressly refuses any altered authenticated input, even equivalent formatting. Its scope is arithmetic over inherited conditional certificates, not a proof of their mathematical assumptions.

Run from workspace root:
```
python3 -B -O w32audit/out/ledger/council/pinned_consumer.py w32audit
python3 -B -O w32audit/out/ledger/council/mutations.py w32audit
```
