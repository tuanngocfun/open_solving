# Wave 90 independent audit: 130/557 finite periods

**Scoped numerical RELEASE; PR #2 HOLD. Issues #3 and #4 OPEN. Erdős Problem #203 remains OPEN.**

Pinned review input: `366e539b86d83561a62ef86555ddc678398558d2`; actual default branch `erdos-203-binomial-hybrids` remained at `b4437020f3761252f5f7538008176fa3496f2009` during audit.

## Verified results

| Evidence | Result |
| --- | --- |
| Actual fresh exact full-power and modular GCD pairs | 45/45 |
| Known-prime incidences and valuations | 5,019/5,019 |
| Residual primes / bins | 34 / 33 |
| Independent torus projections / grid points | 13,467 / 219,408 |
| Worst bound (L=10,483,200) | $1956427/1965600<1$ |
| Prior verified / newly verified | 85 / 45 |
| Cumulative public finite-period cohort | **130/557** |
| Remaining public finite periods | 427 |
| Outside two screens | 45/45 (12 prior + 33 new) |
| Earlier claimed 213 still unverified | 83 (22 prior + 61 other) |

All 45 were members of the earlier reported-but-unverified cohort; new *verified evidence*, not 45 IDs beyond that earlier claim. No reduction of the historical 748 proxy. No global solution claimed.

## Audit of submitted gate

Original ZIP: 215,444 bytes, SHA-256 `fa1ff98b973aa1901a04376663661fe9bf6dbbd3aa06a46ad65bff1ce97b4f7b`. 19 entries; 1,090/1,090 transitive pins independently matched Git blob and checkout bytes. Original live gate 9/9 PASS, schema fixtures 204/204, math fixtures 12/12. The original verifier compares stored GCDs rather than computes them, may accept one route as dual, and does not in general establish maximal residual capacity, exact order-bin membership or all CRT hypotheses. Independent A/B/C fresh GMP work and complete residual factor verification establish the actual 45 certificates separately. See [gate peer](gate_peer.md), [numeric join](final_numeric_join.md), and [council](FINAL_COUNCIL.md).

The original incomplete verifier is not published as a verified proof engine. `source/` retains the independently validated witness data in five JSON shards, a byte-exact reconstruction helper, and the submitted ledger and identical direct/modular TSVs for reproducible identity comparison. `review/live/` is diagnostic original gate output, not fresh GCD evidence. Fresh mathematical receipts are in `review/replay_*`. [Replay instructions](REPLAY.md).

## Governance and next work

Keep the review PR draft; do not merge to the default branch. Issue #3 still requires full historical provenance, 65,145 residual-pool and 10,163 Stage B replays, original raw counts/chunks, 85 S19/678 S18 missing history and million-period reconciliation. Issue #4 needs the original H3 support/rank/projective and mixed-term proof, all 48 rows, all-k including r=1, and simultaneous unrestricted actual-prime assignment. T03 full 1M/50M peer rerun and T04/T05 inherited local algebra pass only in stated scope. [Ranked next priorities](NEXT_PRIORITIES.md). 
