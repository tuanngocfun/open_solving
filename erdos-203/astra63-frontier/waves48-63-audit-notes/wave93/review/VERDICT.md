# Wave 93: prior eight reverified; no new exclusion

**160/557 finite fixed-period exclusions remain certified; 397 unresolved (53 prior claims, 344 outside the claims).** No Batch 1B clearance. No subtraction from the historical 748. Erdős #203 remains open.

[Canary replay](REPLAY.md) · [Proof review](canary.md) · [Audit findings](AUDIT.md) · [Council](COUNCIL.md)

The incoming bundle (42,172 bytes, 13 files, SHA-256 `16f41578488433e1846d5740033a0d277d3956a8b29a796dd353ffe716c1e143`) matched all supplied hashes and ZIP CRC. Its master selftest passes, with ten Python AST audits and nine child reports. This is not proof that all mathematical claims were replayed.

On the actual review input `23e4de8e6870552d85dcfc4d2f2739ecf53850f5`, the complete W92 public replay exited zero in a clean scratch copy. All eight Batch 1A GCDs and bounds were regenerated. W93's native-GMP joint-GCD CLI also passed four two-period shards with precisely the same eight GCD input claims. The full and modular routes share GMP. The receipt check preserves the exact 160/557 ID partition; it is not a new proof.

The separate bounded canary wrapper checks the actual eight W92 proof objects using pinned census bytes, GCDs and the peer arithmetic. Four deliberately altered certificates (residual, endpoint, ID, status) reject even after updating their checksums. An independent reviewer also checked all eleven peer mutations and four artifact-integrity failures. The wrapper has no new-cohort or freshness-attestation capability; requiring the upstream W92 replay is essential.

Additional complete exact GCD factorizations at L=55440 and L=65520 yield 55 and 56 distinct primes and joint-order sums 21493/18480 and 4519/4095. Both exceed one; the union bound does not exclude these periods. These are not an actual covering assignment.

## Governance

Keep PR #2 draft; leave #3 and #4 open. The submitted W93 source is not distributed as a proof engine here. Its mathematical countermodels and independent regression scripts are in the separate audit package. No Batch 1B run was authorized by these checks.
