# Wave 92: eight fixed-period exclusions; no merge

**160 of 557 excluded** under the finite torus model, conditional on the 152 previously verified. The eight period IDs are all from the outstanding 61 claims. **397 unresolved: 53 earlier claims and 344 other periods.** Nothing is subtracted from the historical 748. Erdős #203 remains open.

[Reproduce](REPLAY.md) · [Run log](replay.log) · [All bounds](direction.json) · [Exact cohorts](join.json) · [Council](COUNCIL.md) · [Toolkit review](AUDIT.md)

## Independent arithmetic

At review input `baff55fe9e4ff3ba6bee65220391c7cd9cd51f1d`, the prior public replay passed for W91's 22 additions; the earlier 130 were inherited, not re-proved. The W92 bundle proposes the eight Batch 1A periods but contains no computed eight-row proof. We produced a separate replay for them.

The W92 native GMP CLI checked four two-period shards (16 base rows), computing the joint GCD with full powers and both modular reductions. A separate helper run rejected all eight adjacent wrong GCD claims. Public reproduction needs neither the submitted source nor its gate: full powers and Mersenne folding agree with the saved integers. They share GMP. A regenerated 22-million census and independent endpoint check confirm 768 known incidences and six residual primes in six bins. All 18 direct controls and 11 endpoint mutations were rejected.

| L | Conditional upper bound | Charged residual |
| ---: | ---: | ---: |
| 10701600 | 18515849/21403200 | 1/254800 |
| 10920000 | 1352407/1560000 | 0 |
| 10299960 | 111591/127160 | 1/47685 |
| 10225800 | 388487/444600 | 11/2272400 |
| 10322400 | 209171/234600 | 0 |
| 10474200 | 1162529/1309275 | 0 |
| 10867500 | 9394687/10867500 | 1/72450 |
| 10909800 | 9643169/10909800 | 1/606100 |

The maximum is **209171/234600** at L=10322400, leaving **25429/234600**. The [argument](finite_council.md) permits at most one translated kernel per eligible prime on the full exponent torus. Neither the global conjecture nor unrestricted lifting follows.

## Decision

Accept the eight independent finite results, not the incoming evidence gate. Leave PR #2 in draft and issues #3 and #4 open. Do not treat this review as successful clearance for Batch 1B. First require the unchanged eight witnesses to pass a content-aware gate and deliberately corrupted witnesses to fail even after regenerating their digests.
