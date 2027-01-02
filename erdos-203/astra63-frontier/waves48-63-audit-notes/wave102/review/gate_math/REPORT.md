# W102 mathematical verification gate audit

## Verdict

**HOLD general verifier.** This does not invalidate the authentic 32-row candidate set if independently checked with complete prime products and actual fan fibres.

### Exact one-point fixture

For (L=12), direct integer arithmetic gives (G(L)=gcd(4095,531440)=455=5cdot7cdot13).
For (n=1), the prescribed grid consists of ((0,0)). Its residue is 1 for every prime in the complete pool; a single prime with target residue 1 covers that point. Hence a universal strict fan bound (B<n) cannot hold on this witness set.

The supplied C++ engine correctly computes (B=1) and rejects the claimed (B=0). The supplied Python CLI accepts the same false bound under both forms of caller-supplied arithmetic: an empty `fan_terms` list, or `center_assignments=[[]]` with zero outside upper bound. Both return PASS with exact GCD, three verified primes, one verified fan bound and positive strict margin. These are not independent fibre computations. No external or operational security target is involved; these are tiny mathematical certificates.

### Metadata contract

For the same exact period and (n=20), the C++ engine on centers ({5,7}) returns (H=B=11), deficit (0), margin (9). The public CLI accepts contradictory row data (wrong width/centers, prime count 999, negative claimed deficit, claimed B-from-DP zero) because the Python parser ignores those fields and the engine batch mode tries its fixed center sets rather than the declared set. A separate fixture with row margin 123 likewise passes while the summary correctly derives 9. This is metadata unsoundness, not a false strict exclusion for this valid n=20 witness.

### Repair boundary

1. Remove the caller-supplied sum mode from the mathematical-certification CLI, or replace it with independent fibre generation from the complete prime pool, exact grid and declared centers; require each leaf contribution and center state to be independently derived. For authentic W102 rows the current Python route cannot operate without adding extra terms or assignments.
2. Validate unique centers with correct width and membership in the factor pool. Transmit the exact declared centers to C++ rather than trying defaults. Return typed per-row results including L, n, centers, H, B, margin and deficit; compare against the declared values, including row margin and prime count. 
3. Distinguish the identity H−B from an independent DP replay; it proves algebraic consistency only.
4. Keep the direct GCD/primality checks and row-count/summary arithmetic. Separate package-wide governance and provenance requirements from the numerical proof. No generalized PASS until the two explicit one-point countermodels are rejected.
5. Preserve the original input unmodified; add these tiny fixtures to a clean independent test suite.
