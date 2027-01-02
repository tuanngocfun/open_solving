# Wave 75 rank-drop / two-dimensional M2 audit

**Scoped arithmetic PASS for the 42 listed M2 candidates after independent repair; original driver and general support census HOLD.** Neither this result nor the W74 exceptional M3 discharge settles Issue #4 or the global problem.

## Original driver deficiencies (reproduced)

- `--weights 2` completed under `python -B -O`: 83 admissible rank-drop roots outside the old global 170 primes, 42 K0-zero roots over 35 distinct primes. **All 42** calls to the imported W67 checker printed `W67_EXCEPTION: ValueError: unexpected nullity`. W67's entry point requires nullity 1 at weights 2 and 3; these cases instead have nullity 2 at weight 2 and 0 at weight 3. The W75 driver catches the exception and exits successfully. Thus original code does not evidence its own narrative 42/42 eliminations. `m2_only.log` is the full output.
- The `--full-heavy` unified gate runs t08 (66-row C++), never t01 or t02 despite help text advertising the full rank census. Gate success alone cannot cover RankDrops or v2zero.
- An actual all-61 M1..M6 run was started; the snapshot `full_w65_partial.log` reports M1=0 admissible roots outside170, M2=83 (42 K0), M3=17 (**0** K0), then was still computing M4. Unfinished, no claim of 144 new primes or completed multi-weight census. Original background log is outside this review tree; it may be collected separately if execution finishes.
- In fact the known `(3,11,10,2), q=35837, m=27245` case is not discovered by W75 t02 in either matrix mode. W75 excludes inactive rows, making M3 a 3x3 square determinant, whose nontrivial polynomial gcd has degree 6. Neither mode includes q=35837 in the content/residual resultant suspect set, despite determinant zero at that root. `known_m3.log` demonstrates both missed cases and replays the pinned W67 elimination for the same point. The W74 diagnostic and separate scoped proof remain valid but W75 t02 did not reproduce their 18/1 census.
- More generally when all maximal minors share a nontrivial primitive polynomial factor, roots of this factor may cause rank drops in infinitely many characteristics. Dividing it out and factoring only integer content or nonzero pairwise resultants of the residuals does not enumerate all such points. A square matrix has exactly one maximal minor, so this flaw is especially stark. For a finite K0 exception theorem, compute common factors/resultants including K0, separate geometric/generic common roots from finite bad characteristics, and prove the remaining cases. `all_m` and excluded `m=-1` are not classified, and a globally historical prime can be missing for an individual shape. The source does not prove completeness.

## Independent ordinary-polynomial proof for all 42 reported M2 points

`verify_m2_candidates.py` reads the exact reported K0 roots and uses SHA-pinned W67 ordinary remainder operations (`P_C(X+Y)P_D(X+mY)` modulo `P_A,P_B`), not the erroneous W75 call to W67's fixed-nullity entry point. It verifies K0 directly, proper-grid cardinalities (<q), and full centering rank of both C/D columns of M1. As a,b are invertible modulo q, translate A and B independently to center their first elementary coefficients; the M1 equations then force the corresponding C and D coefficients to zero. Direct finite-field elimination gives nullity 2 at weight 2 and full active-column rank at **every** subsequent weight through max(a,b,c,d), not merely weights 3–6.

Let `(z,y)` be coordinates in the computed basis of the M2 kernel. Weight 3 has zero residual (all weight-1 coefficients vanish) and unique solution 0. The weight-4 residual modulo the column space of M4 is homogeneous quadratic in `(z,y)`: the only lower nonzero coefficient weight is 2. Evaluate at `(1,0),(0,1),(1,1)` and compute all left-nullspace constraints, recovering their exact quadratic coefficients. Nonzero coordinates must meet these homogeneous constraints. Test all finite projective roots by factoring the univariate polynomial with y=1, plus the point `(1,0)` if admissible; filter by every constraint. This includes both coordinates zero/nonzero cases and does not rely on v2≠0. The zero vector in the M2 kernel alone is excluded by the full-rank induction: all coefficients of higher weight vanish, giving monic pure powers, not distinct finite sets of the specified size.

For each nonzero projective point, solve successive triangular remainder equations, rejecting any inconsistent linear system, and check exact residual after each successful step. Scaling `(z,y)` by any nonzero field element scales the even-weight residuals by the corresponding degree (w4 quadratic, w6 cubic), odd-weight residuals vanish. Therefore the projective tests suffice for every nonzero coordinate pair; this does not assume the scale is a square. The result is **17/42 eliminated at weight 4, 25/42 at weight 6 (50 projective points)**. Independent exact output `independent_m2.log` matches the narrative. `check_m2_primes.py` separately uses direct integer trial division through isqrt(q) for each of the 35 candidates. No global consequence follows without the missing support and geometric-to-arithmetic bridge proofs.

## Replay

With `D` the pinned repo's `erdos-203/astra63-frontier/waves48-63-audit-notes` directory and `PKG` the W75 source directory:

```sh
ERDOS_REPO_DIR=/path/to/pinned/repo python3 -B -O "$PKG/01_h3_all61_v2zero_and_algebra/w75_t02_all61_rankdrops.py" --weights 2 > m2_only.log 2>&1
python3 -B -O verify_m2_candidates.py m2_only.log "$D/wave67/review/derived-h3/check_large_q_remainders.py"
python3 -B -O check_m2_primes.py m2_only.log
python3 -B -O check_known_m3.py "$PKG/01_h3_all61_v2zero_and_algebra/w75_t02_all61_rankdrops.py" "$D/wave65/review/derived-h3/certify_beta11_h3_all_minors.py" "$D/wave67/review/derived-h3/check_large_q_remainders.py" "$D/wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl"
```
