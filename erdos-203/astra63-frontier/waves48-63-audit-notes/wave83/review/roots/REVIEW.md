# T04 independent regression audit (Wave 83)

**Scoped PASS.** Source T04 executed under `python -B -O` on the pinned checkout 035e23d; exit 0, 15/15 checks, 67.491 s. No external writes, no private queue.

A second execution of the previous independent binomial-coefficient/dense-polynomial implementation reproduced W82's exact rowwise JSON, not merely totals. Fresh W81 specialization root enumeration from the pinned localization factors reproduced all 78 distinct keys and every M2 rank. Independently reran W81's W4 peer using exact factorization and deterministic 64-bit primality / recursive Lucas checks: 56 strata, 111 distinct prime factors, 201 proper incidences, 106 proper primes, 118 rank-three consistent roots (42 ≤307 and 76 >307), compact max 302 bits, 5 recursive Lucas proof nodes. The W83 source W4 factor check is otherwise only a product/divisibility check; "116 Bezout verified" is inherited from pinned W81 data, not 116 fresh symbolic identities in T04 itself.

Fresh row-by-row reconciliation:
- 78 specialization roots: 74 excluded (W4=2, W6=56, W7=8, W8=7, W10=1), 4 explicit covers (two rank-2), 0 undecided;
- 8 W4/W6 exceptions: 4 excluded at W12, 4 explicit covers, 0 undecided;
- disjoint keys between the two particular ledgers, but do not add to other historical counts without an explicit join;
- every exclusion agrees with the separate zero-v2/M3 branches and both singular W4 branches at (4,11,9,4), q=73,m=57 and (4,11,7,6), q=4859273,m=4178242. If h4=0 all A/B roots collapse; nonzero h4 is excluded at W8 using fourth-root dilation over the algebraic closure (not a claim every scalar is a fourth power in Fq). This relies on the inherited centered necessary coefficient theorem.
- direct independent pair enumeration and determinant-minor rank checks for all eight actual finite local witnesses: all sets have correct cardinalities, range, and zero uncovered A×B pairs. Both rank-two witnesses cover 44/44 pairs, respectively 28/12/4 and 22/20/2 sum-only/difference-only/both.

## Replay
Set REPO to the pinned 035e23d checkout, SOURCE to W83's original source folder, OUT to this folder; BASE to the inherited W81 review folder under `$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes/wave81/review`.
```sh
python3 -B -O "$SOURCE/w83_t04_78roots_74_4_0_and_rank2_witnesses.py" --repo "$REPO" --out "$OUT/t04_live.json"
python3 -B -O "$BASE/../../wave82/review/roots/independent.py" --repo "$REPO" --out "$OUT/independent.json"
python3 -B -O "$BASE/council/specialization_roots.py" > "$OUT/specialization_roots_fresh.json"
python3 -B -O "$BASE/council/w4_peer.py" "$BASE/w4/t01_ledger.json" > "$OUT/w4_peer_fresh.json"
python3 -B -O "$OUT/reconcile.py" --repo "$REPO" --dir "$OUT"
```
The SymPy specialization root and W4 peer invocations emitted a deprecation warning on ordered comparisons of modular integers; no numerical mismatch. Logs note this separately.

**Scope:** no new local classifications versus W82; no evidence that these finite witnesses admit simultaneous actual-prime labeling/global CRT or that arbitrary lifts/power systems are exhausted. Issue #4 stays OPEN, PR #2 HOLD.
