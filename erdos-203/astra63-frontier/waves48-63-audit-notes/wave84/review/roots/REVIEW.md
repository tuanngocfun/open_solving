# T05 independent Wave84 regression review

Fresh alternate computation on pinned Wave83 head 9bc26314f58b79f950fc30ef8277b8be8708ad64 reproduces **all** W82/W83 numeric artifacts below, exact parsed JSON equality, rather than relying on the wrapper's aggregate counts.

- Dense binomial recurrence: 78 specialization roots (74 eliminated, 4 actual local covers, 0 undecided), 8 separate W4/W6 exceptions (4 eliminated, 4 local covers, 0 undecided). All finite root/zero-v2 histories match W82 rowwise. Fresh exact specialization root scan matches all 78 keys and ranks.
- Independent direct A×B enumeration of pinned W83 local witnesses confirms all eight distinct covers, exact sizes/ranges and determinant-minor ranks; zero uncovered. See inherited_direct_witnesses.json. Two rank-two cases genuinely cover 44/44.
- W4 peer independently verifies 56 strata, 111 distinct factor primes (deterministic 64-bit checks plus five recursive Lucas nodes), 201 proper prime incidences / 106 proper distinct primes, 118 consistent rank-three roots (42 <=307 and 76 >307), compact max 302 bits.
- Direct finite-field rank calculation: 75 rank-two M2 keys, 112 unique legal rank-drop M3 roots.
- Independent SymPy quotient-field W4–W11 recurrence reproduces seven complete characteristic-zero histories and the six elimination weights; the remaining generic rank-three factor is (8,11,13,4), m=-1, an actual integer witness.
- Recursive certificate replay independently verifies 57 residual product factorizations, 92 certified primes, 117 nodes, four large roots; all proper denominator residuals=1. The 90-prime T07 census is separate.

Standalone W84 T05 started under python -B -O; its current JSON and root gate result should be checked when completed. T05 reruns pinned W83 T04 and T06. Its sole tolerated T06 mismatch is expected W83 head pin vs actual W84 baseline; no error in inherited mathematical checks. The source W4 “116 Bezout” statement is inherited from prior pinned W81 computation, not fresh reproduction of 116 symbolic identities by T05. No new classification beyond W83.

Scope: 62/63 generic rank-three char0 eliminations are on nonzero v2 only, with square-root normalization over algebraic closure; four generic rank-two strata separate. Canonical v2=0,v3≠0 branch covers 61 beta=11 shapes and proper primes, not v2=v3=0. B tail absent through W11 because b=11; later weights must include reciprocal B tail. The 78/8 finite ledgers have disjoint keys but not interchangeable with historical/global counts. The singular fourth-moment branches use fourth-root dilation over the closure; existence of actual local covers does not imply actual-prime labeling/CRT. Issue #4 OPEN; PR #2 HOLD.

Reproduce using separate pinned CHECKOUT; all output files in this folder:
```sh
export ERDOS_REPO_DIR=CHECKOUT
B="$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes"
python3 -B "$B/wave82/review/roots/independent.py" --repo "$ERDOS_REPO_DIR" --out independent.json
python3 -B "$B/wave81/review/council/specialization_roots.py" > specialization_roots_fresh.json
python3 -B "$B/wave81/review/council/w4_peer.py" "$B/wave81/review/w4/t01_ledger.json" > w4_peer_fresh.json
python3 -B "$B/wave81/review/m3m2/direct_rank.py" > direct_rank.json
python3 -B "$B/wave81/review/council/w56_char0_w11.py" "$B/wave81/source/w81_t02_w4_7strata_and_w5w6_attack.py" > char0_sympy.json
python3 -B "$B/wave80/review/council/check_m3_certs.py" > m3_cert_peer.jsonl
python3 -B -O ../../source/w84_t05_roots_74_4_0_and_canonical_m3_m2.py --repo "$ERDOS_REPO_DIR" --out t05_live.json
python3 -B -O reconcile.py --repo "$ERDOS_REPO_DIR" --dir .
```
Peer commands omit -O to retain assertions (where present); SymPy printed only modular integer comparison deprecation notices.

Coordinator follow-up: source standalone T05 completed PASS 9/9. The actual track JSON is included, and reconcile.py re-executed PASS with reconcile.json.
