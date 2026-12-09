# Erdős #203: 47-smooth re-audit and bounded follow-up

**Review baseline:** [nnc2bz at `3e0b736`](https://erdosproblemaday.com/submission/nnc2bz). That review covers the 43-smooth **pure-cover** exclusion for joint orders at most 100,000. It is not a Lean proof or a solution to the original problem. The later maintenance commit does not change the certificate or extend its theorem. The 47-smooth census and the unsuccessful uniform-weight pilot below were the baseline for an improved, independently replayable [doubled-ray proof candidate](SMOOTH_47_CANDIDATE.md). Re-audit that candidate first; the fallback experiments below are only useful if it fails review.

## What the two reviews established

- **Erdős Problem a Day / Claude:** the published 43-smooth review is
  pinned to `3e0b736`. Its concrete follow-ups were to explain the sole
  missing-direction source and make the geometry tests reach the intended
  gates. The 43 maintenance patch does both without changing the certificate.
- **Gemini 4 Neon:** reported an independent replay of 47-smooth commit
  [`c9e02f8`](https://github.com/tuanngocfun/open_solving/commit/c9e02f83c9d020a2a2646027b82f56565b816de9),
  using separate gcd/order and rational-arithmetic code, direct local
  histograms, and separate checks of mixed 43×47 rows and the reverse lift.
  It reproduced all 9,639 completeness checks and the exact strict squeeze
  against 71. This is a model re-audit, not a 47-smooth site verdict. The
  supplied review is a transcript; its independent script and logs are
  not part of the repository.
- **Verification follow-up:** the 47 verifier now tests missing-affine and
  excessive-parallel directions at the same gate used by the real replay.
  Filling `(1,11)` must fail, 46 parallel rows must pass the gate, and
  47 must fail. These synthetic tests intentionally bypass input checks;
  the production proof still uses recomputed slopes and the pinned census.
  Reverting the ray weights separately still fails at the escape gate.

For a subsequent independent reviewer: save or attach a clean replay
script and machine-readable results, record the pinned commit, command
and dependency versions, and distinguish byte checks, arithmetic
checks and mathematical reasoning. Ask the site reviewer to examine the
47 result separately, in particular the offset-independent reverse lift
and the blocking-set argument. Nothing has been submitted for 47.

## Reproduce from the repository root

```sh
git status --short
git log -3 --oneline
git diff 3e0b736..HEAD --exit-code -- erdos-203/combined-screen/smooth_43_certificate.json
python3 erdos-203/combined-screen/verify_smooth_43_exclusion.py
python3 erdos-203/combined-screen/tools/verify_smooth_47_candidate.py --full
# For the pilot only, in an environment with gmpy2 2.3.2 and sympy 1.14.0:
python3 erdos-203/combined-screen/tools/pilot_smooth_47_bounds.py > /tmp/erdos-203-smooth47-bounds.json
```

The first two Python checks require only the standard library. Run without Python optimization (both verifiers check the 43 seed using assertions). The fast 47 replay (omit `--full`) rebuilds the 899 new indices on the pinned 43 seed. The full run independently checks gcd residuals at all 9,639 eligible indices, including all 8,740 old indices. Neither mode rewrites the reference JSON unless asked to with `--write-report`. This run's PDF was built from `paper.typ` with Typst 0.15.2.

### 43-smooth maintenance acceptance criteria

- Same 2,156 input rows, 2,040 survivors, and exact comparison:
  `78759170127806510076987 / 1530065992539070604047 < 65`.
- Only `p=73961` projects to `(1,40)` before peeling. Its joint order is `2^3 * 5 * 43^2`, and the first round removes it at `(43,2)`. Without the missing direction, an affine pencil of 44 lines is possible and the comparison does not close.
- The tampered slope must fail at slope recomputation. Separately, inject the missing normal into the geometry gate and require the affine-pencil rejection; leave the missing normal absent, raise one multiplicity from 42 to 43, and require the parallel-pencil rejection. A failure earlier in the verifier does not count as exercising either gate.

### 47-smooth census acceptance criteria

- 183 added primes, 2,339 rows total, and 2,236 survivors. Start-of-round safe-peeling counts must be recomputed on the **whole** enlarged pool.
- 2,061 surviving old rows, of which 21 were peeled in the reviewed 43 pool but survive here (including `90989`). Core partition: 1,875 neither, 186 43-only, 171 47-only, 4 mixed (`60631, 125303, 145513, 194017`).
- The 175 surviving 47-divisible rows have valuation one. Their normals omit `(1,11)`, which is absent even before peeling, and max multiplicity is 7. The core 43-projection (including mixed rows) omits `(1,40)` and has max multiplicity 13. Use canonical normals consistently, and check both affine and parallel pencils.
- An independent full replay should reduce every gcd residual to 1. Deliberately omitting `p=283` at `d=282` must leave 283. Report a nonunit residual as a blocker, not a proof.

## Proof pilots: outcomes to reproduce, not assumptions to reuse

The script emits exact fractions and forest edges. Rounding below is only for readability. The direct route needs an offset-uniform 43-only escape probability **strictly greater** than `22614696176353/2897370508032000` (about 0.00780525) with the direct pilot's product weights. At equality the capped mean is 71; a non-strict comparison is insufficient.

| Fixed-strategy diagnostic | Result |
|---|---:|
| Direct two-block escape lower bound, original split | −0.01116349 |
| Direct escape lower bound, best factor bipartition | −0.00897086 |
| Sparse forest correction alone (32 anchors, coprime joint orders) | 0.01270081 |
| Required correction if using a forest alone | strictly greater than 0.03687249 |
| Best bipartition plus forest on the **other rows only**: escape lower bound | −0.00781262 |
| Escape lower bound on the 1,875-row ≤41 base, best factor bipartition | 0.01370427 |
| Two separate marginal mean bounds on that ≤41 escape set | 49.90134 (pure 43), 57.33120 (all 47, stripping 43 and 47) |

A negative lower bound is vacuous, not a measured negative probability. These are bounds for this strategy and these edge sets, not impossibility results for better measures. The two marginal means do **not** guarantee a common good point.

## Original re-audit brief

**First: try to break the [47-smooth candidate](SMOOTH_47_CANDIDATE.md).** Run
`python3 erdos-203/combined-screen/tools/verify_smooth_47_candidate.py --full` and then build an independent replay. The doubled-ray weights give a positive floor ≈0.00970485 and exact capped mean ≈63.62452 < 71. This is the brief issued before Neon’s report above. Do not submit based on our replay alone.

### Fallback only if the candidate fails re-audit

1. **Audit before optimizing.** Independently rebuild the 47 pool and the two histograms from orders, compare the core partition, and replay the unsuccessful bounds above. Check the small-factor translations and the division by the higher-lift modulus in the forest weights. Do not sum overlapping Bonferroni/Hunter corrections. The combined pilot is valid because the forest only uses rows outside both bipartition blocks.
2. **Try the joint 43×47 gate.** Fix arbitrary prime offsets. On the ≤41 escape set, let `a,b,c` count active pure-43, pure-47, and mixed rows. It suffices to certify a base point with `a<=64, b<=70, a+b+c<=134`: allocate each mixed row to either coordinate within capacities 64 and 70. The resulting line sets cannot cover their respective planes by the missing-direction/cap bounds. Choose an escaping point in each plane; every mixed rectangle is avoided in at least its assigned coordinate. The lower bounds on lines in a covering fiber are 65 and 71, respectively.
3. **Prove the point is uniform in the offsets.** Bound the *unconditioned* mass of the ≤41 escape set intersected with the bad union `{a>=65 or b>=71 or a+b+c>=135}`, and compare it strictly with the exact base lower bound. Try first/second factorial moments, followed by a joint majorant if useful. Pair intersections need CRT compatibility and upper bounds under the *actual* local distributions (use maxima over offsets), not an independence assumption. Keep exact slack and the dominant terms. If revisiting the cheaper direct forest, a candidate extension is shared-2 pairs with independent normals: compute offset-uniform joint **minima** under the actual local measure, and only divide for higher lifts after checking surjectivity.
4. **Stop cleanly.** One bounded pass first. If inconclusive, report the failed inequality and consider a smaller 47-smooth cap before expanding to 53. A witness for chosen offsets or a favorable approximate run is not a uniform exclusion. Before proposing a new Erdős submission, require a strict exact inequality, review of reverse peeling, a replayable certificate, and an independent audit. Do not submit on the basis of the direction census alone.
